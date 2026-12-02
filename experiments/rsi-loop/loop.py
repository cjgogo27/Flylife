"""Budgeted sequential selection, versioning and promotion on real archived assays."""
from pathlib import Path
import argparse, csv, hashlib, json, sqlite3
from contextlib import contextmanager
import os
import numpy as np
from scipy.stats import binomtest, spearmanr
from policies import predict, propose, rank

ROOT = Path(__file__).resolve().parent
TRACKS = ("adaptive","fixed","random")
def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
def dump(value):
    return json.dumps(value, ensure_ascii=False, sort_keys=True, allow_nan=False)
def paths():
    return ROOT/"data", ROOT/"protocol.json"
class Dataset:
    def __init__(self):
        data, cfg = paths()
        with np.load(data/"features.npz", allow_pickle=False) as bundle:
            self.X=bundle["X"]; self.ids=list(map(str,bundle["ids"]))
            self.group=np.asarray(bundle["group"]).astype(str); self.split=np.asarray(bundle["split"]).astype(str)
        assert len(set(self.ids))==len(self.ids)==len(self.X)==len(self.group)==len(self.split)
        assert not set(self.group[self.split=="pool"])&set(self.group[self.split=="holdout"])
        self.index={name:i for i,name in enumerate(self.ids)}
        self.config=json.loads(cfg.read_text(encoding="utf-8-sig"))
        self.seed=self.config["seed"]
        self.pool=set(np.where(self.split=="pool")[0].tolist())
        rng=np.random.default_rng(self.seed)
        cfg=self.config
        # Randomization uses identities and scaffolds only. Reserve entire sentinel scaffolds.
        groups=np.unique(self.group[list(sorted(self.pool))]);rng.shuffle(groups)
        self.sentinels=[]; reserved=set()
        for group in groups[:cfg["rounds"]*cfg["sentinel"]]:
            members=np.where((self.group==group)&(self.split=="pool"))[0]
            self.sentinels.append(int(rng.choice(members)));reserved.update(members.tolist())
        self.acquirable=self.pool-reserved
        assert len(self.sentinels)==cfg["rounds"]*cfg["sentinel"]
        assert len(self.acquirable)>=cfg["initial"]+cfg["rounds"]*cfg["active"]
        self.initial=list(map(int,rng.choice(sorted(self.acquirable),cfg["initial"],replace=False)))
    def collect(self, indices, mode):
        ids=[self.ids[i] for i in indices]
        if mode not in {"pool","holdout"} or any(self.split[i]!=mode for i in indices):
            raise ValueError("Requested labels outside the authorized split")
        want=set(ids)
        with (ROOT/"data"/"replay_oracle.csv").open(encoding="utf-8-sig") as f:
            rows={r["id"]:r for r in csv.DictReader(f) if r["id"] in want}
        if len(want)!=len(ids) or set(rows)!=want: raise ValueError("Label identity mismatch")
        names=["live"] if mode=="pool" else ["live","uv"]
        result={n:[float(rows[k][n]) for k in ids] for n in names}
        if not all(np.isfinite(v).all() for v in result.values()):raise ValueError("Invalid observations")
        return result

@contextmanager
def txn(db):
    db.execute("BEGIN IMMEDIATE")
    try:
        yield
        db.commit()
    except BaseException:
        db.rollback(); raise
def init(db,d):
    db.execute("CREATE TABLE IF NOT EXISTS meta (k TEXT PRIMARY KEY,v TEXT NOT NULL)")
    db.execute("CREATE TABLE IF NOT EXISTS ledger (track TEXT, round_no INTEGER, phase TEXT, payload TEXT NOT NULL, PRIMARY KEY(track,round_no,phase))")
    with txn(db):
        names=["protocol.json","policies.py","loop.py","data/features.npz","data/replay_oracle.csv"]
        hashes={n:sha(ROOT/n) for n in names}
        old=db.execute("SELECT v FROM meta WHERE k='version'").fetchone()
        if old and json.loads(old[0])!=hashes:raise RuntimeError("Inputs or code changed; use another run directory.")
        if not old:db.execute("INSERT INTO meta VALUES('version',?)",(dump(hashes),))
def get(db,track,t,phase):
    row=db.execute("SELECT payload FROM ledger WHERE track=? AND round_no=? AND phase=?",(track,t,phase)).fetchone()
    return json.loads(row[0]) if row else None
def put(db,track,t,phase,payload):
    db.execute("INSERT INTO ledger VALUES(?,?,?,?)",(track,t,phase,dump(payload)))
def snap(db,track,d):
    rows=db.execute("SELECT payload FROM ledger WHERE track=? AND phase='observe' ORDER BY round_no",(track,))
    inds=[];values=[];history=[];champ="knn5";logs=[]
    for (raw,) in rows:
        o=json.loads(raw);inds.extend([d.index[k] for k in o["ids"]]);values.extend(o["values"])
        if o.get("record"):
            history.append(o["record"]);champ=o["next_policy"];logs.append(o)
    if len(set(inds))!=len(inds): raise ValueError("Duplicate assay purchase")
    return np.array(inds,dtype=int),np.array(values),history,champ,logs
def fold_loss(d,policy,seen,y,seed):
    groups=np.unique(d.group[seen]); np.random.default_rng(seed).shuffle(groups)
    errors=[]
    for fold in np.array_split(groups,min(4,len(groups))):
        val=np.isin(d.group[seen],fold);pred=predict(policy,d.X[seen[~val]],y[~val],d.X[seen[val]],seed)
        for g in fold: errors.append(float(np.mean(abs(pred[d.group[seen[val]]==g]-y[val][d.group[seen[val]]==g]))))
    return float(np.mean(errors))
def make_plan(track,t,d,seen,y,hist,champ):
    conf=d.config;seed=d.seed+t*101
    if t==0:return {"ids":[d.ids[i] for i in d.initial],"starting_policy":"knn5"}
    rivals=propose(hist,champ,t) if track=="adaptive" else []
    cv={c:fold_loss(d,c,seen,y,seed) for c in rivals}
    challenger=min(cv,key=lambda c:(cv[c],c)) if cv else champ
    ss=d.sentinels[(t-1)*conf["sentinel"]:t*conf["sentinel"]]
    available=np.array(sorted(d.acquirable-set(seen.tolist())))
    scoring="random" if track=="random" else champ
    if scoring=="random":sc=np.random.default_rng(seed+991).random(len(available))
    else:sc=rank(scoring,d.X[seen],y,d.X[available],seed)
    chosen=available[np.argsort(-sc,kind='stable')[:conf["active"]]].tolist()
    ids=ss+chosen
    forecast=lambda p:predict(p,d.X[seen],y,d.X[ss],seed).tolist()
    return dict(ids=[d.ids[i] for i in ids],sentinel=[d.ids[i] for i in ss],active=[d.ids[i] for i in chosen],
        policy=champ,challenger=challenger,proposals=rivals,validation_mae=cv,
        incumbent_forecast=forecast(champ),challenger_forecast=forecast(challenger),n_train=len(y))
def paired_sign(improvement):
    x=np.asarray(improvement); nz=x[abs(x)>1e-10]
    return float(binomtest(sum(nz>0),len(nz),.5,alternative="greater").pvalue) if len(nz) else 1.
def observe(track,t,d,plan):
    inds=[d.index[k] for k in plan["ids"]]
    y=d.collect(inds,"pool")["live"]
    result=dict(ids=plan["ids"],values=y)
    if t==0:return result
    n=len(plan["sentinel"]);actual=np.array(y[:n])
    assert len(set(d.group[inds[:n]]))==n
    pred0=np.array(plan["incumbent_forecast"]);pred1=np.array(plan["challenger_forecast"])
    err0=abs(actual-pred0);err1=abs(actual-pred1);gain=err0-err1
    p=paired_sign(gain);threshold=d.config["alpha"]/d.config["rounds"]
    promote=bool(track=="adaptive" and plan["challenger"]!=plan["policy"] and gain.mean()>0 and p<=threshold)
    rho=None
    if np.ptp(actual) and np.ptp(pred0):rho=float(spearmanr(actual,pred0).statistic)
    rec=dict(n=plan["n_train"],spearman=rho,mae=float(err0.mean()),policy=plan["policy"],promoted=promote)
    result.update(record=rec,next_policy=plan["challenger"] if promote else plan["policy"],
                  sentinel_wins=int((gain>1e-10).sum()),sentinel_losses=int((gain< -1e-10).sum()),
                  sign_p=p,gate_alpha=threshold,challenger_mae=float(err1.mean()),acquired_mean=float(np.mean(y[n:])))
    return result

def step(db,track,d,stop_after_plan=False):
    rounds=d.config["rounds"]
    with txn(db):
        cur=db.execute("SELECT MAX(round_no) FROM ledger WHERE track=? AND phase='observe'",(track,)).fetchone()[0]
        t=0 if cur is None else cur+1
        if t>rounds:return False
        plan=get(db,track,t,"plan")
        if plan is None:
            seen,y,h,c,_=snap(db,track,d)
            plan=make_plan(track,t,d,seen,y,h,c);put(db,track,t,"plan",plan)
    # A crash here leaves an immutable ticket; resume uses its stored forecast.
    if stop_after_plan:return True
    with txn(db):
        if not get(db,track,t,"observe"):put(db,track,t,"observe",observe(track,t,d,plan))
    return True

def holdout_forecasts(db,d):
    hold=np.where(d.split=="holdout")[0];out={}
    for track in TRACKS:
        seen,y,h,c,_=snap(db,track,d)
        if len(h)!=d.config["rounds"]:raise ValueError("Cannot unseal before all tracks finish")
        score=rank(c,d.X[seen],y,d.X[hold],d.seed).tolist()
        out[track]=dict(policy=c,n=len(seen),forecast=predict(c,d.X[seen],y,d.X[hold],d.seed).tolist(),score=score)
    s=np.array(d.initial); init_obs=get(db,"adaptive",0,"observe")
    f=predict("knn5",d.X[s],np.array(init_obs["values"]),d.X[hold],d.seed).tolist()
    out["initial"]=dict(policy="knn5",n=len(s),forecast=f,score=f)
    return {"ids":[d.ids[i] for i in hold],"tracks":out}
def summarize(d,plan,truth):
    groups=d.group[[d.index[k] for k in plan["ids"]]];ug=np.unique(groups)
    Y=np.array(truth['live']);U=np.array(truth['uv']);n=len(Y);k=max(1,int(np.ceil(n*.25)));top=max(1,int(np.ceil(n*.10)))
    results={}; losses={}
    for track,info in plan["tracks"].items():
        pred=np.array(info["forecast"]); scores=np.array(info["score"]);errors=abs(pred-Y)
        losses[track]=np.array([np.mean(errors[groups==g]) for g in ug])
        chosen=np.argsort(-scores,kind="stable")[:k]; row=dict(n_train=info["n"],policy=info["policy"],mae_by_scaffold=float(losses[track].mean()))
        for cond,y in [("live",Y),("uv",U)]:
            hit=y>=np.sort(y)[-top]
            row[cond]=dict(selected=k,hits=int(hit[chosen].sum()),possible_hits=int(hit.sum()),expected_random_hits=k*float(hit.mean()),selected_mean=float(y[chosen].mean()))
        results[track]=row
    diff=losses["fixed"]-losses["adaptive"];rng=np.random.default_rng(d.config["bootstrap_seed"])
    samples=rng.choice(diff,size=(10000,len(diff)),replace=True).mean(axis=1)
    p=paired_sign(diff)
    return dict(n_compounds=n,n_scaffolds=len(ug),results=results,fixed_minus_adaptive_mae=float(diff.mean()),
        ci95=np.quantile(samples,[.025,.975]).tolist(),sign_test_p=p,passed=bool(p<.05 and diff.mean()>0),tracks_scaffold_losses={t:a.tolist() for t,a in losses.items()})
def finish(db,d):
    with txn(db):
        if not get(db,"test",0,"plan"):put(db,"test",0,"plan",holdout_forecasts(db,d))
    with txn(db):
        if not get(db,"test",0,"observe"):
            plan=get(db,"test",0,"plan");truth=d.collect([d.index[i] for i in plan["ids"]],"holdout")
            put(db,"test",0,"observe",dict(metrics=summarize(d,plan,truth),values=truth))
    return get(db,"test",0,"observe")["metrics"]
def export(db,out):
    log=db.execute("SELECT track,round_no,phase,payload FROM ledger ORDER BY track,round_no,phase DESC").fetchall()
    dest=out/"ledger.jsonl"; tmp=out/f".ledger-{os.getpid()}.tmp"
    tmp.write_text("\n".join(dump(dict(track=t,round=r,phase=p,**json.loads(s))) for t,r,p,s in log)+"\n",encoding="utf8");tmp.replace(dest)
    result=get(db,"test",0,"observe")
    if result:
        tmp=out/f".summary-{os.getpid()}.tmp"
        tmp.write_text(json.dumps(result["metrics"],indent=2),encoding="utf8");tmp.replace(out/"summary.json")
def main():
    a=argparse.ArgumentParser();a.add_argument("action",choices=["run","step","plan","status","finish"]);a.add_argument("--run-dir",type=Path,default=ROOT/"run")
    args=a.parse_args();out=args.run_dir.resolve();out.mkdir(exist_ok=True,parents=True)
    d=Dataset();db=sqlite3.connect(out/"ledger.sqlite",timeout=90,isolation_level=None);init(db,d)
    if args.action in {"run","step","plan"}:
        for _ in range(d.config["rounds"]+1 if args.action=="run" else 1):
            for track in TRACKS: step(db,track,d,args.action=="plan")
    if args.action in {"run","finish"}:finish(db,d)
    export(db,out)
    for track in TRACKS:
        seen,y,h,c,logs=snap(db,track,d)
        print(track,"acquired",len(seen),"cycles",len(h),"policy",c,"promotions",sum(r["promoted"] for r in h))
    if (out/"summary.json").exists():print((out/"summary.json").read_text())
    db.close()
if __name__=="__main__":main()

