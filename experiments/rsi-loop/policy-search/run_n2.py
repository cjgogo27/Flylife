"""Budgeted chronological replay on the original N2 discovery pool; no terminal holdout queries."""
import os
for variable in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[variable]="1"

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path

import numpy as np
from policies import build_policy

HERE=Path(__file__).resolve().parent
DATA=HERE.parent/"data"
PROTOCOL=HERE/"protocol.json"
SHUFFLE=("thompson","posterior_mean","knn5")


def read_inputs():
    cfg=json.loads(PROTOCOL.read_text(encoding="utf-8-sig"))
    with np.load(DATA/"features.npz",allow_pickle=False) as raw:
        mask=raw["split"]=="pool"
        assert mask.sum()==120 and not set(raw["group"][mask])&set(raw["group"][~mask])
        names=raw["ids"][mask].astype(str).tolist()
        x=raw["X"][mask].copy()
    with (DATA/"replay_oracle.csv").open(encoding="utf-8-sig") as f:
        selected=set(names)
        table={r["id"]:(float(r["live"]),float(r["uv"])) for r in csv.DictReader(f) if r["id"] in selected}
    if len(names)!=len(table) or not np.isfinite(list(table.values())).all():
        raise ValueError("Coverage mismatch or missing observed reward")
    return cfg,names,x,np.array([table[i] for i in names])


def make_seed(master, i, stream):
    return int(np.random.SeedSequence([master,i,stream]).generate_state(1)[0])


def one_rep(i):
    cfg,names,x,oracle=read_inputs()
    initial=np.random.default_rng(make_seed(cfg["seed"],i,1)).choice(len(names),cfg["initial"],replace=False).tolist()
    initial_set=set(initial)
    remaining=np.array([k for k in range(len(names)) if k not in initial_set])
    expected=oracle[remaining].mean(axis=0)
    hit_expected=float(np.mean(oracle[remaining,0]>=10-1e-9))
    best=float(np.sort(oracle[remaining,0])[-cfg["budget"]:].mean())
    perm=np.random.default_rng(make_seed(cfg["seed"],i,2)).permutation(len(x))
    rows=[]; summary=[]
    for world,features,methods in (("observed",x,cfg["policies"]),("scrambled",x[perm],SHUFFLE)):
        for method in methods:
            model=build_policy(method,features,make_seed(cfg["seed"],i,3))
            for k in initial:
                model.observe(k,float(oracle[k,0]))
            options=remaining.tolist()
            seq=[]
            for t in range(1,cfg["budget"]+1):
                k=int(model.choose(options))
                if k not in options:
                    raise RuntimeError("Policy chose unoffered compound")
                options.remove(k)
                live,uv=oracle[k]
                rows.append((i,world,method,t,names[k],float(live),float(uv)))
                seq.append(k)
                model.observe(k,float(live))
            values=oracle[seq]
            summary.append(dict(rep=i,world=world,policy=method,live=float(values[:,0].mean()),
                uv=float(values[:,1].mean()),hit_fraction=float(np.mean(values[:,0]>=10-1e-9)),
                expected_live=float(expected[0]),expected_uv=float(expected[1]),expected_hit=hit_expected,
                oracle_best_live=best,**{f"at_{n}":float(values[:n,0].mean()) for n in (1,4,8,16,24)}))
    return [names[k] for k in initial],summary,rows


def distribution(a):
    a=np.asarray(a,float)
    mean=float(a.mean()); sd=float(np.std(a,ddof=1)); error=1.96*sd/np.sqrt(len(a))
    return dict(mean=mean,sd=sd,mc95=[mean-error,mean+error],p05_p95=np.quantile(a,[.05,.95]).tolist())


def save_csv(path,rows,fields=None):
    with path.open("w",newline="",encoding="utf-8") as out:
        writer=csv.DictWriter(out,fieldnames=fields or list(rows[0]))
        writer.writeheader();writer.writerows(rows)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=HERE/"results"/"n2")
    cli.add_argument("--jobs",type=int,default=1)
    args=cli.parse_args()
    cfg,names,x,oracle=read_inputs()
    out=args.out.resolve();out.mkdir(parents=True,exist_ok=True)
    files=[PROTOCOL,HERE/"policies.py",Path(__file__).resolve(),DATA/"features.npz",DATA/"replay_oracle.csv"]
    lock={p.name:sha(p) for p in files}
    seal=out/"input_hashes.json"
    if seal.exists() and json.loads(seal.read_text())!=lock:
        raise SystemExit("Different input or policy version: use a new output directory.")
    seal.write_text(json.dumps(lock,indent=2),encoding="utf-8")
    reps=range(cfg["replicates"])
    if args.jobs<=1:
        all_results=list(map(one_rep,reps))
    else:
        with ProcessPoolExecutor(max_workers=args.jobs) as workers:
            all_results=list(workers.map(one_rep,reps,chunksize=2))
    scores=[]; initials=[]
    with (out/"trajectories.csv.gz").open("wb") as raw, gzip.GzipFile(filename="",mode="wb",fileobj=raw,mtime=0) as gz, io.TextIOWrapper(gz,encoding="utf-8",newline="") as handle:
        writer=csv.writer(handle)
        writer.writerow(["rep","world","policy","paid_step","compound_id","live","uv_secondary"])
        for i,(warm,s,rows) in enumerate(all_results):
            initials.extend(dict(rep=i,initial_order=j+1,compound_id=v) for j,v in enumerate(warm))
            scores.extend(s);writer.writerows(rows)
    save_csv(out/"initial_panels.csv",initials)
    save_csv(out/"episodes.csv",scores)
    def arr(world,name,key):
        return np.array([r[key] for r in scores if r["policy"]==name and r["world"]==world])
    ref=arr("observed","uniform","expected_live")
    results={}
    for name in cfg["policies"]:
        results[name]=dict(live=distribution(arr("observed",name,"live")),gain_over_exact_uniform=distribution(arr("observed",name,"live")-ref),
            gain_over_knn=distribution(arr("observed",name,"live")-arr("observed","knn5","live")),
            uv=distribution(arr("observed",name,"uv")),average_hits=float(arr("observed",name,"hit_fraction").mean()*cfg["budget"]),
            trajectory={n:float(arr("observed",name,f"at_{n}").mean()) for n in (1,4,8,16,24)})
    checks={}
    for a,b in (("thompson","posterior_mean"),("exp3","uniform_experts")):
        checks[a+"_minus_"+b]=distribution(arr("observed",a,"live")-arr("observed",b,"live"))
    for name in SHUFFLE:
        checks[name+"_true_minus_scrambled"]=distribution(arr("observed",name,"live")-arr("scrambled",name,"live"))
    result=dict(library=len(names),initial=cfg["initial"],selectable=len(names)-cfg["initial"],budget=cfg["budget"],seeds=len(reps),
        conditional_exact_uniform=float(ref.mean()),uniform_hits=float(arr("observed","uniform","expected_hit").mean()*cfg["budget"]),
        oracle_upper_bound=float(arr("observed","uniform","oracle_best_live").mean()),results=results,
        diagnostics=checks,n2_nomination_gate=all(results["thompson"][k]["mean"]>=1 for k in ("gain_over_knn","gain_over_exact_uniform")))
    (out/"summary.json").write_text(json.dumps(result,indent=2),encoding="utf-8")
    for k,v in results.items():
        print(k,"mean",round(v["live"]["mean"],4),"gain vs exact random",round(v["gain_over_exact_uniform"]["mean"],4))
    print("N2 gate",result["n2_nomination_gate"])


if __name__=="__main__":
    main()

