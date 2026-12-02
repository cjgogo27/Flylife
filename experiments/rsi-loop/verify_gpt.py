"""Audit six archived LLM rounds directly from the paper workbook; no model calls."""
import argparse
import hashlib
import json
from collections import defaultdict
from contextlib import closing
from math import comb
from pathlib import Path
import sqlite3

import numpy as np
from openpyxl import load_workbook


ROOT = Path(__file__).resolve().parent
INITIAL = dict(k=5, power=2.0, shrink=0.0, novelty=0.0)
BOUNDS = {"k":(1,20),"power":(0.25,4),"shrink":(0,0.9),"novelty":(0,1)}
PREFIX = (
    "Return JSON only. Do not call tools, read files or use the internet. "
    "You propose the next novel fingerprint-neighbour policy in a budgeted retrospective "
    "worm compound-selection experiment. Only use the aggregate observations below. "
    "Choose k nearest Tanimoto neighbours (ties included), similarity exponent power, "
    "shrinkage fraction toward the observed mean and novelty reward in label standard deviations. "
    "Novelty affects queries only. Objective: reduce prediction MAE versus incumbent and learn "
    "which compounds to query. Per round 8 evaluation compounds on distinct new scaffolds, "
    "4 exploratory acquisitions. A challenger may be promoted only at a preset gate. "
    "Return a distinct plausible tuple; explain briefly how the latest feedback or initial "
    "uncertainty motivated it. Do not make efficacy claims. Bounds: "
)


def require(value, msg):
    if not value:
        raise ValueError(msg)


def same_vec(a,b,msg):
    aa,bb = np.asarray(a,dtype=float),np.asarray(b,dtype=float)
    require(aa.shape==bb.shape and np.allclose(aa,bb,rtol=0,atol=1e-9),msg)


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def canonical(obj):
    return json.dumps(obj,ensure_ascii=False,sort_keys=True,allow_nan=False)


def prompt_hash(history):
    content = PREFIX + canonical(BOUNDS) + ". Initial policy: " + canonical(INITIAL) + ". Previous rounds: " + canonical(history)
    return hashlib.sha256(content.encode()).hexdigest()


def read_db(path):
    return closing(sqlite3.connect(path.resolve().as_uri()+"?mode=ro",uri=True))


def workbook_measurements(file, pool_names):
    workbook = load_workbook(file, read_only=True, data_only=True)
    trials = defaultdict(list)
    try:
        rows = iter(workbook["Figure7_Screen_Live"].values)
        headers = list(next(rows))
        temperature, = [col for col in headers if str(col).startswith("Temperature")]
        for values in rows:
            r = dict(zip(headers,values))
            name = str(r["Drug"]).strip().lower()
            if name not in pool_names:
                continue
            if (r["Genotype"]=="N2" and r["Drug Administration Stage"]=="L4"
                    and r[temperature]==20 and str(r["Conc."]).strip()=="10uM"):
                trials[name].append((float(r["MedianTreated"])/float(r["MedianControl"])-1)*100)
    finally:
        workbook.close()
    require(set(trials)==set(pool_names),"A pool compound is absent from the published Live sheet")
    return {name:float(np.mean(values)) for name,values in trials.items()},trials


def score(cfg, fingerprints, seen, live, candidates):
    x=fingerprints[seen]
    targets=np.asarray([live[i] for i in seen])
    result,rank = [],[]
    for j in candidates:
        # Literal intersection and union of on-bit positions, independent of the production matrix multiplication.
        query=fingerprints[j]
        n=np.count_nonzero(x & query,axis=1).astype(np.float32)
        u=np.count_nonzero(x | query,axis=1)
        sim=np.divide(n,u.astype(np.float32),out=np.zeros_like(n),where=u>0).astype(float)
        cutoff=sorted(sim,reverse=True)[min(len(seen),cfg["k"])-1]
        neighbours=sim>=cutoff
        w=sim[neighbours]**cfg["power"]
        local=float(np.average(targets[neighbours],weights=w)) if w.any() else float(targets.mean())
        pred=(1-cfg["shrink"])*local+cfg["shrink"]*float(targets.mean())
        result.append(pred)
        rank.append(pred+cfg["novelty"]*float(np.std(targets))*(1-np.max(sim)))
    return np.array(result),np.array(rank)


def verify(path, workbook, output, official):
    files=ROOT/"data"
    manifest=json.loads((files/"manifest.json").read_text(encoding="utf-8-sig"))
    require(sha(workbook)==manifest["inputs_sha256"]["ACEL-24-e14424-s002.xlsx"],"Published workbook checksum differs")
    with read_db(path/"evolution.sqlite") as db:
        records={(t,ph):(row,json.loads(payload)) for row,track,t,ph,payload in
                 db.execute("SELECT rowid,track,round_no,phase,payload FROM ledger ORDER BY rowid") if track=="gpt"}
        fingerprints=json.loads(db.execute("SELECT v FROM metadata WHERE k='fingerprint'").fetchone()[0])
        require(all(sha(ROOT/n)==value for n,value in fingerprints.items()),"Frozen code or data checksum differs")
    expected={(t,p) for t in range(1,7) for p in ("plan","observe")}|{(0,"observe")}
    require(records.keys()==expected,"Run must contain six completed rounds and initialization")
    lineage=json.loads((path/"lineage.json").read_text(encoding="utf-8-sig"))
    require(lineage["budget"]==lineage["completed"]==len(lineage["rounds"])==6,"Incomplete lineage export")
    with np.load(files/"features.npz",allow_pickle=False) as f:
        names=f["ids"].astype(str)
        groups=f["group"].astype(str)
        structure=f["X"].astype(bool)
        split=f["split"].astype(str)
    cfg=json.loads((ROOT/"protocol.json").read_text(encoding="utf-8-sig"))
    pool=np.where(split=="pool")[0].tolist()
    held=set(np.where(split=="holdout")[0].tolist())
    require(set(groups[pool]).isdisjoint(groups[sorted(held)]),"Training and held-out scaffolds overlap")
    with read_db(official/"ledger.sqlite") as db:
        official_hold=json.loads(db.execute("SELECT payload FROM ledger WHERE track='test' AND phase='plan'").fetchone()[0])["ids"]
    require(set(official_hold)==set(names[sorted(held)]),"Fixed primary test differs")
    all_live,trials=workbook_measurements(workbook,names[pool])
    live={i:all_live[names[i]] for i in pool}
    rnd=np.random.default_rng(cfg["seed"])
    scaffold_ids=np.unique(groups[pool])
    rnd.shuffle(scaffold_ids)
    sentinel, reserved=[],set()
    for scaffold in scaffold_ids[:48]:
        members=sorted(i for i in pool if groups[i]==scaffold)
        sentinel.append(int(rnd.choice(members)))
        reserved.update(members)
    eligible=set(pool)-reserved
    seen=list(map(int,rnd.choice(sorted(eligible),16,replace=False)))
    previous,initial=records[0,"observe"]
    require(list(names[seen])==initial["ids"],"Initial cohort differs")
    same_vec(initial["values"],[live[j] for j in seen],"Initial labels differ from paper")
    history, audits, configs, used_models = [],[],[],[]
    incumbent=INITIAL
    for t in range(1,7):
        plan_row,plan=records[t,"plan"]
        obs_row,obs=records[t,"observe"]
        require(previous<plan_row<obs_row,"Recorded order differs from plan before observation")
        previous=obs_row
        exported=lineage["rounds"][t-1]
        require(plan==exported["plan"] and obs["feedback"]==exported["feedback"],"SQLite and lineage export differ")
        require(plan["prior_rounds"]==len(history)==t-1 and plan["prompt_sha256"]==prompt_hash(history),
                "Exact prompt hash does not match verified prior aggregate feedback")
        if history:
            mutated=[dict(rec) for rec in history]
            mutated[-1]["exploratory_mean"]+=1.
            require(prompt_hash(mutated)!=plan["prompt_sha256"],"Changing prior feedback did not alter prompt")
        require(isinstance(plan["rationale"],str) and plan["rationale"].strip() and plan["model"],"Missing recorded rationale/model")
        proposal=plan["config"]
        require(set(proposal)==set(BOUNDS) and type(proposal["k"]) is int and
                all(lo<=proposal[k]<=hi for k,(lo,hi) in BOUNDS.items()),"Invalid proposed parameters")
        require(plan["n_train"]==len(seen) and plan["incumbent"]==incumbent,"Incorrect training pool or incumbent")
        checks=sentinel[(t-1)*8:t*8]
        candidates=sorted(eligible-set(seen))
        require(set(names[checks])==set(plan["sentinel"]) and len(set(groups[checks]))==8,"Evaluation sample differs")
        baseline=score(incumbent,structure,seen,live,checks)[0]
        forecast=score(proposal,structure,seen,live,checks)[0]
        acquisition=score(proposal,structure,seen,live,candidates)[1]
        active=sorted(zip(candidates,acquisition),key=lambda q:(-q[1],q[0]))[:4]
        active=[j for j,_ in active]
        require(list(names[checks])==plan["sentinel"] and list(names[active])==plan["active"],"Purchases differ")
        same_vec(plan["pred0"],baseline,"Incumbent prediction differs")
        same_vec(plan["pred1"],forecast,"Challenger prediction differs")
        new=checks+active
        require(set(new).isdisjoint(seen) and set(new).isdisjoint(held),"Repeated assay or cross-held-out acquisition")
        require(list(names[new])==obs["ids"],"Label reveal diverges from plan")
        actual=np.array([live[j] for j in new])
        same_vec(obs["values"],actual,"Revealed labels differ from original publication")
        err0,err1=abs(actual[:8]-baseline),abs(actual[:8]-forecast)
        improvement=err0-err1
        wins=int((improvement>1e-10).sum())
        losses=int((improvement< -1e-10).sum())
        n=wins+losses
        p=sum(comb(n,i) for i in range(wins,n+1))/(2**n)
        promoted=bool(p<=0.05/6 and improvement.mean()>0)
        observed=obs["feedback"]
        require(observed["round"]==t and observed["incumbent"]==incumbent and observed["proposal"]==proposal and
                observed["promoted"] is promoted and observed["wins"]==wins and observed["losses"]==losses,
                "Outcome/wins/losses inconsistent with independent comparison")
        incumbent=proposal if promoted else incumbent
        require(observed["next_incumbent"]==incumbent,"Incorrect promoted configuration")
        for k,v in dict(sign_p=p, incumbent_mae=err0.mean(), proposal_mae=err1.mean(),
                        mean_signed_residual=(forecast-actual[:8]).mean(), exploratory_mean=actual[8:].mean()).items():
            same_vec(observed[k],v,f"Feedback field differs: {k}")
        # The historical prompt was serialized from original float payloads. Compare their numbers
        # above, then use their exact serialized representation to verify the following prompt digest.
        history.append(observed)
        seen.extend(new)
        configs.append(canonical(proposal))
        used_models.append(plan["model"])
        audits.append(dict(round=t,model=plan["model"],history_aggregates=t-1,prompt_sha256=plan["prompt_sha256"],
                           n_train=plan["n_train"],incumbent_mae=float(err0.mean()),proposal_mae=float(err1.mean()),
                           wins=wins, losses=losses,sign_p=p,promoted=promoted,
                           max_forecast_absdiff=float(max(np.max(abs(baseline-plan["pred0"])),np.max(abs(forecast-plan["pred1"])))) ))
    require(len(seen)==len(set(seen))==88 and set(seen).isdisjoint(held),"Invalid terminal cohort")
    report=dict(status="passed",model_labels=sorted(set(used_models)),model_calls_made_by_verifier=0,
                attribution="Model identity is the recorded CLI model label. Prompt digests bind all historical aggregates; these records do not establish which features causally determined each answer.",
                lineage_sha256=sha(path/"lineage.json"),workbook_sha256=sha(workbook),model_conditions="Live, N2, L4, 20 C, 10 uM",
                cutoff=0.05/6,initial=16,distinct_acquired=88,published_live_trial_rows_for_acquired=sum(len(trials[names[j]]) for j in seen),
                sentinel_predictions_reproduced=96,active_purchases_reproduced=24,unique_configs=len(set(configs)),
                prompt_hashes_reproduced=6,verified_nonempty_history_prompts=5,heldout_ids_in_seen=0,
                heldout_scaffolds_in_seen=len(set(groups[seen])&set(groups[sorted(held)])),
                fixed_final_holdout_ids=len(held),heldout_labels_used=False,promotions=sum(r["promoted"] for r in audits),
                rounds=audits)
    out=output or path/"verification.json"
    out.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    print(f"Verified {len(audits)} rounds, {len(seen)} compounds, {report['model_labels']}, {report['promotions']} promotions")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir",type=Path,default=ROOT/"runs"/"gpt")
    parser.add_argument("--workbook",type=Path,default=ROOT/"data"/"external_sources"/"ACEL-24-e14424-s002.xlsx")
    parser.add_argument("--official",type=Path,default=ROOT/"runs"/"official")
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    verify(args.run_dir,args.workbook,args.output,args.official)

