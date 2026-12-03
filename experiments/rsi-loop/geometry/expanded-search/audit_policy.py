"""Independent trace audit and retrospective, full finite-population initialization sensitivity."""
from itertools import combinations
from pathlib import Path
import json

import numpy as np
from rdkit import Chem
import search


def main():
    dest=Path(__file__).resolve().parent
    out=dest/"results"
    cfg=search.read(dest/"protocol.json")
    plans=search.read(out/"acquisitions.json")
    decision=search.read(out/"decision.json")
    pool=sorted(tuple(a+b) for a in cfg["ring_and_offset"] for b in cfg["methylene_edits"])
    names={search.label(s):s for s in pool}
    reward={names[r["candidate"]]:float(r["worst_gap_A"]) for r in search.table(out/"full_pool_rewards.tsv")}
    coords=np.asarray(pool,dtype=float)/[2,1,1,1]
    kernel=np.exp(-0.5*np.sum((coords[:,None]-coords[None,:])**2,axis=2))
    y=np.asarray([reward[s] for s in pool])
    budget=cfg["acquisition_budget"]

    def step(seen,beta):
        unseen=np.asarray([i for i in range(len(y)) if i not in seen])
        X=kernel[np.ix_(seen,seen)]+np.eye(len(seen))*0.12
        cross=kernel[np.ix_(unseen,seen)]
        obs=y[seen]
        pred=cross@np.linalg.solve(X,(obs-obs.mean())/max(0.15,float(obs.std())))
        uncertainty=np.sqrt(np.maximum(0,1-np.diag(cross@np.linalg.solve(X,cross.T))))
        return int(unseen[np.argmax(pred+beta*uncertainty)])

    def trace(start,beta):
        seen=list(start)
        while len(seen)<budget:
            seen.append(step(seen,beta))
        return seen

    initial=[pool.index(tuple(q)) for q in cfg["initial"]]
    official=trace(initial,1)
    assert [search.label(pool[i]) for i in official]==[r["selected"] for r in plans]
    assert decision["challenger"]==search.label(pool[official[np.argmax(y[official])]])
    for i,r in enumerate(plans):
        ticket=search.read(out/f"plan_{i+1:02d}.json")
        assert ticket["seen"]==[q["selected"] for q in plans[:i]] and ticket["selected"]==r["selected"]
    entries=search.table(out/"fragment_trace.tsv")
    strata=search.table(out/"fragment_strata.tsv")
    buckets={}
    for e in entries:
        if e["retained"]=="True":
            assert e["status"]=="0" and e["face"]==e["face3d"]
            buckets.setdefault((e["candidate"],e["seed"],e["face"]),[]).append(float(e["distance"]))
    for r in strata:
        assert np.isclose(np.median(buckets[r["candidate"],r["seed"],r["face"]]),float(r["median"]),rtol=0,atol=1e-10)
    for name,s in names.items():
        gaps=[np.median(buckets[name,str(seed),"trans"])-np.median(buckets[name,str(seed),"cis"]) for seed in cfg["seed_panels"]["discovery"]]
        assert np.isclose(min(gaps),reward[s],rtol=0,atol=1e-9)
    full={}
    for r in search.table(out/"full_trace.tsv"):
        if r["unique_minimum"]=="1":
            full.setdefault((r["candidate"],r["template"],r["seed"],r["face"]),[]).append(float(r["dOO"]))
    for r in search.table(out/"full_comparisons.tsv"):
        for field,name in [("anchor_gap_A",decision["anchor"]),("challenger_gap_A",decision["challenger"])]:
            base=(name,r["template"],r["seed"])
            gap=np.median(full[base+("trans",)])-np.median(full[base+("cis",)])
            assert np.isclose(gap,float(r[field]),rtol=0,atol=1e-9)
    assert all(Chem.MolToInchiKey(m)==m.GetProp("InChIKey") for m in Chem.SDMolSupplier(str(out/"structures.sdf")))
    all_rows=[]
    for start in combinations(range(len(y)),len(initial)):
        for method,beta in [("UCB",1),("greedy",0)]:
            todo=trace(start,beta)
            all_rows.append(dict(start=",".join(search.label(pool[i]) for i in start),method=method,
                    sequence=",".join(search.label(pool[i]) for i in todo),
                    mean=float(y[todo].mean()),best=float(y[todo].max()),found_best=bool(y[todo].max()==y.max())))
    summary={}
    for method in ("UCB","greedy"):
        subset=[r for r in all_rows if r["method"]==method]
        summary[method]=dict(initial_sets=len(subset),aggregate_mean=float(np.mean([r["mean"] for r in subset])),
            aggregate_best=float(np.mean([r["best"] for r in subset])),found_best_count=sum(r["found_best"] for r in subset))
    reference=list(combinations(range(len(y)),budget))
    summary["uniform"]=dict(total_subsets=len(reference),aggregate_mean=float(y.mean()),
        aggregate_best=float(np.mean([max(y[list(s)]) for s in reference])),
        found_best_fraction=sum(np.argmax(y) in s for s in reference)/len(reference))
    search.g.save_table(dest/"ablation_traces.tsv",all_rows)
    search.g.save_json(dest/"ablation.json",dict(stats=summary,predeclared_after_primary=True,
        primary_sdf_entries=32,cap_strata_verified=len(strata),independently_recovered_primary_actions=len(official),
        original_decision_sha256=search.g.digest(out/"decision.json"),plan_sha256=search.g.digest(dest/"ablation_plan.json")))
    print(json.dumps(summary))


if __name__=="__main__":
    main()

