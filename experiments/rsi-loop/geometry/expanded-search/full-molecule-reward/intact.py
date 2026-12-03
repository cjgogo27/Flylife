"""Rank the complete registered spacer set using the intact sirolimus molecule."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import itertools
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PREV = HERE.parent
sys.path.insert(0,str(PREV))
import search
import numpy as np
from scipy.stats import spearmanr
from rdkit import Chem, rdBase

g=search.g


def safe_job(job):
    try:
        return search.full_job(job)
    except (ValueError,RuntimeError,AssertionError) as exc:
        template,face,seed,row=job
        return [],dict(template=template,face=face,seed=seed,candidate=row["candidate"],error=repr(exc)),None,None


def calculate(stage, structures, names, templates, seeds, workers, out):
    selected=[r for r in structures if r["candidate"] in names]
    jobs=[(t,r["face"],s,r) for t,s,r in itertools.product(templates,seeds,selected)]
    traces,strata,atom_maps,median=[],[],[],{}
    with ProcessPoolExecutor(workers,initializer=g.load_full,initargs=(search.REF,selected)) as executor, Chem.SDWriter(str(out/(stage+"_poses.sdf"))) as writer:
        for rows,ss,idx,block in executor.map(safe_job,jobs):
            traces.extend(rows)
            strata.append(ss)
            if block:
                atom_maps.append(idx)
                key=tuple(ss[k] for k in ("candidate","template","seed","face"))
                median[key]=float(ss["median_dOO"])
                mol=Chem.MolFromMolBlock(block)
                mol.SetProp("_Name","_".join(map(str,key)))
                mol.SetProp("InChIKey",idx["full_key"])
                writer.write(mol)
    gaps=[]
    for name,t,s in itertools.product(names,templates,seeds):
        a,b=median.get((name,t,s,"trans")),median.get((name,t,s,"cis"))
        gaps.append(dict(candidate=name,template=t,seed=s,trans=a,cis=b,gap=a-b if a is not None and b is not None else None))
    g.save_table(out/(stage+"_trace.tsv"),traces)
    g.save_table(out/(stage+"_strata.tsv"),strata)
    g.save_table(out/(stage+"_atom_map.tsv"),atom_maps)
    g.save_table(out/(stage+"_gaps.tsv"),gaps)
    return gaps,dict(expected_jobs=len(jobs),failed_jobs=sum("error" in r for r in strata),
        observed_starts=len(traces),converged=sum(r["status"]=="ok" for r in traces))


def compare(pool,anchor,gaps,adapt):
    valid={r["candidate"]:r["gap"] for r in gaps if r["candidate"]!=anchor and r["gap"] is not None}
    common=sorted(set(valid)&set(pool))
    ranking=sorted(common,key=lambda x:(-valid[x],x))
    fragments=sorted(common,key=lambda x:(-pool[x],x))
    previous_set={r["selected"] for r in adapt}
    desc=[]
    for f in ranking:
        desc.append(dict(candidate=f,full_rank=ranking.index(f)+1,full_A=valid[f],fragment_rank=fragments.index(f)+1,
                         fragment_A=pool[f],old_ucb_pick=f in previous_set))
    metadata=dict(comparable=len(common),all_15_available=len(common)==15)
    if len(common)>=3:
        metadata["spearman"]=float(spearmanr([pool[f] for f in common],[valid[f] for f in common]).statistic)
        for key,picks in [("fragment_top10",set(fragments[:10])),("prior_UCB_10",previous_set&set(common)),("fragment_top3",set(fragments[:3]))]:
            hits=len(picks&set(ranking[:3]))
            exp=len(picks)*3/len(common)
            metadata[key]=dict(budget=len(picks),hits_in_full_top3=hits,expected_uniform_hits=exp,
                fold_enrichment=hits/exp if exp else None,best_full_rank=min(ranking.index(f)+1 for f in picks),
                mean_full_gap=float(np.mean([valid[f] for f in picks])))
    return desc,metadata


def run(out,workers):
    cfg=search.read(HERE/"protocol.json")
    old=search.read(PREV/"protocol.json")
    records=search.table(PREV/"results"/"structures.tsv")
    pool={r["candidate"]:float(r["worst_gap_A"]) for r in search.table(PREV/"results"/"full_pool_rewards.tsv")}
    adapt=search.read(PREV/"results"/"acquisitions.json")
    d,h=cfg["discovery"],cfg["held"]
    anchor=d["anchor"]
    assert len(pool)==15 and len(records)==32 and {r["candidate"] for r in records}==set(pool)|{anchor}
    assert len({r["InChIKey"] for r in records})==32
    oldseeds=set(sum(old["seed_panels"].values(),[]))
    new=d["seeds"]+h["seeds"]
    assert set(new).isdisjoint(oldseeds) and len(set(new))==len(new)
    out.mkdir(parents=True,exist_ok=False)
    g.save_json(out/"lock.json",dict(protocol=g.digest(HERE/"protocol.json"),script=g.digest(Path(__file__)),parent=g.digest(PREV/"search.py"),
        original_input=g.digest(PREV/"results"/"structures.tsv"),old_lock=g.digest(PREV/"results"/"run_lock.json"),
        full_engine=g.digest(search.REF/"full-scaffold"/"full_geometry.py"),
        templates={p.name:g.digest(p) for p in sorted((search.REF/"full-scaffold"/"source").iterdir()) if p.is_file()},
        ranks_source=g.digest(PREV/"results"/"full_pool_rewards.tsv"),names=sorted(pool),rdkit=rdBase.rdkitVersion,numpy=np.__version__))
    gaps,n_discovery=calculate("discovery",records,[anchor,*sorted(pool)],[d["template"]],d["seeds"],workers,out)
    ordered,comparison=compare(pool,anchor,gaps,adapt)
    g.save_table(out/"rankings.tsv",ordered)
    g.save_json(out/"rank_comparison.json",comparison)
    if not ordered:
        g.save_json(out/"decision.json",dict(promoted=False,reason="no complete discovery pair",discovery=n_discovery))
        return
    win=ordered[0]["candidate"]
    base=next(r["gap"] for r in gaps if r["candidate"]==anchor)
    discovery_ok=bool(base is not None and ordered[0]["full_A"]>=0.4 and ordered[0]["full_A"]>base)
    g.save_json(out/"freeze.json",dict(challenger=win,anchor=anchor,discovery_pass=discovery_ok,
        challenger_discovery_gap=ordered[0]["full_A"],anchor_discovery_gap=base,rankings_sha256=g.digest(out/"rankings.tsv")))
    results,n_held=calculate("validation",records,[anchor,win],h["templates"],h["seeds"],workers,out)
    by={(r["candidate"],r["template"],r["seed"]):r["gap"] for r in results}
    confirm=[]
    for t,s in itertools.product(h["templates"],h["seeds"]):
        a,b=by[anchor,t,s],by[win,t,s]
        confirm.append(dict(template=t,seed=s,anchor_gap_A=a,challenger_gap_A=b,
                            passed=bool(b is not None and a is not None and b>=0.40 and b>a)))
    g.save_table(out/"confirmation.tsv",confirm)
    decision=dict(challenger=win,anchor=anchor,discovery=n_discovery,validation=n_held,discovery_pass=discovery_ok,
                  held_passes=sum(r["passed"] for r in confirm),held_required=len(confirm),
                  unseen_template_passes=sum(r["passed"] for r in confirm if r["template"]==h["primary_unseen_template"]),
                  promoted=discovery_ok and all(r["passed"] for r in confirm))
    g.save_json(out/"decision.json",decision)
    print(json.dumps(dict(decision=decision,comparison=comparison)))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=HERE/"results")
    p.add_argument("--workers",type=int,default=7)
    args=p.parse_args()
    run(args.out,args.workers)

