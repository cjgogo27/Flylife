"""Audit study labels, acquisition budgets and summary contrasts; plot reproducible results."""
import csv
from collections import defaultdict
import gzip
import json
from pathlib import Path

import numpy as np

from run_n2 import HERE, read_inputs
from planning import NODES, WEIGHTS, plan
from policies import NOISE_RATIO, PRIOR_SD, build_policy


def load(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def verify_planning():
    rng=np.random.default_rng(77)
    x=(rng.uniform(size=(12,20))>.65).astype(np.uint8)
    p=build_policy("posterior_mean",x,19)
    for k in range(4):
        p.observe(k,float(rng.normal(0,4)))
    available=list(range(4,len(x)))
    slow=[]
    for k in available:
        future=0.
        for z,w in zip(NODES,WEIGHTS):
            child=build_policy("posterior_mean",x,19).restore(p.checkpoint())
            observation=p.mean[k]+PRIOR_SD*np.sqrt(p.covariance[k,k]+NOISE_RATIO)*z
            child.observe(k,observation)
            future+=w*max(child.mean[j] for j in available if j!=k)
        slow.append(p.mean[k]+future)
    best=max(slow)
    tied=[j for j,s in zip(available,slow) if abs(s-best)<=1e-12]
    assert plan(p,available,2)==max(tied,key=lambda j:p.mean[j])
    assert plan(p,available,1)==max(available,key=lambda j:p.mean[j])


def main():
    cfg,ids,_,oracle=read_inputs()
    index={s:i for i,s in enumerate(ids)}
    out=HERE/"results"
    with (out/"n2"/"initial_panels.csv").open() as f:
        initial=defaultdict(set)
        for r in csv.DictReader(f):
            initial[int(r["rep"])].add(r["compound_id"])
    assert len(initial)==cfg["replicates"] and all(len(s)==cfg["initial"] for s in initial.values())
    traces=defaultdict(list)
    with gzip.open(out/"n2"/"trajectories.csv.gz","rt") as f:
        for r in csv.DictReader(f):
            k=index[r["compound_id"]]
            assert np.allclose(oracle[k],[float(r["live"]),float(r["uv_secondary"])],atol=1e-12,rtol=0)
            key=(r["world"],r["policy"],int(r["rep"]))
            assert int(r["paid_step"])==len(traces[key])+1
            traces[key].append(k)
    assert len(traces)==cfg["replicates"]*(len(cfg["policies"])+3)
    n2=load(out/"n2"/"summary.json")
    for (w,pol,i),items in traces.items():
        assert len(set(items))==len(items)==cfg["budget"] and not (set(ids[k] for k in items)&initial[i])
    for pol in cfg["policies"]:
        arr=np.array([oracle[traces["observed",pol,i],0].mean() for i in range(cfg["replicates"])])
        assert np.isclose(arr.mean(),n2["results"][pol]["live"]["mean"])
    with (out/"planning"/"trajectory.csv").open() as f:
        check=defaultdict(list)
        for r in csv.DictReader(f):
            key=(int(r["rep"]),int(r["horizon"]))
            assert int(r["step"])==len(check[key])+1
            assert abs(oracle[index[r["id"]],0]-float(r["live"]))<1e-12
            check[key].append(index[r["id"]])
    for i in range(cfg["replicates"]):
        assert check[i,1]==traces["observed","posterior_mean",i]
        for horizon in (1,2):
            assert len(set(check[i,horizon]))==cfg["budget"] and not ({ids[k] for k in check[i,horizon]}&initial[i])
    verify_planning()
    ext=load(out/"external"/"summary.json")
    geom=load(HERE.parent/"geometry"/"expanded-search"/"results"/"decision.json")
    summary=dict(n2_verified_trajectories=len(traces),planning_verified_trajectories=len(check),
        one_step_greedy_matches_main_each_step=True,explicit_branching_checks_two_step=True,
        n2_plus_onepp_gate=n2["n2_nomination_gate"],external_plus_onepp_gate=ext["passed_external_only"],
        recommend_promote=bool(n2["n2_nomination_gate"] and ext["passed_external_only"]),
        geometry_challenger=geom["challenger"],geometry_promote=geom["promoted"])
    intact=load(HERE.parent/"geometry"/"expanded-search"/"full-molecule-reward"/"results"/"decision.json")
    summary.update(intact_reward_challenger=intact["challenger"],intact_reward_promote=intact["promoted"],
                   intact_validation_passes=intact["held_passes"],intact_validation_required=intact["held_required"])
    (out/"decision.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    fig,ax=plt.subplots(figsize=(8.4,4.9),layout="constrained")
    methods=["thompson","posterior_mean","epsilon_greedy","exp3","uniform_experts","knn5"]
    labels=["Thompson sampling","Posterior mean","Epsilon-greedy","EXP3","Fixed expert mixture","5-neighbour baseline"]
    for j,(study,delta,color) in enumerate([("N2",.12,"#245181"),("CF512",-.12,"#a24729")]):
        vals=[];los=[];his=[]
        for m in methods:
            row=n2["results"][m]["gain_over_exact_uniform"] if j==0 else ext["per_policy"]["external_only"][m]["gain_vs_exact_random"]
            mean=row["mean"];lo,hi=row["mc95"] if j==0 else row["conditional_mc95"]
            vals.append(mean);los.append(mean-lo);his.append(hi-mean)
        ax.errorbar(vals,np.arange(len(methods))+delta,xerr=[los,his],fmt="o",ms=5,capsize=3,color=color,label=study)
    ax.axvline(0,lw=1,color="#444444");ax.axvline(1,lw=1,color="#999999",ls=":")
    ax.set_yticks(np.arange(len(methods)),labels); ax.invert_yaxis()
    ax.set_xlabel("Gain vs. equal-budget random selection (percentage points)")
    ax.set_title("Measured lifespan yield across 24 selected compounds",loc="left",fontweight="bold")
    ax.legend(frameon=False);ax.grid(axis="x",alpha=.17)
    fig.savefig(out/"selection-gains.png",dpi=170)
    plt.close(fig)
    print(json.dumps(summary))
if __name__=="__main__":main()

