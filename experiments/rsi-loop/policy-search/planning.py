"""Evaluate a receding-horizon two-action planner on the same locked, finite replay."""
from run_n2 import HERE, PROTOCOL, DATA, read_inputs, make_seed, distribution, save_csv, sha
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import numpy as np
from policies import build_policy, NOISE_RATIO, PRIOR_SD

NODES, WEIGHTS=np.polynomial.hermite.hermgauss(7)
NODES*=np.sqrt(2)
WEIGHTS/=np.sqrt(np.pi)


def plan(model, available, horizon):
    a=np.array(sorted(available))
    now=model.mean[a]
    if horizon==1 or len(a)==1:
        return int(a[np.argmax(now)])
    cov=model.covariance[np.ix_(a,a)]
    # Each row i describes posterior means of all possible next arms j
    # after observing the hypothetical standardized innovation at arm i.
    sensitivity=PRIOR_SD*cov / np.sqrt(np.diag(cov)[:,None]+NOISE_RATIO)
    future=np.zeros(len(a))
    for z,w in zip(NODES,WEIGHTS):
        next_values=now[None,:]+z*sensitivity
        np.fill_diagonal(next_values,-np.inf)
        future+=w*next_values.max(axis=1)
    value=now+future
    tied=np.flatnonzero(abs(value-value.max())<=1e-12)
    return int(a[tied[np.argmax(now[tied])]])


def episode(i):
    cfg,ids,x,y=read_inputs()
    init=np.random.default_rng(make_seed(cfg["seed"],i,1)).choice(len(x),cfg["initial"],replace=False).tolist()
    available_start=sorted(set(range(len(x)))-set(init))
    results=[]; events=[]
    for horizon in (1,2):
        p=build_policy("posterior_mean",x,make_seed(cfg["seed"],i,3))
        for k in init:
            p.observe(k,float(y[k,0]))
        available=available_start.copy()
        chosen=[]
        for t in range(cfg["budget"]):
            k=plan(p,available,min(horizon,cfg["budget"]-t))
            available.remove(k)
            p.observe(k,float(y[k,0]))
            chosen.append(k)
            events.append(dict(rep=i,horizon=horizon,step=t+1,id=ids[k],live=float(y[k,0])))
        results.append(float(y[chosen,0].mean()))
    return events,results,float(y[available_start,0].mean())


def main():
    a=argparse.ArgumentParser()
    a.add_argument("--jobs",type=int,default=1)
    a.add_argument("--out",type=Path,default=HERE/"results"/"planning")
    args=a.parse_args()
    cfg,*_=read_inputs()
    out=args.out.resolve();out.mkdir(parents=True,exist_ok=True)
    files=[HERE/"planning_protocol.json",PROTOCOL,HERE/"policies.py",HERE/"run_n2.py",Path(__file__).resolve(),DATA/"features.npz",DATA/"replay_oracle.csv"]
    lock={p.name:sha(p) for p in files}
    seal=out/"input_hashes.json"
    if seal.exists() and json.loads(seal.read_text())!=lock:
        raise SystemExit("Inputs changed; choose a new output.")
    seal.write_text(json.dumps(lock,indent=2),encoding="utf-8")
    reps=range(cfg["replicates"])
    if args.jobs<=1:
        runs=list(map(episode,reps))
    else:
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            runs=list(pool.map(episode,reps,chunksize=2))
    table=[e for ev,s,r in runs for e in ev]
    save_csv(out/"trajectory.csv",table)
    one,two=np.array([s for ev,s,r in runs]).T
    ref=np.array([r for ev,s,r in runs])
    report=dict(horizon_one=distribution(one),horizon_two=distribution(two),
        two_minus_one=distribution(two-one),two_minus_random=distribution(two-ref))
    (out/"summary.json").write_text(json.dumps(report,indent=2),encoding="utf-8")
    print(json.dumps(report))
if __name__=="__main__":
    main()
