"""Budgeted external lifespan replay on previously reported CF512 measurements."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
from openpyxl import load_workbook
from rdkit import Chem, rdBase
from rdkit.Chem import rdFingerprintGenerator

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OLD = ROOT / "external" / "results"
DEFAULT = HERE / "results" / "external"
PROTOCOL = DEFAULT / "protocol.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rows(path):
    with path.open(newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def save_json(path, data):
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False)+"\n", encoding="utf-8")


def source_pool():
    with np.load(ROOT/"data/features.npz",allow_pickle=False) as data:
        mask = data["split"] == "pool"
        ids = data["ids"][mask].astype(str)
        x = data["X"][mask].copy()
    by_id = set(ids)
    with (ROOT/"data/replay_oracle.csv").open(encoding="utf-8-sig") as f:
        y = {r["id"]: float(r["live"]) for r in csv.DictReader(f) if r["id"] in by_id}
    assert len(y) == len(ids) == 120
    return x, np.array([y[k] for k in ids])


def panel():
    """Obtain molecular fingerprints and separately reconstruct every external reward from S3."""
    seal = json.loads((OLD/"seal.json").read_text())
    assert sha(OLD/"predictions.csv") == seal["predictions_sha256"]
    for name, digest in seal["source_sha256"].items():
        assert sha(ROOT/"data/external_sources"/name) == digest, name
    frozen = rows(OLD/"predictions.csv")
    assert len(frozen) == 72
    # Repeat the old structure join; concurrent analyses never write to the old run.
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run([sys.executable,str(ROOT/"external/evaluate.py"),"freeze","--out",tmp],
                       check=True,stdout=subprocess.DEVNULL)
        regen = rows(Path(tmp)/"predictions.csv")
        for original, current in zip(frozen, regen,strict=True):
            for k in ("key","smiles","names","group","source_rows","rounds"):
                if original[k] != current[k]:
                    raise ValueError(f"External compound identity mismatch: {k}")
    workbook = load_workbook(ROOT/"data/external_sources/aaz7628_Table_S3.xlsx", read_only=True,data_only=True)
    sheet = workbook["Worm Effect Criteria"]
    values = {j:r[0] for j,r in enumerate(sheet.iter_rows(min_row=3,min_col=6,max_col=6,
                                                            values_only=True),start=3)}
    workbook.close()
    archived = {r["key"]:float(r["mean_lifespan_change"]) for r in rows(OLD/"scored_compounds.csv")}
    fp = rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=1024,includeChirality=True)
    data, bits, dropped = [],[],[]
    for r in frozen:
        vs = [values[int(j)] for j in r["source_rows"].split("|")]
        vs = [float(v) for v in vs if isinstance(v,(int,float)) and math.isfinite(v)]
        if not vs:
            dropped.append(r["names"])
            continue
        y = 100*float(np.mean(vs))
        if abs(y-archived[r["key"]])>1e-9:
            raise ValueError("S3 and previous archive disagree")
        mol=Chem.MolFromSmiles(r["smiles"])
        assert Chem.MolToInchiKey(mol)==r["key"]
        bits.append(fp.GetFingerprintAsNumPy(mol))
        data.append(dict(key=r["key"],name=r["names"],group=r["group"],rounds=r["rounds"],
                         rows=r["source_rows"],reward_pp=y))
    assert dropped == ["Genistein"] and len(data)==71 and len({r["group"] for r in data})==62
    return data,np.array(bits,dtype=np.uint8)


def mean_interval(x):
    x=np.array(x,dtype=float)
    avg=float(x.mean())
    half=1.96*float(np.std(x,ddof=1))/math.sqrt(len(x))
    return dict(mean=avg,conditional_mc95=[avg-half,avg+half],
                realized_5_95=np.quantile(x,[.05,.95]).tolist())


def first_pick(build_policy,name,mode,x,initial,choice_seed,prior,oracle):
    policy=build_policy(name,x,choice_seed,*prior)
    if mode != "source_frozen":
        for i in initial:
            policy.observe(int(i),float(oracle[i]))
    available=np.setdiff1d(np.arange(len(x)),initial)
    return policy.choose(available)


def run_episode(build_policy,name,mode,x,initial,choice_seed,prior,oracle,budget):
    policy=build_policy(name,x,choice_seed,*prior)
    if mode != "source_frozen":
        for i in initial:
            policy.observe(int(i),float(oracle[i]))
    available=np.ones(len(x),dtype=bool)
    available[initial]=False
    if mode == "source_frozen":
        # A fixed source model ranks all eligible compounds once, before any target observations.
        candidates=np.flatnonzero(available)
        score=policy._scores(name,candidates)
        order=np.argsort(-score,kind="stable")
        return candidates[order[:budget]]
    picks=[]
    for step in range(budget):
        chosen=int(policy.choose(np.flatnonzero(available)))
        if not (0 <= chosen < len(x) and available[chosen]):
            raise ValueError(f"Invalid acquisition {chosen} at draw {step}")
        picks.append(chosen)
        available[chosen]=False
        if mode != "source_frozen":
            policy.observe(chosen,float(oracle[chosen]))
    return np.array(picks,dtype=int)


def write_csv(path, data):
    with path.open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]),lineterminator="\n")
        w.writeheader();w.writerows(data)


def main(out):
    from policies import build_policy
    config=json.loads(PROTOCOL.read_text(encoding="utf-8-sig"))
    data,x=panel()
    y=np.array([r["reward_pp"] for r in data])
    sx,sy=source_pool()
    modes={k:config["policies"] for k in ("external_only","source_plus_external")}
    modes["source_frozen"]=["knn5","posterior_mean"]
    metrics={(m,p):[] for m,names in modes.items() for p in names}
    out.mkdir(parents=True,exist_ok=True)
    ledger, trajectories, first_checks=[],{},0
    nseed=config["replicates"]; ninit=config["initial"]; budget=config["budget"]
    for episode in range(nseed):
        rng=np.random.default_rng(np.random.SeedSequence([config["seed"],episode,19007]))
        # Chemical identity ordering is randomized before policy sees anything, decoupling stable ties from identity.
        global_ids=rng.permutation(len(x));xx=x[global_ids]; yy=y[global_ids]
        initial=np.arange(ninit); available=np.arange(ninit,len(x))
        baseline=float(yy[available].mean())
        policy_seed=int(rng.integers(0,2**31-1))
        for mode,names in modes.items():
            prior=(sx,sy) if mode != "external_only" else (None,None)
            for name in names:
                indices=run_episode(build_policy,name,mode,xx,initial,policy_seed,prior,yy,budget)
                if episode==0:
                    hidden=yy.copy()
                    hidden[available]=-1234-hidden[available]
                    if mode=="source_frozen":
                        hidden[initial]=8888-hidden[initial]
                    blind=first_pick(build_policy,name,mode,xx,initial,policy_seed,prior,hidden)
                    assert int(blind)==indices[0]
                    first_checks+=1
                ids=global_ids[indices]
                benefits=y[ids]
                rec=dict(episode=episode,mode=mode,policy=name,mean=float(benefits.mean()),
                         random_expectation=baseline,at_least_ten=int((benefits>=10).sum()),
                         structure_groups=len({data[j]["group"] for j in ids}),
                         initial_indices="|".join(map(str,global_ids[initial])),
                         acquired_indices="|".join(map(str,ids)))
                ledger.append(rec); metrics[mode,name].append(rec)
                trajectories[mode,name,episode]=tuple(ids.tolist())
    for episode in range(nseed):
        assert trajectories["external_only","uniform",episode] == trajectories["source_plus_external","uniform",episode]
    report={}
    for mode,names in modes.items():
        report[mode]={}
        for name in names:
            rec=metrics[mode,name]
            vals=np.array([r["mean"] for r in rec])
            # Both comparators for the transfer-only baselines use uniform expectation and static KNN.
            knn=np.array([r["mean"] for r in metrics[mode,"knn5"]])
            exact=np.array([r["random_expectation"] for r in rec])
            realized=np.array([r["mean"] for r in metrics["external_only","uniform"]])
            dr=mean_interval(vals-exact);dk=mean_interval(vals-knn)
            report[mode][name]=dict(yield_pp=mean_interval(vals),gain_vs_exact_random=dr,
                    gain_vs_knn5=dk,gain_vs_realized_uniform=mean_interval(vals-realized),
                    mean_hits_ge10=float(np.mean([r["at_least_ten"] for r in rec])),
                    mean_structure_groups=float(np.mean([r["structure_groups"] for r in rec])),
                    practical_gate=bool(dr["mean"]>=1 and dk["mean"]>=1))
    prior_effect={}
    for name in config["policies"]:
        with_prior=np.array([r["mean"] for r in metrics["source_plus_external",name]])
        target_only=np.array([r["mean"] for r in metrics["external_only",name]])
        prior_effect[name]=mean_interval(with_prior-target_only)
    archive=out/"trajectories.csv.gz"
    content=io.StringIO(newline="")
    writer=csv.DictWriter(content,fieldnames=list(ledger[0]),lineterminator="\n")
    writer.writeheader();writer.writerows(ledger)
    archive.write_bytes(gzip.compress(content.getvalue().encode("utf-8"),mtime=0))
    write_csv(out/"compound_index.csv", [dict(index=i,**r) for i,r in enumerate(data)])
    result=dict(label_condition="CF512, mean lifespan relative to control at 10 µM; day-one adults, 25 C, UV-killed OP50",
                prior_condition="120 allowed N2 training pool, median change at 10 µM; L4, 20 C, live OP50",
                passed_external_only=report["external_only"]["thompson"]["practical_gate"],
                passed_external_with_prior=report["source_plus_external"]["thompson"]["practical_gate"],
                n_compounds=len(y),n_groups=len({r["group"] for r in data}),n_random_starts=nseed,
                initial=ninit,budget=budget,full_panel_mean_pp=float(y.mean()),
                eligible_random_expectation_pp=float(np.mean([r["random_expectation"] for r in metrics["external_only","uniform"]])),
                per_policy=report,paired_source_prior_effect=prior_effect,
                replay_audit=dict(identities_regenerated_from_S1_S2=72,outcomes_matched_to_original_S3=71,
                                  missing=["Genistein"],first_pick_hidden_label_perturbation_checks=first_checks,
                                  total_trajectories=len(ledger),total_paid_selections_simulated=len(ledger)*budget,
                                  rdkit=rdBase.rdkitVersion,numpy=np.__version__,hashes={
                                  "external_protocol":sha(PROTOCOL),"script":sha(Path(__file__)),
                                  "policy":sha(HERE/"policies.py"),"old_frozen_predictions":sha(OLD/"predictions.csv"),
                                  "s3":sha(ROOT/"data/external_sources/aaz7628_Table_S3.xlsx"),
                                  "trajectory_archive":sha(archive)}))
    save_json(out/"summary.json",result)
    for mode in modes:
        name="thompson" if mode!="source_frozen" else "posterior_mean"
        item=report[mode][name]
        print(mode,name,"gain random/knn",item["gain_vs_exact_random"]["mean"],item["gain_vs_knn5"]["mean"])
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=DEFAULT)
    main(parser.parse_args().out)

