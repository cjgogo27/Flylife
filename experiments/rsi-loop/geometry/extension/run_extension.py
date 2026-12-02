"""Registered extension of the eight-pair C40 geometry experiment."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import argparse
import csv
import itertools
import json
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
sys.dont_write_bytecode = True
sys.path.insert(0,str(ROOT))

import geometry_loop as g
from rdkit import Chem, rdBase


def read(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def table(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def check(condition,message):
    if not condition:
        raise ValueError(message)


def execute(out, workers):
    config = read(HERE/"preregistered.json")
    for name,digest in config["original_sha256"].items():
        check(g.digest(ROOT/name)==digest,"First batch digest mismatch: "+name)
    original = read(ROOT/"geometry/protocol.json")
    rd = ROOT/"geometry_reference"
    for name,digest in original["input_sha256"].items():
        check(g.digest(rd/name)==digest,"Reference input mismatch: "+name)
    check(rdBase.rdkitVersion==original["rdkit_version"] and g.np.__version__==original["numpy_version"],
          "Use locked RDKit and NumPy versions")
    groups={g.key(spec):spec for spec in [g.ANCHOR]+g.POOL}
    completed=[r["candidate"] for r in read(ROOT/"geometry/rounds.json")]
    missing=[k for k in original["candidate_pool"] if k not in completed]
    check(config["remaining"]==missing and config["new_pair_budget"]==len(missing)==3,"Registered remainder mismatch")
    anchor=config["anchor"]
    old=read(ROOT/"geometry/result.json")
    check(old["frozen"]==config["first_batch_challenger"] and not old["full_validation_pass"],"First batch decision differs")
    old_seeds=set(original["discovery_seeds"]+original["validation_seeds"]+original["full_seeds"])
    seeds=config["discovery"]+config["validation"]+config["full"]
    check(old_seeds.isdisjoint(seeds) and len(set(seeds))==len(seeds),"Repeated seeds")
    # Exclusive creation prevents overwriting a prior result or a partial run.
    out.mkdir(parents=True,exist_ok=False)
    g.save_json(out/"run_lock.json",dict(protocol_sha256=g.digest(HERE/"preregistered.json"),
                code_sha256=g.digest(Path(__file__)),first_batch_sha256=config["original_sha256"],
                candidates=missing,baseline=anchor,seeds=seeds))
    get_ref=lambda name:read(rd/"source"/(name+"_pubchem.json"))["PropertyTable"]["Properties"][0]
    parent=get_ref("sirolimus")
    ever=get_ref("everolimus")
    source=ever["SMILES"]
    base=Chem.MolFromSmiles(parent["SMILES"])
    check(source.count("OCCO")==1 and Chem.MolToInchiKey(Chem.MolFromSmiles(source.replace("OCCO","O")))==parent["InChIKey"],"C40 reference mismatch")
    prior={r["InChIKey"] for r in table(ROOT/"geometry/structures.tsv")}
    for name,col in [("source/refinement.tsv","inchikey"),("source/chemical_structures.tsv","inchikey"),("results/all_structures.tsv","InChIKey")]:
        prior.update(r[col] for r in table(rd/name))
    structures=[]
    for name in [anchor]+missing:
        pair=g.full_pair(groups[name],source,base)
        for row in pair:
            check((row["InChIKey"] in prior)==(name==anchor),"Duplicate new structure or misassigned comparator")
            structures.append(row)
    check(len(set(r["InChIKey"] for r in structures))==len(structures),"Duplicate stereoisomer")
    g.save_table(out/"structures.tsv",structures)
    with Chem.SDWriter(str(out/"structures.sdf")) as writer:
        for row in structures:
            m=Chem.MolFromSmiles(row["isomeric_SMILES"])
            m.SetProp("_Name",row["candidate"]+"_"+row["face"])
            for k in ("candidate","face","InChIKey","tail_SMILES","recovered_parent"):
                m.SetProp(k,row[k])
            writer.write(m)
    roundtrip=list(Chem.SDMolSupplier(str(out/"structures.sdf")))
    check([Chem.MolToInchiKey(m) for m in roundtrip]==[r["InChIKey"] for r in structures],"SDF stereo mismatch")
    confs,strata=[],[]
    discovery={k:g.measure(groups[k],config["discovery"],confs,strata,"discovery") for k in [anchor]+missing}
    g.save_json(out/"discovery.json",discovery)
    options=[name for name in missing if discovery[name]["status"]=="ok"]
    if not options:
        g.save_table(out/"cap_conformers.tsv",confs)
        g.save_table(out/"cap_strata.tsv",strata)
        g.save_json(out/"result.json",dict(promoted=False,stop="No complete new pair in discovery"))
        return
    candidate=max(options,key=lambda k:discovery[k]["worst_gap_A"])
    freeze=dict(frozen=candidate,baseline=anchor,discovery_sha256=g.digest(out/"discovery.json"),
                run_lock_sha256=g.digest(out/"run_lock.json"))
    g.save_json(out/"frozen_challenger.json",freeze)
    chosen=[anchor,candidate]
    held={k:g.measure(groups[k],config["validation"],confs,strata,"validation") for k in chosen}
    g.save_table(out/"cap_conformers.tsv",confs)
    g.save_table(out/"cap_strata.tsv",strata)
    g.save_json(out/"validation.json",held)
    cap_ok=all(r["status"]=="ok" for r in held.values())
    cap_wins=0
    if cap_ok:
        cap_wins=sum(a>b and a>=config["gate_A"] for a,b in zip(held[candidate]["gaps_A"],held[anchor]["gaps_A"]))
    chosen_rows=[r for r in structures if r["candidate"] in chosen]
    jobs=[(tpl,r["face"],seed,r) for tpl,r,seed in itertools.product(config["templates"],chosen_rows,config["full"])]
    logs,summaries,fullmed=[],[],{}
    with ProcessPoolExecutor(max_workers=workers,initializer=g.load_full,initargs=(rd,chosen_rows)) as pool, Chem.SDWriter(str(out/"full_poses.sdf")) as writer:
        for trace,summary,block in pool.map(g.full_job,jobs):
            logs.extend(trace)
            summaries.append(summary)
            if block:
                m=Chem.MolFromMolBlock(block)
                key=tuple(summary[k] for k in ("candidate","template","face","seed"))
                match=next(r for r in chosen_rows if (r["candidate"],r["face"])==(key[0],key[2]))
                check(Chem.MolToInchiKey(m)==match["InChIKey"],"Full pose identity mismatch")
                m.SetProp("_Name","_".join(map(str,key)))
                writer.write(m)
                fullmed[key]=summary["median_dOO"]
    g.save_table(out/"full_relaxations.tsv",logs)
    g.save_table(out/"full_strata.tsv",summaries)
    comparisons=[]
    for tpl,seed in itertools.product(config["templates"],config["full"]):
        gaps={}
        for name in chosen:
            if all((name,tpl,f,seed) in fullmed for f in g.FACES):
                gaps[name]=fullmed[name,tpl,"trans",seed]-fullmed[name,tpl,"cis",seed]
        a,b=gaps.get(candidate),gaps.get(anchor)
        ok=a is not None and b is not None and a>b and a>=config["gate_A"]
        comparisons.append(dict(template=tpl,seed=seed,anchor_gap_A=b,challenger_gap_A=a,pass_gate=ok))
    g.save_table(out/"full_comparisons.tsv",comparisons)
    full_wins=sum(r["pass_gate"] for r in comparisons)
    passed=bool(cap_ok and cap_wins==len(config["validation"]) and full_wins==len(comparisons))
    result=dict(stop="All eight registered proposals have now been screened across two batches; one extension challenger tested",
                first_batch_new_pairs=len(completed)-1,additional_pairs=len(missing),new_isomers=2*len(missing),
                original_anchor=anchor,frozen=candidate,cap_passes=cap_wins,cap_required=len(config["validation"]),
                full_passes=full_wins,full_required=len(comparisons),full_jobs=len(summaries),
                full_failed_jobs=sum(s["status"]!="ok" for s in summaries),full_relaxations=len(logs),
                full_converged=sum(s.get("n_ok",0) for s in summaries),cap_strata=len(strata),cap_conformers=len(confs),
                promoted=passed,retained=candidate if passed else anchor,rdkit=rdBase.rdkitVersion)
    g.save_json(out/"result.json",result)
    print(json.dumps(result))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=HERE/"results")
    p.add_argument("--workers",type=int,default=8)
    a=p.parse_args()
    execute(a.out,a.workers)

