"""Verify a repeat and reconstruct medians, comparisons and promotion from raw outputs."""
import argparse
import csv
import hashlib
import json
from math import isclose
from pathlib import Path
from statistics import median
from rdkit import Chem

HERE=Path(__file__).resolve().parent


def rows(p):
    with p.open(newline="",encoding="utf-8-sig") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def check(cond,msg):
    if not cond:
        raise ValueError(msg)


def verify(a,b):
    digest=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    names=sorted(p.name for p in a.iterdir() if p.is_file())
    check(names==sorted(p.name for p in b.iterdir() if p.is_file()),"Run artifact list differs")
    same={n:digest(a/n) for n in names}
    check(all(same[n]==digest(b/n) for n in names),"An output differs across runs")
    spec=json.loads((HERE/"preregistered.json").read_text(encoding="utf-8-sig"))
    original=json.loads((a/"result.json").read_text())
    win,base=original["frozen"],spec["anchor"]
    by={}
    raw=rows(a/"cap_conformers.tsv")
    for r in rows(a/"cap_strata.tsv"):
        keys=("stage","candidate","face","seed")
        k=tuple(r[f] for f in keys)
        sample=[float(x["distance_A"]) for x in raw if x["retained"]=="True" and tuple(x[f] for f in keys)==k]
        check(r["status"]=="ok" and len(sample)==int(r["unique_low_energy"]),"Cap sample count")
        by[k]=median(sample)
        check(isclose(by[k],float(r["median_A"]),abs_tol=1e-12),"Cap median")
    score=lambda name,stage,seed:by[stage,name,"trans",str(seed)]-by[stage,name,"cis",str(seed)]
    scores={c:min(score(c,"discovery",s) for s in spec["discovery"]) for c in spec["remaining"]}
    check(max(scores,key=scores.get)==win,"Frozen compound does not match discovery selection")
    cap=sum(score(win,"validation",s)>=spec["gate_A"] and score(win,"validation",s)>score(base,"validation",s) for s in spec["validation"])
    whole=rows(a/"full_relaxations.tsv")
    by={}
    for r in rows(a/"full_strata.tsv"):
        keys=("candidate","template","face","seed")
        k=tuple(r[f] for f in keys)
        sample=[float(x["dOO"]) for x in whole if x["unique_minimum"]=="1" and tuple(x[f] for f in keys)==k]
        check(len(sample)==int(r["n_unique"]),"Full sample count")
        by[k]=median(sample)
        check(isclose(by[k],float(r["median_dOO"]),abs_tol=1e-12),"Full median")
    comp=rows(a/"full_comparisons.tsv")
    passing=0
    for r in comp:
        gap=lambda g:by[g,r["template"],"trans",r["seed"]]-by[g,r["template"],"cis",r["seed"]]
        check(isclose(gap(win),float(r["challenger_gap_A"]),abs_tol=1e-12) and isclose(gap(base),float(r["anchor_gap_A"]),abs_tol=1e-12),"Whole-molecule gap differs")
        pass_gate=gap(win)>=spec["gate_A"] and gap(win)>gap(base)
        check(str(pass_gate)==r["pass_gate"],"Full gate")
        passing+=pass_gate
    check(original["promoted"]==(cap==5 and passing==4),"Promotion differs")
    structs=rows(a/"structures.tsv")
    identity={(r["candidate"],r["face"]):r["InChIKey"] for r in structs}
    for r,m in zip(structs,Chem.SDMolSupplier(str(a/"structures.sdf")),strict=True):
        check(Chem.MolToInchiKey(m)==r["InChIKey"],"SDF identity mismatch")
    poses=list(Chem.SDMolSupplier(str(a/"full_poses.sdf")))
    for m in poses:
        group,pos,template,face,seed=m.GetProp("_Name").split("_")
        check(Chem.MolToInchiKey(m)==identity[(group+"_"+pos,face)],"Full pose identity mismatch")
    return dict(original_workers=8,repeat_workers=4,identical_files=same,raw_cap_conformers=len(raw),full_relaxations=len(whole),
                structure_identities=len(identity),full_pose_identities=len(poses),recomputed_cap_passes=cap,recomputed_full_passes=passing,
                recomputed_decision=original["promoted"])


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--compared",type=Path,default=HERE/"repeat")
    args=p.parse_args()
    report=verify(HERE/"results",args.compared)
    (HERE/"audit.json").write_text(json.dumps(report,indent=2)+"\n")
    print("independently verified", len(report["identical_files"]), "files")

