"""Prepare the measured assay replay and an outcome-free structural universe.

Run from any working directory. RDKit can be installed in this environment or
reused from active-learning/_deps. Requires numpy, openpyxl and RDKit.
"""
from __future__ import annotations
import argparse
import csv
import hashlib
import json
import os
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
PROJECT = ROOT.parent
SOURCE = PROJECT / "active-learning"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def emit_csv(path, fields, rows):
    with path.open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def scaffold_groups(scaffolds, features):
    # Keep both identical achiral frameworks and close stereochemistry-aware
    # fingerprint neighbours on the same side of the split (transitive closure).
    wins = {}
    parent = list(range(len(scaffolds)))

    def root(i):
        while parent[i] != i:
            i, parent[i] = parent[i], parent[parent[i]]
        return i

    def merge(a, b):
        aa, bb = root(a), root(b)
        parent[max(aa, bb)] = min(aa, bb)

    for i, scaffold in enumerate(scaffolds):
        merge(i, wins.setdefault(scaffold, i))
    f = features.astype("int32")
    overlap = f @ f.T
    union = f.sum(1)[:, None] + f.sum(1)[None, :] - overlap
    sim = overlap / np.maximum(union, 1)
    for a, b in zip(*np.where(np.triu(sim >= 0.80, 1))):
        merge(int(a), int(b))

    members = defaultdict(set)
    for i, scaffold in enumerate(scaffolds):
        members[root(i)].add(scaffold)
    labels = {k: "group-" + hashlib.sha256("\n".join(sorted(v)).encode()).hexdigest()[:20] for k,v in members.items()}
    return [labels[root(i)] for i in range(len(scaffolds))], sim


def group_split(groups):
    group_members = defaultdict(list)
    for i, group in enumerate(groups):
        group_members[group].append(i)
    target = round(len(groups) / 4)
    order = sorted(group_members, key=lambda g: hashlib.sha256(("rsi/2026-12-02/v1/" + g).encode()).digest())
    # Exact subset sum, independent of endpoint values. First feasible subset
    # in the seeded group order fixes all tie decisions.
    subsets = {0: ()}
    for g in order:
        size = len(group_members[g])
        for total, used in tuple(subsets.items()):
            if total + size <= target and total + size not in subsets:
                subsets[total + size] = used + (g,)
        if target in subsets:
            break
    selected = set(subsets[max(subsets)])
    return np.array(["holdout" if g in selected else "pool" for g in groups])


def confirm_measured(raw, cohort):
    from openpyxl import load_workbook
    wb = load_workbook(raw, read_only=True, data_only=True)
    dates = set()
    counts = {}
    try:
        for cond in ("Live", "UV"):
            sh = wb["Figure7_Screen_" + cond].values
            header = list(next(sh))
            temp = [k for k in header if str(k).startswith("Temperature")]
            assert len(temp) == 1
            actual = defaultdict(list)
            for values in sh:
                row = dict(zip(header, values))
                if not (row["Genotype"] == "N2" and row["Drug Administration Stage"] == "L4"
                        and row[temp[0]] == 20 and str(row["Conc."]).strip() == "10uM"):
                    continue
                name = row["Drug"].strip().lower()
                if name in cohort:
                    actual[name].append(100*(row["MedianTreated"]/row["MedianControl"]-1))
                    dates.add(str(row["Start Date"])[:10])
            for name, rec in cohort.items():
                if len(actual[name])!=rec[cond+"_trials"] or not np.isclose(np.mean(actual[name]),rec[cond],atol=1e-9,rtol=0):
                    raise ValueError(f"External workbook mismatch: {name}, {cond}")
            counts[cond] = sum(map(len, actual.values()))
    finally:
        wb.close()
    return sorted(dates), counts


def prepare(data_dir, seed_source, structures):
    if not (seed_source / "cohort.json").exists():
        raise FileNotFoundError(f"Missing prior curated input in {seed_source}")
    # Respect standard installations on the server, then try the Windows setup.
    try:
        from rdkit import Chem, rdBase
    except ImportError:
        sys.path.insert(0, str(seed_source / "_deps"))
        from rdkit import Chem, rdBase
    from rdkit.Chem import rdFingerprintGenerator
    from rdkit.Chem.Scaffolds import MurckoScaffold
    data_dir.mkdir(parents=True, exist_ok=True)
    cohort_path=seed_source/"cohort.json"
    feature_path=seed_source/"X.npy"
    audit_path=seed_source/"cohort_audit.json"
    source_audit=json.loads(audit_path.read_text(encoding="utf-8-sig"))
    xlsx=seed_source/source_audit["input"]
    if digest(xlsx)!=source_audit["sha256"] or source_audit["concentration"]!="10uM":
        raise ValueError("Underlying longevity assay workbook or condition changed")
    original=json.loads(cohort_path.read_text(encoding="utf-8-sig"))
    order=sorted(range(len(original)),key=lambda n:original[n]["name"])
    records=[original[n] for n in order]
    names=[row["name"] for row in records]
    assert len(set(names))==len(names)
    dates, trial_counts=confirm_measured(xlsx,dict(zip(names,records)))
    fp=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=1024,includeChirality=True)
    mols=[Chem.MolFromSmiles(rec["parent_smiles"]) for rec in records]
    X=np.array([fp.GetFingerprintAsNumPy(m) for m in mols],dtype=np.uint8)
    upstream=np.load(feature_path,allow_pickle=False)
    if not np.array_equal(upstream[order,:1024],X):
        raise AssertionError("Recomputed chiral Morgan features disagree with the curated input.")
    scaffolds=[MurckoScaffold.MurckoScaffoldSmiles(mol=m,includeChirality=False) or "ACYCLIC" for m in mols]
    group,sim=scaffold_groups(scaffolds,X)
    split=group_split(group)
    mask=split=="holdout"
    assert (~mask).sum()>80 and not set(np.array(group)[mask]) & set(np.array(group)[~mask])
    assert float(sim[np.ix_(mask,~mask)].max())<0.8
    np.savez_compressed(data_dir/"features.npz", X=X,ids=np.array(names),split=split,group=np.array(group))
    emit_csv(data_dir/"replay_oracle.csv",["id","live","uv"],
             [{"id":r["name"],"live":r["Live"],"uv":r["UV"]} for r in records])
    emit_csv(data_dir/"structures.csv",["id","cid","smiles","scaffold","group","split"],
             [{"id":name,"cid":r["cid"],"smiles":r["parent_smiles"],"scaffold":s,"group":g,"split":p}
              for name,r,s,g,p in zip(names,records,scaffolds,group,split)])
    with structures.open(encoding="utf-8-sig",newline="") as f:
        novel=[{"id":r["id"],"smiles":r["isomeric_SMILES"],"inchikey":r["InChIKey"]}
               for r in csv.DictReader(f,delimiter="\t") if r["group"]=="new_hypothesis"]
    assert len({r["inchikey"] for r in novel})==len(novel)==8
    assert all(Chem.MolToInchiKey(Chem.MolFromSmiles(r["smiles"]))==r["inchikey"] for r in novel)
    emit_csv(data_dir/"unmeasured_candidates.csv",["id","smiles","inchikey"],novel)
    fp2048 = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=True)
    sparse = []
    for row in novel:
        bits = fp2048.GetFingerprint(Chem.MolFromSmiles(row["smiles"])).GetOnBits()
        sparse.append({"id": row["id"], "bits": " ".join(map(str, sorted(bits)))})
    emit_csv(data_dir/"candidate_fingerprints.csv", ["id", "bits"], sparse)
    # Keep external unmeasured-molecule features separate from the historical assay.
    U = np.array([fp.GetFingerprintAsNumPy(Chem.MolFromSmiles(r["smiles"])) for r in novel],dtype=np.uint8)
    np.savez_compressed(data_dir/"unmeasured_features.npz", X=U, ids=np.array([r["id"] for r in novel]))
    meta={"version":"2026-12-02.1","source_paper":"https://doi.org/10.1111/acel.14424",
          "source_tables":["Figure7_Screen_Live","Figure7_Screen_UV"],"source_experiment_dates":dates,
          "measured_conditions":"Wild-type N2 worms; L4 administration, 20 °C, 10 µM nominal single compound. Live or UV-killed OP50.",
          "endpoint_units":"percentage points of median lifespan change versus concurrent vehicle. 100*(median_treated/median_control-1), then same-dose replicate trials equally weighted per molecule; values may be negative.",
          "source_trial_rows":trial_counts,"inputs_sha256":{p.name:digest(p) for p in [cohort_path,feature_path,audit_path,xlsx,structures]},
          "outputs_sha256":{n:digest(data_dir/n) for n in ["features.npz","structures.csv","replay_oracle.csv","unmeasured_candidates.csv","unmeasured_features.npz","candidate_fingerprints.csv"]},
          "n":len(names),"n_pool":int((~mask).sum()),"n_holdout":int(mask.sum()),"n_murcko_including_acyclic":len(set(scaffolds)),"n_split_groups":len(set(group)),
          "holdout_group_count":len(set(np.array(group)[mask])),"pool_group_count":len(set(np.array(group)[~mask])),"max_cross_split_tanimoto":float(sim[np.ix_(mask,~mask)].max()),
          "fingerprints":f"RDKit {rdBase.rdkitVersion}; radius-2 chiral 1024-bit Morgan fingerprints of curated neutral parents, uint8 (cast to int32 or float before matrix multiplication).",
          "split":"Union of identical achiral Bemis–Murcko scaffolds (all acyclic in same group), and structure pairs with Morgan Tanimoto >=0.80. Hash-ordered component subset sum selects exactly one quarter when feasible. No outcome is used.",
          "holdout_scope":"Held out from this new loop only. Both Live and UV summary values from this corpus were previously used or inspected in separate project analyses. This is retrospective within-study evaluation, not fresh external blind validation.",
          "novel":"Eight stereospecified design hypotheses have structure and no measured effect; no new lifespan p-values or fabricated outcomes.",
          "rebuild":"python prepare_inputs.py --source <prior active-learning folder> --structures <prior round3/design/results/all_structures.tsv>"}
    (data_dir/"manifest.json").write_text(json.dumps(meta,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
    print({k:meta[k] for k in ["n","n_pool","n_holdout","n_split_groups","max_cross_split_tanimoto"]})

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--source",type=Path,default=SOURCE)
    p.add_argument("--structures",type=Path,default=PROJECT/"round3"/"design"/"results"/"all_structures.tsv")
    p.add_argument("--output",type=Path,default=ROOT/"data")
    a=p.parse_args(); prepare(a.output,a.source,a.structures)

