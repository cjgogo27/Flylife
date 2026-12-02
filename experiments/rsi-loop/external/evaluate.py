"""Independent published lifespan panel. Freeze predictions before scoring the outcomes."""
import argparse
import csv
import hashlib
import io
import json
import re
import sqlite3
import sys
from collections import defaultdict, Counter
from pathlib import Path

import numpy as np
from openpyxl import load_workbook
from scipy.stats import rankdata, spearmanr

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
try:
    from rdkit import Chem
except ImportError:
    sys.path.insert(0, str(ROOT.parent/"active-learning"/"_deps"))
    from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.Scaffolds import MurckoScaffold
from loop import Dataset, snap
from policies import predict
from prepare_inputs import scaffold_groups

SRC = ROOT/"data"/"external_sources"
PRE = json.loads((HERE/"protocol.json").read_text(encoding="utf-8-sig"))
FP = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024, includeChirality=True)
UNCHARGE = rdMolStandardize.Uncharger()
NAMES = ["aaz7628_Table_S1.xlsx", "aaz7628_Table_S2.xlsx", "aaz7628_Table_S3.xlsx", "aaz7628_SM.pdf"]
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def frozen_file(path, content):
    content = content.encode("utf-8")
    if path.exists():
        if path.read_bytes() != content:
            raise RuntimeError(f"Frozen artifact differs: {path}. Use a separate run for a different configuration.")
        return
    with path.open("xb") as f:
        f.write(content)

def json_file(path, value):
    frozen_file(path, json.dumps(value, indent=2, sort_keys=True, ensure_ascii=False, allow_nan=False)+"\n")

def csv_file(path, rows):
    buf = io.StringIO(newline="")
    wr = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator="\n")
    wr.writeheader()
    wr.writerows(rows)
    frozen_file(path, buf.getvalue())

def norm(v):
    return re.sub(r"[^a-z0-9]", "", str(v or "").lower())

def first_sheet(file, sheet):
    wb = load_workbook(SRC/file, read_only=True, data_only=True)
    return wb, wb[sheet]

def parent(raw):
    mol = Chem.MolFromSmiles(raw)
    if mol is None:
        return None
    frags = sorted(Chem.GetMolFrags(mol,asMols=True),key=lambda f:f.GetNumHeavyAtoms(),reverse=True)
    if len(frags)>1 and frags[1].GetNumHeavyAtoms()>=5:
        return None
    m = UNCHARGE.uncharge(frags[0])
    if sum(a.GetAtomicNum()==6 for a in m.GetAtoms())<2:
        return None
    return Chem.MolToSmiles(m, isomericSmiles=True)

def union_similarity(a, b):
    a, b = a.astype(np.float32), b.astype(np.float32)
    overlaps = a @ b.T
    return overlaps / (a.sum(axis=1)[:, None]+b.sum(axis=1)-overlaps)

def freeze(run, official):
    if not (official/"summary.json").is_file():
        raise ValueError("Official loop not complete.")
    ds = Dataset()
    with sqlite3.connect((official/"ledger.sqlite").resolve().as_uri()+"?mode=ro",uri=True) as db:
        idx, y, _, pol, log = snap(db, "adaptive", ds)
    assert len(log)==ds.config["rounds"]
    by_cid, by_name = defaultdict(set), defaultdict(set)
    w, tab = first_sheet(NAMES[0], "Table S1")
    for r in tab.iter_rows(min_row=2,max_col=11,values_only=True):
        if not isinstance(r[10],str): continue
        by_cid[r[1]].add(r[10])
        for alias in [r[2],r[4]]:
            if alias: by_name[norm(alias)].add(r[10])
    w.close()
    w, tab = first_sheet(NAMES[1], "Table S2")
    for ccg, _, name in tab.iter_rows(min_row=2,max_col=3,values_only=True):
        if name and ccg in by_cid:
            by_name[norm(name)].update(by_cid[ccg])
    w.close()
    # Intake is restricted to assay round and drug name. Column F (outcome) is read in score().
    w, tab = first_sheet(NAMES[2], "Worm Effect Criteria")
    catalog = [(n, str(rr), str(name).strip()) for n, (rr, name) in
               enumerate(tab.iter_rows(min_row=3,min_col=3,max_col=4,values_only=True), start=3) if rr and name]
    w.close()
    internal = list(csv.DictReader((ROOT/"data"/"structures.csv").open(encoding="utf-8-sig")))
    excluded_keys = {Chem.MolToInchiKey(Chem.MolFromSmiles(r["smiles"])).split("-")[0] for r in internal}
    internal_order = {r["id"]:r for r in internal}
    assert set(internal_order)==set(ds.ids)
    exposed = {norm(x) for x in PRE["exclude_preexposed_names"]+PRE["exclude_mixtures"]}
    exposed.update(norm(name) for n, _, name in catalog if n in PRE["exclude_preexposed_s3_rows"])
    all_names={name.lower() for _,_,name in catalog}
    exclusions, joined = [], {}
    for n, round_id, name in catalog:
        base = name[:-3] if name.lower().endswith(" ii") and name[:-3].lower() in all_names else name
        why = ""
        if norm(base) in exposed or norm(name) in exposed:
            why = "pre-exposed or mixture"
        raw = by_name.get(norm(name),set())|by_name.get(norm(base),set())
        if not raw and not why: why="no exact structure alias in S1/S2"
        if not why:
            ss = {parent(m) for m in raw}
            if len(ss)!=1 or None in ss: why="ambiguous identity or multi-component structure"
        if not why:
            smiles = next(iter(ss))
            key = Chem.MolToInchiKey(Chem.MolFromSmiles(smiles))
            if key.split("-")[0] in excluded_keys: why="connectivity overlap with internal 160"
        if why:
            exclusions.append({"row":n,"name":name,"reason":why})
        else:
            rec=joined.setdefault(key,{"key":key,"smiles":smiles,"names":set(),"rows":[],"rounds":set()})
            rec["names"].add(name);rec["rows"].append(n);rec["rounds"].add(round_id)
    if len(joined)<10: raise ValueError(f"Insufficient independently identified molecules: {len(joined)}")
    recs=[joined[key] for key in sorted(joined)]
    mols=[Chem.MolFromSmiles(r["smiles"]) for r in recs]
    x=np.array([FP.GetFingerprintAsNumPy(m) for m in mols])
    sim=union_similarity(x,ds.X).max(axis=1)
    retain=(sim<0.8)
    for r in [r for i,r in enumerate(recs) if not retain[i]]:
        exclusions.extend({"row":k,"name":" | ".join(sorted(r["names"])),"reason":"Tanimoto >=0.80 to internal 160"} for k in r["rows"])
    x=x[retain]; sims=sim[retain]; mols=[m for i,m in enumerate(mols) if retain[i]]
    recs=[r for i,r in enumerate(recs) if retain[i]]
    s=[MurckoScaffold.MurckoScaffoldSmiles(mol=m,includeChirality=False) or "ACYCLIC" for m in mols]
    g,_=scaffold_groups(s,x)
    yhat=predict(pol,ds.X[idx],y,x,ds.seed)
    predictrows=[]
    for i,r in enumerate(recs):
        predictrows.append({"key":r["key"],"smiles":r["smiles"],"names":" | ".join(sorted(r["names"])),
                 "source_rows":"|".join(map(str,r["rows"])),"rounds":"|".join(sorted(r["rounds"])),"group":g[i],
                 "max_similarity_to_internal":float(sims[i]),"prediction":float(yhat[i])})
    run.mkdir(parents=True, exist_ok=True)
    csv_file(run/"predictions.csv",predictrows)
    csv_file(run/"excluded.csv",sorted(exclusions,key=lambda r:r["row"]))
    json_file(run/"seal.json",{"protocol":sha(HERE/"protocol.json"),"code":sha(Path(__file__)),"run":"official",
                "reference_Dataset":sha(ROOT/"data"/"features.npz"),"model_code":sha(ROOT/"policies.py"),
                "historical_summary":sha(official/"summary.json"),"source_sha256":{n:sha(SRC/n) for n in NAMES},
                "predictions_sha256":sha(run/"predictions.csv"),"exclusions_sha256":sha(run/"excluded.csv"),
                "policy":pol,"n_train":len(y),"train_ids":[ds.ids[i] for i in idx],"training_mean":float(y.mean()),
                "independent_molecules":len(recs),"groups":len(set(g)),"considered_rows":len(catalog),
                "exclusions":dict(Counter(e["reason"] for e in exclusions))})
    print("Frozen independent predictions",len(recs),"groups",len(set(g)),"policy",pol)

def corr(a,b):
    a=rankdata(a);b=rankdata(b);a-=a.mean();b-=b.mean()
    denom=np.linalg.norm(a)*np.linalg.norm(b)
    return float(a@b/denom) if denom>0 else np.nan

def score(run):
    seal=json.loads((run/"seal.json").read_text(encoding="utf-8"))
    assert sha(run/"predictions.csv")==seal["predictions_sha256"] and sha(HERE/"protocol.json")==seal["protocol"]
    assert sha(Path(__file__))==seal["code"] and sha(SRC/NAMES[2])==seal["source_sha256"][NAMES[2]]
    preds=list(csv.DictReader((run/"predictions.csv").open(encoding="utf-8")))
    w,tab=first_sheet(NAMES[2],"Worm Effect Criteria")
    labels={n:v[0] for n,v in enumerate(tab.iter_rows(min_row=3,min_col=6,max_col=6,values_only=True),start=3)}
    w.close()
    outcomes=[]
    for r in preds:
        vals=[labels[int(i)] for i in r["source_rows"].split("|")]
        if not all(isinstance(v,(int,float)) and np.isfinite(v) for v in vals):
            raise ValueError(f"Missing external numeric outcome: {r['names']}")
        outcomes.append({"key":r["key"],"names":r["names"],"group":r["group"],"rounds":r["rounds"],
                         "prediction":float(r["prediction"]),"mean_lifespan_change":100*float(np.mean(vals))})
    groupids=sorted(set(r["group"] for r in outcomes)); grouped=[[r for r in outcomes if r["group"]==g] for g in groupids]
    x=np.array([np.mean([r["prediction"] for r in mates]) for mates in grouped])
    y=np.array([np.mean([r["mean_lifespan_change"] for r in mates]) for mates in grouped])
    strata=["|".join(sorted(set(k for r in mates for k in r["rounds"].split("|")))) for mates in grouped]
    rho=corr(x,y)
    rng=np.random.default_rng(12779)
    strata_idxs=[np.flatnonzero(np.array(strata)==k) for k in sorted(set(strata))]
    p_samples=[]; boot=[]
    for _ in range(9999):
        perm=np.arange(len(y))
        for ix in strata_idxs:
            if len(ix)>1: perm[ix]=rng.permutation(ix)
        p_samples.append(corr(x,y[perm]))
        i=rng.integers(0,len(y),len(y));boot.append(corr(x[i],y[i]))
    # Two tails account for a nonzero block-conditional expectation.
    pos=(1+sum(a>=rho-1e-12 for a in p_samples))/(len(p_samples)+1)
    neg=(1+sum(a<=rho+1e-12 for a in p_samples))/(len(p_samples)+1)
    mu=seal["training_mean"]
    xm=np.array([r["prediction"] for r in outcomes]);ym=np.array([r["mean_lifespan_change"] for r in outcomes])
    order=np.argsort(xm,kind="stable");q=(len(xm)+3)//4
    pval=min(1,2*min(pos,neg))
    details={"source_doi":PRE["study"],"n":len(preds),"groups":len(x),"n_internal_overlap":0,
      "max_tanimoto_to_internal":max(float(r["max_similarity_to_internal"]) for r in preds),
      "rho_group":rho,"rho_group_95pct_bootstrap_ci":np.nanquantile(boot,[.025,.975]).tolist(),
      "p_two_sided_permutation_stratified_by_assay_rounds":pval,"group_round_stratum_sizes":dict(Counter(strata)),
      "rho_compound_descriptive":corr(xm,ym),"mae_exploratory_percentage_points":float(np.abs(xm-ym).mean()),
      "training_mean_mae_percentage_points":float(np.abs(mu-ym).mean()),"quartile_n":q,
      "top_minus_bottom_quartile_mean_percentage_points":float(ym[order[-q:]].mean()-ym[order[:q]].mean()),
      "interpretation":"Exploratory cross-domain transfer; cannot infer efficacy in N2 or mammals. CI is conditional on sampled structural groups. Permutation test keeps round membership strata fixed. Source screen selected a stress-resistance subset as well as controls."}
    csv_file(run/"scored_compounds.csv",outcomes); json_file(run/"results.json",details)
    print(json.dumps(details,indent=2))

if __name__=="__main__":
    a=argparse.ArgumentParser()
    a.add_argument("stage",choices=["freeze","score"])
    a.add_argument("--out",type=Path,default=HERE/"results")
    a.add_argument("--official",type=Path,default=ROOT/"runs"/"official")
    opts=a.parse_args()
    if opts.stage=="freeze": freeze(opts.out,opts.official)
    else: score(opts.out)

