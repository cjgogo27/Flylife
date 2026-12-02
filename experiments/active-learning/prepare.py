"""Assemble features and observed labels for the fixed-condition Fig. 7 cohort."""
from pathlib import Path
import json
import hashlib
import sys

import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/"_deps"))
from rdkit import Chem, rdBase
from rdkit.Chem import Descriptors, rdFingerprintGenerator
from rdkit.Chem.MolStandardize import rdMolStandardize

SHEETS={"Live":"Figure7_Screen_Live","UV":"Figure7_Screen_UV"}
EXCLUDE={"17-estradiol","dinitrophenol","bacitracin","fucoidan","pectin","inulin","ivermectin","milbemycin oxime","spinosad","hyaluronic acid"}
DESCRIPTORS=(Descriptors.MolWt, Descriptors.MolLogP, Descriptors.TPSA, Descriptors.NumRotatableBonds, Descriptors.NumHDonors,Descriptors.NumHAcceptors,Descriptors.RingCount)
GEN=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=1024,includeChirality=True)
UNCHARGER=rdMolStandardize.Uncharger()

def read_frames():
    source=next(ROOT.glob("*.xlsx"))
    frames={}
    for cond,sheet in SHEETS.items():
        frame=pd.read_excel(source,sheet_name=sheet)
        selection=frame.Genotype.eq("N2") & frame["Drug Administration Stage"].eq("L4") & frame["Temperature (ºC)"].eq(20)
        frame=frame.loc[selection].copy()
        frame["name"]=frame.Drug.str.strip().str.lower()
        frame["concentration"]=frame["Conc."].str.strip()
        frames[cond]=frame
    keys=["name","concentration"]
    coverage=frames["Live"][keys].drop_duplicates().merge(frames["UV"][keys].drop_duplicates())
    ranking=coverage.groupby("concentration").size().sort_values(ascending=False)
    assert ranking.iloc[0]>ranking.iloc[1]
    return source,frames,ranking

def molecule(row):
    if row["name"] in EXCLUDE:
        return None,"unspecified stereochemistry/positional isomer, mixture, or polymer"
    if row["status"]!="ok":
        return None,"PubChem "+row["status"]
    mol=Chem.MolFromSmiles(row["SMILES"])
    if mol is None:
        return None,"unparseable SMILES"
    parts=sorted(Chem.GetMolFrags(mol,asMols=True),key=lambda p:p.GetNumHeavyAtoms(),reverse=True)
    if len(parts)>1 and parts[1].GetNumHeavyAtoms()>=5:
        return None,"multiple substantial components"
    parent=UNCHARGER.uncharge(parts[0])
    if sum(a.GetAtomicNum()==6 for a in parent.GetAtoms())<2:
        return None,"no organic scaffold"
    return parent,None

def main():
    source,frames,coverage=read_frames()
    dose=coverage.index[0]
    lookup={r["name"]:r for r in json.loads((ROOT/"chemical_structures.json").read_text(encoding="utf8"))}
    # Independent exact PubChem CID match for the unambiguous paper label "everolimus (RAD001)".
    identity=json.loads((ROOT/"curated_identity.json").read_text(encoding="utf8"))
    lookup["everolimus (rad001)"]={**identity,"name":"everolimus (rad001)","status":"ok"}
    chosen={c:f[f.concentration.eq(dose)].copy() for c,f in frames.items()}
    paired=sorted(set(chosen["Live"].name)&set(chosen["UV"].name))
    exclusions={}
    valid={}
    for name in paired:
        mol,reason=molecule(lookup[name])
        if reason:
            exclusions[name]=reason
            continue
        smi=Chem.MolToSmiles(mol,isomericSmiles=True)
        valid.setdefault(smi,[]).append((name,mol))
    features=[]
    records=[]
    for smi,items in sorted(valid.items(),key=lambda kv:kv[1][0][0]):
        if len(items)>1:
            for name,_ in items:
                exclusions[name]="duplicate neutral parent: "+", ".join(i[0] for i in items)
            continue
        name,mol=items[0]
        fp=GEN.GetFingerprintAsNumPy(mol)
        desc=np.array([f(mol) for f in DESCRIPTORS])
        features.append(np.concatenate([fp,desc]))
        rec={"name":name,"cid":lookup[name]["CID"],"parent_smiles":smi}
        for cond,frame in chosen.items():
            obs=frame[frame.name.eq(name)]
            assert len(obs) and obs[["MedianTreated","MedianControl","Start Date"]].notna().all().all()
            effects=100*(obs["MedianTreated"]/obs["MedianControl"]-1)
            rec[cond]=float(effects.mean())
            rec[cond+"_trials"]=len(obs)
            rec[cond+"_trial_effects"]=list(effects)
            rec[cond+"_treated_counts"]=list(obs.NTreated)
            rec[cond+"_control_counts"]=list(obs.NControl)
            rec[cond+"_published_p"]=list(obs.Pvalue)
            rec[cond+"_dates"]=[str(i.date()) for i in pd.to_datetime(obs["Start Date"])]
        records.append(rec)
    X=np.array(features,dtype=np.float32);assert np.isfinite(X).all()
    # Trees use invariant split ordering, so descriptor units need no outcome-dependent scaling.
    np.save(ROOT/"X.npy",X)
    (ROOT/"cohort.json").write_text(json.dumps(records,indent=2,ensure_ascii=False),encoding="utf8")
    facts={"input":source.name,"sha256":hashlib.sha256(source.read_bytes()).hexdigest(),"rdkit":rdBase.rdkitVersion,
           "concentration":dose,"paired_names_by_concentration":{str(k):int(v) for k,v in coverage.items()},
           "n_by_condition":{c:len(f) for c,f in frames.items()},"n_paired":len(paired),"included":len(records),"excluded":exclusions,
           "desc_names":[f.__name__ for f in DESCRIPTORS]}
    (ROOT/"cohort_audit.json").write_text(json.dumps(facts,indent=2,ensure_ascii=False),encoding="utf8")
    print("Included",len(records),"paired at",dose,"of",len(paired),"names (" ,len(exclusions),"excluded).")

if __name__=="__main__":
    main()
