"""Design a predeclared C40 matched stereoisomer panel and measure capped-tail geometry."""
from pathlib import Path
import csv, json, hashlib, sys
import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors, Draw
from rdkit.Chem import rdDepictor

root = Path(__file__).resolve().parent
source = root / "source"
stage = sys.argv[1] if len(sys.argv)>1 else "opposite"
if stage not in {"opposite","vicinal"}:
    raise ValueError("Specify opposite or vicinal")
lock_file = source / ("lock.json" if stage=="opposite" else "vicinal_lock.json")
result = root / "results" if stage=="opposite" else root / "results" / "vicinal"
result.mkdir(parents=True,exist_ok=True)
def dump_csv(filename, rows):
    with (result / filename).open("w", newline="") as output:
        w = csv.DictWriter(output, rows[0].keys(), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
def exact(m): return Chem.MolToInchiKey(m)
def canon(m): return Chem.MolToSmiles(m,isomericSmiles=True)
def getref(name):
    p = json.loads((source/(name+"_pubchem.json")).read_text())["PropertyTable"]["Properties"][0]
    mol = Chem.MolFromSmiles(p["SMILES"])
    assert exact(mol) == p["InChIKey"]
    return p,mol

rap,parent = getref("sirolimus")
ever,reference = getref("everolimus")
seed_smiles = ever["SMILES"]
assert seed_smiles.count("OCCO") == 1
def full(tail):
    return Chem.MolFromSmiles(seed_smiles.replace("OCCO",tail))
assert exact(full("O")) == rap["InChIKey"]
assert exact(full("OCCO")) == ever["InChIKey"]
with (source/"chemical_structures.tsv").open() as f:
    previous = {r["inchikey"]: r["id"] for r in csv.DictReader(f,delimiter="\t")}
with (source/"refinement.tsv").open() as f:
    previous.update({r["inchikey"]:r["candidate"] for r in csv.DictReader(f,delimiter="\t")})

specs=json.loads(lock_file.read_text())
ring_ids = {name for name, tail, kind in specs["panel"] if name.startswith("ring_")}
seeds=specs["seeds"]
chem_rows,confs,geom_rows = [],[],[]
mols=[]
names={}
for entry in specs["panel"]:
    name,tail,kind=entry
    mol=full(tail)
    assert mol.HasSubstructMatch(parent,useChirality=True)
    key=exact(mol)
    assert exact(Chem.MolFromSmiles(canon(mol))) == key
    mols.append(mol)
    if kind=="new_hypothesis": assert key not in previous
    chem_rows.append(dict(id=name,group=kind,previous_label=previous.get(key,""),tail_SMILES=tail,
        formula=rdMolDescriptors.CalcMolFormula(mol),exact_mass=round(Descriptors.ExactMolWt(mol),7),
        cLogP=round(Descriptors.MolLogP(mol),4),tPSA=round(Descriptors.TPSA(mol),3),
        HBD=rdMolDescriptors.CalcNumHBD(mol),HBA=rdMolDescriptors.CalcNumHBA(mol),
        InChIKey=key,connectivity_block=key[:14],isomeric_SMILES=canon(mol)))
    if name=="sirolimus":continue
    cap_mol=Chem.MolFromSmiles("C"+tail)
    oidx=[a.GetIdx() for a in cap_mol.GetAtoms() if a.GetSymbol()=="O"]
    assert len(oidx)==2 and [cap_mol.GetAtomWithIdx(x).GetDegree() for x in oidx]==[2,1]
    label_candidates=set()
    for seed in seeds:
        h=Chem.AddHs(cap_mol)
        params=AllChem.ETKDGv3()
        params.randomSeed=seed
        params.pruneRmsThresh=specs["rms_prune_A"]
        params.numThreads=1
        params.enforceChirality=True
        cids=list(AllChem.EmbedMultipleConfs(h,numConfs=specs["n_attempts"],params=params))
        assert cids and AllChem.MMFFHasAllMoleculeParams(h)
        mmff=AllChem.MMFFOptimizeMoleculeConfs(h,mmffVariant="MMFF94s",maxIters=1000,numThreads=1)
        converged=[(i,float(e)) for i,(status,e) in zip(cids,mmff) if status==0]
        assert converged
        emin=min(e for _,e in converged)
        ds=[]
        for i,e in converged:
            if e > emin + specs["relative_energy_window_kcal"] + 1e-9:continue
            xyz=h.GetConformer(i).GetPositions()
            d=float(np.linalg.norm(xyz[oidx[0]]-xyz[oidx[1]]))
            face=""
            if name in ring_ids:
                ring=list(h.GetRingInfo().AtomRings()[0])
                centers=xyz[ring]
                normal=np.linalg.svd(centers-centers.mean(axis=0))[2][-1]
                attached=[next(a.GetIdx() for a in h.GetAtomWithIdx(o).GetNeighbors() if a.GetIdx() in ring) for o in oidx]
                heights=[np.dot(xyz[o]-xyz[c],normal) for o,c in zip(oidx,attached)]
                assert min(abs(x) for x in heights)>0.20
                face="cis" if heights[0]*heights[1]>0 else "trans"
                label_candidates.add(face)
            ds.append(d)
            confs.append(dict(id=name,seed=seed,confid=i,energy_kcal_mol=e,relative_energy=e-emin,oxygen_distance_A=d,ring_face=face))
        geom_rows.append(dict(id=name,seed=seed,n_attempts=specs["n_attempts"],n_embedded=len(cids),
                              n_converged=len(converged),n_in_window=len(ds),minimum_A=min(ds),
                              median_A=float(np.median(ds)),maximum_A=max(ds)))
    if name in ring_ids:
        assert len(label_candidates)==1
        face=label_candidates.pop()
        names[name]="ring_"+face if stage=="opposite" else "vicinal_"+face+"_"+name.split("_")[1]
for row in chem_rows + geom_rows + confs:row["id"]=names.get(row["id"],row["id"])
ring_names=set(names.values())
expected={"ring_cis","ring_trans"} if stage=="opposite" else {"vicinal_"+face+"_"+center for face in ("cis","trans") for center in ("at","atat")}
assert ring_names==expected
byid={r["id"]:r for r in chem_rows}
assert len({r["InChIKey"] for r in chem_rows})==len(chem_rows)
quad=[byid[n] for n in ring_names | {"alkene_E","alkene_Z"}]
for attr in ("formula","exact_mass","HBD","HBA","tPSA"):assert len({r[attr] for r in quad})==1
assert len({byid[n]["connectivity_block"] for n in ring_names})==1
assert byid["alkene_E"]["connectivity_block"]==byid["alkene_Z"]["connectivity_block"]
assert byid[next(iter(ring_names))]["connectivity_block"] != byid["alkene_E"]["connectivity_block"]
assert byid["C3_linear"]["InChIKey"] in previous and byid["C4_linear"]["InChIKey"] in previous
dump_csv("structures.tsv",chem_rows)
dump_csv("conformers.tsv",confs)
dump_csv("seed_geometry.tsv",geom_rows)
distance={(r["id"],r["seed"]):r["median_A"] for r in geom_rows}
if stage=="opposite":
    gap=[distance[("ring_trans",s)]-distance[("ring_cis",s)] for s in seeds]
else:
    gap=[min(distance[(n,s)] for n in ring_names if "_trans_" in n)
         -max(distance[(n,s)] for n in ring_names if "_cis_" in n) for s in seeds]
verdict={"scope":"methyl-capped C40 side chain, solvent-free MMFF94s",
         "rdkit":rdBase.rdkitVersion, "delta_trans_minus_cis_seed_medians_A":gap,
         "all_positive_above_threshold":bool(min(gap)>=specs["gap_threshold_A"]),
         "spec_sha256":hashlib.sha256(lock_file.read_bytes()).hexdigest()}
(result/"geometry_check.json").write_text(json.dumps(verdict,indent=2)+"\n")
with Chem.SDWriter(str(result/"panel.sdf")) as writer:
    for r,m in zip(chem_rows,mols):
        rdDepictor.Compute2DCoords(m)
        m.SetProp("_Name",r["id"])
        for k in ("InChIKey","tail_SMILES","group","formula"): m.SetProp(k,str(r[k]))
        writer.write(m)
check=[exact(m) for m in Chem.SDMolSupplier(str(result/"panel.sdf"))]
assert check==[r["InChIKey"] for r in chem_rows]
# The cap methyl is replaced by the common C40 of sirolimus in every full candidate.
caps=[];labels=[]
for r in chem_rows:
    if r["id"]=="sirolimus":continue
    v=Chem.MolFromSmiles("C"+r["tail_SMILES"])
    v.GetAtomWithIdx(0).SetProp("atomNote","cap")
    rdDepictor.Compute2DCoords(v)
    caps.append(v);labels.append(r["id"])
pic=Draw.MolsToGridImage(caps,molsPerRow=3,subImgSize=(330,220),legends=labels)
pic.save(result/"sidechains.png")
print(verdict)
print([(r["id"],r["InChIKey"]) for r in chem_rows])
