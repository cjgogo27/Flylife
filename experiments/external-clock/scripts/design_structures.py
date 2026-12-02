"""Enumerate C40 side-chain hypotheses. Report structures only, without inferring treatment effects."""
import csv,json
from pathlib import Path
from rdkit import Chem,rdBase,DataStructs
from rdkit.Chem import Descriptors,rdFingerprintGenerator,rdMolDescriptors
root=Path(__file__).resolve().parents[1]
fpgen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048,includeChirality=True)
def read(name):
 data=json.loads((root/"inputs"/f"{name}_pubchem.json").read_text())["PropertyTable"]["Properties"][0]
 m=Chem.MolFromSmiles(data["SMILES"])
 assert Chem.MolToInchiKey(m)==data["InChIKey"]
 return m,data["CID"]
def append_ether(m,site,length):
 mol=Chem.RWMol(m); prev=site
 for symbol in ["C"]*length+["O"]:
  idx=mol.AddAtom(Chem.Atom(symbol))
  mol.AddBond(prev,idx,Chem.BondType.SINGLE);prev=idx
 out=mol.GetMol();Chem.SanitizeMol(out);return out
original,cid=read("sirolimus");ever,_=read("everolimus")
match=[a.GetIdx() for a in original.GetAtoms() if a.GetSymbol()=="O" and a.GetTotalNumHs()==1 and
 Chem.MolToInchiKey(append_ether(original,a.GetIdx(),2))==Chem.MolToInchiKey(ever)]
if len(match)!=1: raise ValueError("Ambiguous substitution site")
fp0=fpgen.GetFingerprint(original)
def entry(name,m,cid,role):
 return dict(id=name,cid=cid,role=role,formula=rdMolDescriptors.CalcMolFormula(m),
  isomeric_smiles=Chem.MolToSmiles(m),inchikey=Chem.MolToInchiKey(m),mol_weight=round(Descriptors.MolWt(m),3),
  calculated_logp=round(Descriptors.MolLogP(m),3),polar_surface_A2=round(Descriptors.TPSA(m),2),
  similarity_to_parent=round(DataStructs.TanimotoSimilarity(fp0,fpgen.GetFingerprint(m)),4))
rows=[entry(n,*read(n),"registered reference") for n in ["sirolimus","everolimus","temsirolimus","DL001","zotarolimus","metformin"]]
# Bracket the two-carbon ether by one-carbon increments on its longer side.
# Select length 3 first (smallest extension), 4 as a series comparator.
for n in [3,4]:
 m=append_ether(original,match[0],n);r=entry(f"C40-O-(CH2){n}-OH",m,"","unmeasured structural hypothesis")
 assert r["inchikey"] not in [i["inchikey"] for i in rows]
 rows.append(r)
with (root/"results"/"chemical_structures.tsv").open("w") as f:
 w=csv.DictWriter(f,rows[0],delimiter="\t");w.writeheader();w.writerows(rows)
with Chem.SDWriter(str(root/"results"/"virtual_candidates.sdf")) as w:
 for r in rows[-2:]:
  m=Chem.MolFromSmiles(r["isomeric_smiles"]); m.SetProp("_Name",r["id"])
  m.SetProp("Evidence","virtual proposal only; activity and lifespan unknown");w.write(m)
assert len([m for m in Chem.SDMolSupplier(str(root/"results"/"virtual_candidates.sdf")) if m])==2
print(rdBase.rdkitVersion,"reference-site match",match)
for r in rows: print(r["id"],r["inchikey"],r["formula"],r["similarity_to_parent"])
