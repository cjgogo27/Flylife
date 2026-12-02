"""Second design round, pre-specified descriptor test comparing same-carbon-length tails."""
import csv
from pathlib import Path
from rdkit import Chem,DataStructs
from rdkit.Chem import Descriptors,rdFingerprintGenerator,rdMolDescriptors
def refine(path):
 out=path/"results"
 with (out/"chemical_structures.tsv").open() as f: ref={r["id"]:r for r in csv.DictReader(f,delimiter="\t")}
 parent=Chem.MolFromSmiles(ref["sirolimus"]["isomeric_smiles"])
 key=ref["everolimus"]["inchikey"]
 def attach(site,atoms):
  mol=Chem.RWMol(parent);prev=site
  for element in atoms:
   index=mol.AddAtom(Chem.Atom(element));mol.AddBond(prev,index,Chem.BondType.SINGLE);prev=index
  m=mol.GetMol();Chem.SanitizeMol(m);return m
 hits=[a.GetIdx() for a in parent.GetAtoms() if a.GetSymbol()=="O" and a.GetTotalNumHs()==1 and Chem.MolToInchiKey(attach(a.GetIdx(),"CCO"))==key]
 if len(hits)!=1: raise ValueError("Failed to map registered everolimus")
 gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048,includeChirality=True)
 v1=attach(hits[0],"CCCCO")
 assert Chem.MolToInchiKey(v1)==ref["C40-O-(CH2)4-OH"]["inchikey"]
 # Reduce v1's calculated lipophilicity at constant side-chain carbon count, accepting a bounded polarity rise.
 v2=attach(hits[0],"CCOCCO")
 fp=gen.GetFingerprint(parent)
 rows=[]
 for round_,name,m in [(1,"C40-O-(CH2)4-OH",v1),(2,"C40-O-CH2CH2-O-CH2CH2-OH",v2)]:
  rows.append(dict(round=round_,candidate=name,smiles=Chem.MolToSmiles(m),inchikey=Chem.MolToInchiKey(m),formula=rdMolDescriptors.CalcMolFormula(m),cLogP=Descriptors.MolLogP(m),TPSA=Descriptors.TPSA(m),similarity=DataStructs.TanimotoSimilarity(fp,gen.GetFingerprint(m))))
 baseline,candidate=rows
 passed=(candidate["cLogP"]<=baseline["cLogP"]-0.5 and candidate["TPSA"]<=baseline["TPSA"]+15 and candidate["similarity"]>=0.8)
 with (out/"refinement.tsv").open("w") as f:
  w=csv.DictWriter(f,fieldnames=rows[0].keys(),delimiter="\t");w.writeheader();w.writerows(rows)
 with Chem.SDWriter(str(out/"round2_candidate.sdf")) as w:
  v2.SetProp("_Name",candidate["candidate"]);v2.SetProp("Scope","unmeasured virtual structure; structural descriptors only");w.write(v2)
 assert len([m for m in Chem.SDMolSupplier(str(out/"round2_candidate.sdf")) if m])==1
 print([(r['candidate'],r['inchikey'],r['cLogP'],r['TPSA'],r['similarity']) for r in rows], "physicochemical proxy gate",passed)
if __name__=="__main__": refine(Path(__file__).resolve().parents[1])
