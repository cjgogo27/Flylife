"""Render registered and virtual structures from their verified stereochemical records."""
import csv
from pathlib import Path
from rdkit import Chem
from rdkit.Chem import Draw,rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D
r=Path(__file__).resolve().parents[1]/"results"
with (r/"chemical_structures.tsv").open() as f: tab={row["id"]:row for row in csv.DictReader(f,delimiter="\t")}
with (r/"refinement.tsv").open() as f: v2=list(csv.DictReader(f,delimiter="\t"))[-1]
smi=[tab[x]["isomeric_smiles"] for x in ["sirolimus","DL001","C40-O-(CH2)4-OH"]]+[v2["smiles"]]
legends=["Sirolimus | parent","DL001 | published analogue","Round 1 | four-carbon tail","Round 2 | PubChem CID 11520903"]
mols=[Chem.MolFromSmiles(s) for s in smi]
rdDepictor.SetPreferCoordGen(True)
for m in mols: rdDepictor.Compute2DCoords(m)
# Align the added side chains to the two-dimensional parent where the parent is a substructure.
for m in mols[2:]:
 try: rdDepictor.GenerateDepictionMatching2DStructure(m,mols[0])
 except ValueError: pass
highlights=[[],[]]+[[a.GetIdx() for a in m.GetAtoms() if a.GetIdx() not in set(m.GetSubstructMatch(mols[0]))] for m in mols[2:]]
assert [len(x) for x in highlights[2:]]==[5,6]
opts=rdMolDraw2D.MolDrawOptions();opts.legendFontSize=21;opts.padding=.06
pic=Draw.MolsToGridImage(mols,molsPerRow=2,subImgSize=(700,470),legends=legends,highlightAtomLists=highlights,drawOptions=opts)
pic.save(str(r/"compound_structures.png"));print(pic.size)
