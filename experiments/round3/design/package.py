"""Write a unified manifest and SDF and draw the modified position and capped probes."""
import csv
from pathlib import Path
from rdkit import Chem
from rdkit.Chem import Draw,rdDepictor
from PIL import Image,ImageDraw,ImageFont
import numpy as np
out=Path(__file__).resolve().parent/"results"
def rows(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter="\t"))
def table(name, data):
    with (out/name).open("w",newline="") as f:
        w=csv.DictWriter(f,data[0].keys(),delimiter="\t");w.writeheader();w.writerows(data)
allrows, geo = {},{}
for sub in (out,out/"vicinal"):
    for r in rows(sub/"structures.tsv"):
        allrows[r["id"]]=r
    for r in rows(sub/"seed_geometry.tsv"):
        geo[r["id"],r["seed"]]=r
parent=Chem.MolFromSmiles(allrows["sirolimus"]["isomeric_SMILES"])
mols={}
for n,r in allrows.items():
    m=Chem.MolFromSmiles(r["isomeric_SMILES"])
    match=m.GetSubstructMatch(parent,useChirality=True)
    assert len(match)==parent.GetNumAtoms()
    new_atoms=set(range(m.GetNumAtoms()))-set(match)
    a_c40=next((a.GetIdx() for a in m.GetAtoms() if a.GetIdx() in match and any(v.GetIdx() in new_atoms for v in a.GetNeighbors())),None)
    if new_atoms:
        assert m.GetAtomWithIdx(a_c40).GetAtomicNum()==8
    stereocenters=dict(Chem.FindMolChiralCenters(m,useLegacyImplementation=False,includeUnassigned=True))
    if n.startswith("vicinal"):
        ether_ring_atom=next(v.GetIdx() for v in m.GetAtomWithIdx(a_c40).GetNeighbors() if v.GetIdx() in new_atoms)
        hydroxy_O=next(i for i in new_atoms if m.GetAtomWithIdx(i).GetAtomicNum()==8)
        alcohol_ring_atom=m.GetAtomWithIdx(hydroxy_O).GetNeighbors()[0].GetIdx()
        r['CIP_ring_attachment']=stereocenters[ether_ring_atom]
        r['CIP_ring_hydroxyl']=stereocenters[alcohol_ring_atom]
    else:
        r['CIP_ring_attachment']=r['CIP_ring_hydroxyl']=""
    m.SetProp("_Name",n)
    for k,v in r.items():m.SetProp(k,str(v))
    rdDepictor.Compute2DCoords(m)
    mols[n]=(m,a_c40,new_atoms)
table("all_structures.tsv",list(allrows.values()))
with Chem.SDWriter(str(out/"all_structures.sdf")) as w:
    for m,_,_ in mols.values():w.write(m)
restored=[Chem.MolToInchiKey(m) for m in Chem.SDMolSupplier(str(out/"all_structures.sdf"))]
assert restored==[r["InChIKey"] for r in allrows.values()]
summary=[]
for n in allrows:
    seeds=[r for (k,s),r in geo.items() if k==n]
    if not seeds:continue
    summary.append(dict(id=n,seed_median_min_A=min(float(r['median_A']) for r in seeds),
       seed_median_max_A=max(float(r['median_A']) for r in seeds),
       all_conformers_min_A=min(float(r['minimum_A']) for r in seeds),
       all_conformers_max_A=max(float(r['maximum_A']) for r in seeds)))
table("geometry_summary.tsv",summary)
pic=Image.new("RGB",(1420,1130),"white");d=ImageDraw.Draw(pic)
def font(sz):
    try:return ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",sz)
    except OSError:return ImageFont.load_default()
def text(x,y,s,size=22):d.text((x,y),s,fill=(33,42,52),font=font(size))
text(26,18,"Rapamycin C40 ether  |  matched structural probes",30)
text(26,65,"Hydroxyethyl side chain and its attachment oxygen in registered everolimus",21)
m,site,extra=mols['everolimus']
full=Draw.MolToImage(m,size=(1150,405),highlightAtoms=sorted(extra|{site}),highlightColor=(0.70,0.87,0.80))
pic.paste(full,(130,101))
text(26,510,"Methyl-capped side chains used in the geometry calculation",23)
names=["ring_cis","ring_trans","alkene_E","alkene_Z","vicinal_cis_at","vicinal_trans_at","vicinal_cis_atat","vicinal_trans_atat"]
for i,n in enumerate(names):
    r=allrows[n];w=345;h=215
    sm=Chem.MolFromSmiles("C"+r["tail_SMILES"])
    sm.GetAtomWithIdx(0).SetProp("atomNote","cap")
    locx=18+(i%4)*350;locy=554+(i//4)*262
    pic.paste(Draw.MolToImage(sm,size=(w,h)),(locx,locy))
    if n.startswith('vicinal'):
        label="1,2 "+("trans" if "trans" in n else "cis")+"  ("+r['CIP_ring_attachment']+","+r['CIP_ring_hydroxyl']+")"
    elif n.startswith('ring'):label="1,3 "+n.split("_")[1]
    else:label="Open alkene "+n.split("_")[1]
    text(locx+26,locy+h,label,22)
text(26,1080,"1,2 configurations refer to complete molecules (attachment carbon first, hydroxyl-bearing carbon second).",17)
pic.save(out/"C40_stereopairs.png")
for r in summary:print(r['id'],round(r['seed_median_min_A'],3),round(r['seed_median_max_A'],3))
