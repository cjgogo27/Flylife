"""Independently place full rapalog stereopairs on two observed ligand crystal poses."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from math import cos, sin, pi
import csv, gzip, hashlib, itertools, json
import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem
from rdkit.Geometry import Point3D

root=Path(__file__).resolve().parent
src=root/"source";out=root/"results";out.mkdir(exist_ok=True)
config=json.loads((root/"lock.json").read_text())
with (root.parent/"results"/"all_structures.tsv").open() as f:
    panel={r["InChIKey"]:r for r in csv.DictReader(f,delimiter="\t")}
parent=Chem.MolFromSmiles(panel["QFJCIRLUMZQUOT-HPLJOQBZSA-N"]["isomeric_SMILES"])
def write(name,data):
    with (out/name).open("w",newline="") as f:
        w=csv.DictWriter(f,data[0].keys(),delimiter="\t");w.writeheader();w.writerows(data)
def coords(template):
    x=Chem.MolFromMolFile(str(src/(template+".sdf")),removeHs=True)
    assert x.GetNumAtoms()==65 and Chem.MolToInchiKey(x)==Chem.MolToInchiKey(parent)
    maps=x.GetSubstructMatches(parent,useChirality=True,uniquify=False)
    assert len(maps)==1
    xyz=x.GetConformer().GetPositions()[list(maps[0])]
    atoms=[s for s in (src/(template+".pdb")).read_text().splitlines()
           if s.startswith("HETATM") and s[17:20]=="RAP" and s[76:78].strip()!="H"]
    names=[]; ledger=[]
    for atom,coord in zip(parent.GetAtoms(),xyz):
        matches=[s for s in atoms if s[76:78].strip()==atom.GetSymbol() and np.linalg.norm(coord-np.array([float(s[i:i+8]) for i in (30,38,46)]))<0.001]
        assert len(matches)==1
        line=matches[0]; names.append(line[12:16].strip())
        ledger.append(dict(template=template,parent_idx=atom.GetIdx(),element=atom.GetSymbol(),PDB_atom=names[-1],PDB_chain=line[21],PDB_resnum=line[22:26].strip(),
                           x=coord[0],y=coord[1],z=coord[2],occupancy=float(line[54:60]),B_A2=float(line[60:66])))
    return xyz,names,ledger
def rotate(axis,angle):
    v=np.array([[0,-axis[2],axis[1]],[axis[2],0,-axis[0]],[-axis[1],axis[0],0]])
    return np.eye(3)+sin(angle)*v+(1-cos(angle))*v@v
def orient(v,t):
    a=v/np.linalg.norm(v); b=t/np.linalg.norm(t);cross=np.cross(a,b)
    length=np.linalg.norm(cross); angle=np.arctan2(length,np.dot(a,b))
    if length<1e-9:
        if np.dot(a,b)>0:return np.eye(3)
        cross=np.cross(a,np.eye(3)[np.argmin(np.abs(a))]);length=np.linalg.norm(cross)
    return rotate(cross/length,angle)
def identity_from_geometry(m):
    q=Chem.RemoveHs(m)
    Chem.RemoveStereochemistry(q)
    Chem.AssignStereochemistryFrom3D(q,confId=0,replaceExistingTags=True)
    return Chem.MolToInchiKey(q)
def run(job):
    tpl,face,seed=job
    key=config['selection'][face]
    chem=panel[key]
    mol=Chem.MolFromSmiles(chem["isomeric_SMILES"])
    cap=Chem.MolFromSmiles("C"+chem["tail_SMILES"])
    core=mol.GetSubstructMatches(parent,useChirality=True,uniquify=False)
    assert len(core)==1
    core=np.array(core[0]); extras=sorted(set(range(mol.GetNumAtoms()))-set(core))
    site=[i for i in core if any(v.GetIdx() in extras for v in mol.GetAtomWithIdx(int(i)).GetNeighbors())]
    assert len(site)==1
    site=int(site[0]);cid=next(v.GetIdx() for v in mol.GetAtomWithIdx(site).GetNeighbors() if v.GetIdx() in core)
    cp=[s for s in mol.GetSubstructMatches(cap,useChirality=True,uniquify=False) if s[0]==cid and s[1]==site]
    assert len(cp)==1 and set(cp[0][2:])==set(extras)
    cp=list(cp[0])
    oend=next(i for i in extras if mol.GetAtomWithIdx(i).GetAtomicNum()==8)
    source_xyz,names,_=coords(tpl)
    i_ether=list(core).index(site);i_carbon=list(core).index(cid)
    anchor=source_xyz[i_ether]; c40=source_xyz[i_carbon]
    axis=(c40-anchor)/np.linalg.norm(c40-anchor)
    c=Chem.AddHs(cap)
    para=AllChem.ETKDGv3();para.randomSeed=seed;para.numThreads=1;para.pruneRmsThresh=0.15
    cap_ids=list(AllChem.EmbedMultipleConfs(c,numConfs=config["cap_embed_attempts"],params=para))
    cap_energies=AllChem.MMFFOptimizeMoleculeConfs(c,numThreads=1,mmffVariant="MMFF94s",maxIters=1000)
    starts=[i for i,(status,e) in zip(cap_ids,cap_energies) if status==0][:config["max_cap_starts"]]
    assert starts
    rows=[];poses=[];audit=dict(template=tpl,face=face,seed=seed,site_atom=names[i_ether],site_C=names[i_carbon],site_idx=site,
                               terminal_O_idx=oend,full_key=key,n_core=len(core),n_extra=len(extras),n_cap_starts=len(starts))
    for k,angle in itertools.product(starts,config["torsion_degrees"]):
        r=dict(template=tpl,face=face,seed=seed,cap_conf=k,rotation=angle,status="",energy="",dOO="",core_drift_max_A="",geometry_key="",ether_x="",ether_y="",ether_z="",hydroxyl_x="",hydroxyl_y="",hydroxyl_z="",window=0,unique_minimum=0)
        rows.append(r)
        try:
            cap_xyz=c.GetConformer(k).GetPositions()[:cap.GetNumAtoms()]
            rot=rotate(axis,angle*pi/180)@orient(cap_xyz[0]-cap_xyz[1],axis)
            moved=(rot@(cap_xyz-cap_xyz[1]).T).T+anchor
            conf=Chem.Conformer(mol.GetNumAtoms());conf.Set3D(True)
            for i,xyz in zip(core,source_xyz):conf.SetAtomPosition(int(i),Point3D(*xyz))
            for i,xyz in zip(cp[2:],moved[2:]):conf.SetAtomPosition(i,Point3D(*xyz))
            whole=Chem.Mol(mol);whole.RemoveAllConformers();whole.AddConformer(conf)
            h=Chem.AddHs(whole,addCoords=True)
            if identity_from_geometry(h)!=key:
                r["status"]="bad_start_stereo";continue
            props=AllChem.MMFFGetMoleculeProperties(h,mmffVariant="MMFF94s")
            ff=AllChem.MMFFGetMoleculeForceField(h,props,nonBondedThresh=100)
            for i in core:ff.AddFixedPoint(int(i))
            ff.Initialize()
            done=ff.Minimize(maxIts=800,forceTol=1e-3,energyTol=1e-6)
            if done: done=ff.Minimize(maxIts=1200,forceTol=1e-3,energyTol=1e-6)
            xyz=h.GetConformer().GetPositions()
            r.update(energy=float(ff.CalcEnergy()),dOO=float(np.linalg.norm(xyz[site]-xyz[oend])),
                     core_drift_max_A=float(np.max(np.linalg.norm(xyz[core]-source_xyz,axis=1))),geometry_key=identity_from_geometry(h))
            for atom, label in [(site,"ether"), (oend,"hydroxyl")]:
                for dim,val in zip("xyz",xyz[atom]):
                    r[label+"_"+dim]=float(val)
            assert r["core_drift_max_A"] < 1e-6
            r["status"]="ok" if done==0 and r["geometry_key"]==key else "nonconverged" if done else "bad_final_stereo"
            if r["status"]=="ok":poses.append((r,xyz[extras],Chem.MolToMolBlock(Chem.RemoveHs(h))))
        except (RuntimeError,ValueError) as e:r["status"]="optimizer_error_"+type(e).__name__
    assert poses,(job,{r['status'] for r in rows})
    ranked=sorted(poses,key=lambda p:p[0]['energy'])
    best=ranked[0]; used=[]; window=[]
    for r,x,mb in ranked:
        if r["energy"]>best[0]["energy"]+config["window_kcal"]: break
        r["window"]=1; window.append(r)
        if all(np.sqrt(np.mean(np.sum((x-previous)**2,axis=1)))>=config["sidechain_RMS_prune_A"] for previous in used):
            used.append(x);r["unique_minimum"]=1
    ds=[r["dOO"] for r in rows if r["unique_minimum"]]
    summary=dict(template=tpl,face=face,seed=seed,starts=len(rows),n_ok=len(ranked),n_window=len(window),n_unique=len(ds),
                 min_dOO=min(ds),median_dOO=float(np.median(ds)),max_dOO=max(ds),
                 median_before_RMS=float(np.median([r["dOO"] for r in window])),lowest_E_dOO=best[0]["dOO"])
    return rows,summary,audit,best[2],[(r,block) for r,_,block in poses]
if __name__=="__main__":
    allrows=[];sums=[];audits=[]
    selected=[]
    write("crystal_atom_map.tsv",sum([coords(t)[2] for t in config["templates"]],[]))
    jobs=list(itertools.product(config["templates"],config["selection"],config["seeds"]))
    crystal_xyz=[coords(t)[0] for t in config["templates"]]
    a,b=[xyz-xyz.mean(axis=0) for xyz in crystal_xyz]
    u,_,vt=np.linalg.svd(a.T@b); flip=np.eye(3);flip[-1,-1]=np.linalg.det(u@vt)
    residuals=np.linalg.norm((a@u@flip@vt)-b,axis=1)
    write("template_overlap.tsv",[dict(template1=config["templates"][0],template2=config["templates"][1],
        heavy_atom_RMSD_A=float(np.sqrt(np.mean(residuals**2))),max_aligned_residual_A=float(np.max(residuals)))])
    with ProcessPoolExecutor(max_workers=6) as pool, gzip.open(out/"all_converged_full_poses.sdf.gz","wt") as stream:
        for rows,summary,audit,block,poses in pool.map(run,jobs):
            print(summary,flush=True);allrows.extend(rows);sums.append(summary);audits.append(audit)
            for row,mb in poses:
                m2=Chem.MolFromMolBlock(mb,removeHs=True)
                m2.SetProp("_Name","_".join(str(row[k]) for k in ("template","face","seed","cap_conf","rotation")))
                for key in ("energy","dOO","window","unique_minimum","geometry_key"):m2.SetProp(key,str(row[key]))
                stream.write(Chem.SDWriter.GetText(m2))
            m=Chem.MolFromMolBlock(block,removeHs=True);assert Chem.MolToInchiKey(m)==audit["full_key"]
            m.SetProp("_Name","_".join(str(summary[x]) for x in ("template","face","seed")));m.SetProp("O_O_A",str(summary["lowest_E_dOO"]));selected.append(m)
    write("relaxations.tsv",allrows);write("strata.tsv",sums);write("anchor_map.tsv",audits)
    with Chem.SDWriter(str(out/"lowest_energy_full_poses.sdf")) as wr:
        for m in selected:wr.write(m)
    by={(r["template"],r["face"],r["seed"]):r for r in sums}
    gaps=[]
    for t,s in itertools.product(config["templates"],config["seeds"]):
        a,b=by[t,"trans",s],by[t,"cis",s]
        g=dict(template=t,seed=s,cis_A=b["median_dOO"],trans_A=a["median_dOO"],trans_minus_cis_A=a["median_dOO"]-b["median_dOO"],
               before_dedup_gap_A=a["median_before_RMS"]-b["median_before_RMS"],lowest_energy_gap_A=a["lowest_E_dOO"]-b["lowest_E_dOO"])
        print(g,flush=True);gaps.append(g)
    write("comparisons.tsv",gaps)
    verdict=dict(rdkit_version=rdBase.rdkitVersion,rule_sha256=hashlib.sha256((root/"lock.json").read_bytes()).hexdigest(),
                 n_relaxations=len(allrows),n_ok=sum(r["status"]=="ok" for r in allrows),
                 n_pass=sum(r["trans_minus_cis_A"]>=config["gate_A"] for r in gaps),n_total=len(gaps),
                 all_pass=all(r["trans_minus_cis_A"]>=config["gate_A"] for r in gaps))
    (out/"verdict.json").write_text(json.dumps(verdict,indent=2)+"\n")
    print(verdict,flush=True)
