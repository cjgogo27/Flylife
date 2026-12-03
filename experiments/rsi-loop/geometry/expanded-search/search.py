"""C40 spacer search with a fixed finite action space and a budgeted GP-UCB policy."""
import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
import itertools
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
REF = ROOT / "geometry_reference"
sys.path.insert(0, str(ROOT))
import geometry_loop as g
import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem, rdMolDescriptors


def read(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def check(ok, message):
    if not ok:
        raise ValueError(message)


def label(spec):
    n, d, p, q = spec
    return f"r{n}_1{d+1}_p{p}_d{q}"


def tail(spec, face):
    n, d, p, q = spec
    branch = ("C" if q else "") + "O"
    tag = "[C@H]" if face == "trans" else "[C@@H]"
    return "O" + "C"*p + "[C@H]5" + "C"*(d-1) + tag + "(" + branch + ")" + "C"*(n-d-1) + "5"


def structures(spec, source, parent):
    rows = []
    for face in g.FACES:
        fragment = tail(spec, face)
        mol = Chem.MolFromSmiles(source.replace("OCCO", fragment))
        key = Chem.MolToInchiKey(mol)
        core, = mol.GetSubstructMatches(parent,useChirality=True,uniquify=False)
        extras = set(range(mol.GetNumAtoms())) - set(core)
        link, = [(a,b) for a in core for b in extras if mol.GetBondBetweenAtoms(a,b)]
        site, attach = link
        end, = [b for b in extras if mol.GetAtomWithIdx(b).GetAtomicNum()==8]
        check(mol.GetAtomWithIdx(site).GetSymbol()=="O" and mol.GetAtomWithIdx(site).GetDegree()==2,"Bad ether")
        check(mol.GetAtomWithIdx(end).GetTotalNumHs()==1 and mol.GetAtomWithIdx(end).GetDegree()==1,"Bad hydroxyl")
        cap = Chem.MolFromSmiles("C"+fragment)
        cap_map, = [m for m in mol.GetSubstructMatches(cap,useChirality=True,uniquify=False)
                    if m[0] in core and m[1]==site and set(m[2:])==extras]
        terminal, = [a.GetIdx() for a in cap.GetAtoms() if a.GetSymbol()=="O" and a.GetDegree()==1]
        check(cap_map[terminal]==end,"Wrong full O vs fragment O")
        cut=Chem.RWMol(mol)
        cut.RemoveBond(site,attach)
        parent_hash=Chem.MolToInchiKey(parent)
        check(sum(Chem.MolToInchiKey(m)==parent_hash for m in Chem.GetMolFrags(cut,asMols=True))==1,"Parent mismatch")
        rows.append(dict(candidate=label(spec),face=face,tail_SMILES=fragment,isomeric_SMILES=Chem.MolToSmiles(mol),
                         InChIKey=key,formula=rdMolDescriptors.CalcMolFormula(mol),parent=parent_hash,
                         cap_ether_idx=1,cap_hydroxyl_idx=terminal))
    check(rows[0]["InChIKey"] != rows[1]["InChIKey"] and rows[0]["InChIKey"][:14]==rows[1]["InChIKey"][:14],
          "Invalid cis/trans pair")
    return rows


def cap_job(job):
    spec,face,seed=job
    molecule=Chem.AddHs(Chem.MolFromSmiles("C"+tail(spec,face)))
    oxygens=[a.GetIdx() for a in molecule.GetAtoms() if a.GetSymbol()=="O"]
    ether,=[i for i in oxygens if sum(a.GetAtomicNum()>1 for a in molecule.GetAtomWithIdx(i).GetNeighbors())==2]
    end,=set(oxygens)-{ether}
    ring,=molecule.GetRingInfo().AtomRings()
    orders=[]
    for o,spacer in [(ether,spec[2]),(end,spec[3])]:
        path=min((Chem.GetShortestPath(molecule,o,j) for j in ring),key=len)
        check(len(path)==2+spacer,"Incorrect oxygen to ring distance")
        center=path[-1]
        hydrogen,=[n.GetIdx() for n in molecule.GetAtomWithIdx(center).GetNeighbors() if n.GetAtomicNum()==1]
        i=ring.index(center)
        orders.append((ring[(i-1)%len(ring)],ring[(i+1)%len(ring)],path[-2],hydrogen))
    options=AllChem.ETKDGv3()
    options.randomSeed=seed
    options.numThreads=1
    options.pruneRmsThresh=0.08
    ids=AllChem.EmbedMultipleConfs(molecule,numConfs=48,params=options)
    optimized=AllChem.MMFFOptimizeMoleculeConfs(molecule,numThreads=1,mmffVariant="MMFF94s",maxIters=1000)
    meta=dict(candidate=label(spec),face=face,seed=seed,ether_idx=ether,hydroxyl_idx=end)
    rows=[]
    positions={}
    for cid,(code,energy) in zip(ids,optimized):
        xyz=molecule.GetConformer(cid).GetPositions()
        chirality=[np.dot(np.cross(xyz[a]-xyz[h],xyz[b]-xyz[h]),xyz[c]-xyz[h]) for a,b,c,h in orders]
        observed="cis" if np.prod(chirality)>0 else "trans"
        check(code!=0 or observed==face,"3D configuration differs from selected ring face")
        rows.append(dict(**meta,cid=cid,status=code,energy=float(energy),face3d=observed,
                         distance=float(np.linalg.norm(xyz[ether]-xyz[end])),retained=False))
        pos=xyz[:molecule.GetNumHeavyAtoms()]
        positions[cid]=pos-pos.mean(axis=0)
    ok=sorted((r for r in rows if r["status"]==0),key=lambda r:r["energy"])
    selected=[]
    if ok:
        for r in ok:
            if r["energy"]>ok[0]["energy"]+5:
                break
            pos=positions[r["cid"]]
            for prev in selected:
                u,_,vt=np.linalg.svd(pos.T@prev)
                u[:,-1]*=np.linalg.det(u@vt)
                if np.sqrt(np.mean(np.sum((pos@(u@vt)-prev)**2,axis=1)))<0.15:
                    break
            else:
                selected.append(pos)
                r["retained"]=True
    ds=[r["distance"] for r in rows if r["retained"]]
    return rows,dict(**meta,embedded=len(rows),converged=len(ok),kept=len(ds),median=float(np.median(ds)) if ds else None)


def measure(pool,spec,seeds,stage,conformers,strata):
    jobs=[(spec,face,seed) for seed in seeds for face in g.FACES]
    by={}
    for rows,summary in pool.map(cap_job,jobs):
        for row in rows:
            row["stage"]=stage
        conformers.extend(rows)
        strata.append(dict(stage=stage,**summary))
        by[summary["seed"],summary["face"]]=summary["median"]
    gaps=[]
    for s in seeds:
        a,b=by[s,"trans"],by[s,"cis"]
        gaps.append(a-b if a is not None and b is not None else None)
    return gaps


def kernel(a,b):
    dims=np.array([2,1,1,1])
    delta=(np.asarray(a)[:,None,:]-np.asarray(b)[None,:,:])/dims
    return np.exp(-0.5*np.sum(delta**2,axis=2))


def propose(tested,rewards,remaining):
    observed=np.asarray(rewards)
    scale=max(0.15,float(observed.std()))
    gram=kernel(tested,tested)+0.12*np.eye(len(tested))
    cross=kernel(remaining,tested)
    mean=cross@np.linalg.solve(gram,(observed-observed.mean())/scale)
    var=np.maximum(0,1-np.sum(cross*np.linalg.solve(gram,cross.T).T,axis=1))
    score=mean+np.sqrt(var)
    records=[dict(candidate=label(r),predicted=float(observed.mean()+scale*m),uncertainty=float(scale*np.sqrt(v)),
                  ucb=float(z)) for r,m,v,z in zip(remaining,mean,var,score)]
    return remaining[int(np.argmax(score))],records


def full_job(job):
    template,face,seed,row=job
    g.fullmod.config["selection"][face]=row["InChIKey"]
    trace,summary,indices,block,_=g.fullmod.run((template,face,seed))
    pose=Chem.MolFromMolBlock(block)
    site,end=indices["site_idx"],indices["terminal_O_idx"]
    check(indices["full_key"]==Chem.MolToInchiKey(pose),"Mismatched full pose")
    check(indices["n_core"]==65 and pose.GetAtomWithIdx(site).GetDegree()==2 and
          pose.GetAtomWithIdx(site).GetAtomicNum()==8 and pose.GetAtomWithIdx(end).GetAtomicNum()==8 and
          pose.GetAtomWithIdx(end).GetTotalNumHs()==1,"Full oxygen identity mismatch")
    pos=pose.GetConformer().GetPositions()
    check(abs(np.linalg.norm(pos[site]-pos[end])-summary["lowest_E_dOO"])<0.00025,"Stored oxygen distance mismatch")
    for r in trace:
        if r["status"]=="ok":
            xa=np.array([r[f"ether_{a}"] for a in "xyz"])
            xb=np.array([r[f"hydroxyl_{a}"] for a in "xyz"])
            check(abs(np.linalg.norm(xa-xb)-r["dOO"])<1e-9,"Full trace O distance mismatch")
    return [dict(candidate=row["candidate"],**r) for r in trace],dict(candidate=row["candidate"],**summary),dict(candidate=row["candidate"],**indices),block


def main(out,workers):
    cfg=read(HERE/"protocol.json")
    anchor=tuple(cfg["anchor"])
    space=sorted(tuple(a+b) for a in cfg["ring_and_offset"] for b in cfg["methylene_edits"])
    starts=[tuple(s) for s in cfg["initial"]]
    seeds=cfg["seed_panels"]
    old_protocol=read(ROOT/"geometry"/"protocol.json")
    prior_seeds=sum((old_protocol[k] for k in ["discovery_seeds","validation_seeds","full_seeds"]),[])
    old2=read(ROOT/"geometry"/"extension"/"preregistered.json")
    prior_seeds+=sum((old2[k] for k in ["discovery","validation","full"]),[])
    new_seeds=sum(seeds.values(),[])
    check(not set(prior_seeds).intersection(new_seeds) and len(set(new_seeds))==len(new_seeds),"Repeated seeds")
    out.mkdir(parents=True,exist_ok=False)
    g.save_json(out/"run_lock.json",dict(protocol_sha256=g.digest(HERE/"protocol.json"),code_sha256=g.digest(Path(__file__)),
        shared_code_sha256=g.digest(ROOT/"geometry_loop.py"),full_engine_sha256=g.digest(REF/"full-scaffold"/"full_geometry.py"),
        template_sha256={p.name:g.digest(p) for p in sorted((REF/"full-scaffold"/"source").glob("*")) if p.is_file()},
        rdkit=rdBase.rdkitVersion,numpy=np.__version__,candidate_names=list(map(label,space)),budget=cfg["acquisition_budget"]))
    source=lambda n:read(REF/"source"/(n+"_pubchem.json"))["PropertyTable"]["Properties"][0]
    parent=Chem.MolFromSmiles(source("sirolimus")["SMILES"])
    ever=source("everolimus")["SMILES"]
    check(ever.count("OCCO")==1 and Chem.MolToInchiKey(Chem.MolFromSmiles(ever.replace("OCCO","O")))==Chem.MolToInchiKey(parent),"Bad template")
    records=[r for spec in [anchor,*space] for r in structures(spec,ever,parent)]
    prior=set()
    for file,field in [(ROOT/"geometry"/"structures.tsv","InChIKey"),(ROOT/"geometry"/"extension"/"results"/"structures.tsv","InChIKey"),
                       (REF/"results"/"all_structures.tsv","InChIKey"),(REF/"source"/"chemical_structures.tsv","inchikey"),(REF/"source"/"refinement.tsv","inchikey")]:
        prior.update(row[field] for row in table(file))
    check(all((r["InChIKey"] in prior)==(r["candidate"]==label(anchor)) for r in records),"Registry collision")
    check(len({r["InChIKey"] for r in records})==len(records),"Duplicate structure")
    g.save_table(out/"structures.tsv",records)
    with Chem.SDWriter(str(out/"structures.sdf")) as sdf:
        for r in records:
            mol=Chem.MolFromSmiles(r["isomeric_SMILES"])
            mol.SetProp("_Name",r["candidate"]+"_"+r["face"])
            for k in ("candidate","face","InChIKey","tail_SMILES"):
                mol.SetProp(k,r[k])
            sdf.write(mol)
    check([Chem.MolToInchiKey(m) for m in Chem.SDMolSupplier(str(out/"structures.sdf"))]==
          [r["InChIKey"] for r in records],"Failed SDF roundtrip")
    confs,strata,history,rewards=[],[],[],{}
    budget=cfg["acquisition_budget"]
    with ProcessPoolExecutor(workers) as pool:
        for i in range(budget):
            remain=[s for s in space if s not in rewards]
            proposal,options=(starts[i],[]) if i<len(starts) else propose(list(rewards),list(rewards.values()),remain)
            ticket=dict(round=i+1,seen=list(map(label,rewards)),selected=label(proposal),options=options)
            g.save_json(out/f"plan_{i+1:02d}.json",ticket)
            gaps=measure(pool,proposal,seeds["discovery"],"adaptive",confs,strata)
            check(None not in gaps,"Incomplete discovery; stopping before promotion")
            rewards[proposal]=min(gaps)
            history.append(dict(round=i+1,selected=label(proposal),gaps=gaps,reward=min(gaps)))
            g.save_json(out/"acquisitions.json",history)
        winner=min(rewards,key=lambda s:(-rewards[s],s))
        g.save_json(out/"freeze.json",dict(candidate=label(winner),observed=budget,score=rewards[winner],ledger=g.digest(out/"acquisitions.json")))
        held={label(s):measure(pool,s,seeds["validation"],"sealed_validation",confs,strata) for s in [anchor,winner]}
    g.save_json(out/"held.json",held)
    finalists=[r for r in records if r["candidate"] in (label(anchor),label(winner))]
    jobs=[(t,r["face"],s,r) for t,r,s in itertools.product(cfg["full"]["templates"],finalists,seeds["full"])]
    traces,summaries,audits,medians=[],[],[],{}
    with ProcessPoolExecutor(workers,initializer=g.load_full,initargs=(REF,finalists)) as pool, Chem.SDWriter(str(out/"full_poses.sdf")) as writer:
        for trace,ss,au,block in pool.map(full_job,jobs):
            traces.extend(trace);summaries.append(ss);audits.append(au)
            key=tuple(ss[k] for k in ("candidate","template","face","seed"))
            medians[key]=ss["median_dOO"]
            mol=Chem.MolFromMolBlock(block)
            mol.SetProp("_Name","_".join(map(str,key)))
            writer.write(mol)
    g.save_table(out/"full_trace.tsv",traces)
    g.save_table(out/"full_strata.tsv",summaries)
    g.save_table(out/"full_atom_map.tsv",audits)
    full=[]
    for t,s in itertools.product(cfg["full"]["templates"],seeds["full"]):
        def gap(spec):
            return medians[label(spec),t,"trans",s]-medians[label(spec),t,"cis",s]
        a,b=gap(anchor),gap(winner)
        full.append(dict(template=t,seed=s,anchor_gap_A=a,challenger_gap_A=b,passed=bool(b>=0.4 and b>a)))
    g.save_table(out/"full_comparisons.tsv",full)
    cap_wins=sum(b is not None and a is not None and b>=0.4 and b>a for a,b in zip(held[label(anchor)],held[label(winner)]))
    full_wins=sum(r["passed"] for r in full)
    decision=dict(challenger=label(winner),anchor=label(anchor),cap_passes=cap_wins,cap_required=len(seeds["validation"]),
                  full_passes=full_wins,full_required=len(full),promoted=bool(cap_wins==5 and full_wins==4),
                  full_attempted=len(traces),full_ok=sum(r["status"]=="ok" for r in traces))
    g.save_json(out/"decision.json",decision)
    all_rewards=dict(rewards)
    with ProcessPoolExecutor(workers) as pool:
        for s in space:
            if s not in all_rewards:
                gaps=measure(pool,s,seeds["discovery"],"after_decision",confs,strata)
                check(None not in gaps,"Incomplete post-decision oracle")
                all_rewards[s]=min(gaps)
    g.save_table(out/"fragment_strata.tsv",strata)
    g.save_table(out/"fragment_trace.tsv",confs)
    g.save_table(out/"full_pool_rewards.tsv",[dict(candidate=label(s),worst_gap_A=all_rewards[s],seen_before_validation=s in rewards) for s in space])
    summary={}
    for name,subsets in [("unconditional",itertools.combinations(space,budget)),
                         ("same_initial",([*starts,*z] for z in itertools.combinations([s for s in space if s not in starts],budget-len(starts))))]:
        ref=np.array([[np.mean([all_rewards[s] for s in z]),max(all_rewards[s] for s in z)] for z in subsets])
        actual=np.array([np.mean(list(rewards.values())),max(rewards.values())])
        summary[name]=dict(subsets=len(ref),ucb_mean=float(actual[0]),ucb_best=float(actual[1]),expected_random_mean=float(ref[:,0].mean()),
                           expected_random_best=float(ref[:,1].mean()),fraction_random_matching_or_beating= (ref>=actual-1e-10).mean(axis=0).tolist())
    g.save_json(out/"random_reference.json",summary)
    print(json.dumps(dict(decision=decision,rank_reference=summary,full_pool_best=label(max(all_rewards,key=all_rewards.get)))))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=HERE/"results")
    parser.add_argument("--workers",type=int,default=6)
    args=parser.parse_args()
    main(args.out,args.workers)

