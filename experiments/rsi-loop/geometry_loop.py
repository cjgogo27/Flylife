"""Adaptive, bounded conformer search for methyl-capped C40 stereo pairs."""
import argparse
import csv
import hashlib
import importlib.util
import itertools
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem, rdMolDescriptors


DISCOVERY = [112043, 125839, 138563]
VALIDATION = [401393, 418961, 429497, 438367, 447439]
FULL_SEEDS = [550841, 574229]
POOL = [(s, d) for s in (5, 6, 7) for d in range(1, s // 2 + 1)]
ANCHOR = (4, 1)
FACES = ["cis", "trans"]


def save_json(path, obj):
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def save_table(path, rows):
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, list(dict.fromkeys(key for r in rows for key in r)), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def key(spec):
    return f"ring{spec[0]}_1{1 + spec[1]}"


def tail(spec, face):
    size, offset = spec
    hydroxy = "[C@H](O)" if face == "trans" else "[C@@H](O)"
    return "O[C@H]5" + "C" * (offset - 1) + hydroxy + "C" * (size - offset - 1) + "5"


def full_pair(spec, template, parent):
    result = []
    for face in FACES:
        side = tail(spec, face)
        mol = Chem.MolFromSmiles(template.replace("OCCO", side))
        ids = mol.GetSubstructMatches(parent, useChirality=True, uniquify=False)
        if len(ids) != 1:
            raise ValueError("Missing or ambiguous stereochemical parent match")
        core = set(ids[0])
        crossing = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()
                    if (b.GetBeginAtomIdx() in core) != (b.GetEndAtomIdx() in core)]
        if len(crossing) != 1:
            raise ValueError("Unexpected number of new parent bonds")
        cut = Chem.RWMol(mol)
        cut.RemoveBond(*crossing[0])
        frags = Chem.GetMolFrags(cut, asMols=True)
        parent_key = Chem.MolToInchiKey(parent)
        if sum(Chem.MolToInchiKey(m) == parent_key for m in frags) != 1:
            raise ValueError("Cutting the C40 substituent failed to recover sirolimus")
        smi = Chem.MolToSmiles(mol, isomericSmiles=True)
        result.append(dict(candidate=key(spec), size=spec[0], offset=spec[1], face=face,
                           tail_SMILES=side, isomeric_SMILES=smi, InChIKey=Chem.MolToInchiKey(mol),
                           formula=rdMolDescriptors.CalcMolFormula(mol), recovered_parent=parent_key))
    if result[0]["InChIKey"] == result[1]["InChIKey"] or result[0]["InChIKey"][:14] != result[1]["InChIKey"][:14]:
        raise ValueError("Invalid matched stereo pair")
    return result


def evaluate_cap(spec, face, seed):
    fragment = Chem.AddHs(Chem.MolFromSmiles("C" + tail(spec, face)))
    options = AllChem.ETKDGv3()
    options.randomSeed = seed
    options.numThreads = 1
    options.pruneRmsThresh = 0.08
    confs = list(AllChem.EmbedMultipleConfs(fragment, numConfs=48, params=options))
    if not confs or not AllChem.MMFFHasAllMoleculeParams(fragment):
        return [], {"status": "embedding_or_parameter_failure"}
    opt = AllChem.MMFFOptimizeMoleculeConfs(fragment, numThreads=1, mmffVariant="MMFF94s", maxIters=1000)
    oxygen = [a.GetIdx() for a in fragment.GetAtoms() if a.GetAtomicNum() == 8]
    ring, = fragment.GetRingInfo().AtomRings()
    orders = []
    for o in oxygen:
        c, = [v.GetIdx() for v in fragment.GetAtomWithIdx(o).GetNeighbors() if v.GetIdx() in ring]
        h, = [v.GetIdx() for v in fragment.GetAtomWithIdx(c).GetNeighbors() if v.GetAtomicNum() == 1]
        i = ring.index(c)
        orders.append((ring[(i-1) % len(ring)], ring[(i+1) % len(ring)], o, h))
    rows = []
    for cid, (code, energy) in zip(confs, opt):
        xyz = fragment.GetConformer(cid).GetPositions()
        # Use an oriented tetrahedron at each center, valid also for puckered rings.
        signs = [np.dot(np.cross(xyz[a]-xyz[h], xyz[b]-xyz[h]), xyz[o]-xyz[h]) for a,b,o,h in orders]
        observed = "cis" if signs[0] * signs[1] > 0 else "trans"
        d = float(np.linalg.norm(xyz[oxygen[0]] - xyz[oxygen[1]]))
        rows.append(dict(candidate=key(spec), face=face, seed=seed, cid=cid, energy=float(energy),
                         distance_A=d, stereo=observed, mmff_status=code, retained=False))
    valid = [r for r in rows if r["mmff_status"] == 0 and r["stereo"] == face]
    if not valid or any(r["stereo"] != face for r in rows if r["mmff_status"] == 0):
        return rows, {"status":"missing_or_wrong_stereo", "embedded":len(confs)}
    best = min(r["energy"] for r in valid)
    used = []
    for r in sorted(valid, key=lambda q:q["energy"]):
        if r["energy"] > best + 5:
            continue
        # Atom-matched heavy-atom RMS after rigid alignment, preserving atom identities.
        xyz = fragment.GetConformer(r["cid"]).GetPositions()[:fragment.GetNumHeavyAtoms()].copy()
        xyz -= xyz.mean(axis=0)
        distinct = True
        for prev in used:
            u,_,vt = np.linalg.svd(xyz.T @ prev)
            u[:,-1] *= np.linalg.det(u @ vt)
            rms = np.sqrt(np.mean(np.sum((xyz @ (u @ vt) - prev)**2, axis=1)))
            if rms < 0.15:
                distinct = False
                break
        if distinct:
            used.append(xyz)
            r["retained"] = True
    good = [r["distance_A"] for r in rows if r["retained"]]
    return rows, dict(status="ok", attempted=48, embedded=len(confs), converged=len(valid),
                      unique_low_energy=len(good), median_A=float(np.median(good)))


def measure(spec, seeds, allconfs, strata, stage):
    gaps = []
    for seed in seeds:
        pair = {}
        for face in FACES:
            try:
                rr, ss = evaluate_cap(spec, face, seed)
            except (ValueError, RuntimeError) as e:
                rr, ss = [], {"status":"error", "detail":str(e)}
            allconfs.extend(dict(stage=stage, **r) for r in rr)
            strata.append(dict(stage=stage, candidate=key(spec), seed=seed, face=face, **ss))
            if ss["status"] == "ok":
                pair[face] = ss["median_A"]
        if len(pair) == 2:
            gaps.append(float(pair["trans"] - pair["cis"]))
    return dict(gaps_A=gaps, worst_gap_A=min(gaps) if len(gaps) == len(seeds) else None,
                status="ok" if len(gaps)==len(seeds) else "incomplete")


def proposal(history):
    admissible = [(s, h["worst_gap_A"]) for s,h in history.items() if h["status"]=="ok"]
    if not admissible:
        return None, []
    # Local surrogate and modest exploration reward, using completed outcomes only.
    # Penalize edits beyond one ring carbon while local feedback is still scarce.
    best = max(admissible, key=lambda x:x[1])[0]
    scored = []
    for s in POOL:
        if s in history:
            continue
        distances = np.array([abs(s[0]-p[0]) + 1.5*abs(s[1]-p[1]) for p,v in admissible])
        weights = 1 / distances**2
        expected = float(np.average([v for p,v in admissible], weights=weights))
        step = abs(s[0]-best[0]) + 0.8*abs(s[1]-best[1])
        score = expected + 0.045 * min(float(distances.min()), 2.) - 0.075*step
        scored.append((s, dict(candidate=key(s), expected_A=expected, nearest_distance=float(distances.min()),
                               distance_from_leader=step, acquisition=score)))
    scored.sort(key=lambda t:(-t[1]["acquisition"],t[0]))
    return (scored[0][0] if scored else None), [r for _,r in scored]


def load_full(design, structures):
    global fullmod
    path = design / "full-scaffold" / "full_geometry.py"
    module = importlib.util.spec_from_file_location("previous_full_geometry", path)
    fullmod = importlib.util.module_from_spec(module)
    module.loader.exec_module(fullmod)
    for row in structures:
        fullmod.panel[row["InChIKey"]] = row
    fullmod.config.update(cap_embed_attempts=32, max_cap_starts=3, torsion_degrees=[0,90,180,270],
                          window_kcal=5, sidechain_RMS_prune_A=0.2)


def full_job(job):
    tpl, face, seed, row = job
    fullmod.config["selection"][face] = row["InChIKey"]
    try:
        rows, summary, _, block, _ = fullmod.run((tpl,face,seed))
        return [dict(candidate=row["candidate"], **r) for r in rows], dict(candidate=row["candidate"],status="ok", **summary), block
    except (ValueError, RuntimeError, AssertionError) as e:
        return [], dict(candidate=row["candidate"],template=tpl,face=face,seed=seed,status="failed",detail=repr(e)), None


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--design-dir", type=Path, default=Path(__file__).resolve().parent.parent/"round3"/"design")
    p.add_argument("--output", type=Path, default=Path(__file__).resolve().parent/"geometry")
    p.add_argument("--workers",type=int,default=8)
    args = p.parse_args()
    d = args.design_dir.resolve()
    out = args.output.resolve()
    out.mkdir(parents=True,exist_ok=True)
    if any(out.iterdir()):
        p.error("use a fresh output directory to preserve earlier results")
    ref = lambda name: json.loads((d/"source"/(name+"_pubchem.json")).read_text())["PropertyTable"]["Properties"][0]
    parent_ref = ref("sirolimus")
    ever = ref("everolimus")
    t = ever["SMILES"]
    parent = Chem.MolFromSmiles(parent_ref["SMILES"])
    assert t.count("OCCO")==1 and Chem.MolToInchiKey(Chem.MolFromSmiles(t))==ever["InChIKey"]
    assert Chem.MolToInchiKey(Chem.MolFromSmiles(t.replace("OCCO","O")))==parent_ref["InChIKey"]
    resources = [d/"source"/(n+"_pubchem.json") for n in ("sirolimus","everolimus")]
    resources += [d/"full-scaffold"/"full_geometry.py", d/"full-scaffold"/"lock.json", d/"results"/"all_structures.tsv"]
    resources += [d/"full-scaffold"/"source"/(n+e) for n in ("1FAP","1FKB") for e in (".pdb",".sdf")]
    lock = dict(scope="independent capped-tail geometry search and fixed-core full-molecule sensitivity analysis",
                baseline=key(ANCHOR), candidate_pool=[key(s) for s in POOL], new_pair_budget=5,
                discovery_seeds=DISCOVERY,validation_seeds=VALIDATION,full_seeds=FULL_SEEDS,
                decision="freeze new design maximizing minimum discovery seed trans minus cis median oxygen distance",
                validation="require >=0.40 A absolute gap AND strictly larger gap than paired anchor for all validation seeds",
                full_confirmation="identical rule at both 1FAP/1FKB on both independent full seeds",
                full_config=dict(attempts=32,starts=3,rotations=[0,90,180,270],window_kcal=5,prune_A=0.2),
                code_sha256=digest(Path(__file__)),input_sha256={str(f.relative_to(d)):digest(f) for f in resources},
                rdkit_version=rdBase.rdkitVersion,numpy_version=np.__version__)
    save_json(out/"protocol.json",lock)
    known = set()
    for path, col in [(d/"results"/"all_structures.tsv","InChIKey"),
                      (d/"source"/"chemical_structures.tsv","inchikey"),(d/"source"/"refinement.tsv","inchikey")]:
        with path.open() as f:
            known.update(r[col] for r in csv.DictReader(f,delimiter="\t"))
    allrows, strata, structures, rounds, potential, history = [], [], [], [], [], {}
    baseline = full_pair(ANCHOR, t, parent)
    assert all(r["InChIKey"] in known for r in baseline)
    spec = ANCHOR
    for i in range(6):
        newpair = full_pair(spec, t, parent)
        if i and any(r["InChIKey"] in known for r in newpair):
            raise ValueError("Proposed structure duplicates a tested local reference")
        structures.extend(newpair)
        known.update(r["InChIKey"] for r in newpair)
        result = measure(spec, DISCOVERY, allrows, strata, "discovery")
        history[spec] = result
        rounds.append(dict(round=i, candidate=key(spec), **result))
        print(f"Round {i} {key(spec)}: {result}",flush=True)
        save_json(out/"rounds.json",rounds)
        if i == 5:
            break
        spec, options = proposal(history)
        potential.extend(dict(proposal_round=i+1, **r) for r in options)
        if spec is None:
            break
    save_table(out/"acquisition.tsv",potential)
    save_table(out/"structures.tsv",structures)
    with Chem.SDWriter(str(out/"structures.sdf")) as w:
        for row in structures:
            mol = Chem.MolFromSmiles(row["isomeric_SMILES"])
            mol.SetProp("_Name",row["candidate"]+"_"+row["face"])
            mol.SetProp("InChIKey",row["InChIKey"])
            w.write(mol)
    finalists = [s for s in history if s!=ANCHOR and history[s]["status"]=="ok"]
    if not finalists:
        save_json(out/"result.json", {"stop":"no new design completed the discovery panel"})
        save_table(out/"cap_strata.tsv",strata)
        save_table(out/"cap_conformers.tsv",allrows)
        return
    winner = max(finalists,key=lambda x:history[x]["worst_gap_A"])
    freeze = dict(candidate=key(winner), baseline=key(ANCHOR), seed_budget=lock["new_pair_budget"],
                  rounds_sha256=digest(out/"rounds.json"), protocol_sha256=digest(out/"protocol.json"))
    save_json(out/"frozen_candidate.json",freeze)
    groups = [ANCHOR,winner]
    held = {key(s):measure(s,VALIDATION,allrows,strata,"validation") for s in groups}
    save_table(out/"cap_strata.tsv",strata)
    save_table(out/"cap_conformers.tsv",allrows)
    save_json(out/"validation.json",held)
    cap_pass = all(r["status"]=="ok" for r in held.values()) and all(x>=0.40 and x>y for x,y in zip(
                     held[key(winner)]["gaps_A"],held[key(ANCHOR)]["gaps_A"]))
    byspec = [r for r in structures if r["candidate"] in {key(s) for s in groups}]
    jobs = [(tpl,r["face"],seed,r) for tpl,r,seed in itertools.product(["1FKB","1FAP"],byspec,FULL_SEEDS)]
    relax, fullstrata, by = [], [], {}
    with ProcessPoolExecutor(max_workers=max(1,min(len(jobs),args.workers)),
                             initializer=load_full,initargs=(d,byspec)) as workers, Chem.SDWriter(str(out/"full_best_poses.sdf")) as w:
        for trace,summary,block in workers.map(full_job,jobs):
            relax.extend(trace)
            fullstrata.append(summary)
            if block:
                m = Chem.MolFromMolBlock(block)
                label = "_".join(str(summary[k]) for k in ("candidate","template","face","seed"))
                m.SetProp("_Name",label)
                w.write(m)
                by[tuple(summary[k] for k in ("candidate","template","face","seed"))] = summary["median_dOO"]
            print("full",summary["candidate"],summary["template"],summary["face"],summary["seed"],summary["status"],flush=True)
    save_table(out/"full_relaxations.tsv",relax)
    save_table(out/"full_strata.tsv",fullstrata)
    comparisons = []
    for tpl,seed in itertools.product(["1FKB","1FAP"],FULL_SEEDS):
        gap = {}
        for s in groups:
            if all((key(s),tpl,f,seed) in by for f in FACES):
                gap[key(s)] = by[key(s),tpl,"trans",seed]-by[key(s),tpl,"cis",seed]
        base, win = gap.get(key(ANCHOR)),gap.get(key(winner))
        passed = base is not None and win is not None and win>=0.4 and win>base
        comparisons.append(dict(template=tpl,seed=seed,baseline_gap_A=base,challenger_gap_A=win,pass_gate=passed))
    save_table(out/"full_comparisons.tsv",comparisons)
    verdict = dict(stop="discovery budget consumed; prespecified independent checks complete",
                   frozen=key(winner), cap_validation_pass=bool(cap_pass),full_validation_pass=all(r["pass_gate"] for r in comparisons),
                   actual_new_pairs=len(finalists), n_full_attempted=sum(s.get("starts",0) for s in fullstrata),
                   n_full_converged=sum(s.get("n_ok",0) for s in fullstrata), full_failed_jobs=sum(s["status"]!="ok" for s in fullstrata),
                   evidence="geometry only; no assay labels, lifespan estimate, medical efficacy, or synthesis tested")
    save_json(out/"result.json",verdict)
    print(verdict,flush=True)


if __name__ == "__main__":
    main()

