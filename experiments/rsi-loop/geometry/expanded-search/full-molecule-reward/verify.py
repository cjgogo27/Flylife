"""Audit stored atom roles, pose coordinates, per-seed statistics and release decision."""
from collections import defaultdict
from pathlib import Path
from itertools import combinations
import argparse
import json
import math
from statistics import median
from rdkit import Chem
import intact


def close(a,b,tol=1e-8):
    assert abs(float(a)-float(b))<tol,(a,b)


def verify(compared=None):
    here=intact.HERE
    out=here/"results"
    table=intact.search.table
    read=intact.search.read
    keys={r["candidate"]+"_"+r["face"]:r["InChIKey"] for r in table(intact.PREV/"results"/"structures.tsv")}
    gap={}
    counts={}
    for stage in ["discovery","validation"]:
        atommap=table(out/(stage+"_atom_map.tsv"))
        roles={(r["candidate"],r["template"],r["seed"],r["face"]):r for r in atommap}
        for r in atommap:
            assert r["site_atom"]=="O13" and r["site_C"]=="C40" and r["n_core"]=="65"
            assert keys[r["candidate"]+"_"+r["face"]]==r["full_key"]
        mins=defaultdict(list)
        by={}
        logs=table(out/(stage+"_trace.tsv"))
        for r in logs:
            if r["status"]!="ok":
                continue
            k=tuple(r[x] for x in ("candidate","template","seed","face"))
            dist=math.sqrt(sum((float(r["ether_"+x])-float(r["hydroxyl_"+x]))**2 for x in "xyz"))
            assert r["geometry_key"]==roles[k]["full_key"]
            close(dist,r["dOO"])
            if r["unique_minimum"]=="1":
                mins[k].append(dist)
        for k,x in mins.items():
            by[k]=median(x)
        for r in table(out/(stage+"_gaps.tsv")):
            k=tuple(r[x] for x in ("candidate","template","seed"))
            close(r["gap"],by[k+("trans",)]-by[k+("cis",)])
            gap[k]=float(r["gap"])
        poses=list(Chem.SDMolSupplier(str(out/(stage+"_poses.sdf"))))
        for m in poses:
            assert Chem.MolToInchiKey(m)==m.GetProp("InChIKey")
        counts[stage]=dict(rows=len(logs),identities_checked=len(roles),poses=len(poses))
    cfg=read(here/"protocol.json")
    discovery=cfg["discovery"]
    s=str(discovery["seeds"][0])
    t=discovery["template"]
    base=discovery["anchor"]
    ranking=sorted((k[0] for k in gap if k[0]!=base and k[1:]==(t,s)),key=lambda name:(-gap[name,t,s],name))
    assert ranking==[r["candidate"] for r in table(out/"rankings.tsv")]
    frag={r["candidate"]:float(r["worst_gap_A"]) for r in table(intact.PREV/"results"/"full_pool_rewards.tsv")}
    fragments=sorted(frag,key=lambda name:(-frag[name],name))
    old_set={r["selected"] for r in read(intact.PREV/"results"/"acquisitions.json")}
    result=read(out/"rank_comparison.json")
    assert set(ranking)==set(frag) and len(set(frag.values()))==len(ranking) and len(set(gap[name,t,s] for name in ranking))==len(ranking)
    # Exact no-tie rank correlation with a formula independent of scipy.
    rho=1-6*sum((i-fragments.index(name))**2 for i,name in enumerate(ranking))/(len(ranking)*(len(ranking)**2-1))
    close(rho,result["spearman"])
    for k,p in [("fragment_top3",fragments[:3]),("fragment_top10",fragments[:10]),("prior_UCB_10",old_set)]:
        assert len(set(p)&set(ranking[:3]))==result[k]["hits_in_full_top3"]
    win=read(out/"freeze.json")["challenger"]
    assert ranking[0]==win
    passes=[]
    for r in table(out/"confirmation.tsv"):
        key=(r["template"],r["seed"])
        close(r["challenger_gap_A"],gap[(win,)+key]);close(r["anchor_gap_A"],gap[(base,)+key])
        yes=gap[(win,)+key]>=0.40 and gap[(win,)+key]>gap[(base,)+key]
        assert (r["passed"]=="True")==yes
        passes.append(yes)
    dec=read(out/"decision.json")
    assert (all(passes) and gap[win,t,s]>=0.4 and gap[win,t,s]>gap[base,t,s])==dec["promoted"]
    report=dict(coordinate_and_identity_checks=counts,rank_count=len(ranking),spearman_recomputed=rho,
        full_pass_count=sum(passes),decision_sha256=intact.g.digest(out/"decision.json"))
    if compared:
        expected={p.name:intact.g.digest(p) for p in out.iterdir() if p.is_file()}
        actual={p.name:intact.g.digest(p) for p in compared.iterdir() if p.is_file()}
        assert expected==actual,"Independent run differs"
        report["identical_file_hashes"]=expected
    intact.g.save_json(here/"verification.json",report)
    print(json.dumps({k:v for k,v in report.items() if k!="identical_file_hashes"}))


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--compared",type=Path)
    verify(ap.parse_args().compared)

