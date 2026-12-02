"""Post hoc acquisition-yield comparison against an exactly defined finite population."""
import csv
import json
import math
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.stats import hypergeom

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))
from loop import Dataset
from verify_gpt import read_db, require, same_vec, sha, workbook_measurements

SPEC = json.loads((HERE / "protocol.json").read_text(encoding="utf-8-sig"))
N = SPEC["budget"]["rounds"] * SPEC["budget"]["active_each_round"]
TRACKS = {
    "GPT": ("gpt-openai/evolution.sqlite", "gpt"),
    "DeepSeek": ("gpt/evolution.sqlite", "gpt"),
    "Adaptive": ("official/ledger.sqlite", "adaptive"),
    "Fixed": ("official/ledger.sqlite", "fixed"),
    "Random": ("official/ledger.sqlite", "random"),
}

def write_csv(name, rows):
    with (HERE / name).open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

def evaluate_population(v, n):
    # Every possible size-n unordered subset has probability one over C(M,n).
    units = np.rint(100*v).astype(int)
    low = int(units.min())
    z = units - low
    possible = math.comb(len(v), n)
    if max(math.comb(len(v), j) for j in range(n+1)) >= 2**63:
        raise ValueError("Subset counts exceed exact int64 storage.")
    hist = np.zeros((n+1, n*int(z.max())+1), dtype=np.int64)
    hist[0,0] = 1
    for i, step in enumerate(z):
        for j in range(min(i+1, n), 0, -1):
            if step:
                hist[j,step:] += hist[j-1,:-step]
            else:
                hist[j] += hist[j-1]
    h = hist[n].cumsum()
    if int(h[-1]) != possible: raise ValueError("Enumeration count mismatch.")
    def quantile(numerator):
        target = (numerator*possible+39)//40
        return (int(np.searchsorted(h, target))+n*low)/(100*n)
    q=np.array([quantile(1),quantile(39)])
    bound=float(np.max(np.abs(units/100-v)))
    return {"subsets":possible, "population_mean":float(v.mean()),
            "sd_of_random_sample_mean":float(v.std(ddof=1)*np.sqrt((1-n/len(v))/n)),
            "central95_exact_rounded_means":q.tolist(),
            "central95_conservative_unrounded_means":[float(q[0]-0.005),float(q[1]+0.005)],
            "max_rounding_error_per_point":bound}

def main():
    d=Dataset()
    workbook=ROOT.parent/"active-learning"/"ACEL-24-e14424-s002.xlsx"
    manifest=json.loads((ROOT/"data"/"manifest.json").read_text(encoding="utf-8-sig"))
    require(sha(workbook)==manifest["inputs_sha256"][workbook.name], "source workbook digest mismatch")
    pool=set(d.pool)
    raw, _ = workbook_measurements(workbook, {d.ids[i] for i in pool})
    idx=sorted(d.acquirable-set(d.initial))
    pop=np.array([raw[d.ids[i]] for i in idx])
    cand={d.ids[i] for i in idx}
    same_vec(pop, d.collect(idx, "pool")["live"], "Oracle differs from original workbook.")
    expected_init=[d.ids[i] for i in d.initial]
    require(N==24 and len(expected_init)==16 and len(d.sentinels)==48,"Unexpected campaign budget")
    selections={}
    rows=[]
    files={ROOT/"runs"/path for path, _ in TRACKS.values()}
    hashes={str(p.relative_to(ROOT)):sha(p) for p in files}
    for name,(rel, track) in TRACKS.items():
        path=ROOT/"runs"/rel
        with read_db(path) as db:
            records={(t,ph):(i,json.loads(raw_payload)) for i,t,ph,raw_payload in db.execute(
                "SELECT rowid,round_no,phase,payload FROM ledger WHERE track=? ORDER BY rowid", (track,))}
        lastpos,initial=records[0,"observe"]
        require(initial["ids"]==expected_init,"Initial drugs differ")
        same_vec(initial["values"],[raw[k] for k in expected_init],"Initial labels differ")
        active=[]
        for t in range(1,7):
            planpos,plan=records[t,"plan"];obspos,obs=records[t,"observe"]
            require(lastpos<planpos<obspos,"Plan/observation order differs")
            lastpos=obspos
            sentinel=[d.ids[i] for i in d.sentinels[8*(t-1):8*t]]
            selected=plan["active"]
            require(plan["sentinel"]==sentinel and len(selected)==4 and set(selected)<=cand,"Ineligible purchase.")
            require(obs["ids"]==sentinel+selected,"Plan/observation identities differ.")
            same_vec(obs["values"],[raw[k] for k in obs["ids"]],"Ledger contains modified labels.")
            active.extend(selected)
            rows.extend({"policy":name,"round":t,"id":k,"live_pp":raw[k]} for k in selected)
        require(len(set(active))==len(active)==N,"Repeated active purchase")
        selections[name]=active
    require(hashes=={str(p.relative_to(ROOT)):sha(p) for p in files},"A ledger changed during read")
    q=evaluate_population(pop,N)
    tol=1e-9
    pos=(pop>tol)
    big=(pop>=10-tol)
    def hypergeometric_info(mask):
        dist=hypergeom(len(pop),int(mask.sum()),N)
        return {"count_in_population":int(mask.sum()),"exact_expected_hits":float(dist.mean()),
                "central95_random_count":[int(dist.ppf(.025)),int(dist.ppf(.975))]}
    q["positive_counts"]=hypergeometric_info(pos)
    q["atleast10_counts"]=hypergeometric_info(big)
    mc=SPEC["reference"]["simulations"];seed=SPEC["reference"]["seed"]
    rng=np.random.default_rng(seed)
    means=[]; npos=[]; nbig=[]
    for k in range(0,mc,1000):
        # I.i.d. continuous random priorities give a uniform size-N subset in each row.
        sample=np.argpartition(rng.random((min(1000,mc-k),len(pop))),N-1,axis=1)[:,:N]
        means.extend(pop[sample].mean(axis=1))
        npos.extend(pos[sample].sum(axis=1));nbig.extend(big[sample].sum(axis=1))
    q["simulated_means_average"]=float(np.mean(means))
    q["simulated_raw_means_central95"]=np.quantile(means,[.025,.975]).tolist()
    q["simulated_positive_count_average"]=float(np.mean(npos))
    q["simulated_atleast10_count_average"]=float(np.mean(nbig))
    q["n_simulations"]=mc;q["random_seed"]=seed
    out=[]
    for name,active in selections.items():
        v=np.array([raw[k] for k in active])
        out.append({"policy":name,"n":N,"mean_live_pp":float(v.mean()),"mean_minus_random_expectation_pp":float(v.mean()-pop.mean()),
            "positive":int((v>tol).sum()),"atleast10":int((v>=10-tol).sum()),"median_live_pp":float(np.median(v)),
            "range_pp":[float(v.min()),float(v.max())]})
    pairs=[]
    for a,b in combinations(selections,2):
        aa,bb=set(selections[a]),set(selections[b])
        pairs.append({"a":a,"b":b,"overlap":len(aa&bb),"union":len(aa|bb),"jaccard":len(aa&bb)/len(aa|bb)})
    res={"design":SPEC["status"],"protocol_sha256":sha(HERE/"protocol.json"),"input_ledger_sha256":hashes,
         "source_workbook_sha256":sha(workbook),"total":len(d.ids),"holdout":len(d.ids)-len(d.pool),
         "pool":len(pool),"reserved":len(pool-d.acquirable),"sentinel":len(d.sentinels),"initial":len(d.initial),
         "eligible":len(cand),"active_per_policy":N,"unique_across_5":len(set.union(*(set(a) for a in selections.values()))),
         "distinct_ordered_traces":len({tuple(s) for s in selections.values()}),"reference":q,"policy_metrics":out,"pairwise_overlaps":pairs}
    write_csv("selections.csv",rows)
    write_csv("eligible_pool.csv",[{"id":d.ids[i],"live_pp":raw[d.ids[i]]} for i in idx])
    (HERE/"results.json").write_text(json.dumps(res,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
    print(json.dumps({k:res[k] for k in ("eligible","reserved","unique_across_5","distinct_ordered_traces","reference","policy_metrics","pairwise_overlaps")},indent=2))

if __name__=="__main__":
    main()

