"""Fixed, paired replay of batch acquisition. Selection functions cannot access UV outcomes."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import gzip
import hashlib
import json
import platform

import numpy as np
from scipy.stats import spearmanr
import sklearn
from sklearn.ensemble import ExtraTreesRegressor

ROOT=Path(__file__).resolve().parent
N_SEEDS=100
N_ROUNDS=4
BATCH=8
BUDGETS=[BATCH*(r+1) for r in range(N_ROUNDS+1)]

def replay(seed,X,live):
    size=len(live)
    rng=np.random.default_rng(seed)
    initial=rng.permutation(size)[:BATCH].tolist()
    active=initial.copy()
    baseline=initial.copy()
    for round_idx in range(N_ROUNDS):
        priority=rng.permutation(size).tolist()
        left_active=[i for i in priority if i not in active]
        left_baseline=[i for i in priority if i not in baseline]
        # Only acquired live observations are exposed to the fitted model.
        forest=ExtraTreesRegressor(n_estimators=128,min_samples_leaf=2,max_features=1.0,
                bootstrap=False,n_jobs=1,random_state=seed*(N_ROUNDS+1)+round_idx)
        forest.fit(X[active],live[active])
        predicted=forest.predict(X[left_active])
        top=np.argsort(-predicted,kind="stable")[:6]
        exploit=[left_active[i] for i in top]
        explore=[i for i in left_active if i not in exploit][:2]
        active.extend(exploit+explore)
        baseline.extend(left_baseline[:8])
    assert len(active)==len(set(active))==len(baseline)==len(set(baseline))==BUDGETS[-1]
    assert active[:BATCH]==baseline[:BATCH]
    return {"seed":seed,"active":active,"random":baseline}

def score(outcomes,selected,threshold):
    return np.array([sum(outcomes[selected]>=threshold),np.max(outcomes[selected])],dtype=float)

def compare(x,y):
    diff=x-y
    half=1.9842169515*diff.std(ddof=1)/np.sqrt(len(diff))
    return {"active_mean":float(x.mean()),"random_mean":float(y.mean()),
            "random_seed_sd":float(y.std(ddof=1)),"paired_delta":float(diff.mean()),
            "mc95_difference":[float(diff.mean()-half),float(diff.mean()+half)],
            "active_more":int((diff>1e-9).sum()),"tied":int((abs(diff)<=1e-9).sum()),"active_less":int((diff< -1e-9).sum())}

def evaluate(paths,records):
    out={}
    for condition in ("Live","UV"):
        y=np.array([r[condition] for r in records]);cut=np.quantile(y,0.9)
        rankings={}
        for budget in BUDGETS:
            a=np.array([score(y,p["active"][:budget],cut) for p in paths])
            b=np.array([score(y,p["random"][:budget],cut) for p in paths])
            rankings[budget]={"top_decile_hits":compare(a[:,0],b[:,0]),"best_observed_effect_pct":compare(a[:,1],b[:,1])}
        out[condition]={"q90":float(cut),"n_top":int(sum(y>=cut)),"budgets":rankings}
    return out

def main():
    records=json.loads((ROOT/"cohort.json").read_text(encoding="utf8"))
    X=np.load(ROOT/"X.npy")
    live=np.array([r["Live"] for r in records])
    assert len(X)==len(live) and len(live)>=BUDGETS[-1]
    with ThreadPoolExecutor(max_workers=4) as pool:
        paths=list(pool.map(lambda seed: replay(seed,X,live),range(N_SEEDS)))
    # Freeze the ordered structures from the live-only learner before evaluating UV labels.
    stream=json.dumps(paths,separators=(",",":")).encode("utf8")
    (ROOT/"selection_paths.json.gz").write_bytes(gzip.compress(stream,mtime=0))
    out=evaluate(paths,records)
    external=np.array([r["UV"] for r in records])
    out["condition_descriptive_spearman"]=float(spearmanr(live,external).statistic)
    for policy in ("active","random"):
        chosen=paths[0][policy]
        winner=chosen[np.argmax(live[chosen])]
        out["seed0_"+policy+"_live_winner"]=records[winner]
    out["seed_count"]=N_SEEDS
    out["model_fits"]=N_SEEDS*N_ROUNDS
    out["library_size"]=len(live)
    out["trace_sha256_uncompressed"]=hashlib.sha256(stream).hexdigest()
    out["python"]=platform.python_version()
    out["sklearn"]=sklearn.__version__
    (ROOT/"replay_results.json").write_text(json.dumps(out,indent=2,ensure_ascii=False),encoding="utf8")
    print(json.dumps({c:out[c]["budgets"][40] for c in ("Live","UV")},indent=2))
    print("seed 0 learned winner:",out["seed0_active_live_winner"]["name"])
if __name__=="__main__":
    main()
