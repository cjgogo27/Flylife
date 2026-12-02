"""Nested live-only scaffold validation of a small prespecified set of screening policies."""
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
from sklearn.model_selection import GroupKFold
from sklearn.ensemble import ExtraTreesRegressor
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/"_deps"))
from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold

OPTIONS=("nn5","nn5_diversity","diversity")

def similarity(features):
    f=features[:,:1024].astype(float)
    overlap=f@f.T
    sizes=f.sum(axis=1)
    return overlap/np.maximum(sizes[:,None]+sizes[None,:]-overlap,1)

def nearest(train,test,sim,y):
    out=[]
    for i in test:
        s=sim[i,train]
        best=np.argsort(-s,kind="stable")[:5]
        weights=s[best]**2
        out.append(np.average(y[train[best]],weights=weights) if weights.sum()>0 else y[train].mean())
    return np.asarray(out)

def select(rule,train,test,budget,sim,y):
    pred=nearest(train,test,sim,y)
    order=np.argsort(-pred,kind="stable")
    if rule=="nn5":
        return test[order[:budget]]
    selected=[]
    used=set()
    while len(selected)<budget:
        left=[i for i in range(len(test)) if i not in used]
        if rule=="nn5_diversity" and len(selected)%2==0:
            i=next(k for k in order if k not in used)
        elif not selected:
            i=left[np.argmax(sim[np.ix_(test[left],test)].mean(axis=1))]
        else:
            mindist=1-sim[np.ix_(test[left],test[selected])].max(axis=1)
            i=left[np.argmax(mindist)]
        selected.append(i);used.add(i)
    return test[selected]

def split(indices,groups,n,seed):
    kf=GroupKFold(n_splits=n,shuffle=True,random_state=seed)
    for a,b in kf.split(indices,groups=groups[indices]):
        train,test=indices[a],indices[b]
        assert not (set(groups[train])&set(groups[test]))
        yield train,test

def target(test,y):
    budget=math.ceil(len(test)*.25)
    n_top=math.ceil(len(test)*.1)
    cutoff=np.sort(y[test])[-n_top]
    top=set(test[y[test]>=cutoff].tolist())
    return budget,top

def stats_for(train,test,sim,y,rule):
    budget,top=target(test,y)
    selected=select(rule,train,test,budget,sim,y)
    return len(top.intersection(selected)),len(top)

def choose(train,groups,sim,y):
    folds=list(split(train,groups,4,811))
    scores={}
    for rule in OPTIONS:
        recalls=[]
        for a,b in folds:
            hits,n=stats_for(a,b,sim,y,rule)
            recalls.append(hits/n)
        scores[rule]=float(np.mean(recalls))
    return max(OPTIONS,key=scores.get),scores

def external_availability(records):
    compound_lookup={r["name"]:r for r in records}
    # Display name is the portal's published standardization, including a typo in the raw name.
    aliases={"everolimus":"everolimus (rad001)", "dexamethazone":"dexamethasone", "meclizine":"meclizine dihydrochloride"}
    source=ROOT/"citp_external_summary.json"
    portal=json.loads(source.read_text(encoding="utf8"))
    rows=[]
    for r in portal:
        if r["Strain"] not in ("N2","N2_PD1073") or r["Concentration"] not in ("10 μM","10 µM") or r["experiment_type"]!="manual survival":
            continue
        key=r["comp_display_name"].strip().lower()
        key=aliases.get(key,key)
        if key in compound_lookup:
            rows.append({"published_name":key,"cid":compound_lookup[key]["cid"],"CITP_median_change_pct":r["pct_change_median"],
                         "CITP_n_treated":r["comp_n_total"],"CITP_n_vehicle":r["ctrl_n_total"],"CITP_doi":r["doi"],
                         "Phelps_median_change_pct":compound_lookup[key]["Live"]})
    ids={r["cid"] for r in rows}
    return {"filesha":hashlib.sha256(source.read_bytes()).hexdigest(),"matches":rows,"n_unique_compounds":len(ids),
            "benchmark_eligible":len(ids)>=20}

def main():
    for filename,h in json.loads((ROOT/"revision2_lock.json").read_text(encoding="utf8")).items():
        assert hashlib.sha256((ROOT/filename).read_bytes()).hexdigest()==h
    records=json.loads((ROOT/"cohort.json").read_text(encoding="utf8"))
    y=np.array([r["Live"] for r in records])
    X=np.load(ROOT/"X.npy");sim=similarity(X)
    ids=np.arange(len(records));groups=np.array([MurckoScaffold.MurckoScaffoldSmiles(mol=Chem.MolFromSmiles(r["parent_smiles"])) or "acyclic" for r in records])
    rows=[]
    for turn,(train,test) in enumerate(split(ids,groups,5,401)):
        assert set(train).isdisjoint(test)
        chosen,scores=choose(train,groups,sim,y)
        budget,top=target(test,y)
        proposed=select(chosen,train,test,budget,sim,y)
        et=ExtraTreesRegressor(n_estimators=128,min_samples_leaf=2,max_features=1.,bootstrap=False,random_state=turn,n_jobs=1)
        et.fit(X[train],y[train])
        reference=test[np.argsort(-et.predict(X[test]),kind="stable")[:budget]]
        hits=len(set(proposed)&top); baseline=len(set(reference)&top)
        rows.append({"fold":turn+1,"train_n":len(train),"test_n":len(test),"n_top":len(top),"budget":budget,
                    "chosen":chosen,"inner_scores":scores,"new_hits":hits,"et_hits":baseline,"random_expected_hits":budget*len(top)/len(test),
                    "test_ids":test.tolist(),"proposed_ids":proposed.tolist(),"et_ids":reference.tolist()})
    assert sorted(i for r in rows for i in r["test_ids"])==ids.tolist()
    wins_both=sum(r["new_hits"]>r["et_hits"] and r["new_hits"]>r["random_expected_hits"] for r in rows)
    totals={k:sum(r[k] for r in rows) for k in ["n_top","budget","new_hits","et_hits","random_expected_hits"]}
    eligible=totals["new_hits"]>max(totals["et_hits"],totals["random_expected_hits"]) and wins_both>=3
    reported={"folds":rows,"totals":totals,"folds_beating_both":wins_both,"eligible_for_promotion":eligible,
              "scaffolds":len(set(groups)),"external_availability":external_availability(records)}
    (ROOT/"revision2_results.json").write_text(json.dumps(reported,ensure_ascii=False,indent=2),encoding="utf8")
    print(totals,wins_both,eligible,"scaffolds",reported["scaffolds"])
    print([(r["fold"],r["chosen"],r["test_n"],r["new_hits"],r["et_hits"],round(r["random_expected_hits"],2)) for r in rows])
    print("external",reported["external_availability"]["matches"])

if __name__=="__main__":
    main()

