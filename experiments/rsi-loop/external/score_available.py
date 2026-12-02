"""Score the existing immutable seal, omitting blank S3 measurements with no imputation.

The first evaluator strictly rejected a missing numeric endpoint. This scoring-only
correction leaves all frozen per-molecule predictions and structural exclusions as written.
"""
import csv
import json
from collections import Counter
from pathlib import Path
import numpy as np
from evaluate import HERE, SRC, NAMES, PRE, sha, first_sheet, corr, csv_file, json_file

def score(run):
    seal=json.loads((run/"seal.json").read_text(encoding="utf-8"))
    assert sha(run/"predictions.csv")==seal["predictions_sha256"] and sha(HERE/"protocol.json")==seal["protocol"]
    assert sha(HERE/"evaluate.py")==seal["code"] and sha(SRC/NAMES[2])==seal["source_sha256"][NAMES[2]]
    preds=list(csv.DictReader((run/"predictions.csv").open(encoding="utf-8")))
    w,tab=first_sheet(NAMES[2],"Worm Effect Criteria")
    labels={n:v[0] for n,v in enumerate(tab.iter_rows(min_row=3,min_col=6,max_col=6,values_only=True),start=3)}
    w.close()
    outcomes=[]
    missing=[]
    retained=[]
    for r in preds:
        vals=[labels[int(i)] for i in r["source_rows"].split("|")]
        vals=[v for v in vals if isinstance(v,(int,float)) and np.isfinite(v)]
        if not vals:
            missing.append(r["names"])
            continue
        retained.append(r)
        outcomes.append({"key":r["key"],"names":r["names"],"group":r["group"],"rounds":r["rounds"],
                         "prediction":float(r["prediction"]),"mean_lifespan_change":100*float(np.mean(vals))})
    frozen_n=len(preds)
    preds=retained
    groupids=sorted(set(r["group"] for r in outcomes)); grouped=[[r for r in outcomes if r["group"]==g] for g in groupids]
    x=np.array([np.mean([r["prediction"] for r in mates]) for mates in grouped])
    y=np.array([np.mean([r["mean_lifespan_change"] for r in mates]) for mates in grouped])
    strata=["|".join(sorted(set(k for r in mates for k in r["rounds"].split("|")))) for mates in grouped]
    rho=corr(x,y)
    rng=np.random.default_rng(12779)
    strata_idxs=[np.flatnonzero(np.array(strata)==k) for k in sorted(set(strata))]
    p_samples=[]; boot=[]
    for _ in range(9999):
        perm=np.arange(len(y))
        for ix in strata_idxs:
            if len(ix)>1: perm[ix]=rng.permutation(ix)
        p_samples.append(corr(x,y[perm]))
        i=rng.integers(0,len(y),len(y));boot.append(corr(x[i],y[i]))
    # Two tails account for a nonzero block-conditional expectation.
    pos=(1+sum(a>=rho-1e-12 for a in p_samples))/(len(p_samples)+1)
    neg=(1+sum(a<=rho+1e-12 for a in p_samples))/(len(p_samples)+1)
    mu=seal["training_mean"]
    xm=np.array([r["prediction"] for r in outcomes]);ym=np.array([r["mean_lifespan_change"] for r in outcomes])
    order=np.argsort(xm,kind="stable");q=(len(xm)+3)//4
    pval=min(1,2*min(pos,neg))
    details={"n_frozen_before_outcomes":frozen_n,"missing_external_labels":missing,"source_doi":PRE["study"],"n":len(preds),"groups":len(x),"n_internal_overlap":0,
      "max_tanimoto_to_internal":max(float(r["max_similarity_to_internal"]) for r in preds),
      "rho_group":rho,"rho_group_95pct_bootstrap_ci":np.nanquantile(boot,[.025,.975]).tolist(),
      "p_two_sided_permutation_stratified_by_assay_rounds":pval,"group_round_stratum_sizes":dict(Counter(strata)),
      "rho_compound_descriptive":corr(xm,ym),"mae_exploratory_percentage_points":float(np.abs(xm-ym).mean()),
      "training_mean_mae_percentage_points":float(np.abs(mu-ym).mean()),"quartile_n":q,
      "top_minus_bottom_quartile_mean_percentage_points":float(ym[order[-q:]].mean()-ym[order[:q]].mean()),
      "interpretation":"Exploratory cross-domain transfer; cannot infer efficacy in N2 or mammals. CI is conditional on sampled structural groups. Permutation test keeps round membership strata fixed. Source screen selected a stress-resistance subset as well as controls."}
    csv_file(run/"scored_compounds.csv",outcomes); json_file(run/"results.json",details)
    print(json.dumps(details,indent=2))


if __name__ == "__main__":
    score(HERE/"results")

