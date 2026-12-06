"""Secondary analyses after inspecting the primary results. No tuning on later cohorts."""
import argparse
from itertools import combinations
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import CensoredData, chi2, ecdf, logrank

from analysis import HERE, PRIMARY, adjust_holm, compare, load_inputs, write_table

# Low to high concentration or short/intermittent to continuous, at the same starting age.
# Add the only combination with one of its components present at the identical start age.
ACTIVE_ARMS = {
    "C2005": [("CAPE_lo","CAPE_hi")],
    "C2006": [("Res_lo","Res_hi"),("Sim_lo","Sim_hi")],
    "C2009": [("Rapa_lo","Rapa_mid","Rapa_hi")],
    "C2010": [("FO_lo","FO_hi"),("ND_lo","ND_mid","ND_hi")],
    "C2011": [("Met","MetRapa")],
    "C2013": [("ACA_lo","ACA_mid","ACA_hi")],
    "C2014": [("Asp_60","Asp_200")],
    "C2015": [("rapa_hi_start_stop","rapa_hi_cycle","rapa_hi_continuous")],
    "C2018": [("Fis_Cyc","Fis_On")],
}

# Original article tables (see README). The workbooks distributed by JAX are version-locked.
# Order within each tuple: reported N, reported median age in days.
PUBLISHED = {
    "C2009": {"Control":((280,896),(300,807)), "Rapa_lo":((136,1043),(156,834)),
        "Rapa_mid":((136,1086),(156,909)), "Rapa_hi":((136,1132),(156,992))},
    "C2015": {"Control":((280,905),(300,772)), "rapa_hi_continuous":((136,1040),(156,856)),
        "rapa_hi_cycle":((136,977),(159,841)), "rapa_hi_start_stop":((136,940),(153,854))},
}


def censored(g):
    return CensoredData(uncensored=g.age[g.dead==1], right=g.age[g.dead==0])


def full_followup(test, ref):
    times = np.union1d(test.age, ref.age)
    n1 = len(test)-np.searchsorted(np.sort(test.age), times)
    n0 = len(ref)-np.searchsorted(np.sort(ref.age), times)
    d1 = np.bincount(np.searchsorted(times,test.age[test.dead==1]),minlength=len(times))
    d0 = np.bincount(np.searchsorted(times,ref.age[ref.dead==1]),minlength=len(times))
    risk, deaths = n0+n1, d0+d1
    oe = (d1-n1*deaths/risk).sum()
    keep = risk>1
    variance = ((n1*n0*deaths*(risk-deaths))[keep] / (risk**2*(risk-1))[keep]).sum()
    scipy_stat = logrank(censored(test),censored(ref)).statistic
    np.testing.assert_allclose(abs(oe)/np.sqrt(variance), abs(scipy_stat), rtol=1e-8)
    return oe, variance


def plot(table, dest):
    fig, axs = plt.subplots(1,2, figsize=(10.5,4.4), sharex=True, layout="constrained")
    palette = {"f":"#00786e","m":"#934a19"}
    labels = ["2006  ·  14 ppm vs control", "2009  ·  14 ppm vs control",
              "2009  ·  42 vs 14 ppm", "2015  ·  continuous vs cycles",
              "2015  ·  continuous vs 3 months"]
    for ax, sex in zip(axs,["f","m"]):
        sub = table[table.sex==sex].set_index(["cohort","arm","reference"]).loc[PRIMARY]
        y = np.arange(len(sub))
        ax.errorbar(sub.delta_days,y, xerr=[sub.delta_days-sub.ci_low,sub.ci_high-sub.delta_days],
                    fmt="o", capsize=3, color=palette[sex])
        ax.axvline(0, color="#727272", lw=1)
        ax.set_yticks(y, labels if sex=="f" else [""]*len(y))
        ax.invert_yaxis()
        ax.grid(axis="x", color="#e8e8e8")
        ax.set_xlabel("Difference in mean days alive through day 1,050")
        ax.set_title("Females" if sex=="f" else "Males")
        ax.spines[["top","right","left"]].set_visible(False)
    fig.savefig(dest, dpi=170, metadata={"Software":"Matplotlib"})
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data",type=Path,default=HERE/"input-cache")
    parser.add_argument("--output",type=Path,default=HERE/"results")
    args = parser.parse_args()
    mice, _ = load_inputs(args.data,False)
    groups = dict(tuple(mice.groupby(["cohort","group","sex","site"])))
    p = pd.read_csv(args.output/"primary.tsv",sep="\t")
    screen = pd.read_csv(args.output/"screen.tsv",sep="\t").set_index(["cohort","arm","sex"])
    rows, unavailable = [], []
    for cohort, sets in ACTIVE_ARMS.items():
        for arms in sets:
            for ref, arm in combinations(arms,2):
                for sex in ("f","m"):
                    if any((cohort,g,sex) not in screen.index for g in (ref,arm)):
                        unavailable.append(dict(cohort=cohort, arm=arm, reference=ref, sex=sex,
                                                reason="No animals of this sex in at least one arm"))
                        continue
                    a, b = screen.loc[(cohort,arm,sex)], screen.loc[(cohort,ref,sex)]
                    assert a.start_day==b.start_day and a.sites==b.sites
                    pooled, _, _ = compare(groups,(cohort,arm,sex),ref,int(a.start_day),1050)
                    rows.append(pooled)
    active = pd.DataFrame(rows)
    active["p_holm"] = adjust_holm(active.p)
    active["positive_gate"] = (active.p_holm<.05) & (active.delta_days>0) & (active.min_leave_one_out>0)
    write_table(active,args.output/"active_exploratory.tsv")
    write_table(unavailable,args.output/"unavailable_active.tsv")

    full = []
    for row in p.itertuples():
        strata = []
        for site in row.sites.split("+"):
            a = groups[(row.cohort,row.arm,row.sex,site)]
            b = groups[(row.cohort,row.reference,row.sex,site)]
            strata.append(full_followup(a[a.age>=row.start_day], b[b.age>=row.start_day]))
        oe, var = np.sum(strata, axis=0)
        full.append(dict(cohort=row.cohort, arm=row.arm, reference=row.reference, sex=row.sex,
                         start_day=row.start_day, observed_minus_expected=oe, p=chi2.sf(oe**2/var,1)))
    full = pd.DataFrame(full)
    full["p_holm"] = adjust_holm(full.p)
    write_table(full,args.output/"full_followup.tsv")
    checks = []
    for cohort, arms in PUBLISHED.items():
        for arm, benchmarks in arms.items():
            for sex, (n, median) in zip(["f","m"],benchmarks):
                g = mice[(mice.cohort==cohort)&(mice.group==arm)&(mice.sex==sex)]
                km = ecdf(censored(g)).sf
                observed = km.quantiles[km.probabilities<=.5][0]
                assert n == len(g)
                checks.append(dict(cohort=cohort,arm=arm,sex=sex,n_table=n,n_workbook=len(g),
                                   paper_median=median,workbook_km=observed,difference_days=observed-median))
    write_table(checks,args.output/"paper_check.tsv")
    plot(p,args.output/"primary.png")


if __name__=="__main__":
    main()
