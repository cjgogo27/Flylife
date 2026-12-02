"""Audit published SRSF1 study source tables. Run with Python 3.10+ and --source PATH."""
import argparse
import csv
import hashlib
import json
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, linregress, logrank, t, ttest_ind, ttest_rel


def read(folder, workbook, sheet, header=0):
    return pd.read_excel(folder / f"43587_2026_1234_MOESM{workbook}_ESM.xlsx",
                         sheet_name=sheet, header=header, engine="openpyxl")


def contrasts(frame, endpoint, value, line="Line", gene="Gene", control="BFP", intervention="SRSF1"):
    frame = frame.loc[frame[gene].isin([intervention, control])]
    cells = frame.groupby([line, gene])[value].agg(["mean", "count"]).unstack(gene)
    matched = cells.dropna()
    return pd.DataFrame({"panel": endpoint, "donor": matched.index,
                         "n_treat": matched["count", intervention], "n_control": matched["count", control],
                         "mean_treat": matched["mean", intervention], "mean_control": matched["mean", control],
                         "difference": matched["mean", intervention] - matched["mean", control]}).reset_index(drop=True)


def summarize(panel):
    differences = panel["difference"].to_numpy()
    n = len(panel)
    deviation = float(np.std(differences, ddof=1))
    half_width = t.ppf(.975, n - 1) * deviation / np.sqrt(n)
    test = ttest_rel(panel["mean_treat"], panel["mean_control"])
    return {"panel": panel["panel"].iat[0], "donors": n, "mean_difference": np.mean(differences),
            "ci95_low": np.mean(differences) - half_width, "ci95_high": np.mean(differences) + half_width,
            "paired_t": test.statistic, "df": n - 1, "p_unadjusted": test.pvalue}


def run(source, output):
    output.mkdir(parents=True, exist_ok=True)
    manifest = {}
    for i in [6, 7, 13, 14, 15, 17, 18]:
        name = f"43587_2026_1234_MOESM{i}_ESM.xlsx"
        manifest[name] = {"sha256": hashlib.sha256((source / name).read_bytes()).hexdigest(),
                          "url": "https://static-content.springer.com/esm/art%3A10.1038%2Fs43587-026-01234-8/MediaObjects/" + name}
    provenance = {"doi": "10.1038/s43587-026-01234-8", "sources": manifest,
                  "software": {name: version(name) for name in ["pandas", "numpy", "scipy", "openpyxl"]}}
    (output / "provenance.json").write_text(json.dumps(provenance, indent=2), encoding="utf-8")

    def save(stem, df):
        df.to_csv(output / (stem + ".tsv"), sep="\t", index=False, float_format="%.10g")

    fig1 = read(source, 13, "1c")
    fig1["absolute_error"] = (fig1.Preds - fig1.Line_age).abs()
    clock_qc = fig1.groupby("Set").absolute_error.agg(["count", "mean", "median"]).reset_index()
    save("age_prediction_errors_from_published_values", clock_qc)

    supplementary = read(source, 7, "Predicted ages", header=5)
    supplementary["Gene"] = supplementary.Gene.replace({"mTagBFP2": "BFP"})
    donors = read(source, 7, "Donor lines", header=3)
    supp_matched = contrasts(supplementary, "Supplementary Table 4", "Predicted age (years)")
    supp_matched["donor"] = supp_matched.donor.map(donors.set_index("Coriell ID")["Internal ID"])
    assert supp_matched.donor.notna().all()
    age2 = read(source, 14, "2d")
    early = contrasts(age2, "Fig 2d", "Predicted_age", line="Line_coded")
    save("initial_donor_sensitivity", pd.concat([early, supp_matched], ignore_index=True))

    # The paper's Fig. 2d tests two independent vectors of donor means against BFP
    # (two-sided Welch tests) and corrects the seven tested contrasts together.
    rel = age2.groupby(["Gene","Line_coded"]).Rel_effect.mean().unstack()
    discovery_tests = []
    for gene in ["NTg","SRSF1","HES1","OSKM","WDTC1","EEF2","KAT7"]:
        treated = rel.loc[gene].dropna()
        control = rel.loc["BFP"].dropna()
        test = ttest_ind(treated,control,equal_var=False)
        discovery_tests.append({"gene":gene,"n_treat_donors":len(treated),"n_BFP_donors":len(control),
            "mean_rel_effect_minus_BFP":treated.mean()-control.mean(),"p_welch":test.pvalue})
    test_table = pd.DataFrame(discovery_tests)
    test_table["p_bh_seven_fig2d"] = false_discovery_control(test_table.p_welch)
    save("discovery_fig2d_tests",test_table)

    validation = read(source, 15, "3a")
    if validation.SampleID.duplicated().any():
        raise ValueError("Duplicate sample IDs in Fig. 3a")
    by_gene, stats = [], []
    for gene in ["SRSF1", "WDTC1", "OSKM"]:
        frame = contrasts(validation, "3a_" + gene, "AgeDiff", "Line_coded", intervention=gene)
        by_gene.append(frame)
        stats.append(summarize(frame))
    raw_ps = [row["p_unadjusted"] for row in stats]
    for result, adjusted in zip(stats, false_discovery_control(raw_ps)):
        result["p_bh_three_fig3a"] = adjusted

    # Age differences per donor with treatment and control at the same passage and condition.
    treatment = validation.loc[validation.Gene == "SRSF1"]
    match_keys = ["Line_coded", "Passage", "Dox"]
    controls = validation.loc[validation.Gene == "BFP"].merge(treatment[match_keys].drop_duplicates(),
                                                               on=match_keys, validate="many_to_one")
    matched = pd.concat([treatment, controls], ignore_index=True)
    if matched[match_keys].drop_duplicates().Line_coded.duplicated().any():
        raise ValueError("A donor has multiple matched conditions; specify an aggregation rule")
    ages = contrasts(matched, "3a_same_passage", "Predicted_age", "Line_coded")
    by_gene.append(ages)

    functional_panels = []
    sets = []
    for panel, column, gene in [("5a", "Bgal", "Gene"), ("5b", "Prot", "Gene_ID"),
                                ("5c", "Rel_effect", "Gene"), ("5d", "Rel_effect", "Gene")]:
        data = read(source, 17, panel)
        frame = contrasts(data, panel, column, gene=gene)
        stats.append(summarize(frame))
        by_gene.append(frame)
        functional_panels.append(frame)
        sets.append({"panel": panel, "source_records": len(data), "distinct_donors": data.Line.nunique(),
                     "match": "donor plus intervention; well-level IDs linking RNA and phenotype unavailable",
                     "shared_samples": None})
    for panel in ["5e", "5f", "5g", "5h"]:
        data = read(source, 17, panel)
        merged = data.merge(validation[["SampleID","Line_coded","Gene"]], left_on="Sample_ID",
                            right_on="SampleID", how="left", suffixes=("", "_RNA"), validate="one_to_one")
        if not ((merged.Gene == merged.Gene_RNA) & (merged.Line == merged.Line_coded)).all():
            raise ValueError("Missing or conflicting transcriptomic sample annotation")
        frame = contrasts(data, panel, "gsva_score")
        by_gene.append(frame)
        stats.append(summarize(frame))
        sets.append({"panel": panel, "source_records": len(data), "distinct_donors": data.Line.nunique(),
                     "match": "exact RNA SampleID; GSVA shares RNA assay with Clock",
                     "shared_samples": len(merged)})
    save("validation_functional_tests", pd.DataFrame(stats))
    save("donor_level_results", pd.concat(by_gene, ignore_index=True))
    save("source_pairing_coverage", pd.DataFrame(sets))
    overlap = pd.concat(functional_panels).pivot(index="donor", columns="panel", values="difference")
    save("age_function_donor_overlap", ages.set_index("donor")[["difference"]].rename(
        columns={"difference":"clock_year_difference"}).join(overlap, how="left").reset_index())

    # Coverage of empirical functional labels in the selected discovery genes. Technical wells do not
    # become matched transcriptomes by sharing a replicate number.
    score2 = read(source, 14, "2c")
    score2 = score2.groupby(["Gene", "Line_coded"], as_index=False).agg(
        clock_years=("Predicted_age","mean"), zscore=("zScores","mean")).rename(columns={"Line_coded":"Line"})
    overlap2 = score2
    for panel in ["2e", "2f", "2g"]:
        data = read(source, 14, panel)
        val = data.columns[1]
        function = data.groupby(["Gene", "Line"], as_index=False)[val].mean()
        overlap2 = overlap2.merge(function, how="outer", on=["Gene", "Line"], validate="one_to_one")
    save("discovery_age_function_label_coverage", overlap2)
    candidates = read(source, 6, "Sheet1", header=6)
    candidates = candidates[candidates.gene_symbol.notna()]
    save("screen_library_and_scores", candidates)
    score = candidates.loc[candidates.gene_symbol.eq("SRSF1")].iloc[0]

    surv = read(source, 18, "6c")
    if not surv.Status.eq(1).all():
        raise ValueError("Censoring present; raw median and capped-time mean do not apply.")
    mice = {g: sub.Death_day.to_numpy() for g,sub in surv.groupby("Group")}
    treated, ctrl = mice["SRSF1"], mice["GFP"]
    logtest = logrank(treated, ctrl)
    tau = 972
    rmst = {g: float(np.minimum(y,tau).mean()) for g,y in mice.items()}
    df6d = read(source, 18, "6d")
    trajectories = df6d.iloc[:,:7].dropna(subset=["mouse"]).copy()
    mapping = df6d[["Group","Gene"]].dropna().set_index("Group").Gene.to_dict()
    trajectories["treatment"] = trajectories.group.map(mapping)
    assert trajectories.treatment.notna().all()
    slope_rows = []
    for (mouse,group), records in trajectories.groupby(["mouse","treatment"]):
        ordered = records.sort_values("week_from_start")
        entry = {"mouse":mouse,"group":group,"n":len(ordered),"first_week":ordered.week_from_start.iloc[0],
                 "last_week":ordered.week_from_start.iloc[-1]}
        for key, used in [("slope_all", ordered),("slope_excluding_last", ordered.iloc[:-1])]:
            entry[key] = linregress(used.week_from_start, used.frailty).slope if used.week_from_start.nunique()>1 else None
        slope_rows.append(entry)
    slopes = pd.DataFrame(slope_rows)
    save("frailty_trajectories_by_mouse", slopes)
    embedded = df6d[["mouse.1","group.1","death_day"]].dropna().copy()
    embedded["treatment"] = embedded["group.1"].map(mapping)
    discrepancy = {}
    for group, obs in embedded.groupby("treatment"):
        # External sheet 6c has no IDs; differences are order-statistic comparisons, not mouse assignments.
        discrepancy[group] = (np.sort(mice[group]) - np.sort(obs.death_day)).tolist()

    summary = {"fig2c_gene_by_donor_records": len(score2),
               "fig2c_with_three_function_labels": int(overlap2.dropna().shape[0]),
               "SRSF1_ranks": {k:int(score[k]) for k in ["ag_rank","d_rank","Borda"]},
               "fig3a_donors": int(len(ages)), "fig5a_to_d_sample_pairing": False,
               "fig5e_to_h_fdr_limit": "four of ten tested GSVA pathways provided in this workbook",
               "survival":{"n_GFP":len(ctrl),"n_SRSF1":len(treated),
                    "median_GFP":float(np.median(ctrl)),"median_SRSF1":float(np.median(treated)),
                    "relative_median_change":float(np.median(treated)/np.median(ctrl)-1),
                    "logrank_chisq":float(logtest.statistic**2),"two_sided_p":float(logtest.pvalue),
                    "rmst_tau_days":tau,"rmst_day_difference":rmst["SRSF1"]-rmst["GFP"],
                    "fig6c_minus_fig6d_sorted_death_days":discrepancy},
               "frailty":{"observations":len(trajectories), "animals":len(slopes),
                    "by_treatment":slopes.groupby("group").agg(n_animals=("mouse","count"),
                        n_estimable=("slope_all","count"),mean_slope_all=("slope_all","mean"),
                        mean_slope_excluding_last=("slope_excluding_last","mean")).to_dict("index"),
                    "definition":"Descriptive per-animal observed slopes. Paper used a joint Bayesian survival/longitudinal model."}}
    (output/"audit_summary.json").write_text(json.dumps(summary, indent=2),encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=Path(__file__).with_name("input"))
    parser.add_argument("--output", type=Path, default=Path(__file__).with_name("results"))
    args = parser.parse_args()
    run(args.source, args.output)
