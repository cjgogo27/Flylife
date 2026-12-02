"""Recompute two public nematode drug survival cohorts, offline, from source files."""
from pathlib import Path
import hashlib
import json
import platform

import numpy as np
import openpyxl
import pandas as pd
import scipy
from scipy.stats import CensoredData, chi2, ecdf

ROOT = Path(__file__).resolve().parent
COMPOUNDS = ["control", "rapamycin", "temsirolimus", "everolimus"]
DERIVATIVES = COMPOUNDS[2:]
MATERIALS = {
    "glae196_suppl_supplementary_tables.xlsx": "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11374883/supplementaryFiles",
    "citp_raw.csv": "https://citpaging.org/static/downloads/by_dataset/citp_dataset_ATRA_computational_predictions.csv",
    "citp_summary.json": "https://citpaging.org/static/data_tables/summary.json",
}


def read_discovery():
    workbook = openpyxl.load_workbook(ROOT / next(iter(MATERIALS)), read_only=True, data_only=True)
    records = []
    for trial in (1, 2, 3):
        sheet = list(workbook[f"Table 6({trial})"].values)
        for offset in (0, 4, 8, 12):
            label = sheet[8][offset + 1].lower()
            drug, = [name for name in COMPOUNDS if name in label]
            for row in sheet[28:]:
                age, event = row[offset:offset + 2]
                if age is None and event is None:
                    continue
                assert isinstance(age, (int, float)) and event in (0, 1), (age, event)
                records.append([trial, drug, age, event])
    workbook.close()
    return pd.DataFrame(records, columns=["trial", "compound", "age", "event"])


def survival(group):
    estimates = ecdf(CensoredData.right_censored(group.age, ~group.event.astype(bool))).sf
    median = float(estimates.quantiles[np.flatnonzero(estimates.probabilities <= 0.5 + 1e-10)[0]])
    times = np.r_[0, estimates.quantiles]
    # Integral up to last observation, as for a restricted KM mean.
    mean = float(np.dot(np.diff(times), np.r_[1, estimates.probabilities[:-1]]))
    assert abs(estimates.probabilities[-1]) < 1e-9, "Need common restriction when survival stays positive"
    return {"n": len(group), "events": int(group.event.sum()), "censored": int((1-group.event).sum()),
            "km_median_days": median, "km_mean_days": mean}


def direct_logrank(data, candidate, parent):
    """Two-sided log-rank score and tied-time variance; sum scores/variances across runs."""
    score, variance = 0.0, 0.0
    for _, trial in data.groupby("trial"):
        a, b = [trial[trial.compound.eq(c)] for c in (candidate, parent)]
        if a.empty or b.empty:
            raise ValueError("No contemporaneous comparator")
        for time in sorted(set(a.age[a.event.eq(1)]) | set(b.age[b.event.eq(1)])):
            ar, br = sum(a.age >= time), sum(b.age >= time)
            ad, bd = sum((a.age == time) & (a.event == 1)), sum((b.age == time) & (b.event == 1))
            risk, dead = ar + br, ad + bd
            if risk < 2:
                continue
            score += ad - dead * ar / risk
            variance += ar * br * dead * (risk-dead) / (risk*risk*(risk-1))
    statistic = score**2 / variance
    return {"stratified_chi_square": float(statistic), "unadjusted_two_sided_p": float(chi2.sf(statistic,1))}


def main():
    d = read_discovery()
    discovery = {name: survival(d[d.compound.eq(name)]) for name in COMPOUNDS}
    for summary in discovery.values():
        summary["mean_change_vs_vehicle_pct"] = 100*(summary["km_mean_days"]/discovery["control"]["km_mean_days"] - 1)
    tests = {name: direct_logrank(d, name, "rapamycin") for name in DERIVATIVES}
    pmin, pmax = sorted(DERIVATIVES, key=lambda name: tests[name]["unadjusted_two_sided_p"])
    tests[pmin]["holm_two_sided_p"] = min(1.0, 2*tests[pmin]["unadjusted_two_sided_p"])
    tests[pmax]["holm_two_sided_p"] = max(tests[pmin]["holm_two_sided_p"], tests[pmax]["unadjusted_two_sided_p"])
    for name, test in tests.items():
        test["mean_difference_candidate_minus_parent_days"] = discovery[name]["km_mean_days"]-discovery["rapamycin"]["km_mean_days"]
    raw = pd.read_csv(ROOT/"citp_raw.csv")
    summary = json.loads((ROOT/"citp_summary.json").read_text(encoding="utf8"))
    assert not raw.death_id.duplicated().any() and raw.Strain.unique().tolist()==["N2_PD1073"]
    assert (raw.Dead + raw.Censor).eq(1).all()
    subset = raw[raw.Compound.isin(DERIVATIVES)]
    assert not raw.Compound.eq("rapamycin").any()
    targets = [r for r in summary if r["doi"]=="10.7554/eLife.104375" and r["Compound"] in DERIVATIVES]
    assert all(r["Strain"]=="N2_PD1073" for r in targets)
    comparisons = []
    for r in targets:
        compound, dose = r["Compound"], float(r["Concentration"].split()[0])
        treated = subset[subset.Compound.eq(compound) & subset.Concentration.eq(dose)]
        control = raw[raw.Experiment.isin(subset[subset.Compound.eq(compound)].Experiment.unique()) & raw.Compound.eq("CTRL_DMSO")]
        pair = {}
        for role, table in [("comp",treated),("ctrl",control)]:
            table = table.rename(columns={"DeathAge":"age","Dead":"event"})
            est = survival(table)
            for field, key, tol in [("n","n_total",0),("events","n_dead",0),("censored","n_censored",0),("km_median_days","median",1e-9),("km_mean_days","mean",0.00006)]:
                assert abs(est[field] - r[role+"_"+key]) <= tol, (role, compound, dose, field, est[field],r[role+"_"+key])
            pair[role] = est
        comparisons.append({"compound":compound, "concentration_uM":dose, "trials":sorted(treated.Experiment.unique()),
                            **pair, "mean_change_pct":100*(pair["comp"]["km_mean_days"]/pair["ctrl"]["km_mean_days"]-1),
                            "median_change_pct":100*(pair["comp"]["km_median_days"]/pair["ctrl"]["km_median_days"]-1),
                            "portal_Cox_p_as_reported":r["CPH_p_value"]["sort"]})
    assert len(comparisons)==8
    output = {"input_manifest":[{"local_file":k,"source":v,"sha256":hashlib.sha256((ROOT/k).read_bytes()).hexdigest()} for k,v in MATERIALS.items()],
              "environment":{"python":platform.python_version(),"scipy":scipy.__version__,"numpy":np.__version__,"pandas":pd.__version__,"openpyxl":openpyxl.__version__},
              "discovery":discovery, "discovery_direct_tests_vs_rapamycin":tests,
              "external":comparisons, "external_concurrent_parent":False,
              "external_matching_unique_animals":int(sum(len(raw[raw.Compound.eq(c)]) for c in DERIVATIVES) + sum(raw[raw.Compound.eq("CTRL_DMSO") & raw.Experiment.isin(subset.Experiment.unique())].groupby("Experiment").size()))}
    outfile = ROOT/"functional_results.json"
    outfile.write_text(json.dumps(output,ensure_ascii=False,indent=2),encoding="utf8")
    print(json.dumps({"discovery":discovery,"direct":tests,"external_n":output["external_matching_unique_animals"]},indent=1))

if __name__ == "__main__":
    main()
