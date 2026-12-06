"""Recalculate survival across the public NIA ITP cohorts in sources.tsv."""
import argparse
import hashlib
from pathlib import Path
import re

import numpy as np
import pandas as pd
import requests
from scipy.stats import CensoredData, ecdf, norm

HERE = Path(__file__).resolve().parent
PRIMARY = [
    ("C2006", "Rapa", "Control"),
    ("C2009", "Rapa_mid", "Control"),
    ("C2009", "Rapa_hi", "Rapa_mid"),
    ("C2015", "rapa_hi_continuous", "rapa_hi_cycle"),
    ("C2015", "rapa_hi_continuous", "rapa_hi_start_stop"),
]


def write_table(rows, path):
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False, na_rep="NA",
                              float_format="%.12g", lineterminator="\n")


def load_inputs(directory, download):
    directory.mkdir(parents=True, exist_ok=True)
    cohorts, audit = [], []
    for src in pd.read_csv(HERE / "sources.tsv", sep="\t").itertuples():
        path = directory / src.file
        if not path.exists() and download:
            response = requests.get(src.url, headers={"User-Agent": "Mozilla/5.0",
                "Referer": "https://phenome.jax.org/projects/ITP1"}, timeout=60)
            response.raise_for_status()
            if hashlib.sha256(response.content).hexdigest() != src.sha256:
                raise ValueError(f"Unexpected source hash for {src.file}")
            path.with_suffix(".tmp").write_bytes(response.content)
            path.with_suffix(".tmp").replace(path)
        if hashlib.sha256(path.read_bytes()).hexdigest() != src.sha256:
            raise ValueError(f"Source changed: {src.file}")
        raw = pd.read_excel(path).rename(columns={"Rx(ppm)": "dose",
            "age_initiation(mo)": "age_initiation", "age(days)": "age"})
        fields = ["population","cohort","site","sex","id","group","status","dead","age"]
        assert raw[fields].notna().all().all() and set(raw.population) == {"UM-HET3"}
        assert set(raw.cohort) == {src.cohort} and set(raw.site) == {"TJL", "UM", "UT"}
        assert set(raw.sex) == {"f", "m"} and set(raw.status) == {"dead", "removed"}
        assert (raw.dead == raw.status.eq("dead")).all() and (raw.age > 0).all()
        data = raw[fields + ["dose","age_initiation"]].drop_duplicates().copy()
        assert data.id.is_unique
        cohorts.append(data)
        audit.append(dict(cohort=src.cohort, raw=len(raw), unique_mice=len(data),
            duplicate_rows_removed=len(raw)-len(data), groups=data.group.nunique(),
            deaths=data.dead.sum(), censored=(data.dead==0).sum()))
    all_mice = pd.concat(cohorts, ignore_index=True)
    assert all_mice.id.is_unique
    return all_mice, audit


def rmst(group, start, horizon):
    """KM area and integral Greenwood variance, conditional on follow-up at start."""
    observed = group.loc[group.age >= start]
    age = observed.age.to_numpy()
    event = observed.dead.to_numpy(dtype=bool)
    times, inv, counts = np.unique(age, return_inverse=True, return_counts=True)
    deaths = np.bincount(inv, weights=event, minlength=len(times))
    risk = np.cumsum(counts[::-1])[::-1]
    keep = times < horizon
    times, deaths, risk = times[keep], deaths[keep], risk[keep]
    survival = np.cumprod(1 - deaths / risk)
    n = len(observed)
    result = dict(assigned=len(group), n=n, censored=int((~event).sum()),
                  at_horizon=int((age >= horizon).sum()))
    if n == 0 or (age.max() < horizon and survival[-1] > 1e-12):
        return dict(result, rmst=np.nan, var=np.nan)
    edges = np.r_[start, times, horizon]
    areas = np.diff(edges) * np.r_[1., survival]
    tail_areas = np.cumsum(areas[:0:-1])[::-1]
    greenwood = np.divide(deaths, risk * (risk-deaths), out=np.zeros_like(deaths), where=risk>deaths)
    variance = np.dot(tail_areas**2, greenwood)
    curve = ecdf(CensoredData(uncensored=age[event], right=age[~event])).sf
    scipy_edges = np.unique(np.r_[start, curve.quantiles[(curve.quantiles >= start) &
                                                         (curve.quantiles < horizon)], horizon])
    check = np.dot(np.diff(scipy_edges), curve.evaluate(scipy_edges[:-1]))
    np.testing.assert_allclose(areas.sum(), check, rtol=1e-10, atol=1e-9)
    return dict(result, rmst=areas.sum(), var=variance)


def combine(strata):
    table = pd.DataFrame(strata)
    effect = table.delta_days.mean(skipna=False)
    se = np.sqrt(table.variance.sum(skipna=False)) / len(table)
    return dict(sites="+".join(table.site), site_count=len(table),
                delta_days=effect, ci_low=effect-norm.ppf(.975)*se,
                ci_high=effect+norm.ppf(.975)*se, p=2*norm.sf(abs(effect/se)),
                **{k:int(table[k].sum()) for k in table if k.startswith(("n_", "assigned_", "censored_", "at_horizon_"))})


def adjust_holm(values):
    # Count unestimable comparisons in the family, without interpreting their p-values.
    ordered = values.fillna(1).sort_values()
    adjusted = np.minimum(1, np.maximum.accumulate(ordered.values * np.arange(len(ordered), 0, -1)))
    return pd.Series(adjusted, index=ordered.index).reindex(values.index).where(values.notna())


def compare(groups, key, control, start, horizon):
    cohort, arm, sex = key
    sites = sorted(site for c, g, s, site in groups if (c,g,s)==key)
    common = dict(cohort=cohort, arm=arm, reference=control, sex=sex, start_day=start, horizon=horizon)
    strata = []
    for site in sites:
        test = rmst(groups[cohort,arm,sex,site], start, horizon)
        ref = rmst(groups[cohort,control,sex,site], start, horizon)
        layer = dict(common, site=site, delta_days=test["rmst"]-ref["rmst"], variance=test["var"]+ref["var"])
        for label, result in [("arm",test),("ref",ref)]:
            layer.update({f"{k}_{label}": v for k,v in result.items()})
        strata.append(layer)
    pooled = dict(common, **combine(strata))
    omissions = [dict(common, omitted=site, **combine([s for s in strata if s["site"] != site]))
                 for site in sites if len(sites)>1]
    pooled["min_leave_one_out"] = min((r["delta_days"] for r in omissions), default=np.nan)
    return pooled, strata, omissions


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=HERE/"input-cache")
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--output", type=Path, default=HERE/"results")
    args = parser.parse_args()
    out = args.output
    out.mkdir(exist_ok=True, parents=True)
    mice, audit = load_inputs(args.data, args.download)
    write_table(audit, out/"inventory.tsv")
    groups = dict(tuple(mice.groupby(["cohort","group","sex","site"], sort=True)))
    metadata = (mice[mice.group!="Control"].groupby(["cohort","group","sex"], sort=True)
                .agg(dose=("dose","first"), age=("age_initiation","first"),
                     unique_start=("age_initiation","nunique")))
    assert (metadata.unique_start==1).all()
    screen, primary, sites, jackknife, sensitivity = [], [], [], [], []
    for (cohort, arm, sex), row in metadata.iterrows():
        months = int(re.match(r"^\d+", str(row.age))[0])
        landmark = round(months * 30.4375)
        if cohort == "C2005" and arm == "Rapa":
            landmark = 600
        if cohort == "C2015" and arm.startswith("rapa_hi"):
            landmark = 604
        comparators = ["Control", *(ref for c,a,ref in PRIMARY if (c,a)==(cohort,arm) and ref!="Control")]
        for ref in comparators:
            key = (cohort, arm, sex)
            pooled, layers, omissions = compare(groups,key,ref,landmark,1050)
            pooled.update(dose=row.dose, start_month=months, schedule=row.age)
            if ref == "Control":
                screen.append(pooled.copy())
            if (cohort,arm,ref) in PRIMARY:
                primary.append(pooled.copy())
            sites.extend(layers)
            jackknife.extend(omissions)
            for start, end in ((landmark,1000),(0,1050)):
                sensitivity.append(compare(groups,key,ref,start,end)[0])

    for rows, name in [(screen,"screen"),(primary,"primary")]:
        table = pd.DataFrame(rows)
        table["p_holm"] = adjust_holm(table.p)
        table["positive_gate"] = (table.p_holm<.05) & (table.delta_days>0) & (table.min_leave_one_out>0)
        if name == "primary":
            assert len(table)==10
        write_table(table,out/f"{name}.tsv")
        if name == "screen":
            write_table(table[table.start_month>=16],out/"late_start.tsv")
    write_table(sites,out/"site.tsv")
    write_table(jackknife,out/"leave_one_site_out.tsv")
    write_table(sensitivity,out/"sensitivity.tsv")
    print(f"{len(mice)} unique mice, {len(audit)} cohorts, {len(screen)} screening comparisons, {len(primary)} primary tests")


if __name__ == "__main__":
    main()
