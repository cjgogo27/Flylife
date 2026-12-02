"""Compare exported Clock ages to the authors' public per-row, panel and model data."""
import argparse
import csv
import json
import math
import re
from collections import defaultdict
from pathlib import Path
from statistics import mean, median


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def norm_gene(x):
    return "mTagBFP2" if x in ("BFP", "mTagBFP2") else x


def screen_key(row):
    return (row["Line"], norm_gene(row["Gene"]), str(row["Replicate"]), str(row["Passage"]))


def scores(rows):
    res = {}
    for group in ("Train", "Test"):
        pairs = [(float(r["Line_age"]),float(r["Preds"])) for r in rows if r["Set"] == group]
        if not pairs:
            res[group] = {"n": 0}
            continue
        errors = [abs(predicted - age) for age,predicted in pairs]
        res[group] = {"n":len(errors), "mean_absolute_error_years":mean(errors),
                       "median_absolute_error_years":median(errors),
                       "root_mean_squared_error_years":math.sqrt(mean(e*e for e in errors))}
    return res


def verify(work, ref):
    data = read(work / "applied.tsv")
    byid = {r["SampleID"]:r for r in data}
    if len(data)!=len(byid):
        raise ValueError("Nonunique sample IDs in model predictions")
    bykey = defaultdict(list)
    for row in data:
        # R merge adds .x/.y to colliding IDs. Select the verified screen
        # library for suffixed IDs, never the later namesake library.
        is_screen_id = re.fullmatch(r"[ABC]\d+", row["SampleID"])
        screen_collision = (re.fullmatch(r"[ABC]\d+\.x", row["SampleID"])
                            and row.get("LIB") == "LIB052667")
        if is_screen_id or screen_collision:
            bykey[screen_key(row)].append(row)
    checked = []
    for r in read(ref / "perturbation.tsv"):
        if r["SampleID"]:
            candidate = byid.get(r["SampleID"])
            hits = [] if candidate is None else [candidate]
        else:
            hits = bykey[screen_key(r)]
        status = ("matched" if len(hits) == 1 else ("ambiguous" if hits else "missing"))
        row = hits[0] if len(hits) == 1 else {}
        # Explicit IDs must agree with the biological metadata in the source sheet.
        if row and screen_key(row)!=screen_key(r):
            status = "metadata_mismatch"
        delta = float(row["Preds"]) - float(r["published"]) if status=="matched" else ""
        checked.append(dict(**r, matched_id=row.get("SampleID",""), recalculated=row.get("Preds",""),
                            status=status,difference_years=delta))
    with (work / "sample_comparison.tsv").open("w",encoding="utf-8",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(checked[0]),delimiter="\t")
        writer.writeheader()
        writer.writerows(checked)
    panels = {}
    for panel in ("S4","2d","3a"):
        subset=[r for r in checked if r["panel"]==panel]
        errors=[abs(r["difference_years"]) for r in subset if r["status"]=="matched"]
        panels[panel]={"published_rows":len(subset),"matched":len(errors),
                       "mean_absolute_discrepancy_years":mean(errors) if errors else None,
                       "max_absolute_discrepancy_years":max(errors) if errors else None}
    reconstructed=scores(read(work/"validation_predictions.tsv"))
    reference=scores(read(ref/"model.tsv"))
    process_files = (work/"selected_processes.txt", work/"fixed_processes.txt")
    processes_available = all(path.is_file() for path in process_files)
    selected, fixed = [set(path.read_text().splitlines()) if path.is_file() else set()
                       for path in process_files]
    summary={"per_panel":panels, "model_recalculated":reconstructed, "model_fig1c":reference,
             "process_selection_compared":processes_available,
             "fixed_but_not_selected":sorted(fixed-selected) if processes_available else None,
             "selected_but_not_fixed":sorted(selected-fixed) if processes_available else None}
    # Report discrepancies numerically without imposing a success threshold not specified by the authors.
    all_mapped=all(v["matched"]==v["published_rows"] for v in panels.values())
    cohort_counts_match=all(reconstructed[k]["n"]==reference[k]["n"] for k in reference)
    summary["all_reference_rows_mapped"]=all_mapped
    summary["cohort_counts_match"]=cohort_counts_match
    result=json.dumps(summary,indent=2,allow_nan=False)
    (work/"comparison.json").write_text(result+"\n",encoding="utf-8")
    print(result)
    if not all_mapped or not cohort_counts_match:
        raise SystemExit("Incomplete alignment: see sample_comparison.tsv and comparison.json")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work",type=Path)
    parser.add_argument("--reference",type=Path,default=Path(__file__).resolve().parent/"reference")
    args=parser.parse_args()
    verify(args.work,args.reference)

