"""Aggregate culture repeats before computing matched donor-line differences."""
import csv
from collections import defaultdict
from pathlib import Path
from statistics import mean

root = Path(__file__).resolve().parents[1]
out = root / "results"
def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))
def write(filename, rows):
    with (out / filename).open("w", newline="") as f:
        table = csv.DictWriter(f, rows[0].keys(), delimiter="\t")
        table.writeheader()
        table.writerows(rows)

metadata = {r["sample"]: r for r in read(root / "inputs" / "sample_sheet.tsv")}
cells = defaultdict(list)
scores = {}
for row in read(out / "scores.tsv"):
    sample = row["sample"]
    meta = metadata[sample]
    config = (row["source"], row["impute"], row["library"])
    cell = (int(meta["age"]), int(meta["day"]), meta["treatment"])
    cells[(config, cell)].append(float(row["score"]))
    scores[(sample,*config)] = float(row["score"])
configs = sorted(set(c for c,s in cells))
pairs = [("2c","DMSO"), ("7c","DMSO"), ("2c","7c")]
donor_rows, panel_rows, vehicle_rows = [], [], []
for source, impute, lib in configs:
    config = (source, impute, lib)
    common = dict(source=source, impute=impute, library=lib)
    for day in (6,14):
        available = {}
        for age in (22,23,56,83):
            values = cells[(config,(age,day,"DMSO"))]
            if values:
                available[age] = mean(values)
                vehicle_rows.append(dict(**common, day=day, donor_line_age=age, n_samples=len(values),
                                         vehicle_mean_score=mean(values)))
        for test, ref in pairs:
            diffs = []
            for age in (56,83):
                a = cells[(config,(age,day,test))]
                b = cells[(config,(age,day,ref))]
                if a and b:
                    delta = mean(a)-mean(b)
                    diffs.append(delta)
                    donor_rows.append(dict(**common, day=day, test=test, comparator=ref, donor_line_age=age,
                        n_test=len(a), n_comparator=len(b), test_score=mean(a), comparator_score=mean(b), delta=delta))
            if diffs:
                panel_rows.append(dict(**common, day=day, test=test, comparator=ref, n_lines=len(diffs),
                    mean_line_delta=mean(diffs), min_line_delta=min(diffs), max_line_delta=max(diffs),
                    n_negative=sum(d<0 for d in diffs)))
write("line_deltas.tsv",donor_rows)
write("timepoint_deltas.tsv",panel_rows)
write("vehicle_controls.tsv",vehicle_rows)
cross = []
for (sample, source, mode, lib), val in scores.items():
    if source=="dee2":
        ref = scores[(sample,"archs4",mode,lib)]
        cross.append(dict(sample=sample,impute=mode,library=lib,archs4=ref,dee2=val,dee2_minus_archs4=val-ref))
write("same_sample_cross_pipeline.tsv",cross)
for row in panel_rows:
    if row["source"]=="archs4" and row["impute"]=="training_mean" and row["library"]=="mRNA":
        print(row)
