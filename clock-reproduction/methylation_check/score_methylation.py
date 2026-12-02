"""Audit Horvath Skin & Blood methylation contrasts in the human wash-off cohort."""

import argparse
import csv
import gzip
import hashlib
import json
import math
import re
from collections import Counter
from pathlib import Path
from statistics import mean


HERE = Path(__file__).resolve().parent
GEO_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE326nnn/GSE326022/suppl/GSE326022_S9-S20_Processed.txt.gz"


def read_metadata():
    series = (HERE / "series.soft").read_text(encoding="utf-8")
    order = re.findall(r"^!Series_sample_id = (GSM\d+)$", series, re.MULTILINE)
    samples = {}
    for record in (HERE / "sample.soft").read_text(encoding="utf-8").split("^SAMPLE = ")[1:]:
        gsm = record.splitlines()[0]
        title = re.search(r"^!Sample_title = (.+)$", record, re.MULTILINE).group(1)
        if "5d-ON/2d-OFF" not in title:
            continue
        donor, gene, rep = re.search(r"^(M\d+) line with Dox-inducible (\w+) transgene,.* Rep(\d+)$", title).groups()
        slide, position = re.search(r"_(\d{12})_(R\d+C\d+)_Grn.idat.gz", record).groups()
        column = f"S{order.index(gsm) + 1}"
        samples[column] = dict(column=column, gsm=gsm, donor=donor,
                               group="BFP" if gene == "mTagBFP2" else gene, replicate=int(rep),
                               slide=slide, position=position)
    if set(samples) != {f"S{x}" for x in range(9, 21)}:
        raise ValueError("Unexpected GEO series sample order or wash-off sample count")
    return samples


def write_dicts(filename, records):
    with filename.open("w", encoding="utf-8", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(records[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(records)


def read_betas(path, weights, metadata, compact_file):
    is_gzip = path.suffix == ".gz"
    selected = {}
    total_rows = 0
    opener = gzip.open if is_gzip else open
    with opener(path, "rt", encoding="utf-8-sig") as fp:
        columns = fp.readline().strip().split("\t")
        if columns[0] == "CpG":
            columns = columns[1:]
        if len(columns) != len(metadata) or set(columns) != set(metadata):
            raise ValueError(f"Cannot align columns: {columns}")
        for line in fp:
            total_rows += 1
            name, _, rest = line.rstrip("\r\n").partition("\t")
            if name not in weights:
                continue
            if name in selected:
                raise ValueError(f"Duplicate CpG requires an explicit probe aggregation policy: {name}")
            values = rest.split("\t")
            if len(values) != len(columns):
                raise ValueError(f"Unexpected number of beta values for {name}")
            selected[name] = [float(x) if x not in {"NA", "NaN", "", "nan"} else None for x in values]
            if any(x is not None and not math.isfinite(x) for x in selected[name]):
                raise ValueError(f"Nonfinite processed value at {name}")
    if not selected:
        raise ValueError("No matching clock sites")
    if is_gzip:
        compact_rows = [dict(CpG=name, **dict(zip(columns, values))) for name, values in selected.items()]
        write_dicts(compact_file, compact_rows)
    return columns, selected, total_rows


def inverse_age(x):
    return 21 * math.exp(x) - 1 if x < 0 else 21 * x + 20


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--matrix", type=Path, default=HERE / "clock_betas.tsv")
    args = parser.parse_args()
    with (HERE / "coefs_fixed").open(encoding="utf-8") as fp:
        weights = {r["CpGmarker"]: float(r["CoefficientTraining"]) for r in csv.DictReader(fp)}
    if len(weights) != 391:
        raise ValueError("Expected 391 Skin & Blood CpGs")
    metadata = read_metadata()
    columns, betas, nrows = read_betas(args.matrix, weights, metadata, HERE / "clock_betas.tsv")
    complete = {g: v for g, v in betas.items() if all(x is not None for x in v)}
    missing = sorted(set(weights) - set(complete))
    absent = sorted(set(weights) - set(betas))
    partial = sorted(set(missing) - set(absent))
    if missing:
        raise ValueError(f"Cannot reproduce full 391-site clock. Missing {len(missing)} sites.")
    flagged = {g for g, v in complete.items() if any(not 0 <= x <= 1 for x in v)}
    invalid = [dict(probe=g, column=columns[i], processed_beta=v)
               for g in sorted(flagged) for i,v in enumerate(complete[g]) if not 0 <= v <= 1]
    if invalid:
        write_dicts(HERE / "out_of_range.tsv", invalid)
    scores = []
    for i, sample in enumerate(columns):
        observed = -0.447119319 + sum(weights[g] * values[i] for g, values in complete.items())
        clipped = -0.447119319 + sum(weights[g] * min(1.0, max(0.0, v[i])) for g, v in complete.items())
        neutral = -0.447119319 + sum(weights[g] * (0.5 if g in flagged else v[i]) for g, v in complete.items())
        scores.append(dict(**metadata[sample], linear_score=observed, age_as_deposited=inverse_age(observed),
                           age_clipped=inverse_age(clipped), age_flagged_probe_fixed_half=inverse_age(neutral)))
    write_dicts(HERE / "sample_scores.tsv", scores)
    contrasts = []
    for donor in sorted({r["donor"] for r in scores}):
        donor_rows = [r for r in scores if r["donor"] == donor]
        if Counter(r["group"] for r in donor_rows) != Counter({"SRSF1":2, "BFP":2}):
            raise ValueError(f"Expected two replicates in each group for {donor}")
        paired = []
        for slide in sorted({r["slide"] for r in donor_rows}):
            same_slide = [r for r in donor_rows if r["slide"] == slide]
            if len(same_slide) != 2 or {r["group"] for r in same_slide} != {"SRSF1", "BFP"}:
                raise ValueError(f"Unmatched slide for {donor}")
            t = next(r for r in same_slide if r["group"] == "SRSF1")
            c = next(r for r in same_slide if r["group"] == "BFP")
            paired.append((t, c))
        delta = {k: mean(t[k] - c[k] for t,c in paired) for k in
                 ("age_as_deposited", "age_clipped", "age_flagged_probe_fixed_half")}
        contrasts.append(dict(donor=donor, paired_slides=len(paired), **delta))
    write_dicts(HERE / "donor_contrasts.tsv", contrasts)
    report = {"clock_sites":len(weights), "assayed_sites":len(betas), "complete_sites":len(complete),
              "absent_sites":absent, "partial_sites":partial, "out_of_range":invalid, "groups":contrasts,
              "GEO_source":GEO_URL, "series_accession":"GSE326022",
              "source_mapping":"S number inferred from GEO Series_sample_id ordinal; matched by S label, not stored matrix column position",
              "coefficient_sha256":hashlib.sha256((HERE / "coefs_fixed").read_bytes()).hexdigest()}
    if args.matrix.suffix == ".gz":
        report["processed_matrix_rows"] = nrows
        with args.matrix.open("rb") as fp:
            digest = hashlib.sha256()
            for block in iter(lambda: fp.read(1 << 20), b""):
                digest.update(block)
        report["processed_matrix_sha256"] = digest.hexdigest()
        (HERE / "source_audit.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
