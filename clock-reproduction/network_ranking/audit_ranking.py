"""Recalculate the published candidate rank sums in Supplementary Table 3."""

import argparse
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path
from statistics import median

import openpyxl


SOURCE_SHA256 = "4bf40d95058d6d60e76cc203282448a28659cf5ae0b49d63a18f3a331fce4ece"
DIRECTORY = Path(__file__).resolve().parent


def load_records(source):
    digest = hashlib.sha256(source.read_bytes()).hexdigest()
    if digest != SOURCE_SHA256:
        raise ValueError(f"Unexpected source SHA-256: {digest}")
    workbook = openpyxl.load_workbook(source, read_only=True, data_only=True)
    try:
        iterator = iter(workbook["Sheet1"].values)
        headers = next(row for row in iterator if row[0] == "gene_symbol")
        records = []
        for values in iterator:
            if values[0] is None:
                continue
            row = dict(zip(headers, values))
            for col in ("ag_ DEGscore", "d_ DEGscore", "ag_rank", "d_rank", "ag_ns", "d_ns", "Borda"):
                if row[col] == "NA":
                    row[col] = None
                elif not isinstance(row[col], (int, float)):
                    raise ValueError(f"Unexpected value for {row['gene_symbol']} in {col}: {row[col]!r}")
            records.append(row)
    finally:
        workbook.close()
    if len({row["gene_symbol"] for row in records}) != len(records):
        raise ValueError("Repeated gene symbol in Supplementary Table 3")
    return records


def check_ranks(records):
    for row in records:
        a, d = row["ag_rank"], row["d_rank"]
        both = a is not None and d is not None
        row["recalculated_borda"] = a + d if both else None
        row["audit"] = "matched" if both else "missing component"
        if row["recalculated_borda"] != row["Borda"]:
            raise ValueError(f"Disagreement for {row['gene_symbol']}")
        row["rank_within_selected_candidates"] = None
    candidates = [r for r in records if r["Library category"] == "Candidate"]
    sums = [r["Borda"] for r in candidates if r["Borda"] is not None]
    for row in candidates:
        if row["Borda"] is not None:
            # Competition ranking: equal sums share the same rank.
            row["rank_within_selected_candidates"] = 1 + sum(s < row["Borda"] for s in sums)
    return candidates


def export(path, rows):
    with path.open("w", encoding="utf-8", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workbook", type=Path,
                        default=DIRECTORY.parent / "study_tables" / "input" / "43587_2026_1234_MOESM6_ESM.xlsx")
    parser.add_argument("--output", type=Path, default=DIRECTORY / "results")
    args = parser.parse_args()
    records = load_records(args.workbook)
    candidates = check_ranks(records)
    args.output.mkdir(parents=True, exist_ok=True)
    export(args.output / "screen_library.tsv", records)
    order = lambda r: (r["Borda"] is None, r["Borda"], r["gene_symbol"])
    export(args.output / "selected_candidates.tsv", sorted(candidates, key=order))
    result = {
        "source_sha256": SOURCE_SHA256,
        "published_rows": len(records),
        "candidate_rows": len(candidates),
        "candidate_strata": dict(Counter(r["DEG"] for r in candidates)),
        "matched_rank_sums": sum(r["audit"] == "matched" for r in records),
        "missing_components": [r["gene_symbol"] for r in records if r["audit"] != "matched"],
        "source_borda_is_ordinal_rank": False,
        "candidate_sum_range": [min(r["Borda"] for r in candidates), max(r["Borda"] for r in candidates)],
        "candidate_sum_median": median(r["Borda"] for r in candidates),
        "SRSF1": next(r for r in candidates if r["gene_symbol"] == "SRSF1"),
    }
    (args.output / "audit.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
