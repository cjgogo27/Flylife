"""Make machine-readable reference rows from four published workbooks."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

from openpyxl import load_workbook

HASHES = {
    7:"10c40e53a07e255b15a234d2eba26ad8693f828e533ed279e0091f71030bf375",
    13:"a3c582c669e314f5e0f90c2da4582459554d0310925fed9fabcac302de5f18f3",
    14:"900c7bcd06013464e21c3910a1e89fec3b39dfba5288cf636d91fa426fe82901",
    15:"ccc325183e166fcd7adf23f853b76a90337e7d4fc49ad165a5c1b5aee0a069a3",
}


def rows(folder, number, sheet, header=1):
    file = folder / f"43587_2026_1234_MOESM{number}_ESM.xlsx"
    if hashlib.sha256(file.read_bytes()).hexdigest() != HASHES[number]:
        raise ValueError(f"Unexpected digest for {file}")
    book = load_workbook(file, read_only=True, data_only=True)
    try:
        data = iter(book[sheet].iter_rows(min_row=header, values_only=True))
        keys = next(data)
        return [dict(zip(keys,row)) for row in data if row[0] is not None]
    finally:
        book.close()


def write_tsv(path, records):
    with path.open("w", encoding="utf-8", newline="") as f:
        table = csv.DictWriter(f, fieldnames=list(records[0]), delimiter="\t")
        table.writeheader()
        table.writerows(records)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbooks", type=Path)
    args = parser.parse_args()
    out = Path(__file__).resolve().parent / "reference"
    out.mkdir(exist_ok=True)
    reference = []
    for number, panel in [(14,"2d"),(15,"3a")]:
        for row in rows(args.workbooks, number, panel):
            reference.append(dict(panel=panel, SampleID=row["SampleID"], Line=row["Line"], Gene=row["Gene"],
                             Replicate=row["Replicate"], Passage=row["Passage"], published=row["Predicted_age"]))
    for row in rows(args.workbooks,7,"Predicted ages",6):
        reference.append(dict(panel="S4", SampleID="", Line=row["Line"], Gene=row["Gene"],
                         Replicate=row["Replicate"], Passage=row["Passage"], published=row["Predicted age (years)"]))
    write_tsv(out / "perturbation.tsv",reference)
    write_tsv(out / "model.tsv",rows(args.workbooks,13,"1c"))
    (out / "workbooks.json").write_text(json.dumps(HASHES,indent=2),encoding="utf-8")


if __name__ == "__main__":
    main()

