"""Recalculate donor-level differences from the reproduced Clock application TSV."""
import argparse
import csv
import hashlib
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean


def save(path, records):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, list(records[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def main():
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=here.parents[1] / "clock-reproduction" / "results" / "applied.tsv")
    parser.add_argument("--out", type=Path, default=here)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    with args.input.open(encoding="utf-8-sig", newline="") as stream:
        records = list(csv.DictReader(stream, delimiter="\t"))
    checksum = hashlib.sha256(args.input.read_bytes()).hexdigest()
    by_arm = defaultdict(list)
    audits, selected, effects = [], [], []
    for row in records:
        lib, line, gene = (row[k] for k in ("LIB", "Line", "Gene"))
        if lib == "LIB049469":
            arm = gene
        elif lib == "LIB048130" and line in {"AG04054B", "AG08433C"}:
            arm = gene
        elif lib == "LIBSRR176804":
            arm, line = line, "2DD"
        elif lib == "LIBSRR178756" and line in {"C1", "C2"}:
            arm, origin = row["Comment"].split(";")
            assert origin == "control"
        else:
            continue
        selected.append(dict(LIB=lib, sample=row["SampleID"], line=line, donor_age=row["Line_age"], passage=row["Passage"], arm=arm, set=row["Set"], score=row["Preds"]))
        by_arm[lib, line, arm].append(row)

    def compare(lib, line, treated, control):
        t, c = by_arm[lib, line, treated], by_arm[lib, line, control]
        tmean, cmean = (mean(float(row["Preds"]) for row in arm) for arm in (t,c))
        effects.append(dict(LIB=lib, line=line, treatment=treated, comparator=control,
                            n_treat=len(t), n_ref=len(c), mean_treat=round(tmean,6), mean_ref=round(cmean,6),
                            difference=round(tmean-cmean,6), reference_set=",".join(sorted({r["Set"] for r in c}))))

    for line in ("AG04054B", "AG08433C"):
        compare("LIB048130", line, "Rapa", "NTg")
    for line in ("AG11557A", "AG05192B", "AG05271B", "AG04064B"):
        for hour in (24,48,72):
            compare("LIB049469", line, f"Rapa_{hour}", "NTg")
    for control in ("prolif","quiescent"):
        compare("LIBSRR176804","2DD","rapamycin",control)
    for line in ("C1", "C2"):
        for arm in ("AICAR","chloramphenicol","resveratrol"):
            compare("LIBSRR178756",line,arm,"DMSO")
    assert len(selected)==42 and len(effects)==22
    for lib in ("LIB048130","LIB049469","LIBSRR176804","LIBSRR178756","LIBSRR150962","LIBERR270009","LIBSRR275112"):
        counts=Counter(r["Set"] for r in records if r["LIB"]==lib)
        audits.append(dict(LIB=lib,Train=counts["Train"],Test=counts["Test"],Application=counts["Application"]))
    save(args.out/"sample_scores.tsv", selected)
    save(args.out/"paired_effects.tsv", effects)
    save(args.out/"library_splits.tsv", audits)
    print("input SHA256",checksum)
    for row in effects:
        print(row["LIB"],row["line"],row["treatment"],row["comparator"],row["difference"])
    for hour in (24,48,72):
        differences=[r["difference"] for r in effects if r["treatment"]==f"Rapa_{hour}"]
        print(f"Rapa_{hour} unweighted donor mean", round(mean(differences),6))


if __name__ == "__main__":
    main()
