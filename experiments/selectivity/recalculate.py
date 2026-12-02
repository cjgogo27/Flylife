"""Recalculate selectivity from the source workbook and check raw curves at 50%."""
import csv
from math import isclose
from pathlib import Path
from statistics import mean
import sys
from xml.etree import ElementTree as ET
from zipfile import ZipFile


def cells(archive, name):
    workbook = ET.fromstring(archive.read("xl/workbook.xml"))
    sheet = next(s for s in workbook.findall(".//{*}sheet") if s.get("name") == name)
    rid = sheet.get("{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id")
    rels = ET.fromstring(archive.read("xl/_rels/workbook.xml.rels"))
    target = next(r.get("Target") for r in rels if r.get("Id") == rid)
    root = ET.fromstring(archive.read("xl/"+target))
    shared = ET.fromstring(archive.read("xl/sharedStrings.xml"))
    strings = ["".join(t.text or "" for t in item.findall(".//{*}t")) for item in shared]
    result = {}
    for cell in root.findall(".//{*}c"):
        val = cell.findtext("{*}v")
        if val is not None:
            result[cell.get("r")] = strings[int(val)] if cell.get("t") == "s" else float(val)
    return result


def export(path, records):
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, records[0], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(records)


def midpoint(rows):
    # Interpolate measured 50% response on the log concentration axis.
    brackets = [(a,b) for a,b in zip(rows,rows[1:]) if a[1] <= 50 < b[1]]
    if len(brackets) != 1:
        raise ValueError("Expected exactly one ascending crossing: " + str(rows))
    (x0,y0),(x1,y1)=brackets[0]
    log_fm = x0 + (50-y0)*(x1-x0)/(y1-y0)
    return 10**log_fm / 1000


def main():
    here = Path(__file__).resolve().parent
    path = Path(sys.argv[1]) if len(sys.argv)>1 else here / "source_worksheet_xml.zip"
    rep, curves = [], []
    with ZipFile(path) as z:
        tab = cells(z, "Fig. 1f")
        panels = {k:cells(z,f"Fig. 1{p}") for k,p in (("C1","d"),("C2","e"))}
        for rnum, ident in enumerate("CDEF"):
            for drug, c1, c2, row_ratio, col_start, row_start in [("rapamycin",3,7,12,1,2),("DL001",4,8,13,13,13)]:
                a,b = tab[f"{ident}{c1}"]/1000,tab[f"{ident}{c2}"]/1000
                assert isclose(b/a,tab[f"{ident}{row_ratio}"])
                rec = dict(replicate=rnum+1, compound=drug, c1_pM=a, c2_pM=b, selectivity=b/a)
                for pathway, data in panels.items():
                    entries = []
                    for row in range(row_start,row_start+11):
                        cols = [chr(ord("A")+col_start+rnum*3+i) for i in range(3)]
                        logc = data[f"A{row}"]
                        tech = [data[f"{col}{row}"] for col in cols]
                        entries.append((logc,mean(tech)))
                        curves.append(dict(replicate=rnum+1,compound=drug,pathway=pathway,log10_concentration_fM=logc, technical1=tech[0],technical2=tech[1],technical3=tech[2]))
                    rec["interpolated_"+pathway+"_pM"] = midpoint(sorted(entries))
                rec["interpolated_selectivity"] = rec["interpolated_C2_pM"]/rec["interpolated_C1_pM"]
                rep.append(rec)
    export(here/"replicate_selectivity.tsv",rep)
    export(here/"dose_curves.tsv",curves)
    avg = {drug:{k:mean(r[k] for r in rep if r["compound"]==drug) for k in ("c1_pM","c2_pM","selectivity","interpolated_selectivity")} for drug in ("rapamycin","DL001")}
    print("Means by biological replicate",avg)
    for stat in ("selectivity","interpolated_selectivity"):
        print(stat,"fold improvement",avg["DL001"][stat]/avg["rapamycin"][stat])


if __name__=="__main__":
    main()
