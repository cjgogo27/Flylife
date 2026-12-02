"""Audit recorded deaths and bound the Kaplan-Meier median with undated censoring."""
import csv
from collections import Counter
from hashlib import sha256
from io import BytesIO
from math import ceil
from pathlib import Path
import re
from statistics import mean
from zipfile import ZipFile

from openpyxl import load_workbook


def export(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def table(archive, panel):
    data = archive.read(f"Figure 5/5{panel}/5{panel}.xlsx")
    book = load_workbook(BytesIO(data), read_only=True, data_only=True)
    return list(book.active.values)


def main():
    folder = Path(__file__).resolve().parent
    source = folder/"44321_2025_265_MOESM6_ESM.zip"
    print("Fig5 SHA256", sha256(source.read_bytes()).hexdigest())
    groups, medians, events, function = {}, [], [], []
    with ZipFile(source) as archive:
        for panel in "ABCD":
            rows = table(archive, panel)
            for j, header in enumerate(rows[0][1:],1):
                if not header:
                    continue
                found = re.fullmatch(r"(.+)\s+\(n=(\d+)\)", " ".join(header.split()))
                assert found, header
                arm, n = found.group(1), int(found.group(2))
                values = [(r[0],r[j]) for r in rows[1:] if r[j] is not None]
                assert all(flag == 1 and isinstance(day,int) for day,flag in values)
                dates=sorted(d for d,_ in values)
                if arm in groups:
                    assert groups[arm] == (n,dates)
                    continue
                groups[arm]=n,dates
                for day,count in sorted(Counter(dates).items()):
                    events.append(dict(arm=arm,day=day,observed_deaths=count))
                # If censoring precedes all deaths the remaining risk set has d animals.
                # If censoring follows all deaths the initial risk set remains n.
                # Earlier censoring lowers KM at every observed death time.
                d=len(dates)
                assert 0<d<=n and d>=ceil(n/2)
                lo = dates[ceil(d/2)-1]
                hi = dates[ceil(n/2)-1]
                medians.append(dict(panel=panel,arm=arm,initial_n=n,recorded_deaths=d,
                                    undated_n=n-d,earliest_KM_median=lo,latest_KM_median=hi))
        for panel in "GHI":
            rows=table(archive,panel)
            header=rows[0]
            split=header.index("2c")
            for row in rows[1:]:
                for arm, values in [("control",row[1:split]),("2c",row[split:])]:
                    nums=[x for x in values if isinstance(x,(float,int))]
                    function.append(dict(panel=panel,day=row[0],arm=arm,reported_values=len(nums),mean=mean(nums)))
    export(folder/"median_bounds.tsv",medians)
    export(folder/"observed_deaths.tsv",events)
    export(folder/"movement_summary.tsv",function)
    print("Unique conditions",len(groups))
    print(*medians[:4],sep="\n")
    print("Movement, day 21", [r for r in function if r["day"]=="D21"])


if __name__=="__main__":
    main()
