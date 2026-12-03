"""Source-workbook repeat diagnostics with structural split and dose gates before outcome access."""
import csv
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path
from xml.etree import ElementTree as ET
import zipfile

import numpy as np
from openpyxl import load_workbook
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1]/"data"
XLSX = DATA/"external_sources"/"ACEL-24-e14424-s002.xlsx"
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"


def write_rows(name, rows):
    with (HERE/name).open("w", newline="", encoding="utf-8") as f:
        writer=csv.DictWriter(f, fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def load_rows(pool):
    # xl columns A-H are identity and design metadata. The gate is constructed
    # without reading any outcome columns or using replay_oracle.csv.
    wb=load_workbook(XLSX,read_only=True,data_only=True)
    rows=[]
    audit={}
    try:
        for diet in ["Live","UV"]:
            sheet=wb["Figure7_Screen_"+diet]
            header=next(sheet.values)
            assert header[10:12]==("MedianControl","MedianTreated")
            qualified={}
            other_doses=defaultdict(set)
            for n,(compound,dose,vehicle,genotype,date,temp,bacteria,stage) in enumerate(
                sheet.iter_rows(min_row=2,max_col=8,values_only=True),2):
                compound=str(compound).lower().strip()
                if compound not in pool or genotype!="N2" or stage!="L4" or bacteria!=diet or temp!=20:
                    continue
                if str(dose).strip()!="10uM":
                    other_doses[compound].add(str(dose))
                    continue
                qualified[n]=dict(compound=compound,diet=diet,date=date.date().isoformat(),
                                  vehicle=vehicle,source_row=n)
            registered=frozenset(qualified)
            with zipfile.ZipFile(XLSX) as book, book.open(sheet._worksheet_path) as xml:
                for event, row in ET.iterparse(xml,events=("end",)):
                    if row.tag!=NS+"row":
                        continue
                    n=int(row.get("r"))
                    if n in registered:
                        meta=qualified.pop(n)
                        ctrl=float(row.find(f"{NS}c[@r='K{n}']/{NS}v").text)
                        treat=float(row.find(f"{NS}c[@r='L{n}']/{NS}v").text)
                        if not (np.isfinite([ctrl,treat]).all() and ctrl>0 and treat>0):
                            raise ValueError("Invalid observed median")
                        rows.append(dict(**meta,control_median_days=ctrl,treated_median_days=treat,
                                         effect_pp=100*(treat/ctrl-1)))
                    row.clear()
            if qualified:
                raise ValueError("Missing source rows")
            audit[diet]=dict(eligible_rows=len(registered),outcome_cells_decoded=2*len(registered),
                             other_dose_compounds=len(other_doses),
                             other_dose_labels=sorted(set().union(*other_doses.values())))
    finally:
        wb.close()
    return rows,audit


def correlation(a,b):
    if len(a)<3 or len(np.unique(a))<2 or len(np.unique(b))<2:
        return None
    return float(spearmanr(a,b).statistic)


def compare(a,b):
    a=np.asarray(a); b=np.asarray(b)
    sx=np.where(abs(a)<1e-9,0,np.sign(a))
    sy=np.where(abs(b)<1e-9,0,np.sign(b))
    nz=(sx!=0)&(sy!=0)
    rho=correlation(a,b)
    jack=[]
    if len(a)>=4:
        for i in range(len(a)):
            r=correlation(np.delete(a,i),np.delete(b,i))
            if r is not None:jack.append(r)
    return dict(n=len(a),spearman=rho,
                spearman_drop_one_range=[min(jack),max(jack)] if jack else None,
                nonzero_pairs=int(nz.sum()),agreement_both_nonzero=int(((sx==sy)&nz).sum()),
                agreement_all_categories=int((sx==sy).sum()),
                sign_table={str((int(x),int(y))):int(((sx==x)&(sy==y)).sum()) for x in (-1,0,1) for y in (-1,0,1)},
                first_mean_pp=float(a.mean()),next_mean_pp=float(b.mean()),
                mean_absolute_difference_pp=float(np.abs(b-a).mean()),
                median_absolute_difference_pp=float(np.median(np.abs(b-a))),
                median_signed_change_pp=float(np.median(b-a)))


def main():
    with np.load(DATA/"features.npz",allow_pickle=False) as raw:
        pool=set(raw["ids"][raw["split"]=="pool"].astype(str))
    if len(pool)!=120:raise ValueError("Changed development split")
    if hashlib.sha256(XLSX.read_bytes()).hexdigest()!="72f83d9adba4d48ba1c4ba8847c52b47a3459ac1d39d00ca802f0837e62f497f":
        raise ValueError("Changed source workbook")
    rows, audit=load_rows(pool)
    records=[]
    effects={}
    vehicles={}
    for diet in ["Live","UV"]:
        by_id=defaultdict(list)
        for r in rows:
            if r["diet"]==diet:
                by_id[r["compound"]].append(r)
        assert set(by_id)==pool
        any_vehicle_count=0
        repeated_strata=0
        date_hist=Counter()
        for name,group in sorted(by_id.items()):
            all_dates={r["date"] for r in group}
            any_vehicle_count+=len(all_dates)>1
            effects[(diet,name)]=float(np.mean([r["effect_pp"] for r in group]))
            vehicle_dates=defaultdict(lambda:defaultdict(list))
            for r in group:
                vehicle_dates[r["vehicle"]][r["date"]].append(r["effect_pp"])
            vehicles[(diet,name)]=sorted(vehicle_dates)
            repeats=sorted((v for v,d in vehicle_dates.items() if len(d)>1),key=lambda v:(-len(vehicle_dates[v]),v))
            repeated_strata+=len(repeats)
            date_hist[len(all_dates)]+=1
            if not repeats:continue
            v=repeats[0]
            dates=sorted(vehicle_dates[v])
            date_means=[float(np.mean(vehicle_dates[v][d])) for d in dates]
            records.append(dict(compound=name,diet=diet,vehicle=v,n_distinct_dates=len(dates),first_date=dates[0],
                                later_dates="|".join(dates[1:]),first_pp=date_means[0],later_mean_pp=np.mean(date_means[1:])))
        sub=[r for r in records if r["diet"]==diet]
        audit[diet].update(different_dates_any_vehicle=any_vehicle_count,exact_vehicle_repeat_series=repeated_strata,
                           distinct_dates_histogram=dict(sorted(date_hist.items())),
                           first_vs_later=compare([r["first_pp"] for r in sub],[r["later_mean_pp"] for r in sub]))
    cross=[dict(compound=n,live_pp=effects["Live",n],uv_pp=effects["UV",n],
                live_vehicles="|".join(vehicles["Live",n]),uv_vehicles="|".join(vehicles["UV",n])) for n in sorted(pool)]
    audit["cross_diet"]=compare([r["live_pp"] for r in cross],[r["uv_pp"] for r in cross])
    audit["cross_diet"]["different_vehicle_sets"]=sum(r["live_vehicles"]!=r["uv_vehicles"] for r in cross)
    write_rows("repeat_pairs.csv",records)
    write_rows("within_pool_sources.csv",rows)
    write_rows("cross_diet.csv",cross)
    (HERE/"summary.json").write_text(json.dumps(audit,indent=2,allow_nan=False),encoding="utf-8")
    for diet in ("Live","UV"):
        desc=audit[diet]["first_vs_later"]
        print(diet,"rows",audit[diet]["eligible_rows"],"repeat",desc)
    print("cross",audit["cross_diet"])


if __name__=="__main__":
    main()
