"""Check all Phelps Fig. 3 and Fig. S3 rows against their contemporary single-drug measurements."""
from pathlib import Path
import json
import re
import pandas as pd

ROOT=Path(__file__).resolve().parent
CRITERIA=["Start Date","Temperature (ºC)","Genotype","diet","stage","Solvent Conc.","NControl","MedianControl","90%MaxControl"]
def convert(text):
    m=re.fullmatch(r"([0-9.]+)\s*(um|mm|μm|µm)",str(text).strip().lower())
    return round(float(m[1])*(1000 if m[2]=="mm" else 1),7) if m else None

def name(t):
    return str(t).lower().strip().replace("ly-294002 hcl","ly-294002")
def load():
    w=pd.ExcelFile(ROOT/"phelps_s1.xlsx")
    data=[]
    for sheet in ["Figure3_Combos","Figure1_Live","Figure2_UV","Figure7_Screen_Live","Figure7_Screen_UV"]:
        df=w.parse(sheet)
        df=df.rename(columns={"Drug [Drug 1 + Drug 2]":"Drug","Conc. [Drug 1 + Drug 2]":"Conc.","OP50 Diet":"diet","Diet":"diet",
                    "Drug AdministrationStage":"stage","Drug Administration Stage":"stage"})
        df["sheet"]=sheet;df["excel_row"]=df.index+2
        data.append(df)
    return pd.concat(data,ignore_index=True)

def main():
    all_data=load(); comb=all_data[all_data.sheet.eq("Figure3_Combos") & all_data.Drug.str.contains(" \\+ ",na=False)]
    single=all_data[~all_data.Drug.str.contains(" \\+ ",na=False)].copy()
    single["key"]=single.Drug.map(name);single["uM"]=single["Conc."].map(convert)
    out=[]
    for _,r in comb.iterrows():
        names=r.Drug.split(" + ");doses=[convert(x) for x in r["Conc."].split(" + ")]
        match=single
        for field in CRITERIA: match=match[match[field].eq(r[field])]
        parts=[]
        for compound,dose in zip(names,doses,strict=True):
            candidates=match[match.key.eq(name(compound)) & match.uM.eq(dose)]
            endpoints=candidates[["NTreated","MedianTreated","90%MaxTreated","Pvalue"]].drop_duplicates()
            assert len(endpoints)<=1,"Conflicting matches"
            v=candidates.iloc[0] if len(candidates) else None
            parts.append({"name":compound,"dose_uM":dose,"source_rows":[f"{z.sheet}!{z.excel_row}" for _,z in candidates.iterrows()],
                          "n":None if v is None else int(v.NTreated),"median":None if v is None else float(v.MedianTreated)})
        best=max(t["median"] for t in parts) if all(t["median"] is not None for t in parts) else None
        record={"row":int(r.excel_row),"combo":r.Drug,"concentrations":r["Conc."],"diet":r.diet,"date":str(r["Start Date"].date()),
                "solvent":r["Solvent Conc."],"concurrent_single":parts,"combo_n":int(r.NTreated),"control_n":int(r.NControl),
                "control_median":float(r.MedianControl),"combo_median":float(r.MedianTreated),"published_vs_vehicle_p":float(r.Pvalue),
                "delta_days_vs_best":None if best is None else float(r.MedianTreated-best),
                "delta_pct_vs_best":None if best is None else 100*(float(r.MedianTreated)/best-1)}
        if best is not None:
            if record["combo"]=="Rifampicin + Caffeine": record["published_vs_best"]="<0.001"
            if record["combo"]=="Doxycycline + Resveratrol" and record["diet"]=="UV": record["published_vs_best"]="0.0413"
        out.append(record)
    elig=[r for r in out if r["delta_days_vs_best"] is not None]
    m=len(elig)
    p=[float(r.get("published_vs_best","1").replace("<","")) for r in elig]
    adj=0
    for pos,i in enumerate(sorted(range(m),key=lambda j:p[j])):
        adj=min(1,max(adj,(m-pos)*p[i]))
        if elig[i].get("published_vs_best"):
            elig[i]["conservative_Holm_upper_or_bound"]=adj
    summary={"eligible":m,"combination_rows":len(out),"methods":"Timing, solvent, reference group size, median and tail jointly matched. Unknown direct p assigned 1 only for a conservative Holm bound. Tests versus best are not an IUT.","raw":out}
    (ROOT/"phelps_results.json").write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding="utf8")
    print("matched/all",len(elig),len(out),"descriptively > both",sum(r["delta_days_vs_best"]>0 for r in elig))
    print([(r["combo"],r["diet"],round(r["delta_days_vs_best"],1),r.get("conservative_Holm_upper_or_bound")) for r in elig])
if __name__=="__main__":
    main()
