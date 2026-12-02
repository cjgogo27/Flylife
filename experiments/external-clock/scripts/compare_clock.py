from pathlib import Path
import pandas as pd
import numpy as np
import re
root=Path(__file__).resolve().parents[1]
out=root/"results"
scores=pd.read_csv(out/"external_scores.tsv",sep="\t")
sdrf=pd.read_csv(root/"inputs"/"E-MTAB-16089.sdrf.txt",sep="\t")
labels={"C":"Control","Ctrl":"Control","Rap":"Rapamycin","Met":"Metformin"}
def labels_for(sample):
 a=re.fullmatch(r"(C|Rap|Met)_IBK(\d+)_M(\d+)",sample)
 if a:
  drug,donor,mo=a.groups();donor={"5":1,"12":3,"10":4}[donor]; mo=int(mo)
 else:
  mm,drug=sample.split("_");mo=int(mm[1:]);donor=2
 drug=labels.get(drug,drug)
 meta=sdrf[(sdrf.iloc[:,10]==f"Donor #{donor}") & (sdrf.iloc[:,42]==drug) & (sdrf.iloc[:,43]==mo)]
 age=int(sdrf[sdrf.iloc[:,10]==f"Donor #{donor}"].iloc[0,11])
 return pd.Series((drug,donor,mo,age,len(meta)>0))
scores[["drug","donor","month","age","registered_group"]]=scores["sample"].apply(labels_for)
wide=scores.pivot(index=["series","mode","donor","age","month"],columns="drug",values="age_score").reset_index()
wide["rap_minus_control"]=wide.Rapamycin-wide.Control
wide["met_minus_control"]=wide.Metformin-wide.Control
wide["met_minus_rap"]=wide.Metformin-wide.Rapamycin
paired=wide.dropna(subset=["Control","Metformin","Rapamycin"])
n=paired.groupby(["mode","month"]).donor.nunique().unstack(0)
last=int(n.index[n.min(axis=1)==scores.donor.nunique()].max())
primary=paired[paired.month==last]
metric=["rap_minus_control","met_minus_control","met_minus_rap"]
primary.to_csv(out/"primary_external.tsv",sep="\t",index=False)
wide.to_csv(out/"timecourse_external.tsv",sep="\t",index=False)
summary=primary.groupby("mode")[metric].agg(["mean","median","min","max"])
summary.to_csv(out/"primary_summary.tsv",sep="\t")
print("latest matched month all donors",last,"input samples",scores['sample'].nunique())
print(primary[["mode","donor"]+metric].round(2).to_string(index=False))
print(summary.round(2))
cal=pd.read_csv(out/"masked_anchors.tsv",sep="\t")
cal["absolute_error"]=(cal.masked-cal.original).abs()
anchor=pd.read_csv(out/"anchors.tsv",sep="\t")
print("anchor_error",(anchor.basepred-anchor.original).abs().max(),len(anchor))
print(cal.groupby(["series","mode"]).absolute_error.agg(["mean","max"]).round(4))

scores.to_csv(out/"annotated_external.tsv",sep="\t",index=False)
verified=scores[scores.registered_group].pivot(index=["mode","donor","month"],columns="drug",values="age_score").dropna().reset_index()
months=verified.groupby(["mode","month"]).donor.nunique().unstack(0); last2=int(months.index[months.min(axis=1)==4].max())
v=verified[verified.month==last2].copy();v["met_minus_rap"]=v.Metformin-v.Rapamycin;v["rap_minus_control"]=v.Rapamycin-v.Control;v["met_minus_control"]=v.Metformin-v.Control
v.to_csv(out/"registry_checked_external.tsv",sep="\t",index=False); print("registered-group complete month",last2);print(v.groupby("mode")[metric].mean().round(2));print("labels without SDRF group match",scores.loc[~scores.registered_group,"sample"].unique().tolist())
