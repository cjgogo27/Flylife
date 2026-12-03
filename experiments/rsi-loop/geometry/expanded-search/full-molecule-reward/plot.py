"""Render the observed intact-vs-fragment relationship and the held confirmations."""
from pathlib import Path
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
BASE=HERE/"results"
def records(name):
    with (BASE/name).open() as f:
        return list(csv.DictReader(f,delimiter="\t"))
ranks=records("rankings.tsv")
held=records("confirmation.tsv")
result=records("discovery_gaps.tsv")
fig,(ax,bx)=plt.subplots(1,2,figsize=(10.5,4.1),layout="constrained")
base="#607381"; orange="#b45309"; blue="#166478"
for r in ranks:
    x,y=float(r["fragment_A"]),float(r["full_A"])
    flag=r["full_rank"]=="1" or r["fragment_rank"]=="1"
    ax.scatter(x,y,color=orange if r["full_rank"]=="1" else blue if flag else base,s=70 if flag else 35)
    if flag:
        ax.annotate("Intact winner" if r["full_rank"]=="1" else "Fragment winner",(x,y),xytext=(-4,6),
                    textcoords="offset points",ha="right",fontsize=8)
ax.axhline(0,lw=.7,color="#aaa");ax.axvline(0,lw=.7,color="#aaa")
ax.set(xlabel="Fragment score (Å), worst of three seeds",ylabel="Intact score (Å), one discovery seed",title="15 paired designs")
ax.text(.04,.94,"Spearman ρ = 0.232",transform=ax.transAxes,va="top")
win="r4_12_p0_d1";anchor="r4_12_p0_d0"
a=next(float(r["gap"]) for r in result if r["candidate"]==anchor)
b=next(float(r["gap"]) for r in result if r["candidate"]==win)
labels=["Discovery\n1FAP","Held 1\n1FKB","Held 2\n1FKB","Held 1\n1FAP","Held 2\n1FAP"]
av=[a]+[float(r["anchor_gap_A"]) for r in held]
bv=[b]+[float(r["challenger_gap_A"]) for r in held]
for i,(lo,hi) in enumerate(zip(av,bv)):
    bx.plot([i,i],[lo,hi],color="#bababa",zorder=0,lw=2)
bx.scatter(range(5),av,color=blue,label="Original anchor",s=50)
bx.scatter(range(5),bv,color=orange,marker="D",label="Challenger",s=45)
bx.set_xticks(range(5),labels,fontsize=8);bx.set_ylabel("Trans − cis median O–O distance (Å)")
bx.set_title("Sealed winner vs original anchor")
bx.set_ylim(0,1.68);bx.legend(frameon=False,ncols=2,loc="upper center",fontsize=8)
for sub in (ax,bx):
    sub.spines[["right","top"]].set_visible(False)
fig.savefig(HERE/"geometry_feedback.png",dpi=180)
plt.close(fig)

