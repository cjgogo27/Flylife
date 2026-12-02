import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
p=Path(__file__).resolve().parent
d=json.loads((p/"results.json").read_text(encoding="utf-8"))
q=d["reference"]
lo,hi=q["central95_conservative_unrounded_means"]
rows=d["policy_metrics"]
fig,ax=plt.subplots(figsize=(8,3.8),layout="constrained")
ax.axvspan(lo,hi,color="#dde9ed",label="95% random-selection reference")
ax.axvline(q["population_mean"],color="#3a646c",ls="--",lw=1.6,label="Random-selection expectation")
ax.axvline(0,color="#9da9a9",lw=1)
for i,r in enumerate(rows):
    x=r["mean_live_pp"]
    ax.scatter(x,i,s=60,color="#144957",zorder=3)
    ax.annotate(f"{x:+.2f}",(x,i),xytext=(8,0),textcoords="offset points",va="center")
ax.set(yticks=np.arange(len(rows)),yticklabels=[s["policy"] for s in rows],xlabel="Mean change in worm median lifespan vs. vehicle (%)",xlim=(-3.75,0.4),ylim=(4.65,-.6))
ax.set_title("Observed yield of 24 active compound selections",loc="left",weight="bold")
ax.spines[["top","right","left"]].set_visible(False)
ax.tick_params(axis="y",length=0)
ax.legend(loc="upper center",bbox_to_anchor=(.54,-.23),ncol=2,frameon=False,fontsize=8)
fig.savefig(p/"acquisition.png",dpi=180,bbox_inches="tight")

