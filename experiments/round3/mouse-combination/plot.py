"""Draw site-specific effects for the prespecified 16-month start."""
from pathlib import Path
import matplotlib.pyplot as plt
import pandas as pd

folder=Path(__file__).resolve().parent
result=pd.read_csv(folder/"survival_results.tsv",sep="\t")
selected=result[(result.arm=="RaAc_16") & (result.selection=="start_age")]
fig,axes=plt.subplots(1,2,figsize=(8.8,3.6),sharex=True,sharey=True)
groups=["TJL+UM+UT","TJL","UM","UT","TJL+UM"]
for ax,sex,label,color in zip(axes,["f","m"],["Female","Male"],["#21695e","#845424"]):
    part=selected[selected.sex==sex].set_index("sites").loc[groups]
    center=part.site_standardized_rmst_difference
    ax.errorbar(center,range(5),xerr=[center-part.ci_low,part.ci_high-center],fmt="o",color=color,
                capsize=3,elinewidth=1.5,ms=6)
    ax.axvline(0,color="#777777",ls="--",lw=0.9)
    ax.set_title(label,loc="left",fontweight="bold")
    ax.grid(axis="x",alpha=.18)
    ax.spines[["right","top","left"]].set_visible(False)
    ax.tick_params(axis="y",length=0)
    ax.set_xlim(-130,230)
axes[0].set_yticks(range(5),["All three sites","Jackson Laboratory","Michigan","Texas","Excluding Texas"])
axes[0].invert_yaxis()
fig.supxlabel("Difference in restricted mean survival, days (95% mouse-level bootstrap interval)",fontsize=10)
fig.tight_layout()
fig.savefig(folder/"raac16_rmst.png",dpi=170,bbox_inches="tight")
