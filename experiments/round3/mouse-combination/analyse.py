"""Reanalyse the ITP C2017 individual-level survival file against concurrent controls."""
import hashlib
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2
from statsmodels.duration.survfunc import survdiff

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "ITP_C2017_Lifespan.xlsx"
SHA = "1f1ab41e6497c92bc926ee9ba63f617a239549745ecd2ceede7932fdbf36dc1f"
SITES = ("TJL","UM","UT")
B = 5000
TAU = 1100


def kmtable(times, outcomes):
    age, inv = np.unique(times, return_inverse=True)
    count = np.bincount(inv)
    deaths = np.bincount(inv, weights=outcomes)
    risk = np.cumsum(count[::-1])[::-1]
    surv = np.cumprod(1 - deaths / risk)
    return age, surv


def km_median(df):
    age,s = kmtable(df.age, df.dead)
    return float(age[np.flatnonzero(s<=0.5)[0]])


def restricted_mean(df, landmark, tau, rng):
    # Frequency bootstrap of mice within sex, site, and treatment arm.
    age = np.minimum(df.age.to_numpy(), tau)
    event = df.dead.to_numpy().astype(bool) & (df.age.to_numpy()<=tau)
    levels, inv = np.unique(age, return_inverse=True)
    nt = len(levels)
    counts = np.bincount(2*inv+event, minlength=2*nt).reshape(nt,2)
    weights=rng.multinomial(len(df),counts.reshape(-1)/len(df),size=B)
    weights=np.vstack([counts.reshape(1,-1),weights]).reshape(B+1,nt,2)
    total=weights.sum(axis=2)
    risks=np.cumsum(total[:,::-1],axis=1)[:,::-1]
    hazards=np.divide(weights[:,:,1],risks,out=np.zeros_like(risks,dtype=float),where=risks>0)
    survival=np.cumprod(1-hazards,axis=1)
    area=(levels[0]-landmark) + (survival*np.diff(np.r_[levels,tau])).sum(axis=1)
    # Exclude bootstrap samples having positive survival but no support to the horizon.
    no_support=(total[:,-1]==0) & (survival[:,-1]>1e-12)
    area[no_support]=np.nan
    return area


def logrank_terms(control, treated):
    times = np.union1d(control.age,treated.age)
    n0 = len(control)-np.searchsorted(np.sort(control.age),times)
    n1 = len(treated)-np.searchsorted(np.sort(treated.age),times)
    e0 = np.bincount(np.searchsorted(times,control.age[control.dead==1]),minlength=len(times))
    e1 = np.bincount(np.searchsorted(times,treated.age[treated.dead==1]),minlength=len(times))
    n = n0+n1
    events = e0+e1
    residual=(e1-events*n1/n).sum()
    valid=n>1
    variance=np.sum(n0[valid]*n1[valid]*events[valid]*(n[valid]-events[valid])/(n[valid]**2*(n[valid]-1)))
    return residual,variance


def analyse(raw, arm, landmark, sex, rng, masks, style):
    sel=raw.loc[raw.group.isin(("Control",arm)) & (raw.sex==sex) & (raw.age>=landmark)]
    blocks={}
    tau = min(TAU, sel.groupby(["group","site"]).age.max().min())
    for site in SITES:
        x=sel[sel.site==site]
        control=x[x.group=="Control"]
        treated=x[x.group==arm]
        rmst0=restricted_mean(control,landmark,tau,rng)
        rmst1=restricted_mean(treated,landmark,tau,rng)
        risk=logrank_terms(control,treated)
        blocks[site]=(rmst1-rmst0,risk)
    out=[]
    for sites in masks:
        x=sel[sel.site.isin(sites)]
        c=x[x.group=="Control"]
        t=x[x.group==arm]
        delta=np.stack([blocks[s][0] for s in sites]).mean(axis=0)
        oe,v = np.sum([blocks[s][1] for s in sites],axis=0)
        stat=oe**2/v
        # Cross-check the stratified test by an independent implementation.
        sm_stat,_=survdiff(x.age,x.dead,(x.group==arm).astype(int),strata=x.site)
        assert np.isclose(stat,sm_stat,rtol=1e-7)
        lo,hi=np.nanquantile(delta[1:],[.025,.975])
        out.append(dict(arm=arm,sex=sex,selection=style,landmark=landmark,sites="+".join(sites),
                    n_control=len(c),n_treat=len(t),deaths_control=int(c.dead.sum()),deaths_treat=int(t.dead.sum()),
                    km_median_control=km_median(c),km_median_treat=km_median(t),
                    event_only_median_control=c[c.dead==1].age.median(),event_only_median_treat=t[t.dead==1].age.median(),
                    tau=tau,site_standardized_rmst_difference=delta[0],ci_low=lo,ci_high=hi,
                    usable_bootstrap=int(np.isfinite(delta[1:]).sum()),chi2=stat,logrank_p=chi2.sf(stat,1)))
    return out


def main():
    assert hashlib.sha256(SOURCE.read_bytes()).hexdigest()==SHA
    raw=pd.read_excel(SOURCE)
    assert raw.id.is_unique and set(raw.cohort)=={"C2017"} and (raw.dead==raw.status.eq("dead")).all()
    assert set(raw.status)=={"dead","removed"}
    selected=raw[raw.group.isin(["Control","RaAc_9","RaAc_16"])]
    assert len(selected)==1164 and len(raw)==2916
    selected.to_csv(HERE/"selected_mice.tsv",index=False,sep="\t")
    raw.groupby(["group","sex","site"],as_index=False).size().to_csv(HERE/"cohort_counts.tsv",index=False,sep="\t")
    rng=np.random.default_rng(20261202)
    masks=[SITES, *combinations(SITES,2), *combinations(SITES,1)]
    out=[]
    for arm,lm in [("RaAc_16",487),("RaAc_9",274)]:
        for sex in ("f","m"):
            out.extend(analyse(raw,arm,lm,sex,rng,masks,"start_age"))
            out.extend(analyse(raw,arm,0,sex,rng,[SITES],"assignment"))
            for shift in (-7,7):
                out.extend(analyse(raw,arm,lm+shift,sex,rng,[SITES],"start_age_sensitivity"))
    results=pd.DataFrame(out)
    primary=(results.arm=="RaAc_16") & (results.selection=="start_age") & (results.sites=="+".join(SITES))
    p=results.loc[primary,"logrank_p"].sort_values()
    results.loc[p.index,"holm_p_primary"]=np.minimum(1,np.maximum.accumulate(p.to_numpy()*np.array([2,1])))
    results.to_csv(HERE/"survival_results.tsv",sep="\t",index=False,float_format="%.12g")
    print(results.loc[(results.selection=="start_age") & results.sites.isin(["TJL+UM+UT","TJL+UM","TJL","UM","UT"]),["arm","sex","sites","n_control","n_treat","km_median_control","km_median_treat","site_standardized_rmst_difference","ci_low","ci_high","logrank_p","holm_p_primary"]].round(4).to_string(index=False))


if __name__=="__main__":
    main()
