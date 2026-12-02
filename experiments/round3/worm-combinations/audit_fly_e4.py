"""Additional two-sided familywise check and 90-day RMST for the complete simultaneous E4."""
from pathlib import Path
import json
import numpy as np
from audit_fly import read,calculate

ROOT=Path(__file__).resolve().parent
TAU=90.0
DRAWS=5000

def rmst(t,d,c):
    n=np.cumsum((d+c)[...,::-1],axis=-1)[...,::-1]
    s=np.cumprod(1-np.divide(d,n,out=np.zeros(d.shape,dtype=float),where=n>0),axis=-1)
    inside=t<TAU
    width=np.diff(np.r_[0,t[inside],TAU])
    return np.concatenate([np.ones(s.shape[:-1]+(1,)),s[...,inside]],axis=-1)@width

def main():
    batches,_=read()
    trial="E4. L+R+T(2)"
    cohort=batches[trial]
    result=calculate({trial:cohort},True)
    two={}
    for k,row in result.items():
        ps={name:2*min(v,1-v) for name,v in row["signed_one_sided_logrank_p"].items()}
        two[k]={"two_sided_logrank_p":ps,"iut_max_two_sided":max(ps.values())}
    adj=0.
    for j,k in enumerate(sorted(two,key=lambda d:two[d]["iut_max_two_sided"])):
        adj=min(1,max(adj,(len(two)-j)*two[k]["iut_max_two_sided"]))
        two[k]["holm_iut_two_sided"]=adj
    rng=np.random.default_rng(20261202)
    boot={};point={};risk={}
    for arm in ["R","T","RT"]:
        t,d,c,valid=cohort[arm];assert valid
        n=int(d.sum()+c.sum());w=rng.multinomial(n,np.r_[d,c]/n,size=DRAWS)
        point[arm]=float(rmst(t,d,c));boot[arm]=rmst(t,w[:,:len(t)],w[:,len(t):])
        risk[arm]=int(sum((d+c)[t>=TAU]))
    diffs={}
    for ref in ["R","T","larger_of_two"]:
        if ref=="larger_of_two":
            best=max(point["R"],point["T"]);ref_boot=np.maximum(boot["R"],boot["T"])
        else:
            best=point[ref];ref_boot=boot[ref]
        diffs[ref]={"rmst_gain_days":point["RT"]-best,"individual_conditional_95pct":np.quantile(boot["RT"]-ref_boot,[.025,.975]).tolist()}
    outfile={"per_protocol_directional":result,"two_sided":two,"exploratory_rmst":{"tau":TAU,"method":"KM area from age zero to day 90. Secondary fixed cutoff after seeing lifespan estimates, 5000 animal-level bootstrap draws, no vial identifiers. No familywise adjustment of these descriptive intervals.","draws":DRAWS,
             "mean_time_through_tau_days":point,"at_risk_before_tau":risk,"rt_minus":diffs}}
    (ROOT/"fly_independent_single_trial_check.json").write_text(json.dumps(outfile,indent=2),encoding="utf8")
    print(json.dumps({"one":result["RT"]["holm_iut_p"],"two":two["RT"],"rmst":outfile["exploratory_rmst"]},indent=2))
if __name__=="__main__":
    main()
