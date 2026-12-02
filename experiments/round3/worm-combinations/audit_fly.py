"""Grouped event/censor counts exactly reconstruct event histories up to individual/vial identity."""
from pathlib import Path
import hashlib
import itertools
import json
import numpy as np
from openpyxl import load_workbook
from scipy.stats import norm

ROOT=Path(__file__).resolve().parent
SOURCE=ROOT/"pnas.1913212116.sd01.xlsx"
REPS=2000
SHEETS=["Fig. 2A","E1. L+R","E2. L+T","E3. R+T","E4. L+R+T(2)"]
SHORT={"Lithium":"L","Rapamycin":"R","Trametinib":"T","Control":"C"}

def read():
    w=load_workbook(SOURCE,read_only=True,data_only=True)
    all_batches={}
    audit=[]
    for title in SHEETS:
        rows=list(w[title].values)
        batches={}
        for j in range(1,len(rows[0]),3):
            name=''.join(SHORT[n] for n in rows[0][j].split(" + "))
            t=np.array([r[0] for r in rows[2:]],dtype=float)
            d,v,c=np.array([r[j:j+3] for r in rows[2:]],dtype=int).T
            assert np.all(np.diff(t)>0) and np.min([d.min(),v.min(),c.min()])>=0
            before=np.r_[v[0]+d[0]+c[0],v[:-1]]
            bad=np.where(before-d-c!=v)[0]
            valid=(len(bad)==0) and d.sum()+c.sum()==before[0] and v[-1]==0
            batches[name]=(t,d,c,valid)
            audit.append({"trial":title,"arm":name,"initial_reported":int(before[0]),"events":int(d.sum()),"censors":int(c.sum()),
                          "event_count_sum":int(d.sum()+c.sum()),"invalid_risk_row_days":t[bad].tolist(),"valid":bool(valid)})
        all_batches[title]=batches
    w.close()
    return all_batches,audit

def median(t,d,c):
    # Supports 1D original counts and 2D bootstrap matrices.
    n=np.flip(np.cumsum(np.flip(d+c,axis=-1),axis=-1),axis=-1)
    s=np.cumprod(1-np.divide(d,n,out=np.zeros(d.shape,dtype=float),where=n>0),axis=-1)
    below=s<=0.5+1e-12
    assert bool(np.all(np.any(below,axis=-1)))
    return t[np.argmax(below,axis=-1)]

def median_resamples(row,rng):
    t,death,cen,_=row
    n=int(death.sum()+cen.sum())
    count=rng.multinomial(n,np.r_[death,cen]/n,size=REPS)
    b=median(t,count[:,:len(t)],count[:,len(t):])
    return float(median(t,death,cen)),b

def logrank(first,second):
    t,a,c,_=first;u,b,d,_=second;assert np.array_equal(t,u)
    at=np.cumsum((a+c)[::-1])[::-1].astype(float)
    bt=np.cumsum((b+d)[::-1])[::-1].astype(float)
    n=at+bt; fail=a+b
    use=n>1
    n,at,bt,fail,a=n[use],at[use],bt[use],fail[use],a[use]
    oe=(a-fail*at/n).sum()
    var=np.sum(at*bt*fail*(n-fail)/(n**2*(n-1)))
    return oe,var

def calculate(batches,clean):
    rng=np.random.default_rng(232023)
    result={}
    for drug,refs in {"LR":["L","R"],"LT":["L","T"],"RT":["R","T"],"LRT":["LR","LT","RT"]}.items():
        eligible={k:tr for k,tr in batches.items() if all(c in tr and (tr[c][3] or not clean) for c in [drug]+refs)}
        assert len(eligible)>0
        p={}
        for r in refs:
            u,v=np.sum([logrank(t[drug],t[r]) for t in eligible.values()],axis=0)
            p[r]=float(norm.cdf(u/np.sqrt(v)))
        reps=[]; observed=[]; pertrial={}
        for k,t in eligible.items():
            drug_med,drug_boot=median_resamples(t[drug],rng)
            other=[median_resamples(t[r],rng) for r in refs]
            other_max=max(x[0] for x in other)
            observed.append(drug_med-other_max)
            reps.append(drug_boot-np.max(np.array([x[1] for x in other]),axis=0))
            pertrial[k]={"medians":{drug:drug_med,**{r:x[0] for r,x in zip(refs,other)}},
                "n_by_arm":{r:int(sum(t[r][1])+sum(t[r][2])) for r in [drug]+refs},"days_above_largest_constituent":drug_med-other_max}
        effect=float(np.mean(observed))
        ci=np.quantile(np.mean(reps,axis=0),[.025,.975]).tolist()
        result[drug]={"comparators":refs,"per_trial":pertrial,"signed_one_sided_logrank_p":p,"iut_p":max(p.values()),
                      "avg_trial_median_gain_days":effect,"conditional_bootstrap_95pct":ci}
    adj=0.
    for remaining,k in zip(range(len(result),0,-1),sorted(result,key=lambda z:result[z]["iut_p"])):
        adj=min(1,max(adj,remaining*result[k]["iut_p"]))
        result[k]["holm_iut_p"]=adj
    return result

def main():
    batches,audit=read()
    clean=calculate(batches,True)
    sensitivity=calculate(batches,False)
    out={"source":"https://pmc-oa-opendata.s3.amazonaws.com/PMC6800352.1/pnas.1913212116.sd01.xlsx",
         "sha256":hashlib.sha256(SOURCE.read_bytes()).hexdigest(),"input_checks":audit,"main_clean_only":clean,
         "sensitivity_trust_event_columns_even_when_alive_inconsistent":sensitivity,"bootstrap_draws":REPS,
         "uncertainty":"Conditional on trials and animals sampled; no vial identifiers. Maximum observed comparator median per trial and bootstrap sample."}
    (ROOT/"fly_results.json").write_text(json.dumps(out,indent=2),encoding="utf8")
    print("all unreconciled arms",[(x['trial'],x['arm'],len(x['invalid_risk_row_days'])) for x in audit if not x['valid']])
    for key,r in clean.items():
        print(key,[(k, d['medians'],d['n_by_arm']) for k,d in r['per_trial'].items()],round(r['avg_trial_median_gain_days'],2),r['conditional_bootstrap_95pct'],r['holm_iut_p'], 'inclusive',sensitivity[key]['holm_iut_p'])
if __name__=="__main__":
    main()
