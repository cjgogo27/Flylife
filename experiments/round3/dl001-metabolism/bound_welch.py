"""Sharpen the previously reported cage-level Welch bounds, without estimating a missing cage ID.
Each interval in the relative variance grid gets a mathematically conservative upper p.
"""
import numpy as np
import pandas as pd
from scipy.stats import t
from pathlib import Path
import json

root=Path(__file__).resolve().parent
def envelope(delta, cap_a, cap_b, k, m, grid_size):
    # q is the fraction of the Welch variance due to the DL001 arm.
    q=np.linspace(0,1,grid_size+1)
    left,right=q[:-1],q[1:]
    q_peak=np.clip(cap_a/(cap_a+cap_b),left,right)
    with np.errstate(divide='ignore'):
        max_var=np.minimum(cap_a/q_peak,cap_b/(1-q_peak))
    df=1/(q*q/(k-1)+(1-q)**2/(m-1))
    min_df=np.minimum(df[:-1],df[1:])
    upper_p=2*t.sf(abs(delta)/np.sqrt(max_var),min_df)
    max_radius=(t.ppf(.975,min_df)*np.sqrt(max_var)).max()
    return dict(grid=grid_size,p_bound=upper_p.max(),ci_envelope=[delta-max_radius,delta+max_radius])
data=pd.read_csv(root/'per_mouse.tsv',sep='\t')
res={}
for label,group in data.groupby('endpoint'):
    d=group.loc[group.arm=='D','auc'].to_numpy();r=group.loc[group.arm=='R','auc'].to_numpy()
    k=len(d)//3;m=len(r)//3
    cap_a=np.sort(d).reshape(-1,3).mean(axis=1).var(ddof=1)/k
    cap_b=np.sort(r).reshape(-1,3).mean(axis=1).var(ddof=1)/m
    delta=d.mean()-r.mean()
    res[label]=envelope(delta,cap_a,cap_b,k,m,40000)
    backup=envelope(delta,cap_a,cap_b,k,m,10000)
    assert backup['p_bound']+1e-12>=res[label]['p_bound']
ordered=sorted(res,key=lambda k:res[k]['p_bound'])
res[ordered[0]]['holm_upper']=min(1.,2*res[ordered[0]]['p_bound'])
res[ordered[1]]['holm_upper']=max(res[ordered[0]]['holm_upper'],res[ordered[1]]['p_bound'])
print(json.dumps(res,indent=1))
(root/'sharper_bounds.json').write_text(json.dumps(res,indent=2))

