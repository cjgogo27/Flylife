from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import t
import json
root=Path(__file__).resolve().parent
raw=pd.read_csv(root/"per_mouse.tsv",sep="\t")
bound=json.loads((root/"sharper_bounds.json").read_text())
rng=np.random.default_rng(21031)
for endpoint,rows in raw.groupby("endpoint"):
    x=rows[rows.arm=="D"].auc.to_numpy();y=rows[rows.arm=="R"].auc.to_numpy()
    delta=x.mean()-y.mean();k=len(x)//3;m=len(y)//3
    max_p=0
    for _ in range(20):
        ax=np.argsort(rng.random((1500,len(x))),axis=1);ay=np.argsort(rng.random((1500,len(y))),axis=1)
        a=x[ax].reshape(-1,k,3).mean(axis=2).var(axis=1,ddof=1)/k
        b=y[ay].reshape(-1,m,3).mean(axis=2).var(axis=1,ddof=1)/m
        df=(a+b)**2/(a*a/(k-1)+b*b/(m-1))
        max_p=max(max_p,np.max(2*t.sf(abs(delta)/np.sqrt(a+b),df)))
    assert max_p<=bound[endpoint]["p_bound"]
    print(endpoint,"30,000 partitions tested; max simulated p",max_p,"conservative envelope",bound[endpoint]["p_bound"])

