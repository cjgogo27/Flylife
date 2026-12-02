"""Fit the paper's reported longitudinal initialization independently by Gaussian REML."""
from pathlib import Path
import json

import numpy as np
import pandas as pd
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize

folder = Path(__file__).resolve().parent
data = pd.read_csv(folder / "frailty_long.csv")
blocks = []
for _, frame in data.groupby("mouse"):
    time = frame["week_from_start"].to_numpy()
    group = float(frame["treatment"].iat[0] == "SRSF1")
    intercept = np.ones(len(frame))
    X = np.column_stack([intercept, time, group * intercept, group * time])
    Z = np.column_stack([intercept, time])
    blocks.append((X, Z, frame["frailty"].to_numpy()))

def profile(parameters, *, coefficients=False):
    d_intercept, d_time, residual = np.exp(parameters)
    log_det = 0.0
    info = np.zeros((4,4))
    weighted = np.zeros(4)
    yvy = 0.0
    for X, Z, y in blocks:
        V = (Z * [d_intercept, d_time]) @ Z.T + np.eye(len(y))*residual
        ch = cho_factor(V)
        wy = cho_solve(ch, y)
        info += X.T @ cho_solve(ch, X)
        weighted += X.T @ wy
        yvy += y @ wy
        log_det += 2*np.log(np.diag(ch[0])).sum()
    beta = np.linalg.solve(info, weighted)
    if coefficients:
        return beta
    return 0.5*(log_det + np.linalg.slogdet(info)[1] + yvy - weighted @ beta)

results = []
for start in ((0.5,0.001,0.7),(0.1,0.01,1)):
    fit = minimize(profile, np.log(start), method="L-BFGS-B", bounds=[(-20,10)]*3)
    if not fit.success:
        raise ValueError(fit.message)
    results.append(fit)
fit = min(results,key=lambda x:x.fun)
beta = profile(fit.x,coefficients=True)
for other in results:
    np.testing.assert_allclose(profile(other.x,coefficients=True),beta,atol=0.0001)
out = {"method":"Gaussian restricted maximum likelihood, residual iid, diagonal independent random intercept and slope, all Fig 6d supplied longitudinal rows",
       "n_observations":len(data),"n_mice":len(blocks),"fixed_effects":dict(zip(["intercept","week","SRSF1","week:SRSF1"],beta)),
       "GFP_week_slope":beta[1],"SRSF1_week_slope":beta[1]+beta[3],"relative_slope_reduction":-beta[3]/beta[1],
       "random_intercept_variance":np.exp(fit.x[0]),"random_slope_variance":np.exp(fit.x[1]),"residual_variance":np.exp(fit.x[2])}
(folder/"longitudinal_initialization.json").write_text(json.dumps(out,indent=2),encoding="utf-8")
print(json.dumps(out,indent=2))
