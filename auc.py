"""Discrimination: standalone AUCs, pairwise differences and incremental AUC (base vs base+UHR),
with stratified delete-one-PSU jackknife (JKn) variance using the 15x2 masked design."""
import json, sys, os
import numpy as np
import pandas as pd
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from core import design_matrix, wauc

d = pd.read_pickle('cohort_final.pkl')
d['Qs'] = d.Q.astype(str)
M3 = [('RIDAGEYR', 'num'), ('RIAGENDR', ('cat', 1, [1, 2])), ('RIDRETH3', ('cat', 3, [1, 2, 3, 4, 6, 7])),
      ('Education', ('cat', 1, [1, 2, 3, 4, 5])), ('INDFMPIR', 'num'), ('Smoking', ('cat', 'Never', ['Never', 'Former', 'Current'])),
      ('eGFR', 'num'), ('LipidRx', 'num')]
M2 = M3[:3]
psus = d[['SDMVSTRA', 'SDMVPSU']].drop_duplicates().sort_values(['SDMVSTRA', 'SDMVPSU']).to_numpy()
DF = len(psus) - len(np.unique(psus[:, 0]))


def logit_fit(X, y, w):
    b = np.zeros(X.shape[1])
    for _ in range(100):
        mu = 1 / (1 + np.exp(-(X @ b)))
        step = np.linalg.solve(X.T @ (X * (w * mu * (1 - mu))[:, None]), X.T @ (w * (y - mu)))
        b += step
        if np.abs(step).max() < 1e-10:
            break
    return X @ b


def replicate_weights(data):
    """Yield (stratum, full-sample weight array) for each delete-one-PSU replicate."""
    w = data.WTPH2YR.to_numpy(float); s = data.SDMVSTRA.to_numpy(); p = data.SDMVPSU.to_numpy()
    for h, j in psus:
        nh = (psus[:, 0] == h).sum()
        rw = w.copy(); ins = s == h
        rw[ins & (p == j)] = 0; rw[ins & (p != j)] *= nh / (nh - 1)
        yield h, nh, rw


def jk(data, stat):
    """stat(weights)-> dict of estimates. Returns estimate, SE, 95% CI (t, DF)."""
    full = stat(data.WTPH2YR.to_numpy(float))
    reps = {k: [] for k in full}; strata = []
    for h, nh, rw in replicate_weights(data):
        r = stat(rw); strata.append((h, nh))
        for k in full:
            reps[k].append(r[k])
    out = {}
    c = stats.t.ppf(.975, DF)
    for k, th in full.items():
        v = 0.0
        arr = np.array(reps[k])
        for i, (h, nh) in enumerate(strata):
            v += (nh - 1) / nh * (arr[i] - th) ** 2
        se = np.sqrt(v)
        out[k] = dict(est=th, se=se, lo=th - c * se, hi=th + c * se, p=2 * stats.t.sf(abs(th / se), DF) if se > 0 else np.nan)
    return out


results = {}
for outcome in ['Advanced', 'AdvP']:
    y = d[outcome].to_numpy(bool)
    def standalone(w):
        r = {m: wauc(y, s, w) for m, s in [('UHR', d.UHR), ('Uric acid', d.LBXSUA), ('Negated HDL-C', -d.LBDHDD)]}
        r['UHR minus uric acid'] = r['UHR'] - r['Uric acid']; r['UHR minus negated HDL-C'] = r['UHR'] - r['Negated HDL-C']
        return r
    results[f'{outcome}: standalone (n=4970)'] = jk(d, standalone)

    for base_name, base in [('Model 2 covariates', M2), ('Model 3 covariates', M3)]:
        cc = d.dropna(subset=[t for t, _ in base]).reset_index(drop=True)
        Xb, _ = design_matrix(cc, base)
        Xu = np.column_stack([Xb, cc.uhr_sd.to_numpy()])
        Xa = np.column_stack([Xb, cc.LBXSUA.to_numpy(), cc.LBDHDD.to_numpy()])
        yy = cc[outcome].to_numpy(float)
        def incr(w, Xb=Xb, Xu=Xu, Xa=Xa, yy=yy):
            keep = w > 0
            ww = w / w[keep].mean()
            pb = logit_fit(Xb[keep], yy[keep], ww[keep]); pu = logit_fit(Xu[keep], yy[keep], ww[keep]); pa = logit_fit(Xa[keep], yy[keep], ww[keep])
            ab = wauc(yy[keep], pb, ww[keep]); au = wauc(yy[keep], pu, ww[keep]); aa = wauc(yy[keep], pa, ww[keep])
            return {'Base model': ab, 'Base + UHR': au, 'Delta AUC (UHR)': au - ab,
                    'Base + uric acid + HDL-C': aa, 'Delta AUC (components)': aa - ab, 'UHR vs components': au - aa}
        results[f'{outcome}: incremental, {base_name} (n={len(cc)})'] = jk(cc, incr)

rows = []
for k, v in results.items():
    for m, r in v.items():
        rows.append(dict(analysis=k, quantity=m, **r))
t = pd.DataFrame(rows)
pd.set_option('display.width', 220)
print(t.round(4).to_string())
t.to_csv('results_auc.csv', index=False)
