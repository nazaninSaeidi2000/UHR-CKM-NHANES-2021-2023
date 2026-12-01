"""Core functions: data import and merge, cohort construction, CKM staging features,
and a design-based survey GLM (Taylor linearization) written in NumPy/SciPy.

Imported by final.py and auc.py.
"""
import glob
import os
from io import BytesIO
from zipfile import ZipFile

import numpy as np
import pandas as pd
from scipy import stats

CV = ['MCQ160' + c for c in 'BCDEF']


def read_xpt_zip(path):
    out = {}
    with ZipFile(path) as z:
        for f in z.namelist():
            if f.startswith('__MACOSX/') or not f.lower().endswith(('.xpt', '.xpt.txt')):
                continue
            out[f.split('/')[-1].split('.')[0]] = pd.read_sas(BytesIO(z.read(f)), format='xport')
    return out


def read_xpt_dir(folder):
    """Read every NHANES .xpt file in a folder; keys are file names without extension (e.g. DEMO_L)."""
    out = {}
    for p in sorted(glob.glob(os.path.join(folder, '*.xpt')) + glob.glob(os.path.join(folder, '*.XPT'))):
        out[os.path.basename(p).split('.')[0].upper()] = pd.read_sas(p, format='xport')
    return out


def merge_files(files):
    files = dict(files)
    d = files.pop('DEMO_L')
    assert d.SEQN.is_unique
    for name, x in files.items():
        assert x.SEQN.is_unique
        clash = [c for c in x.columns.intersection(d.columns) if c != 'SEQN']
        d = d.merge(x.rename(columns={c: f'{c}_{name}' for c in clash}), how='left', on='SEQN', validate='one_to_one')
    return d


def stage_features(d, drop_tg=False, drop_hdl=False):
    f = d.RIAGENDR.eq(2)
    asian = d.RIDRETH3.eq(6)
    waist = d.BMXWAIST >= np.where(asian, np.where(f, 80, 90), np.where(f, 88, 102))
    adip = waist | (d.BMXBMI >= np.where(asian, 23, 25)) | d.LBXGH.between(5.7, 6.5, inclusive='left')
    bp = d.SBP_mean.ge(130) | d.DBP_mean.ge(80) | d.BPQ150.eq(1)
    tg = d.LBXSTR
    comps = [waist.astype(int), bp.astype(int), d.LBXGH.ge(5.7).astype(int)]
    if not drop_hdl:
        comps.append(d.LBDHDD.lt(np.where(f, 50, 40)).astype(int))
    if not drop_tg:
        comps.append(tg.ge(150).astype(int))
    mets = sum(comps).ge(3)
    met = bp | d.LBXGH.ge(6.5) | d.DIQ010.eq(1) | mets | d.KDIGO.ne('Low')
    if not drop_tg:
        met = met | tg.ge(135)
    return adip, met


def build_cohort(raw, extra=None):
    """raw: folder with the NHANES .xpt files (or a zip archive of them)."""
    files = read_xpt_dir(raw) if os.path.isdir(raw) else read_xpt_zip(raw)
    if extra:
        files.update(extra)
    d = merge_files(files)
    full = d.copy()
    flow = [('NHANES Aug 2021-Aug 2023', len(d))]
    d = d[~d.RIDAGEYR.lt(20)]; flow.append(('Age >=20', len(d)))
    d = d[~d.RIDEXPRG.eq(1)]; flow.append(('Not pregnant', len(d)))
    d = d[d[['LBXSUA', 'LBDHDD']].notna().all(axis=1)]; flow.append(('UA and HDL present', len(d)))
    key = 'BMXBMI BMXWAIST LBXGH BPXOSY1 BPXODI1 LBXSCR URXUMS URXUCR'.split()
    d = d[d[key].notna().all(axis=1)]; flow.append(('Staging fields present', len(d)))
    d = d[d[CV].isin([1, 2]).all(axis=1)].copy(); flow.append(('Valid CVD responses', len(d)))
    f = d.RIAGENDR.eq(2)
    r = d.LBXSCR / np.where(f, .7, .9)
    d['eGFR'] = 142 * np.minimum(r, 1) ** np.where(f, -.241, -.302) * np.maximum(r, 1) ** -1.2 * .9938 ** d.RIDAGEYR * np.where(f, 1.012, 1)
    d['UACR'] = 100 * d.URXUMS / d.URXUCR
    d['UHR'] = 100 * d.LBXSUA / d.LBDHDD
    d['Q'], edges = pd.qcut(d.UHR, 4, labels=['Q1', 'Q2', 'Q3', 'Q4'], retbins=True)
    sd = d.UHR.std()
    d['uhr_sd'] = (d.UHR - d.UHR.mean()) / sd
    d['trend'] = d.groupby('Q', observed=True).UHR.transform('median')
    g, a = d.eGFR, d.UACR
    very = (g < 30) | ((g < 45) & (a >= 30)) | ((g < 60) & (a >= 300))
    high = ((g < 45) | ((g < 60) & (a >= 30)) | (a >= 300)) & ~very
    mod = ((g < 60) | (a >= 30)) & ~(very | high)
    d['KDIGO'] = np.select([very, high, mod], ['Very high', 'High', 'Moderate'], 'Low')
    d['very'] = very
    d['SBP_mean'] = d[['BPXOSY1', 'BPXOSY2', 'BPXOSY3']].mean(axis=1)
    d['DBP_mean'] = d[['BPXODI1', 'BPXODI2', 'BPXODI3']].mean(axis=1)
    d['cvd'] = d[CV].eq(1).any(axis=1)
    adip, met = stage_features(d)
    d['adip'], d['met'] = adip, met
    d['Stage'] = np.select([d.cvd & (adip | met), d.cvd, very, met, adip], [4, np.nan, 3, 2, 1], default=0)
    unstageable = d[d.Stage.isna() & d.WTPH2YR.gt(0)].copy()
    d = d[d.Stage.notna() & d.WTPH2YR.gt(0)].copy(); flow.append(('Stageable, positive phlebotomy weight', len(d)))
    d.attrs['unstageable'] = unstageable
    d['Stage'] = d.Stage.astype(int)
    d['Advanced'] = d.Stage.ge(3).astype(int)
    d['Secondary'] = d.Stage.ge(2).astype(int)
    d['Education'] = d.DMDEDUC2.where(d.DMDEDUC2.between(1, 5))
    d['Smoking'] = np.select([d.SMQ020.eq(2), d.SMQ020.eq(1) & d.SMQ040.eq(3), d.SMQ020.eq(1) & d.SMQ040.isin([1, 2])],
                             ['Never', 'Former', 'Current'], None)
    d.loc[d.Smoking.eq('None'), 'Smoking'] = None
    d['Smoking'] = d.Smoking.where(d.Smoking.isin(['Never', 'Former', 'Current']))
    d['LipidRx'] = d.BPQ101D.map({1: 1., 2: 0.})
    design = full.loc[full.WTPH2YR.gt(0), ['SDMVSTRA', 'SDMVPSU']].drop_duplicates()
    return d, full, design, flow, edges, sd


# ---------- design-based GLM ----------
class Design:
    def __init__(self, psu_frame):
        self.psus = pd.MultiIndex.from_frame(psu_frame[['SDMVSTRA', 'SDMVPSU']].drop_duplicates().sort_values(['SDMVSTRA', 'SDMVPSU']))
        self.df = len(self.psus) - self.psus.get_level_values(0).nunique()


def design_matrix(data, terms):
    """terms: list of (name, spec). spec 'num' -> column as is; ('cat', ref, levels) -> dummies."""
    cols, names = [np.ones(len(data))], ['Intercept']
    for name, spec in terms:
        if spec == 'num':
            cols.append(data[name].to_numpy(float)); names.append(name)
        else:
            _, ref, levels = spec
            for lv in levels:
                if lv == ref:
                    continue
                cols.append((data[name] == lv).to_numpy(float)); names.append(f'{name}[{lv}]')
    return np.column_stack(cols), names


def fit_glm(data, outcome, terms, des, weight='WTPH2YR', family='logit', maxit=100):
    use = [outcome, weight, 'SDMVSTRA', 'SDMVPSU'] + [t for t, _ in terms]
    sub = data.dropna(subset=use)
    X, names = design_matrix(sub, terms)
    y = sub[outcome].to_numpy(float)
    w = sub[weight].to_numpy(float); w = w / w.mean()
    b = np.zeros(X.shape[1])
    if family == 'poisson':
        b[0] = np.log(np.average(y, weights=w))
    for _ in range(maxit):
        eta = X @ b
        if family == 'logit':
            mu = 1 / (1 + np.exp(-eta)); v = mu * (1 - mu)
        else:
            mu = np.exp(eta); v = mu
        H = X.T @ (X * (w * v)[:, None])
        step = np.linalg.solve(H, X.T @ (w * (y - mu)))
        b = b + step
        if np.max(np.abs(step)) < 1e-10:
            break
    else:
        raise RuntimeError('no convergence')
    eta = X @ b
    mu = 1 / (1 + np.exp(-eta)) if family == 'logit' else np.exp(eta)
    v = mu * (1 - mu) if family == 'logit' else mu
    Binv = np.linalg.inv(X.T @ (X * (w * v)[:, None]))
    U = pd.DataFrame(X * (w * (y - mu))[:, None])
    U['s'] = sub.SDMVSTRA.to_numpy(); U['p'] = sub.SDMVPSU.to_numpy()
    S = U.groupby(['s', 'p']).sum().reindex(des.psus, fill_value=0)
    M = np.zeros((X.shape[1],) * 2)
    for _, blk in S.groupby(level=0):
        z = blk.to_numpy() - blk.to_numpy().mean(0)
        M += len(blk) / (len(blk) - 1) * z.T @ z
    V = Binv @ M @ Binv
    return dict(b=pd.Series(b, names), V=pd.DataFrame(V, names, names), n=len(sub), cases=int(y.sum()), sub=sub, X=X, mu=mu)


def term(res, name, des):
    b = res['b'][name]; se = np.sqrt(res['V'].loc[name, name]); c = stats.t.ppf(.975, des.df)
    return dict(est=np.exp(b), lo=np.exp(b - c * se), hi=np.exp(b + c * se), p=2 * stats.t.sf(abs(b / se), des.df))


def wald_F(res, names, des):
    z = res['b'][names].to_numpy(); V = res['V'].loc[names, names].to_numpy()
    W = float(z @ np.linalg.solve(V, z)); k = len(names)
    return stats.f.sf(W / k, k, des.df - k + 1)


def wauc(y, s, w):
    """Weighted empirical AUC with ties counted 1/2."""
    y = np.asarray(y, bool); s = np.asarray(s, float); w = np.asarray(w, float)
    order = np.argsort(s, kind='mergesort'); s, y, w = s[order], y[order], w[order]
    uniq, idx = np.unique(s, return_inverse=True)
    wp = np.bincount(idx, w * y, len(uniq)); wn = np.bincount(idx, w * ~y, len(uniq))
    below_n = np.cumsum(wn) - wn
    return float((wp * (below_n + 0.5 * wn)).sum() / (wp.sum() * wn.sum()))
