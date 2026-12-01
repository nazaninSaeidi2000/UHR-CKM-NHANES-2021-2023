"""Main analysis: UHR and advanced CKM syndrome, NHANES August 2021-August 2023.

Run:  NHANES_DIR=/path/to/xpt_files python final.py
Needs: Python >= 3.10, numpy, pandas, scipy. Run from the folder that contains core.py and prevent.py.
Input .xpt files: DEMO_L, HDL_L, BIOPRO_L, TCHOL_L, GHB_L, BMX_L, BPXO_L, ALB_CR_L, MCQ_L,
BPQ_L, DIQ_L, SMQ_L, ALQ_L, PAQ_L, TRIGLY_L.

Primary outcome: advanced CKM (stages 3-4) with PREVENT-augmented stage 3.
UHR quartiles, SD and trend medians defined in the final analytic sample (n=4,970).
Outputs: final_tables.xlsx (formatted tables) and final_results.json (all estimates).
"""
import json, os, sys
import numpy as np
import pandas as pd
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from core import *
from prevent import prevent

DATA = os.environ.get('NHANES_DIR', '.')
d, full, des_frame, flow, _, _ = build_cohort(DATA)
des = Design(des_frame)
uns = d.attrs['unstageable'].copy()
assert len(d) == 4970 and len(uns) == 7
OUT = {}


def derive(x):
    x = x.copy()
    for c in ['ALQ121', 'ALQ142', 'PAD790Q', 'PAD810Q', 'INDFMPIR']:
        x[c] = x[c].round(6)
    x['Education'] = x.DMDEDUC2.where(x.DMDEDUC2.between(1, 5))
    sm = pd.Series(None, index=x.index, dtype=object)
    sm[x.SMQ020.eq(2)] = 'Never'; sm[x.SMQ020.eq(1) & x.SMQ040.eq(3)] = 'Former'; sm[x.SMQ020.eq(1) & x.SMQ040.isin([1, 2])] = 'Current'
    x['Smoking'] = sm
    x['LipidRx'] = x.BPQ101D.map({1: 1., 2: 0.})
    # alcohol
    nondrink = x.ALQ111.eq(2) | x.ALQ121.eq(0); cur = x.ALQ121.between(1, 10)
    lim = np.where(x.RIAGENDR.eq(2), 1, 2); ok = x.ALQ130.between(1, 76)
    al = pd.Series(None, index=x.index, dtype=object)
    al[nondrink] = 'None'; al[cur & ok & (x.ALQ130 <= lim)] = 'Moderate'; al[cur & ok & (x.ALQ130 > lim)] = 'Above'
    x['Alcohol'] = al
    def weekly(q, u, mins):
        u = u.map(lambda b: b.decode() if isinstance(b, bytes) else b)
        pw = u.map({'D': 7., 'W': 1., 'M': 1 / 4.345, 'Y': 1 / 52.143})
        q = q.where(q < 7777); mins = mins.where(mins < 7777)
        return (q * pw * mins).where(~q.eq(0), 0.)
    mv = weekly(x.PAD790Q, x.PAD790U, x.PAD800) + 2 * weekly(x.PAD810Q, x.PAD810U, x.PAD820)
    pa = pd.Series(None, index=x.index, dtype=object)
    pa[mv.eq(0)] = 'Inactive'; pa[(mv > 0) & (mv < 150)] = 'Insufficient'; pa[mv >= 150] = 'Active'
    x['PA'] = pa
    # PREVENT
    x['TC'] = x.LBXTC.fillna(x.LBXSCH)
    a = dict(age=x.RIDAGEYR, female=x.RIAGENDR.eq(2), tc=x.TC, hdl=x.LBDHDD, sbp=x.SBP_mean,
             dm=(x.LBXGH.ge(6.5) | x.DIQ010.eq(1)).astype(float), smk=x.Smoking.eq('Current').astype(float),
             egfr=x.eGFR, bptx=x.BPQ150.eq(1).astype(float), statin=x.LipidRx.fillna(0))
    el = x.RIDAGEYR.between(30, 79) & ~x.cvd & x.TC.notna()
    x['prevent'] = np.where(el, prevent(**a), np.nan)
    x['prevent_noHDL'] = np.where(el, prevent(**a, hdl_fixed=True), np.nan)
    rf = x.adip | x.met
    base = np.where(x.cvd, 4, np.where(x.very, 3, np.where(x.met, 2, np.where(x.adip, 1, 0))))
    x['StageK'] = base  # kidney-only stage 3 (original manuscript definition)
    for col, src in [('StageP', 'prevent'), ('StageP_noHDL', 'prevent_noHDL')]:
        hi = x[src].ge(.20) & rf
        x[col] = np.where(base == 4, 4, np.where((base == 3) | hi, 3, np.minimum(base, 2)))
    x['AdvP'] = (x.StageP >= 3).astype(int)
    x['AdvP_noHDL'] = (x.StageP_noHDL >= 3).astype(int)
    x['AdvK'] = (x.StageK >= 3).astype(int)
    x['Sec'] = (x.StageP >= 2).astype(int)
    _, met_nl = stage_features(x, drop_tg=True, drop_hdl=True)
    x['Sec_nolipid'] = ((x.StageP >= 3) | met_nl).astype(int)
    x['Stage3P_vs_low'] = np.where(x.StageP == 3, 1, np.where(x.StageP <= 2, 0, np.nan))
    x['Stage4_vs_low'] = np.where(x.StageP == 4, 1, np.where(x.StageP <= 2, 0, np.nan))
    return x


d = derive(d)
uns['Stage'] = 4  # sensitivity: classify isolated self-reported CVD as stage 4
uns = derive(uns)
uns['StageP'] = 4; uns['AdvP'] = 1

# ---- exposure in final sample ----
edges = np.quantile(d.UHR, [0, .25, .5, .75, 1])
_, edges = pd.qcut(d.UHR, 4, retbins=True)
SD = d.UHR.std(); MEAN = d.UHR.mean()
cut = [-np.inf, edges[1], edges[2], edges[3], np.inf]
for x in (d, uns):
    x['Qs'] = pd.cut(x.UHR, cut, labels=['Q1', 'Q2', 'Q3', 'Q4']).astype(str)
    x['uhr_sd'] = (x.UHR - MEAN) / SD
qmed = d.groupby('Qs').UHR.median()
for x in (d, uns):
    x['trend'] = x.Qs.map(qmed)
OUT['exposure'] = dict(edges=[round(v, 2) for v in edges], sd=round(SD, 3), n_per_q=d.Qs.value_counts().sort_index().to_dict(),
                       quartile_medians=qmed.round(2).to_dict())

Q = ('cat', 'Q1', ['Q1', 'Q2', 'Q3', 'Q4'])
M2 = [('RIDAGEYR', 'num'), ('RIAGENDR', ('cat', 1, [1, 2])), ('RIDRETH3', ('cat', 3, [1, 2, 3, 4, 6, 7]))]
M3 = M2 + [('Education', ('cat', 1, [1, 2, 3, 4, 5])), ('INDFMPIR', 'num'), ('Smoking', ('cat', 'Never', ['Never', 'Former', 'Current'])),
           ('eGFR', 'num'), ('LipidRx', 'num')]
M4 = M3 + [('Alcohol', ('cat', 'None', ['None', 'Moderate', 'Above'])), ('PA', ('cat', 'Active', ['Inactive', 'Insufficient', 'Active']))]
need3 = ['Education', 'INDFMPIR', 'Smoking', 'LipidRx']
s3 = d.dropna(subset=need3)
s4 = d.dropna(subset=need3 + ['Alcohol', 'PA'])
assert len(s3) == 4338 and len(s4) == 3849


def est(data, outcome, adj, family='logit', weight='WTPH2YR'):
    rq = fit_glm(data, outcome, [('Qs', Q)] + adj, des, family=family, weight=weight)
    rs = fit_glm(data, outcome, [('uhr_sd', 'num')] + adj, des, family=family, weight=weight)
    rt = fit_glm(data, outcome, [('trend', 'num')] + adj, des, family=family, weight=weight)
    r = dict(n=rq['n'], cases=rq['cases'], p_trend=term(rt, 'trend', des)['p'])
    for k in ['Q2', 'Q3', 'Q4']:
        r[k] = term(rq, f'Qs[{k}]', des)
    r['SD'] = term(rs, 'uhr_sd', des)
    return r


# ---------------- Table 2 ----------------
T2 = {}
for oc in ['AdvP', 'Sec', 'Sec_nolipid']:
    for fam in ['logit', 'poisson']:
        for mname, adj, data in [('Model 1', [], s3), ('Model 2', M2, s3), ('Model 3', M3, s3), ('Model 4', M4, s4)]:
            T2[(oc, fam, mname)] = est(data, oc, adj, fam)
OUT['table2'] = {f'{a}|{b}|{c}': v for (a, b, c), v in T2.items()}

# ---------------- Sensitivity (Model 3, Q4 vs Q1 and per SD) ----------------
M3_noeGFR = [t for t in M3 if t[0] != 'eGFR']
M3_bmi = M3 + [('BMXBMI', 'num')]
M3_nolip = [t for t in M3 if t[0] != 'LipidRx']
with_uns = pd.concat([d, uns], ignore_index=True)
# IPW for missing covariates
d['complete'] = d[need3].notna().all(axis=1).astype(int)
d['StagePc'] = d.StageP.astype(int)
ipw_model = fit_glm(d, 'complete', [('RIDAGEYR', 'num'), ('RIAGENDR', ('cat', 1, [1, 2])), ('RIDRETH3', ('cat', 3, [1, 2, 3, 4, 6, 7])),
                                    ('Qs', Q), ('StagePc', ('cat', 0, [0, 1, 2, 3, 4])), ('eGFR', 'num'), ('BMXBMI', 'num'), ('LBXGH', 'num')], des)
Xc, _ = design_matrix(d, [('RIDAGEYR', 'num'), ('RIAGENDR', ('cat', 1, [1, 2])), ('RIDRETH3', ('cat', 3, [1, 2, 3, 4, 6, 7])),
                          ('Qs', Q), ('StagePc', ('cat', 0, [0, 1, 2, 3, 4])), ('eGFR', 'num'), ('BMXBMI', 'num'), ('LBXGH', 'num')])
pc = 1 / (1 + np.exp(-(Xc @ ipw_model['b'].to_numpy())))
d['w_ipw'] = d.WTPH2YR / pc
s3 = d.dropna(subset=need3)
SENS = {
    'Primary (Model 3)': est(s3, 'AdvP', M3),
    'Stage 3 = very high kidney risk only (original definition)': est(s3, 'AdvK', M3),
    'HDL-C removed from PREVENT': est(s3, 'AdvP_noHDL', M3),
    'eGFR removed from Model 3': est(s3, 'AdvP', M3_noeGFR),
    'BMI added to Model 3': est(s3, 'AdvP', M3_bmi),
    'Unstageable CVD (n=7) classified as stage 4': est(with_uns.dropna(subset=need3), 'AdvP', M3),
    'Inverse-probability weighting for missing covariates': est(s3, 'AdvP', M3, weight='w_ipw'),
    'Cholesterol-lowering medication not adjusted': est(d.dropna(subset=['Education', 'INDFMPIR', 'Smoking']), 'AdvP', M3_nolip),
    'Stage 3 vs stages 0-2': est(s3, 'Stage3P_vs_low', M3),
    'Stage 4 vs stages 0-2': est(s3, 'Stage4_vs_low', M3),
}
# sex-specific UHR quartiles (cut-offs, SD and quartile medians defined within each sex)
sx = s3.copy()
for v in (1, 2):
    m = sx.RIAGENDR == v
    e = np.quantile(d.loc[d.RIAGENDR == v, 'UHR'], [.25, .5, .75])
    sx.loc[m, 'Qs'] = pd.cut(sx.loc[m, 'UHR'], [-np.inf, *e, np.inf], labels=['Q1', 'Q2', 'Q3', 'Q4']).astype(str)
    dv = d.loc[d.RIAGENDR == v, 'UHR']
    sx.loc[m, 'uhr_sd'] = (sx.loc[m, 'UHR'] - dv.mean()) / dv.std()
    qm = pd.cut(dv, [-np.inf, *e, np.inf], labels=['Q1', 'Q2', 'Q3', 'Q4']).astype(str)
    sx.loc[m, 'trend'] = sx.loc[m, 'Qs'].map(dv.groupby(qm).median())
    OUT.setdefault('sex_specific_edges', {})['Male' if v == 1 else 'Female'] = [round(x, 2) for x in e]
items = list(SENS.items())
k = [i for i, (nm, _) in enumerate(items) if nm == 'Stage 3 vs stages 0-2'][0]
items.insert(k, ('Sex-specific UHR quartiles', est(sx, 'AdvP', M3)))
SENS = dict(items)
OUT['sex_specific_PR'] = est(sx, 'AdvP', M3, 'poisson')
OUT['sensitivity'] = SENS

# ---------------- Subgroups ----------------
d['SexG'] = d.RIAGENDR.map({1: 'Male', 2: 'Female'})
d['AgeG'] = np.where(d.RIDAGEYR < 60, '<60', '>=60')
d['BMIG'] = np.where(d.BMXBMI < 30, '<30', '>=30')
d['SmkG'] = d.Smoking
s3 = d.dropna(subset=need3)
SUB = []
for g, levels, omit in [('SexG', ['Female', 'Male'], 'RIAGENDR'), ('AgeG', ['<60', '>=60'], None),
                        ('BMIG', ['<30', '>=30'], None), ('SmkG', ['Never', 'Former', 'Current'], 'Smoking')]:
    adj = [t for t in M3 if t[0] != omit]
    data = s3.copy()
    # interaction terms
    gd = {lv: (data[g] == lv).astype(float) for lv in levels[1:]}
    terms_q = [('Qs', Q)] + adj + ([(f'g_{lv}', 'num') for lv in levels[1:]] if omit is None else [])
    for lv, v in gd.items():
        data[f'g_{lv}'] = v
        for k in ['Q2', 'Q3', 'Q4']:
            data[f'{k}x{lv}'] = (data.Qs == k).astype(float) * v
        data[f'SDx{lv}'] = data.uhr_sd * v
    if omit is not None:
        terms_q = [('Qs', Q)] + adj + [(g, ('cat', levels[0], levels))]
        terms_s = [('uhr_sd', 'num')] + adj + [(g, ('cat', levels[0], levels))]
    else:
        terms_s = [('uhr_sd', 'num')] + adj + [(f'g_{lv}', 'num') for lv in levels[1:]]
    rq = fit_glm(data, 'AdvP', terms_q + [(f'{k}x{lv}', 'num') for k in ['Q2', 'Q3', 'Q4'] for lv in levels[1:]], des)
    rs = fit_glm(data, 'AdvP', terms_s + [(f'SDx{lv}', 'num') for lv in levels[1:]], des)
    p_q4 = wald_F(rq, [f'Q4x{lv}' for lv in levels[1:]], des)
    p_sd = wald_F(rs, [f'SDx{lv}' for lv in levels[1:]], des)
    for lv in levels:
        sub = data[data[g] == lv]
        r = est(sub, 'AdvP', adj)
        SUB.append(dict(group=g, level=lv, n=r['n'], cases=r['cases'], Q4=r['Q4'], SD=r['SD'], p_int_Q4=p_q4, p_int_SD=p_sd))
OUT['subgroups'] = SUB

# ---------------- Restricted cubic spline ----------------
kn = np.percentile(d.UHR, [5, 35, 65, 95])
def rcs(x, k=kn):
    x = np.asarray(x, float); out = []
    norm = (k[-1] - k[0]) ** 2
    for j in range(len(k) - 2):
        t = (np.maximum(x - k[j], 0) ** 3 - np.maximum(x - k[-2], 0) ** 3 * (k[-1] - k[j]) / (k[-1] - k[-2])
             + np.maximum(x - k[-1], 0) ** 3 * (k[-2] - k[j]) / (k[-1] - k[-2])) / norm
        out.append(t)
    return np.column_stack(out)
SPL = {}
for oc in ['AdvP', 'Sec_nolipid']:
    data = s3.copy()
    B = rcs(data.UHR); data['s0'] = data.UHR; data['s1'] = B[:, 0]; data['s2'] = B[:, 1]
    r = fit_glm(data, oc, [('s0', 'num'), ('s1', 'num'), ('s2', 'num')] + M3, des)
    p_overall = wald_F(r, ['s0', 's1', 's2'], des); p_nl = wald_F(r, ['s1', 's2'], des)
    ref = np.median(d.UHR); grid = np.linspace(np.percentile(d.UHR, 1), np.percentile(d.UHR, 99), 80)
    G = np.column_stack([grid, rcs(grid)]) - np.r_[ref, rcs([ref])[0]]
    bb = r['b'][['s0', 's1', 's2']].to_numpy(); VV = r['V'].loc[['s0', 's1', 's2'], ['s0', 's1', 's2']].to_numpy()
    lo = G @ bb; se = np.sqrt(np.einsum('ij,jk,ik->i', G, VV, G)); c = stats.t.ppf(.975, des.df)
    SPL[oc] = dict(p_overall=p_overall, p_nonlinear=p_nl, knots=kn.round(2).tolist(), ref=ref,
                   grid=grid.tolist(), OR=np.exp(lo).tolist(), lo=np.exp(lo - c * se).tolist(), hi=np.exp(lo + c * se).tolist())
OUT['spline'] = {k: {kk: vv for kk, vv in v.items() if kk in ('p_overall', 'p_nonlinear', 'knots', 'ref')} for k, v in SPL.items()}
json.dump(SPL, open('spline_curves.json', 'w'))

# ---------------- Marginal standardisation (Model 3, jackknife CI) ----------------
cc = s3.reset_index(drop=True)
Xq, names = design_matrix(cc, [('Qs', Q)] + M3)
yq = cc.AdvP.to_numpy(float)
qcols = [names.index(f'Qs[{k}]') for k in ['Q2', 'Q3', 'Q4']]
def irls(X, y, w):
    b = np.zeros(X.shape[1])
    for _ in range(100):
        mu = 1 / (1 + np.exp(-(X @ b)))
        st = np.linalg.solve(X.T @ (X * (w * mu * (1 - mu))[:, None]), X.T @ (w * (y - mu))); b += st
        if np.abs(st).max() < 1e-10: break
    return b
def margins(w):
    keep = w > 0; X, y, ww = Xq[keep], yq[keep], w[keep] / w[keep].mean()
    b = irls(X, y, ww); res = {}
    for i, k in enumerate(['Q1', 'Q2', 'Q3', 'Q4']):
        Xk = X.copy(); Xk[:, qcols] = 0
        if i: Xk[:, qcols[i - 1]] = 1
        res[k] = float(np.average(1 / (1 + np.exp(-(Xk @ b))), weights=ww))
    res['PR_Q4_Q1'] = res['Q4'] / res['Q1']; res['RD_Q4_Q1'] = res['Q4'] - res['Q1']
    return res
psus = cc[['SDMVSTRA', 'SDMVPSU']].drop_duplicates().to_numpy()
w0 = cc.WTPH2YR.to_numpy(float); fullm = margins(w0); reps = []
for h, j in psus:
    nh = (psus[:, 0] == h).sum(); rw = w0.copy(); ins = cc.SDMVSTRA.to_numpy() == h
    rw[ins & (cc.SDMVPSU.to_numpy() == j)] = 0; rw[ins & (cc.SDMVPSU.to_numpy() != j)] *= nh / (nh - 1)
    reps.append((nh, margins(rw)))
MARG = {}
for k, th in fullm.items():
    se = np.sqrt(sum((nh - 1) / nh * (r[k] - th) ** 2 for nh, r in reps)); c = stats.t.ppf(.975, des.df)
    if k == 'PR_Q4_Q1':
        lse = np.sqrt(sum((nh - 1) / nh * (np.log(r[k]) - np.log(th)) ** 2 for nh, r in reps))
        MARG[k] = dict(est=th, lo=float(np.exp(np.log(th) - c * lse)), hi=float(np.exp(np.log(th) + c * lse)))
    else:
        MARG[k] = dict(est=th, lo=th - c * se, hi=th + c * se)
OUT['marginal'] = MARG

# ---------------- Table 1 ----------------
def wq(v, w, q):
    # weighted quantile; weights of tied values are pooled first so the result does not depend on tie order
    v, w = np.asarray(v, float), np.asarray(w, float)
    u, inv = np.unique(v, return_inverse=True); wu = np.bincount(inv, w)
    cw = (np.cumsum(wu) - 0.5 * wu) / wu.sum()
    return np.interp(q, cw, u)
groups = [('Overall', d)] + [(q, d[d.Qs == q]) for q in ['Q1', 'Q2', 'Q3', 'Q4']]
rows = [['Unweighted n'] + [f'{len(g):,}' for _, g in groups]]
cont = [('Age, years', 'RIDAGEYR'), ('Poverty-income ratio', 'INDFMPIR'), ('BMI, kg/m²', 'BMXBMI'), ('Waist circumference, cm', 'BMXWAIST'),
        ('Systolic BP, mmHg', 'SBP_mean'), ('Diastolic BP, mmHg', 'DBP_mean'), ('HbA1c, %', 'LBXGH'), ('Serum uric acid, mg/dL', 'LBXSUA'),
        ('HDL-C, mg/dL', 'LBDHDD'), ('Total cholesterol, mg/dL', 'TC'), ('eGFR, mL/min/1.73 m²', 'eGFR')]
for lab, col in cont:
    r = [lab]
    for _, g in groups:
        x = g[[col, 'WTPH2YR']].dropna(); m = np.average(x[col], weights=x.WTPH2YR); s = np.sqrt(np.average((x[col] - m) ** 2, weights=x.WTPH2YR))
        r.append(f'{m:.1f} ± {s:.1f}' if col != 'LBXGH' else f'{m:.2f} ± {s:.2f}')
    rows.append(r)
for lab, col in [('UHR', 'UHR'), ('Triglycerides, mg/dL', 'LBXSTR'), ('UACR, mg/g', 'UACR')]:
    r = [lab + ', median (IQR)']
    for _, g in groups:
        x = g[[col, 'WTPH2YR']].dropna(); a, b_, c_ = (wq(x[col], x.WTPH2YR, q) for q in (.5, .25, .75))
        r.append(f'{a:.1f} ({b_:.1f}–{c_:.1f})')
    rows.append(r)
r = ['10-year PREVENT risk, %, median (IQR)ᵃ']
for _, g in groups:
    x = g[['prevent', 'WTPH2YR']].dropna(); a, b_, c_ = (100 * wq(x.prevent, x.WTPH2YR, q) for q in (.5, .25, .75))
    r.append(f'{a:.1f} ({b_:.1f}–{c_:.1f})')
rows.append(r)
cats = [('Sex', 'RIAGENDR', [(2, 'Female'), (1, 'Male')]),
        ('Race/ethnicity', 'RIDRETH3', [(1, 'Mexican American'), (2, 'Other Hispanic'), (3, 'Non-Hispanic White'), (4, 'Non-Hispanic Black'), (6, 'Non-Hispanic Asian'), (7, 'Other/multiracial')]),
        ('Education', 'Education', [(1, '<9th grade'), (2, '9th–11th grade'), (3, 'High school/GED'), (4, 'Some college/AA'), (5, 'College graduate or above')]),
        ('Smoking', 'Smoking', [('Never', 'Never'), ('Former', 'Former'), ('Current', 'Current')]),
        ('Alcohol use', 'Alcohol', [('None', 'None in past year'), ('Moderate', 'Within limits'), ('Above', 'Above limits')]),
        ('Physical activity', 'PA', [('Inactive', 'Inactive'), ('Insufficient', 'Insufficient'), ('Active', '≥150 min/week')]),
        ('Cholesterol-lowering medication', 'LipidRx', [(1., 'Yes')]),
        ('CKM stage', 'StageP', [(0, 'Stage 0'), (1, 'Stage 1'), (2, 'Stage 2'), (3, 'Stage 3'), (4, 'Stage 4')]),
        ('Outcomes', None, None)]
for lab, col, lv in cats:
    if col is None:
        rows.append([lab] + [''] * 5)
        for olab, oc in [('Advanced CKM (stages 3–4)', 'AdvP'), ('Stages 2–4', 'Sec')]:
            rows.append(['  ' + olab] + [f'{int(g[oc].sum()):,} ({100 * np.average(g[oc], weights=g.WTPH2YR):.1f})' for _, g in groups])
        continue
    rows.append([lab] + [''] * 5)
    for code, name in lv:
        r = ['  ' + name]
        for _, g in groups:
            x = g[[col, 'WTPH2YR']].dropna(); yes = x[col] == code
            r.append(f'{int(yes.sum()):,} ({100 * x.WTPH2YR[yes].sum() / x.WTPH2YR.sum():.1f})')
        rows.append(r)
    miss = [int(g[col].isna().sum()) for _, g in groups]
    if sum(miss):
        rows.append(['  Missing, n'] + [f'{m:,}' for m in miss])
qlab = ['Overall'] + [f'{q}\n({lo:.2f}–{hi:.2f})' for q, lo, hi in zip(['Q1', 'Q2', 'Q3', 'Q4'], [edges[0], edges[1], edges[2], edges[3]], [edges[1], edges[2], edges[3], edges[4]])]
T1 = pd.DataFrame(rows, columns=['Characteristic'] + qlab)
OUT['table1_rows'] = len(T1)
OUT['prevalence'] = dict(AdvP=float(np.average(d.AdvP, weights=d.WTPH2YR)), Sec=float(np.average(d.Sec, weights=d.WTPH2YR)),
                         Sec_nolipid=float(np.average(d.Sec_nolipid, weights=d.WTPH2YR)),
                         stageP=d.StageP.value_counts().sort_index().to_dict(), n_AdvP=int(d.AdvP.sum()))

d.to_pickle('cohort_final.pkl'); T1.to_pickle('table1.pkl')
json.dump(OUT, open('final_results.json', 'w'), indent=1, default=lambda o: float(o) if isinstance(o, (np.floating, np.integer)) else str(o))
print('done')
