import numpy as np

COEF = {  # female, male
    'A': (0.7939329, 0.7688528), 'N': (0.0305239, 0.0736174), 'H': (-0.1606857, -0.0954431),
    'S1': (-0.2394003, -0.4347345), 'S2': (0.3600781, 0.3362658), 'D': (0.8667604, 0.7692857),
    'M': (0.5360739, 0.4386871), 'E1': (0.6045917, 0.5378979), 'E2': (0.0433769, 0.0164827),
    'T': (0.3151672, 0.288879), 'St': (-0.1477655, -0.1337349), 'S2T': (-0.0663612, -0.0475924),
    'NSt': (0.1197879, 0.150273), 'AN': (-0.0819715, -0.0517874), 'AH': (0.0306769, 0.0191169),
    'AS2': (-0.0946348, -0.1049477), 'AD': (-0.27057, -0.2251948), 'AM': (-0.078715, -0.0895067),
    'AE1': (-0.1637806, -0.1543702), 'C': (-3.307728, -3.031168)}


def prevent(age, female, tc, hdl, sbp, dm, smk, egfr, bptx, statin, hdl_fixed=False):
    # truncate continuous inputs to the ranges for which PREVENT was developed (as in the AHA calculator)
    tc, hdl = np.clip(np.asarray(tc, float), 130, 320), np.clip(np.asarray(hdl, float), 20, 100)
    sbp, egfr = np.clip(np.asarray(sbp, float), 90, 200), np.clip(np.asarray(egfr, float), 15, 140)
    tc_m, hdl_m = tc / 38.67, hdl / 38.67
    A = (np.asarray(age) - 55) / 10
    N = tc_m - hdl_m - 3.5
    H = np.zeros_like(A) if hdl_fixed else (hdl_m - 1.3) / 0.3
    S1 = (np.minimum(sbp, 110) - 110) / 20; S2 = (np.maximum(sbp, 110) - 130) / 20
    E1 = (np.minimum(egfr, 60) - 60) / -15; E2 = (np.maximum(egfr, 60) - 90) / -15
    terms = dict(A=A, N=N, H=H, S1=S1, S2=S2, D=dm, M=smk, E1=E1, E2=E2, T=bptx, St=statin, S2T=S2 * bptx,
                 NSt=N * statin, AN=A * N, AH=A * H, AS2=A * S2, AD=A * dm, AM=A * smk, AE1=A * E1)
    fem = np.asarray(female, bool)
    x = np.where(fem, COEF['C'][0], COEF['C'][1]).astype(float)
    for k, v in terms.items():
        x = x + np.where(fem, COEF[k][0], COEF[k][1]) * np.asarray(v, float)
    return 1 / (1 + np.exp(-x))

