"""Export the analysis datasets as CSV. Run after final.py.

  NHANES_merged_before_exclusions.csv  all NHANES Aug 2021-Aug 2023 participants (n = 11,933),
                                       all source files merged one-to-one on SEQN, no exclusions
  UHR_CKM_final_analytic_dataset.csv   final analytic sample (n = 4,970) with all source and derived variables
  UHR_CKM_derived_variables.csv        codebook for the derived variables
"""
import os, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from core import read_xpt_dir, merge_files

DATA = os.environ.get('NHANES_DIR', '.')


def clean(df):
    df = df.copy()
    num = df.select_dtypes('number').columns
    df[num] = df[num].mask(df[num].abs() < 1e-10, 0)   # SAS transport stores some zeros as ~5e-79
    for c in df.columns:
        if df[c].dtype == float and df[c].dropna().eq(df[c].dropna().round()).all():
            df[c] = df[c].astype('Int64')
    return df


merged = clean(merge_files(read_xpt_dir(DATA)))
merged.to_csv('NHANES_merged_before_exclusions.csv', index=False)

d = pd.read_pickle('cohort_final.pkl')
for c in d.columns:
    if d[c].dtype == bool:
        d[c] = d[c].astype(int)
d = clean(d)
d['Complete_case_Model3'] = d[['UHR', 'Advanced', 'RIDAGEYR', 'RIAGENDR', 'RIDRETH3', 'Education', 'INDFMPIR',
                               'Smoking', 'eGFR', 'LipidRx']].notna().all(axis=1).astype(int)
d.to_csv('UHR_CKM_final_analytic_dataset.csv', index=False)

codebook = [
    ('eGFR', 'Estimated GFR, 2021 race-free CKD-EPI creatinine equation (mL/min/1.73 m2)'),
    ('UACR', 'Urine albumin-to-creatinine ratio = 100 x URXUMS / URXUCR (mg/g)'),
    ('UHR', 'Uric acid-to-HDL cholesterol ratio = 100 x LBXSUA / LBDHDD'),
    ('Q', 'UHR quartile in the final sample (Q1-Q4)'),
    ('uhr_sd', 'UHR standardised (per 1 SD)'),
    ('trend', 'Median UHR of the participant\'s quartile (used for p for trend)'),
    ('SBP_mean / DBP_mean', 'Mean of up to three oscillometric readings (mmHg)'),
    ('KDIGO', 'KDIGO 2024 eGFR-albuminuria risk category (Low, Moderate, High, Very high)'),
    ('cvd', '1 = self-reported CHF, CHD, angina, MI or stroke (MCQ160B-F)'),
    ('adip / met', 'Stage 1 feature / stage 2 feature present (main staging)'),
    ('prevent', 'PREVENT base 10-year total CVD risk (ages 30-79 without CVD; inputs truncated to valid ranges)'),
    ('prevent_noHDL', 'PREVENT risk with HDL-C fixed at the reference value (sensitivity analysis)'),
    ('StageP', 'CKM stage 0-4 used in the main analysis (kidney + PREVENT pathways for stage 3)'),
    ('StageK', 'CKM stage with stage 3 = very high kidney risk only (sensitivity analysis)'),
    ('StageP_noHDL', 'CKM stage using PREVENT without HDL-C (sensitivity analysis)'),
    ('AdvP', 'Primary outcome: advanced CKM (StageP 3-4 vs 0-2)'),
    ('Education', 'DMDEDUC2 categories 1-5; 7/9 set to missing'),
    ('Smoking', 'Never / Former / Current from SMQ020 and SMQ040'),
    ('LipidRx', 'Current cholesterol-lowering medication (BPQ101D), 1 = yes'),
    ('Alcohol', 'None in past year / within limits / above limits (1 drink women, 2 men per drinking day)'),
    ('PA', 'Leisure-time activity: Inactive / Insufficient / Active (>=150 min/week MVPA, vigorous x2)'),
    ('Complete_case_Model3', '1 = included in the Model 3 complete-case analysis (n = 4,338)'),
    ('WTPH2YR, SDMVSTRA, SDMVPSU', 'Phlebotomy weight, strata and PSU: use these for all design-based analyses'),
]
pd.DataFrame(codebook, columns=['Variable', 'Definition']).to_csv('UHR_CKM_derived_variables.csv', index=False)
print('merged', merged.shape, '| final', d.shape, '| Model 3 complete cases', d.Complete_case_Model3.sum())
