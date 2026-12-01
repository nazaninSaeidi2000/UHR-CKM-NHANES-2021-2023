# Serum Uric Acid-to-HDL Cholesterol Ratio and Advanced CKM Syndrome in US Adults

Analysis code for the manuscript:

> Saeidi N. Serum Uric Acid-to-HDL Cholesterol Ratio and Advanced Cardiovascular-Kidney-Metabolic Syndrome in US Adults: A Cross-Sectional Analysis of NHANES August 2021–August 2023.

Author: Nazanin Saeidi, MD (ORCID 0009-0008-9958-4910)

## Data

The analysis uses 15 public NHANES August 2021–August 2023 files (.xpt), available from https://wwwn.cdc.gov/nchs/nhanes/:

DEMO_L, HDL_L, BIOPRO_L, TCHOL_L, GHB_L, BMX_L, BPXO_L, ALB_CR_L, MCQ_L, BPQ_L, DIQ_L, SMQ_L, ALQ_L, PAQ_L, TRIGLY_L

Download them into one folder. The derived datasets are also included in this repository:

- `NHANES_merged_before_exclusions.csv` – merged NHANES data before exclusions
- `UHR_CKM_final_analytic_dataset.csv` – final analytic sample (n = 4,970)
- `UHR_CKM_derived_variables.csv` – definitions of derived variables

## Code

- `core.py` – data loading, merging, variable derivation and survey-weighted estimation functions
- `prevent.py` – AHA PREVENT 10-year total CVD risk equations
- `final.py` – all main, secondary, subgroup and sensitivity analyses
- `auc.py` – discrimination analyses (AUCs, jackknife confidence intervals)
- `export_datasets.py` – exports the merged and analytic datasets as CSV
- `UHR_CKM_analysis.R` – independent replication in R that reproduces every estimate

## How to run

Python 3.13 (numpy, pandas, scipy). Run in this order:

    NHANES_DIR=/path/to/xpt_files python final.py     # -> final_results.json, cohort_final.pkl
    python auc.py                                     # -> results_auc.csv
    NHANES_DIR=/path/to/xpt_files python export_datasets.py

R 4.3.3 (packages: haven, survey):

    Sys.setenv(NHANES_DIR = "/path/to/xpt_files"); source("UHR_CKM_analysis.R")   # -> UHR_CKM_R_results.csv

## Survey design

Weights WTPH2YR, strata SDMVSTRA, PSUs SDMVPSU (15 strata, 30 PSUs, 15 design degrees of freedom).

## Verification

The Python and R implementations were written separately. All 704 model estimates agree at the reported precision; see `R_vs_Python_comparison.csv`.

## License

MIT
