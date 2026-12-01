UHR and advanced CKM syndrome, NHANES August 2021-August 2023: analysis code

Input: 15 NHANES August 2021-August 2023 (.xpt) files in one folder:
DEMO_L, HDL_L, BIOPRO_L, TCHOL_L, GHB_L, BMX_L, BPXO_L, ALB_CR_L, MCQ_L,
BPQ_L, DIQ_L, SMQ_L, ALQ_L, PAQ_L, TRIGLY_L
Download from https://wwwn.cdc.gov/nchs/nhanes/ (August 2021-August 2023 cycle).

Python (numpy, pandas, scipy):
  NHANES_DIR=/path/to/xpt python final.py      # all main and sensitivity analyses -> final_results.json
  python auc.py                                # discrimination analyses -> results_auc.csv
  python export_datasets.py                    # merged and final analytic datasets (CSV)

R (packages: haven, survey):
  Sys.setenv(NHANES_DIR = "/path/to/xpt"); source("UHR_CKM_analysis.R")   # -> UHR_CKM_R_results.csv

Survey design: weights WTPH2YR, strata SDMVSTRA, PSUs SDMVPSU (15 design degrees of freedom).
The Python and R implementations were written separately; all 704 model estimates agree
at the reported precision (see 6_Verification/R_vs_Python_comparison.csv).
