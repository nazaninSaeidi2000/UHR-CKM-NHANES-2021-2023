# Serum Uric Acid-to-HDL Cholesterol Ratio and Advanced CKM Syndrome in US Adults

Analysis code for the manuscript:

> Saeidi N. Serum Uric Acid-to-HDL Cholesterol Ratio and Advanced Cardiovascular-Kidney-Metabolic Syndrome in US Adults: A Cross-Sectional Analysis of NHANES August 2021–August 2023.

Author: Nazanin Saeidi, MD (ORCID 0009-0008-9958-4910)

## Data

This study uses publicly available data from the National Health and Nutrition Examination Survey (NHANES), August 2021–August 2023 cycle. The data are included in this repository. 
[export_datasets.py]

## Code

- `[auc.py]` – main analysis in Python
- `[UHR_CKM_analysis.R]` – independent replication in R that reproduces every estimate in the paper

## How to run

1. Download the NHANES files listed above into `data/`.
2. Run `[auc.py]` (Python 3.13; NumPy, pandas, SciPy).
3. Run `[UHR_CKM_analysis.R]` (R 4.3.3; packages: survey, haven).

## License

MIT
