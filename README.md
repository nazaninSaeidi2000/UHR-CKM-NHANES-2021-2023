# Serum Uric Acid-to-HDL Cholesterol Ratio and Advanced CKM Syndrome in US Adults

Analysis code for the manuscript:

> Saeidi N. Serum Uric Acid-to-HDL Cholesterol Ratio and Advanced Cardiovascular-Kidney-Metabolic Syndrome in US Adults: A Cross-Sectional Analysis of NHANES August 2021–August 2023.

Author: Nazanin Saeidi, MD (ORCID 0009-0008-9958-4910)

## Data

This study uses publicly available data from the National Health and Nutrition Examination Survey (NHANES), August 2021–August 2023 cycle. The data are not included in this repository. Download the following files from https://wwwn.cdc.gov/nchs/nhanes/ and place them in a folder called `data/`:

[DEMO_L, BIOPRO_L, HDL_L, ... add all the .xpt files you used]

## Code

- `[your_python_script.py]` – main analysis in Python
- `[your_r_script.R]` – independent replication in R that reproduces every estimate in the paper

## How to run

1. Download the NHANES files listed above into `data/`.
2. Run `[your_python_script.py]` (Python 3.13; NumPy, pandas, SciPy).
3. Run `[your_r_script.R]` (R 4.3.3; packages: survey, haven).

## License

MIT
