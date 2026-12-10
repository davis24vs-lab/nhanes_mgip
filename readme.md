# Mass Spectrometry-Detected Monoclonal Gammopathies and Long-Term Mortality in U.S. Adults (NHANES 1999–2004)

Reproducible analytic code and decision log accompanying:

> **Vallejos Soto DA.** *Mass Spectrometry-Detected Monoclonal Gammopathies and Long-Term All-Cause and Cancer Mortality in U.S. Adults: A Nationally Representative Cohort Analysis of NHANES 1999–2004.*

- **Author:** Davis A. Vallejos Soto, School of Medicine, Universidad Católica Santo Toribio de Mogrovejo (USAT), Chiclayo, Peru (ORCID: [0009-0009-9608-1776](https://orcid.org/0009-0009-9608-1776))
- **Contact:** davis24vs@gmail.com
- **Data Sources:** Publicly available [NHANES 1999–2004](https://wwwn.cdc.gov/nchs/nhanes/) demographics, clinical/laboratory files, surplus serum mass spectrometry files (`SSMGMS_A`, `SSMGMS_B`, `SSMGMS_C`), and [NCHS 2019 Public-Use Linked Mortality Files](https://www.cdc.gov/nchs/data-linkage/mortality-public.htm). No restricted or private data are stored in this repository.

## Repository Structure

```text
.
├── R/
│   ├── 01_download_nhanes_data.R       # Downloads official CDC/NCHS 1999-2004 .xpt & 2019 LMF .dat files
│   ├── 02_build_analytic_cohort.R      # Merges cycles, applies 6-yr MEC weights, CKD-EPI 2021 eGFR, IPW & exposure strata
│   ├── 03_primary_cox_and_tables.R     # Table 1, Table 2, direct contrasts, 7 concentration bins & FLC+eGFR models
│   ├── 04_gformula_raowu_bootstrap.R   # Table 3: Coherent piecewise G-formula (B = 1,000 Rao-Wu PSU bootstrap) & sensitivities
│   ├── 05_splines_and_lower_tail.R     # Full-range df=3/df=4 splines, unified regTermTest, 0.20 g/L step & 0.015-<0.03 g/L checks
│   ├── 06_sensitivity_analyses.R       # Table 4 & S1-S6: Model 3, IPW, Fine-Gray, MICE (m=20), survSplit, isotypes, E-values
│   └── 07_generate_figures.R           # Generates Figures 1-3 and Supplementary Figures S1-S2 (300 DPI)
├── run_all.R                           # Master script executing R/01 through R/07 sequentially
├── ANALYSIS_DECISION_LOG.md            # Transparent documentation of prespecified vs. post-hoc analytic decisions
└── .gitignore                          # Excludes raw CDC files and generated outputs
```

## Software Environment

All manuscript results were generated in:
- **R** `4.6.0` (Windows x86_64)
- **Key packages:** `survey` (`4.5`), `survival` (`3.8.6`), `splines`, `mice` (`3.20.0`), `dplyr`, `tibble`, `haven`, `ggplot2`, `patchwork`, `grid`, `gtable`

## How to Reproduce

1. Clone this repository and open R / RStudio with the repository root as your working directory.
2. Install any missing CRAN packages:
   ```r
   install.packages(c("dplyr", "tibble", "haven", "survey", "survival", "splines", "mice", "ggplot2", "patchwork", "gtable"))
   ```
3. Run the entire pipeline from start to finish:
   ```r
   source("run_all.R")
   ```
   *(Runtime note: `R/04_gformula_raowu_bootstrap.R` runs `B = 1,000` full-design Rao–Wu PSU-cluster bootstrap replicates and `R/06_sensitivity_analyses.R` runs `m = 20` MICE imputations; allow ~15–25 minutes total on a standard laptop.)*

## Mapping of Scripts to Manuscript Tables & Figures

| Manuscript Output | Script | Output File(s) |
|---|---|---|
| Sample flow & missingness by race/ethnicity | `R/02_build_analytic_cohort.R` | Console audit + `data/analytic_full.rds` |
| Table 1 (Weighted baseline characteristics) | `R/03_primary_cox_and_tables.R` | `outputs/final_v5/01_table1_weighted_demographics.csv` |
| Table 2 (Prevalences & Primary Model 2 HRs) | `R/03_primary_cox_and_tables.R` | `outputs/final_v5/01_primary_outcomes_m2.csv`, `02_weighted_prevalences_ci.csv`, `03_direct_and_prespecified_contrasts.csv` |
| Table 3 (Coherent piecewise G-formula, `B = 1,000`) | `R/04_gformula_raowu_bootstrap.R` | `outputs/final_v5/07_coherent_gformula_B1000_ARDs.csv` |
| Table 4 & Supplementary Tables S1–S6 | `R/05_splines_and_lower_tail.R`, `R/06_sensitivity_analyses.R` | `outputs/final_v5/*.csv`, `outputs/audit_v2/*.csv` |
| Figures 1–3 & Supplementary Figures S1–S2 | `R/07_generate_figures.R` | `outputs/final_figures_v5/fig1_gformula_v5.png`, `fig2_forest_v5_main.png`, `fig3_spline_full_v5.png`, `figS1_observed_weighted_km_aj.png`, `figS2_exploratory_flc_v5.png` |
