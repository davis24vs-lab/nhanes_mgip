# Mass Spectrometry-Detected Monoclonal Protein Concentrations and Long-Term Mortality in U.S. Adults (NHANES 1999–2004)

Reproducible R pipeline analyzing surplus-serum MALDI-TOF mass spectrometry monoclonal gammopathy files (`SSMGMS_A/B/C`) and conventional serum protein electrophoresis files (`SSOL_A/B/C`) from NHANES 1999–2004 linked to the 2019 NCHS Public-Use Linked Mortality Files.

**Author:** Davis A. Vallejos Soto (ORCID: 0009-0009-9608-1776)  
**Preprint (earlier v1.0.2 archive):** https://doi.org/10.5281/zenodo.25069965

## Repository Structure
- `run_revision.R`: Master script executing the full pipeline in clean R sessions (`--vanilla`) and writing logs to `outputs/logs/`.
- `R/01_download_nhanes_data.R`: Downloads public CDC/NCHS NHANES 1999–2004 and 2019 linked mortality files.
- `R/02_build_analytic_cohort.R`: Constructs the analytic cohort (`N = 7,797`; primary Model 2 `n = 7,480`), covariates, and exposure strata.
- `R/03_primary_cox_and_tables.R`: Survey-weighted prevalence, baseline Table 1, primary Model 2 Cox regressions, and direct MS-MGUS vs. MGIP contrasts.
- `R/04_gformula_raowu_bootstrap.R`: Cause-additive piecewise-time G-formula standardization with exact event-time probability allocation and 1,000 full-design Rao–Wu PSU bootstrap replicates (Table 3 & Table S3).
- `R/04b_sparse_cells.R`: 1,000-replicate bootstrap diagnostic combining sparse race/ethnicity categories.
- `R/05_splines_and_lower_tail.R`: Continuous log10 natural cubic spline concentration-response models, 0.20 g/L step test, and lower-tail checks.
- `R/06_sensitivity_analyses.R`: Model 3, MICE (20 imputations with weights and strata), Fine–Gray competing risks, IPW selection weighting, isotype/FLC stratification, E-values, and age/time-split models.
- `R/07_generate_figures.R`: Generates Figures 1–3 and Supplementary Figures S1–S2.
- `R/08_conventional_spep_validation.R`: Links `SSOL_A/B/C` (age ≥50 years) and evaluates mortality among 4,900 participants with explicitly negative conventional SPEP reports (Tables S8–S9).
- `R/09_reverse_causation_clinical.R`: Exclusions for ≥5.0 g/L, reported hematologic cancers (`MCQ230A–C`), combined no-baseline-cancer + 5-year landmark, strict `7/9` missingness coding, and Table S5 count audit.
- `R/11_spep_sensitivity.R`: Sensitivity analyses and direct MS-MGUS vs. MGIP contrasts within the negative conventional SPEP subgroup (Table S10) and local MICE reconciliation.
- `ANALYSIS_DECISION_LOG.md`: Transparent log distinguishing initial analysis plans from post-hoc revisions.

## How to Run
Tested end-to-end under R 4.6.0 (Windows 11) and R 4.5.0 with packages `dplyr`, `tibble`, `survey`, `survival`, `splines`, `haven`, `mice`, `ggplot2`, `gtable`, `patchwork`, and `nnet`:

```r
source("run_revision.R")
