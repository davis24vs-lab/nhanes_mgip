# Retrospective Analysis Decision Log

**Study:** Mass Spectrometry-Detected Monoclonal Gammopathies and Long-Term All-Cause and Cancer Mortality in U.S. Adults: A Nationally Representative Cohort Analysis of NHANES 1999–2004

**Author:** Davis A. Vallejos Soto (ORCID: 0009-0009-9608-1776)

**Repository:** https://github.com/davis24vs-lab/nhanes_mgip

This study was not preregistered. In accordance with transparent observational reporting practices, the table below distinguishes the initial analysis plan (defined prior to survival modeling) from post-hoc methodological refinements adopted during model checking and internal auditing.

| Analytic Element | Timing | Rationale | 
| ----- | ----- | ----- | 
| NHANES 1999–2004 pooling, ≥40-year cohort, all-cause and all-cancer mortality endpoints, CDC operational categories (MGIP 0.015–<0.20 g/L, MS-MGUS ≥0.20 g/L, CDC-negative) | Initial plan (prior to modeling) | Primary clinical and epidemiologic research question following CDC/NCHS release of `SSMGMS_A/B/C`. | 
| Partitioning CDC-negative into Zero peaks (primary reference), Sub-LoQ only (<0.015 g/L), and Light-chain only | Post-hoc refinement | Prevent reference-group heterogeneity from sub-LoQ and unquantified light-chain-only peaks; combined CDC-negative reference retained in Table 2. | 
| Prioritizing Model 2 (sociodemographics, lifestyle, comorbidities) over Model 3 (+eGFR, hemoglobin, albumin, ln-CRP) as primary | Post-hoc refinement | Avoid over-adjustment by potential biological mediators; Model 3 retained in Table 2. | 
| Cause-additive piecewise-time (0–10 and >10 years) G-formula standardization with full-design Rao–Wu PSU-cluster bootstrap (*B* = 1,000, seed `20261209`), plus single-Cox, age-interaction, age 40–79 positivity restriction, and group-specific calibration | Post-hoc refinement | Ensure exact cause additivity (Cancer + CVD + Other = All-Cause), full-design cluster variance while relaxing proportional hazards across the two periods, and positivity/calibration verification. | 
| Full-range natural cubic splines (*df* = 3 and *df* = 4, denominator *df* = 20 and 19), 0.20 g/L step-threshold test, alternative knots (0.10 and 0.50 g/L), fine lower-tail bins (0.015–<0.03 vs. 0.03–<0.05 g/L), redefined MGIP (≥0.03 and ≥0.05 g/L), stabilized selection IPW, and common-outcome E-values | Post-hoc refinement | Characterize concentration-response shape without threshold assumptions, evaluate 14.6% surplus-serum depletion bias, and quantify unmeasured confounding sensitivity. | 

## Revision after examination of the original estimates

All changes below were made after reviewing the initial results. No new analysis is preregistered. The archived v1.0.2 release and historical preprint predate this work.

| Revision | Classification | Implementation and scope |
|---|---|---|
| Consistent probability accounting | Numerical correction | In 04, for each distinct follow-up time allocate the interval probability of death, S(previous) times 1 − exp(−H), in proportion to the three hazard increments. Assign zero when H is zero. Use the same integration for S3 and calibration. Check additivity, monotonicity and probability bounds. |
| Bootstrap diagnostics | Post hoc after warnings | The five-group race adjustment remains primary. All 1,000 estimates were finite. In 142 replicates at least one Cox fit warned about a potentially infinite coefficient. Retain the full sample of draws, inspect intervals without flagged draws and rerun under a four-group race adjustment in 04b. This second specification combines Other Hispanic with Other/Multiracial only for the diagnostic. One replicate was flagged in this check. |
| Electrophoresis subgroup | Post hoc | 08 links SSOL_A–C by cycle and SEQN among adults aged 50 or older. Use literal SSIMP Negative and blank SSIS and SSOL_H. Report overlap, missing records and insufficient specimens. No universal immunofixation, diagnostic accuracy or incremental prediction claim is intended. |
| Clinical restrictions | Post hoc | 09 retains unquantified signals when excluding ≥5 g/L, separately removes reported hematologic cancer types 11, 21 and 24 in MCQ230A–C, combines no cancer at baseline with >60 months, and excludes unresolved codes 7/9 in binary morbidity variables. |
| Peak and count audit | Correction and clarification | Dominant quantified peak for isotype. Unquantified signals are classified by first reported peak. Forty in the sub-LoQ category have mixed patterns. S5 counts come directly from individual values. |
| Other estimands | Post hoc | Distinguish the age interaction across all exposure groups from MS-MGUS versus zero peaks. Compare abnormal with normal FLC directly within MS-MGUS. Recalculate E-values without intermediate rounding and evaluate splines at exactly 0.10 and 0.20 g/L. |
| Imputation and competing risk | Post hoc sensitivity and clarification | Include the MEC examination weight and masked stratum factor in chained equations. Masked strata are nested within cycle. The stratum factor identifies cycle, so include cycle explicitly only in the analysis models. Use 20 chains with 10 iterations each and seeds 20261210–20261229. Fine–Gray estimates use expanded data with combined weights and fixed censoring weights for variance. |


## December 23, 2026 | Electrophoresis sensitivity analyses and reconciliation

After reviewing the negative electrophoresis subgroup and the overall landmark results, we evaluated four further restrictions in the same subgroup. These exploratory analyses were selected after results were known. Script 11 fits five-level survey Cox models for each outcome and specification, computes a direct contrast using the fitted covariance matrix, and omits the cancer-history covariate when constant. Five-year follow-up starts after month 60. Excluding concentrations of at least 5 g/L removes only two individuals in this subgroup. Results are reported in Table S10 with unadjusted intervals. The joint restriction leaves 3,726 participants, including 436 in the MS-MGUS category and 49 cancer deaths in this category. The corresponding full age-range analysis in script 09 includes 6,012 participants.

All 30 subgroup contrasts agreed between R 4.5.0 and 4.6.0 within a tolerance of 1e-12. The two imputation runs are not numerically identical. The eight rows available at exported precision differ in one HR, three upper limits, and six p-values. The largest differences are 0.01, 0.01 and 0.002, respectively. No lower limit differed. The local Windows run (R 4.6.0, mice 3.20.0, survey 4.5, survival 3.8-6) is used consistently in Table 2. All 20 local loggedEvents entries were NULL. This is not a formal convergence assessment. The exact cause of the small differences remains unresolved. No pooled estimates were selected by statistical significance.
