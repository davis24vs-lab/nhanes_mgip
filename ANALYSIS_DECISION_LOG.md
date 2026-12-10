# Retrospective Analysis Decision Log

**Study:** Mass Spectrometry-Detected Monoclonal Gammopathies and Long-Term All-Cause and Cancer Mortality in U.S. Adults: A Nationally Representative Cohort Analysis of NHANES 1999–2004

**Author:** Davis A. Vallejos Soto (ORCID: 0009-0009-9608-1776)

**Repository:** https://github.com/davis24vs-lab/nhanes_mgip

This study was not preregistered. In accordance with transparent observational reporting practices, the table below distinguishes the initial analysis plan (defined prior to survival modeling) from post-hoc methodological refinements adopted during model checking and peer-review auditing.

| Analytic Element | Timing | Rationale | 
| ----- | ----- | ----- | 
| NHANES 1999–2004 pooling, ≥40-year cohort, all-cause and all-cancer mortality endpoints, CDC operational categories (MGIP 0.015–<0.20 g/L, MS-MGUS ≥0.20 g/L, CDC-negative) | Initial plan (prior to modeling) | Primary clinical and epidemiologic research question following CDC/NCHS release of `SSMGMS_A/B/C`. | 
| Partitioning CDC-negative into Zero peaks (primary reference), Sub-LoQ only (<0.015 g/L), and Light-chain only | Post-hoc refinement | Prevent reference-group heterogeneity from sub-LoQ and unquantified light-chain-only peaks; combined CDC-negative reference retained in Table 2. | 
| Prioritizing Model 2 (sociodemographics, lifestyle, comorbidities) over Model 3 (+eGFR, hemoglobin, albumin, ln-CRP) as primary | Post-hoc refinement | Avoid over-adjustment by potential biological mediators; Model 3 retained in Table 2. | 
| Cause-additive piecewise-time (0–10 and >10 years) G-formula standardization with full-design Rao–Wu PSU-cluster bootstrap (*B* = 1,000, seed `20261209`), plus single-Cox, age-interaction, age 40–79 positivity restriction, and group-specific calibration | Post-hoc refinement | Ensure exact cause additivity (Cancer + CVD + Other = All-Cause), full-design cluster variance while relaxing proportional hazards across the two periods, and positivity/calibration verification. | 
| Full-range natural cubic splines (*df* = 3 and *df* = 4, denominator *df* = 20 and 19), 0.20 g/L step-threshold test, alternative knots (0.10 and 0.50 g/L), fine lower-tail bins (0.015–<0.03 vs. 0.03–<0.05 g/L), redefined MGIP (≥0.03 and ≥0.05 g/L), stabilized selection IPW, and common-outcome E-values | Post-hoc refinement | Characterize concentration-response shape without threshold assumptions, evaluate 14.6% surplus-serum depletion bias, and quantify unmeasured confounding sensitivity. | 
