# ==============================================================================
# Master Runner: Reproduces the complete NHANES 1999-2004 MGIP / MS-MGUS
#                mortality analysis (Tables 1-4, Tables S1-S6, Figures 1-3, S1-S2)
# Usage:         Run from the repository root directory: source("run_all.R")
# ==============================================================================

scripts <- c(
  "R/01_download_nhanes_data.R",
  "R/02_build_analytic_cohort.R",
  "R/03_primary_cox_and_tables.R",
  "R/04_gformula_raowu_bootstrap.R",
  "R/05_splines_and_lower_tail.R",
  "R/06_sensitivity_analyses.R",
  "R/07_generate_figures.R"
)

for (s in scripts) {
  message("\n>>> Running ", s, " ...")
  source(s, local = new.env(parent = globalenv()))
}

message("\n>>> Complete pipeline finished cleanly.")
