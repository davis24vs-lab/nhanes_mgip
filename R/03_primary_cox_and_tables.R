# ==============================================================================
# Project:  Mass Spectrometry-Detected Monoclonal Gammopathies and Long-Term
#           All-Cause and Cancer Mortality in U.S. Adults (NHANES 1999-2004)
# Script:   R/03_primary_cox_and_tables.R
# Purpose:  Produce Table 1 (weighted demographics & clinical characteristics),
#           Table 2 (weighted prevalences & primary Model 2 cause-specific Cox
#           models with df = 44 t-based CIs), direct MS-MGUS vs. MGIP and
#           CDC-negative contrasts, 7-category M-protein concentration models,
#           and renal-adjusted FLC + eGFR + log(FLC sum) exploratory models.
# Output:   outputs/final_v5/*.csv (consumed by R/07_generate_figures.R)
# ==============================================================================

library(dplyr)
library(tibble)
library(survey)
library(survival)
library(splines)

options(survey.lonely.psu = "adjust")
dir.create("outputs/final_v5", recursive = TRUE, showWarnings = FALSE)

df <- readRDS("data/analytic_full.rds")
m2_df <- df %>% filter(cc_m2)
cov_m2 <- "ns(RIDAGEYR, df = 3) + sex + race + cycle + edu + smoking + bmi + diabetes + hypertension + base_cvd + base_cancer"

des_all <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt_mec_6yr,
                     nest = TRUE, data = filter(df, !is.na(wt_mec_6yr) & wt_mec_6yr > 0))
des_full <- des_all
des_an   <- subset(des_all, in_analytic)
des_m2   <- subset(des_all, cc_m2)

extract_svy_t <- function(fit, design, label, pattern = "^mg5_group") {
  cf <- summary(fit)$coefficients
  df_d <- degf(design)
  tc <- qt(0.975, df = df_d)
  idx <- grep(pattern, rownames(cf))
  tibble(
    model   = label,
    term    = rownames(cf)[idx],
    HR      = round(exp(cf[idx, "coef"]), 2),
    CI_low  = round(exp(cf[idx, "coef"] - tc * cf[idx, "robust se"]), 2),
    CI_high = round(exp(cf[idx, "coef"] + tc * cf[idx, "robust se"]), 2),
    p_t     = 2 * pt(-abs(cf[idx, "coef"] / cf[idx, "robust se"]), df = df_d),
    degf    = df_d
  )
}

cat(sprintf("Strata: %d | Unique PSUs: %d | degf(des_all): %d | degf(des_m2): %d\n",
            length(unique(df$SDMVSTRA)), length(unique(df$psu_key)), degf(des_all), degf(des_m2)))

ext_svy <- function(fit, pattern, label) {
  cf <- summary(fit)$coefficients
  df_d <- degf(fit$survey.design)
  tc <- qt(0.975, df = df_d)
  idx <- grep(pattern, rownames(cf))
  tibble(
    model   = label,
    term    = rownames(cf)[idx],
    HR      = round(exp(cf[idx, "coef"]), 2),
    CI_low  = round(exp(cf[idx, "coef"] - tc * cf[idx, "robust se"]), 2),
    CI_high = round(exp(cf[idx, "coef"] + tc * cf[idx, "robust se"]), 2),
    p_t     = 2 * pt(-abs(cf[idx, "coef"] / cf[idx, "robust se"]), df = df_d),
    degf    = df_d
  )
}

# 0. PRIMARY MODEL 2 CAUSE-SPECIFIC COX MODELS & COUNTS (TABLE 2 + FIGURE 2A)
cat("\n=== 0. PRIMARY MODEL 2 CAUSE-SPECIFIC COX MODELS (n = 7,480) ===\n")
fit_all_m2 <- svycoxph(as.formula(paste("Surv(fu_years_pos, death_all) ~ mg5_group +", cov_m2)), design = des_m2)
fit_can_m2 <- svycoxph(as.formula(paste("Surv(fu_years_pos, death_cancer) ~ mg5_group +", cov_m2)), design = des_m2)
fit_cvd_m2 <- svycoxph(as.formula(paste("Surv(fu_years_pos, death_cvd) ~ mg5_group +", cov_m2)), design = des_m2)
fit_oth_m2 <- svycoxph(as.formula(paste("Surv(fu_years_pos, death_other) ~ mg5_group +", cov_m2)), design = des_m2)

tbl_primary <- bind_rows(
  ext_svy(fit_all_m2, "^mg5_group", "All-cause (M2)"),
  ext_svy(fit_can_m2, "^mg5_group", "Cancer (M2)"),
  ext_svy(fit_cvd_m2, "^mg5_group", "CVD (M2)"),
  ext_svy(fit_oth_m2, "^mg5_group", "Other causes (M2)")
)
print(as.data.frame(tbl_primary))
write.csv(tbl_primary, "outputs/final_v5/01_primary_outcomes_m2.csv", row.names = FALSE)

cnt_mg5 <- df %>%
  filter(cc_m2) %>%
  group_by(mg5_group) %>%
  summarise(
    n      = n(),
    ev_all = sum(death_all),
    ev_can = sum(death_cancer),
    ev_cvd = sum(death_cvd),
    ev_oth = sum(death_other),
    .groups = "drop"
  )
print(as.data.frame(cnt_mg5))
write.csv(cnt_mg5, "outputs/final_v5/01b_counts_by_mg5_m2.csv", row.names = FALSE)

# 0B. 7 NON-REFERENCE M-PROTEIN CONCENTRATION CATEGORIES (FIGURE 2B)
cat("\n=== 0B. M-PROTEIN CONCENTRATION CATEGORIES (CANCER, MODEL 2) ===\n")
fit_bins <- svycoxph(as.formula(paste("Surv(fu_years_pos, death_cancer) ~ mprot_bins +", cov_m2)), design = des_m2)
cnt_bins <- df %>%
  filter(cc_m2) %>%
  group_by(mprot_bins) %>%
  summarise(n_cat = n(), ev_cat = sum(death_cancer), .groups = "drop")
tbl_bins <- ext_svy(fit_bins, "^mprot_bins", "Cancer bins (M2)") %>%
  mutate(cat = gsub("^mprot_bins", "", term)) %>%
  left_join(cnt_bins, by = c("cat" = "mprot_bins")) %>%
  select(cat, n_cat, ev_cat, HR, CI_low, CI_high, p_t, degf)
print(as.data.frame(tbl_bins))
write.csv(tbl_bins, "outputs/final_v5/04_concentration_bins_m2.csv", row.names = FALSE)

# 1. WEIGHTED DEMOGRAPHIC TABLE 1 + WEIGHTED PREVALENCES WITH 95% CIs
# ==============================================================================
cat("\n=== 1. WEIGHTED DEMOGRAPHIC TABLE 1 (Model 2 Cohort, n = 7,480) ===\n")
t1_age <- svyby(~RIDAGEYR, ~mg5_group, des_m2, svymean, na.rm = TRUE)
t1_bmi <- svyby(~bmi,      ~mg5_group, des_m2, svymean, na.rm = TRUE)
t1_flc <- df %>% filter(cc_m2) %>% group_by(mg5_group) %>%
  summarise(
    n = n(),
    flc_med = median(flc_sum, na.rm = TRUE),
    flc_q25 = quantile(flc_sum, 0.25, na.rm = TRUE),
    flc_q75 = quantile(flc_sum, 0.75, na.rm = TRUE),
    .groups = "drop"
  )

cat("Weighted Mean Age (SE):\n"); print(t1_age)
cat("Weighted Mean BMI (SE):\n"); print(t1_bmi)
cat("FLC Sum Median (IQR):\n"); print(as.data.frame(t1_flc))

cat_vars <- c("sex", "race", "edu", "smoking", "diabetes", "hypertension", "base_cvd", "base_cancer")
t1_cat_list <- list()
for (v in cat_vars) {
  tab <- svytable(as.formula(paste0("~", v, " + mg5_group")), des_m2)
  pct <- round(100 * prop.table(tab, margin = 2), 1)
  pval <- svychisq(as.formula(paste0("~", v, " + mg5_group")), des_m2)$p.value
  df_v <- as.data.frame.matrix(pct) %>%
    rownames_to_column("level") %>%
    mutate(variable = v, p_design = signif(pval, 3)) %>%
    select(variable, level, everything())
  t1_cat_list[[v]] <- df_v
}
p_age <- regTermTest(svyglm(RIDAGEYR ~ mg5_group, design = des_m2), ~mg5_group)$p
p_bmi <- regTermTest(svyglm(bmi ~ mg5_group, design = des_m2), ~mg5_group)$p
cat(sprintf("Design-based p-values -> Age: %.4g | BMI: %.4g\n", p_age, p_bmi))
t1_cats <- bind_rows(t1_cat_list)
print(as.data.frame(t1_cats))
write.csv(t1_cats, "outputs/final_v5/01_table1_weighted_demographics.csv", row.names = FALSE)
write.csv(left_join(as.data.frame(t1_age), as.data.frame(t1_bmi), by = "mg5_group"),
          "outputs/final_v5/01b_table1_weighted_age_bmi.csv", row.names = FALSE)

cat("\n=== WEIGHTED PREVALENCES WITH 95% CIs (Analytic Cohort N = 7,797) ===\n")
des_an <- update(des_an,
                 is_mgip  = as.integer(SSMSDIAG == 2),
                 is_mgus  = as.integer(SSMSDIAG == 1),
                 is_any_m = as.integer(SSMSDIAG %in% c(1, 2)))
prev_ov <- tibble(
  stratum = "Overall (>=40y)",
  MGIP    = sprintf("%.2f (%.2f-%.2f)", 100*coef(svymean(~is_mgip, des_an)), 100*confint(svymean(~is_mgip, des_an))[1], 100*confint(svymean(~is_mgip, des_an))[2]),
  MS_MGUS = sprintf("%.2f (%.2f-%.2f)", 100*coef(svymean(~is_mgus, des_an)), 100*confint(svymean(~is_mgus, des_an))[1], 100*confint(svymean(~is_mgus, des_an))[2]),
  Any_MP  = sprintf("%.2f (%.2f-%.2f)", 100*coef(svymean(~is_any_m, des_an)), 100*confint(svymean(~is_any_m, des_an))[1], 100*confint(svymean(~is_any_m, des_an))[2])
)
get_prev_by <- function(var_name) {
  b1 <- svyby(~is_mgip, as.formula(paste0("~", var_name)), des_an, svymean, vartype = "ci")
  b2 <- svyby(~is_mgus, as.formula(paste0("~", var_name)), des_an, svymean, vartype = "ci")
  b3 <- svyby(~is_any_m, as.formula(paste0("~", var_name)), des_an, svymean, vartype = "ci")
  tibble(
    stratum = paste0(var_name, ": ", b1[[1]]),
    MGIP    = sprintf("%.2f (%.2f-%.2f)", 100*b1$is_mgip, 100*b1$ci_l, 100*b1$ci_u),
    MS_MGUS = sprintf("%.2f (%.2f-%.2f)", 100*b2$is_mgus, 100*b2$ci_l, 100*b2$ci_u),
    Any_MP  = sprintf("%.2f (%.2f-%.2f)", 100*b3$is_any_m, 100*b3$ci_l, 100*b3$ci_u)
  )
}
tbl_prev <- bind_rows(prev_ov, get_prev_by("age_grp"), get_prev_by("sex"), get_prev_by("race"))
print(as.data.frame(tbl_prev))
write.csv(tbl_prev, "outputs/final_v5/02_weighted_prevalences_ci.csv", row.names = FALSE)

# ==============================================================================
# 2. DIRECT CONTRAST MS-MGUS vs MGIP & PRESPECIFIED vs ALL CDC-NEGATIVE
# ==============================================================================
cat("\n=== 2. DIRECT CONTRAST (MS-MGUS vs MGIP) & PRESPECIFIED (vs ALL CDC-NEGATIVE) ===\n")
des_m2_mgipref <- update(des_m2, mg5_re = relevel(mg5_group, ref = "MGIP"))
direct_res <- bind_rows(
  ext_svy(svycoxph(as.formula(paste0("Surv(fu_years_pos, death_all) ~ mg5_re + ", cov_m2)), des_m2_mgipref), "MS-MGUS", "All-cause: MS-MGUS vs MGIP"),
  ext_svy(svycoxph(as.formula(paste0("Surv(fu_years_pos, death_cancer) ~ mg5_re + ", cov_m2)), des_m2_mgipref), "MS-MGUS", "Cancer: MS-MGUS vs MGIP"),
  ext_svy(svycoxph(as.formula(paste0("Surv(fu_years_pos, death_cvd) ~ mg5_re + ", cov_m2)), des_m2_mgipref), "MS-MGUS", "CVD: MS-MGUS vs MGIP"),
  ext_svy(svycoxph(as.formula(paste0("Surv(fu_years_pos, death_other) ~ mg5_re + ", cov_m2)), des_m2_mgipref), "MS-MGUS", "Other: MS-MGUS vs MGIP"),
  ext_svy(svycoxph(as.formula(paste0("Surv(fu_years_pos, death_all) ~ mg3_cdc + ", cov_m2)), des_m2), "^mg3_cdc", "All-cause: vs All CDC-Negative"),
  ext_svy(svycoxph(as.formula(paste0("Surv(fu_years_pos, death_cancer) ~ mg3_cdc + ", cov_m2)), des_m2), "^mg3_cdc", "Cancer: vs All CDC-Negative")
)
print(as.data.frame(direct_res))
write.csv(direct_res, "outputs/final_v5/03_direct_and_prespecified_contrasts.csv", row.names = FALSE)



# 3. RENAL-ADJUSTED FLC RATIO + eGFR + log(FLC SUM) EXPLORATORY MODELS (FIG S2)
cat("\n=== 3. RENAL-ADJUSTED FLC + eGFR + log(FLC SUM) EXPLORATORY MODELS ===\n")
des_flc_egfr <- subset(des_full, cc_m2 & !is.na(mg_flc_pure) & !is.na(egfr) & !is.na(log_flc_sum))
f_flc_nosum  <- svycoxph(as.formula(paste0("Surv(fu_years_pos, death_cancer) ~ mg_flc_pure + ns(egfr, df=3) + ", cov_m2)),
                         design = des_flc_egfr)
f_flc_wsum   <- svycoxph(as.formula(paste0("Surv(fu_years_pos, death_cancer) ~ mg_flc_pure + ns(egfr, df=3) + log_flc_sum + ", cov_m2)),
                         design = des_flc_egfr)

tbl_flc_rec <- bind_rows(
  extract_svy_t(f_flc_nosum, des_flc_egfr, "Cancer FLC + eGFR (NO FLC sum)",   "^mg_flc_pure(MGIP|MS-MGUS)"),
  extract_svy_t(f_flc_wsum,  des_flc_egfr, "Cancer FLC + eGFR (+ log FLC sum)", "^(mg_flc_pure(MGIP|MS-MGUS)|log_flc_sum)")
)
cat("\nFLC reconciliation (eGFR-adjusted, WITHOUT vs WITH log_flc_sum):\n")
print(as.data.frame(tbl_flc_rec))
write.csv(tbl_flc_rec, "outputs/final_v5/02_flc_egfr_reconciliation.csv", row.names = FALSE)


# 4. AGE >=50y WEIGHTED PREVALENCE (COMPARABLE TO PROMISE/MGBB) & ALL-CAUSE CONCENTRATION BINS
cat("\n=== 4. WEIGHTED PREVALENCE AT AGE >=50y (NHANES 1999-2004) ===\n")
des_50 <- subset(des_all, in_analytic & RIDAGEYR >= 50)
des_50 <- update(des_50,
                 mg_any  = as.integer(mg5_group %in% c("MGIP", "MS-MGUS")),
                 mg_mgip = as.integer(mg5_group == "MGIP"),
                 mg_mgus = as.integer(mg5_group == "MS-MGUS"))
for (v in c("mg_any", "mg_mgip", "mg_mgus")) {
  r <- svymean(as.formula(paste0("~", v)), des_50, na.rm = TRUE)
  ci <- confint(r, df = degf(des_50))
  cat(sprintf("  %-8s (>=50y): %.2f%% (%.2f-%.2f)\n", v, 100*coef(r), 100*ci[1], 100*ci[2]))
}

cat("\n=== 5. ALL-CAUSE MORTALITY BY M-PROTEIN CONCENTRATION (MODEL 2) ===\n")
f_ac_bin <- svycoxph(as.formula(paste("Surv(fu_years_pos, death_all) ~ mprot_bins +", cov_m2)), design = des_m2)
tbl_ac_bins <- ext_svy(f_ac_bin, "^mprot_bins", "All-cause conc (M2)")
print(as.data.frame(tbl_ac_bins))
write.csv(tbl_ac_bins, "outputs/final_v5/04b_concentration_bins_allcause_m2.csv", row.names = FALSE)

# 6. REVERSE KAPLAN-MEIER MEDIAN FOLLOW-UP & TABLE 1 UNWEIGHTED BIOMARKERS
cat("\n=== 6. REVERSE KAPLAN-MEIER MEDIAN FOLLOW-UP & TABLE 1 UNWEIGHTED BIOMARKERS ===\n")
an_df <- df %>% filter(in_analytic)
rkm <- survfit(Surv(fu_years_pos, 1 - death_all) ~ 1, data = an_df)
cat(sprintf("Reverse-KM median follow-up (N = %d): %.2f years\n",
            nrow(an_df), summary(rkm)$table["median"]))

tbl_bio <- m2_df %>%
  mutate(total_ig = SSMSIGG + SSMSIGA + SSMSIGM) %>%
  group_by(mg5_group) %>%
  summarise(
    n            = n(),
    tot_ig_med   = round(median(total_ig, na.rm = TRUE), 1),
    tot_ig_q25   = round(quantile(total_ig, 0.25, na.rm = TRUE), 1),
    tot_ig_q75   = round(quantile(total_ig, 0.75, na.rm = TRUE), 1),
    flc_sum_med  = round(median(flc_sum, na.rm = TRUE), 1),
    flc_sum_q25  = round(quantile(flc_sum, 0.25, na.rm = TRUE), 1),
    flc_sum_q75  = round(quantile(flc_sum, 0.75, na.rm = TRUE), 1),
    pct_low_ig   = round(100 * mean(any_low_ig, na.rm = TRUE), 1),
    .groups      = "drop"
  )
print(as.data.frame(tbl_bio))
write.csv(tbl_bio, "outputs/final_v5/01c_table1_unweighted_biomarkers.csv", row.names = FALSE)
