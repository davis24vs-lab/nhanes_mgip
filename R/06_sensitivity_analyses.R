# ==============================================================================
# Project:  Mass Spectrometry-Detected Monoclonal Gammopathies and Long-Term
#           All-Cause and Cancer Mortality in U.S. Adults (NHANES 1999-2004)
# Script:   R/06_sensitivity_analyses.R
# Purpose:  Run all Table 4 and Supplementary Tables S1-S6 sensitivity analyses:
#           Model 3 (+ eGFR, Hgb, albumin, log-CRP), IPW for missing surplus
#           serum (c = 0.648), survey-design Fine-Gray competing-risks, MICE
#           multiple imputation (m = 20), unified survSplit (0-10 vs >10y) across
#           all causes, isotype (IgM vs non-IgM), hypogammaglobulinemia exclusion,
#           cycle-stratified HRs, E-values (rare & common RR), Model 2 smoking HR
#           comparators, Stratum 1 3-PSU check, and El-Khoury comparator.
# ==============================================================================

library(dplyr)
library(tibble)
library(survey)
library(survival)
library(splines)
library(mice)

options(survey.lonely.psu = "adjust")
dir.create("outputs/final_v5", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/audit_v2", recursive = TRUE, showWarnings = FALSE)

df <- readRDS("data/analytic_full.rds") %>%
  mutate(
    is_igm = SSMSP1T %in% c(3, 8, 9),
    mg_iso = case_when(
      mg5_group == "Zero peaks"        ~ "Zero peaks",
      mg5_group == "Sub-LoQ only"      ~ "Sub-LoQ only",
      mg5_group == "Light-chain only"  ~ "Light-chain only",
      mg5_group == "MGIP" & is_igm     ~ "MGIP (IgM)",
      mg5_group == "MGIP" & !is_igm    ~ "MGIP (Non-IgM)",
      mg5_group == "MS-MGUS" & is_igm  ~ "MS-MGUS (IgM)",
      mg5_group == "MS-MGUS" & !is_igm ~ "MS-MGUS (Non-IgM)",
      TRUE                             ~ NA_character_
    ) %>% factor(levels = c(
      "Zero peaks", "Sub-LoQ only", "Light-chain only",
      "MGIP (IgM)", "MGIP (Non-IgM)", "MS-MGUS (IgM)", "MS-MGUS (Non-IgM)"
    )),
    cr_status = factor(
      case_when(
        MORTSTAT == 0                     ~ 0L,
        MORTSTAT == 1 & UCOD_LEADING == 2 ~ 1L,
        MORTSTAT == 1 & UCOD_LEADING != 2 ~ 2L,
        TRUE                              ~ NA_integer_
      ),
      levels = c(0, 1, 2),
      labels = c("Censored", "Cancer", "Other")
    )
  )
m2_df <- df %>% filter(cc_m2)
cov_m2 <- "ns(RIDAGEYR, df = 3) + sex + race + cycle + edu + smoking + bmi + diabetes + hypertension + base_cvd + base_cancer"

des_all <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt_mec_6yr,
                     nest = TRUE, data = filter(df, !is.na(wt_mec_6yr) & wt_mec_6yr > 0))
des_full <- des_all
des_an   <- subset(des_all, in_analytic)
des_m2   <- subset(des_all, cc_m2)
des_m3   <- subset(des_all, cc_m3)
tc44     <- qt(0.975, df = 44)
des_cc3  <- des_m3
cov_m3   <- paste0(cov_m2, " + egfr + hgb + albumin + log_crp_pure")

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

ext_svy <- function(fit, pattern, label = "") {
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
ext <- ext_svy

# 1. IPW SELECTION-BIAS SENSITIVITY, E-VALUES & UNIFIED TIME-SPLIT (ALL-CAUSE & CANCER)
# 3. IPW SELECTION-BIAS SENSITIVITY FOR MISSING SURPLUS SERUM (14.6%)
# ==============================================================================
cat("\n=== 3. IPW SELECTION-BIAS SENSITIVITY (MISSING SURPLUS SERUM) ===\n")
df_mec40 <- df %>% filter(RIDAGEYR >= 40, !is.na(wt_mec_6yr) & wt_mec_6yr > 0)
df_mec40 <- df_mec40 %>%
  mutate(
    edu_ipw  = if_else(is.na(edu), "Missing", as.character(edu)),
    smk_ipw  = if_else(is.na(smoking), "Missing", as.character(smoking)),
    diab_ipw = if_else(is.na(diabetes), "Missing", as.character(diabetes)),
    htn_ipw  = if_else(is.na(hypertension), "Missing", as.character(hypertension)),
    cvd_ipw  = if_else(is.na(base_cvd), "Missing", as.character(base_cvd)),
    can_ipw  = if_else(is.na(base_cancer), "Missing", as.character(base_cancer))
  )
m_ipw <- glm(has_ms ~ ns(RIDAGEYR, df = 3) + sex + race + cycle + edu_ipw + smk_ipw +
               diab_ipw + htn_ipw + cvd_ipw + can_ipw,
             data = df_mec40, family = binomial())
p_hat <- predict(m_ipw, type = "response")
p_marg <- mean(df_mec40$has_ms)
df_mec40$wt_ipw <- df_mec40$wt_mec_6yr * (p_marg / pmax(p_hat, 0.05))
des_ipw <- subset(svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt_ipw,
                            nest = TRUE, data = df_mec40), cc_m2)
ipw_res <- bind_rows(
  ext_svy(svycoxph(as.formula(paste0("Surv(fu_years_pos, death_all) ~ mg5_group + ", cov_m2)), des_ipw), "MGIP|MS-MGUS", "IPW-MEC Model 2: All-cause"),
  ext_svy(svycoxph(as.formula(paste0("Surv(fu_years_pos, death_cancer) ~ mg5_group + ", cov_m2)), des_ipw), "MGIP|MS-MGUS", "IPW-MEC Model 2: Cancer")
)
print(as.data.frame(ipw_res))
write.csv(ipw_res, "outputs/final_v5/04_ipw_selection_sensitivity.csv", row.names = FALSE)

# ==============================================================================
# 4. E-VALUES, UNIFIED SURVSPLIT PERIOD HRs, & COMPLETE 95% CIs FOR ALL SUBGROUPS
# ==============================================================================
cat("\n=== 4. E-VALUES & EXACT SURVSPLIT PERIOD HRs ===\n")
evalue_hr <- function(hr) if (hr <= 1) 1 else hr + sqrt(hr * (hr - 1))
rr_common <- function(hr) (1 - 0.5^sqrt(hr)) / (1 - 0.5^sqrt(1 / hr))
cat(sprintf("E-value All-cause MS-MGUS (HR=1.24->RR=%.2f, LCL=1.10->RR=%.2f): Point = %.2f | CI lower = %.2f\n",
            rr_common(1.24), rr_common(1.10), evalue_hr(rr_common(1.24)), evalue_hr(rr_common(1.10))))
cat(sprintf("E-value Cancer    MS-MGUS (HR=1.61, LCL=1.20): Point = %.2f | CI lower = %.2f\n",
            evalue_hr(1.61), evalue_hr(1.20)))

# Exact survSplit common-covariate period-specific HRs (so HR(>10y)/HR(0-10y) == ratio identically!)
dat_m2 <- df %>% filter(cc_m2)
sp_a <- survSplit(Surv(fu_years_pos, death_all) ~ ., data = dat_m2, cut = 10, episode = "ep")
sp_c <- survSplit(Surv(fu_years_pos, death_cancer) ~ ., data = dat_m2, cut = 10, episode = "ep")
mk_sp_vars <- function(d) {
  d %>% mutate(
    mg5_ep = factor(paste0(mg5_group, "_", ifelse(ep == 1, "0_10y", "gt10y"))),
    mg5_ep = relevel(mg5_ep, ref = "Zero peaks_0_10y"),
    gt10_ref = as.integer(ep == 2 & mg5_group == "Zero peaks")
  )
}
# Cleaner parameterization: separate 4-group indicator for ep==1 and ep==2, stratified baseline by ep
sp_a <- sp_a %>% mutate(
  sub_1 = as.integer(mg5_group == "Sub-LoQ only" & ep == 1),
  lc_1  = as.integer(mg5_group == "Light-chain only" & ep == 1),
  mgip_1 = as.integer(mg5_group == "MGIP" & ep == 1),
  mgus_1 = as.integer(mg5_group == "MS-MGUS" & ep == 1),
  sub_2 = as.integer(mg5_group == "Sub-LoQ only" & ep == 2),
  lc_2  = as.integer(mg5_group == "Light-chain only" & ep == 2),
  mgip_2 = as.integer(mg5_group == "MGIP" & ep == 2),
  mgus_2 = as.integer(mg5_group == "MS-MGUS" & ep == 2)
)
sp_c <- sp_c %>% mutate(
  sub_1 = as.integer(mg5_group == "Sub-LoQ only" & ep == 1),
  lc_1  = as.integer(mg5_group == "Light-chain only" & ep == 1),
  mgip_1 = as.integer(mg5_group == "MGIP" & ep == 1),
  mgus_1 = as.integer(mg5_group == "MS-MGUS" & ep == 1),
  sub_2 = as.integer(mg5_group == "Sub-LoQ only" & ep == 2),
  lc_2  = as.integer(mg5_group == "Light-chain only" & ep == 2),
  mgip_2 = as.integer(mg5_group == "MGIP" & ep == 2),
  mgus_2 = as.integer(mg5_group == "MS-MGUS" & ep == 2)
)
des_spa <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt_mec_6yr, nest = TRUE, data = sp_a)
des_spc <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt_mec_6yr, nest = TRUE, data = sp_c)
fm_spa <- as.formula(paste0("Surv(tstart, fu_years_pos, death_all) ~ sub_1 + lc_1 + mgip_1 + mgus_1 + sub_2 + lc_2 + mgip_2 + mgus_2 + ", cov_m2))
fm_spc <- as.formula(paste0("Surv(tstart, fu_years_pos, death_cancer) ~ sub_1 + lc_1 + mgip_1 + mgus_1 + sub_2 + lc_2 + mgip_2 + mgus_2 + ", cov_m2))
fit_spa <- svycoxph(fm_spa, design = des_spa)
fit_spc <- svycoxph(fm_spc, design = des_spc)
sp_res <- bind_rows(
  ext_svy(fit_spa, "mgip_|mgus_", "All-cause survSplit (common covariates)"),
  ext_svy(fit_spc, "mgip_|mgus_", "Cancer survSplit (common covariates)")
)
print(as.data.frame(sp_res))
write.csv(sp_res, "outputs/final_v5/05_survsplit_unified_period_HRs.csv", row.names = FALSE)

# Full 95% CIs for Age-stratified Cancer HRs
cat("\n=== AGE-STRATIFIED CANCER HRs WITH FULL 95% CIs ===\n")
age_res <- bind_rows(lapply(levels(df$age_grp), function(ag) {
  fit_ag <- svycoxph(as.formula(paste0("Surv(fu_years_pos, death_cancer) ~ mg5_group + ", cov_m2)),
                     design = subset(des_m2, age_grp == ag))
  ext_svy(fit_ag, "MGIP|MS-MGUS", paste0("Cancer Age ", ag))
}))
print(as.data.frame(age_res))
write.csv(age_res, "outputs/final_v5/06_age_stratified_cancer_CI.csv", row.names = FALSE)



# 2. MODEL 3 (FULL LABS), ISOTYPE BREAKDOWN & HYPOGAMMAGLOBULINEMIA SENSITIVITY
# 2. MODEL 3 (FULL LABS), IPW FOR MS AVAILABILITY, & eGFR-ADJUSTED FLC
# ------------------------------------------------------------------------------
cat("\n=== 2. MODEL 3 (+LABS), IPW MS-AVAILABILITY, & eGFR-ADJUSTED FLC ===\n")
f_m3_all <- svycoxph(as.formula(paste0("Surv(fu_years_pos, death_all) ~ mg5_group + ", cov_m3)), design = des_m3)
f_m3_can <- svycoxph(as.formula(paste0("Surv(fu_years_pos, death_cancer) ~ mg5_group + ", cov_m3)), design = des_m3)

wt_ipw_col <- "wt_mec_6yr" # Model 3 only; unified stabilized IPW is run in Section 3 below
cat("Using IPW column:", wt_ipw_col, "\n")
des_ipw_full <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA,
                          weights = as.formula(paste0("~", wt_ipw_col)),
                          nest = TRUE, data = filter(df, !is.na(.data[[wt_ipw_col]]) & .data[[wt_ipw_col]] > 0))
des_ipw_m2 <- subset(des_ipw_full, cc_m2)
f_ipw_all  <- svycoxph(as.formula(paste0("Surv(fu_years_pos, death_all) ~ mg5_group + ", cov_m2)), design = des_ipw_m2)
f_ipw_can  <- svycoxph(as.formula(paste0("Surv(fu_years_pos, death_cancer) ~ mg5_group + ", cov_m2)), design = des_ipw_m2)

tbl_m3_ipw <- bind_rows(
  extract_svy_t(f_m3_all,  des_m3,     "Model 3 (+labs) - All-cause"),
  extract_svy_t(f_m3_can,  des_m3,     "Model 3 (+labs) - Cancer"),
  extract_svy_t(f_ipw_all, des_ipw_m2, "IPW MS-avail (M2) - All-cause"),
  extract_svy_t(f_ipw_can, des_ipw_m2, "IPW MS-avail (M2) - Cancer")
)
print(as.data.frame(tbl_m3_ipw))
write.csv(tbl_m3_ipw, "outputs/final_v5/01_model3_and_ipw_ms.csv", row.names = FALSE)

# 3. ISOTYPE BREAKDOWN (IgM vs Non-IgM, M2, MEC, Zero Peaks)
# ------------------------------------------------------------------------------
cat("\n=== 3. ISOTYPE BREAKDOWN (IgM vs Non-IgM, Model 2) ===\n")
f_iso_all <- svycoxph(as.formula(paste0("Surv(fu_years_pos, death_all) ~ mg_iso + ", cov_m2)), design = des_m2)
f_iso_can <- svycoxph(as.formula(paste0("Surv(fu_years_pos, death_cancer) ~ mg_iso + ", cov_m2)), design = des_m2)

cnt_iso <- df %>% filter(cc_m2) %>% group_by(mg_iso) %>%
  summarise(n_cat = n(), ev_all = sum(death_all), ev_can = sum(death_cancer), .groups = "drop")

tbl_iso <- bind_rows(
  extract_svy_t(f_iso_all, des_m2, "Isotype (M2) - All-cause", "^mg_iso") %>%
    mutate(cat = gsub("^mg_iso", "", term)),
  extract_svy_t(f_iso_can, des_m2, "Isotype (M2) - Cancer",    "^mg_iso") %>%
    mutate(cat = gsub("^mg_iso", "", term))
) %>% left_join(cnt_iso, by = c("cat" = "mg_iso")) %>%
  filter(grepl("MGIP|MS-MGUS", cat))
print(as.data.frame(tbl_iso %>% dplyr::select(model, cat, n_cat, ev_all, ev_can, HR, CI_low, CI_high, p_t)))
write.csv(tbl_iso, "outputs/final_v5/03_isotype_m2.csv", row.names = FALSE)

# ------------------------------------------------------------------------------
# 4. HYPOGAMMAGLOBULINEMIA TAIL CHECK IN ZERO PEAKS + SENSITIVITY
# ------------------------------------------------------------------------------
cat("\n=== 4. HYPOGAMMAGLOBULINEMIA CHECK & EXCLUSION SENSITIVITY ===\n")
hypo_tbl <- df %>% filter(cc_m2) %>% group_by(mg5_group) %>%
  summarise(
    n          = n(),
    pct_lowIgG = round(100 * mean(low_igg, na.rm = TRUE), 1),
    pct_lowIgA = round(100 * mean(low_iga, na.rm = TRUE), 1),
    pct_lowIgM = round(100 * mean(low_igm, na.rm = TRUE), 1),
    pct_anyLow = round(100 * mean(any_low_ig, na.rm = TRUE), 1),
    .groups = "drop"
  )
print(as.data.frame(hypo_tbl))
write.csv(hypo_tbl, "outputs/final_v5/04_hypogammaglobulinemia_by_group.csv", row.names = FALSE)

des_nohypo <- subset(des_full, cc_m2 & any_low_ig == 0)
f_nh_all   <- svycoxph(as.formula(paste0("Surv(fu_years_pos, death_all) ~ mg5_group + ", cov_m2)), design = des_nohypo)
f_nh_can   <- svycoxph(as.formula(paste0("Surv(fu_years_pos, death_cancer) ~ mg5_group + ", cov_m2)), design = des_nohypo)
tbl_nohypo <- bind_rows(
  extract_svy_t(f_nh_all, des_nohypo, "Excl. any low Ig (M2) - All-cause"),
  extract_svy_t(f_nh_can, des_nohypo, "Excl. any low Ig (M2) - Cancer")
)
print(as.data.frame(tbl_nohypo))
write.csv(tbl_nohypo, "outputs/final_v5/04b_excl_low_ig_m2.csv", row.names = FALSE)

# ------------------------------------------------------------------------------


# 3. UNIFIED survSplit (CVD & OTHER CAUSES), EL-KHOURY COMPARATOR & IPW DIAGNOSTICS
# 5. UNIFIED survSplit (0-10 vs >10y) FOR CVD AND OTHER CAUSES
# ------------------------------------------------------------------------------
cat("\n=== 5. UNIFIED survSplit (0-10 vs >10y) FOR CVD & OTHER CAUSES ===\n")
for (ev in c("death_cvd", "death_other")) {
  sp_d <- survSplit(as.formula(paste("Surv(fu_years_pos,", ev, ") ~ .")),
                    data = m2_df, cut = 10, episode = "ep", id = "id_sp") %>%
    mutate(
      post10 = as.integer(ep == 2),
      sub_p10  = as.integer(mg5_group == "Sub-LoQ only" & post10 == 1),
      lc_p10   = as.integer(mg5_group == "Light-chain only" & post10 == 1),
      mgip_p10 = as.integer(mg5_group == "MGIP" & post10 == 1),
      mgus_p10 = as.integer(mg5_group == "MS-MGUS" & post10 == 1)
    )
  des_t <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt_mec_6yr, nest = TRUE, data = sp_d)
  f_t <- svycoxph(as.formula(paste("Surv(tstart, fu_years_pos,", ev, ") ~ mg5_group + sub_p10 + lc_p10 + mgip_p10 + mgus_p10 +", cov_m2)),
                  design = des_t)
  cf <- coef(f_t); V <- vcov(f_t)
  b1 <- cf["mg5_groupMS-MGUS"]; se1 <- sqrt(V["mg5_groupMS-MGUS", "mg5_groupMS-MGUS"])
  bi <- cf["mgus_p10"];         sei <- sqrt(V["mgus_p10", "mgus_p10"])
  b2 <- b1 + bi
  se2 <- sqrt(V["mg5_groupMS-MGUS", "mg5_groupMS-MGUS"] + V["mgus_p10", "mgus_p10"] +
              2 * V["mg5_groupMS-MGUS", "mgus_p10"])
  rt_t <- regTermTest(f_t, ~ sub_p10 + lc_p10 + mgip_p10 + mgus_p10, method = "Wald")
  cat(sprintf("%s MS-MGUS | 0-10y: %.2f (%.2f-%.2f, p=%.3f) | >10y: %.2f (%.2f-%.2f, p=%.3f) | ratio: %.2f (%.2f-%.2f) | joint p=%.3f (df=%d,%d)\n",
              ev,
              exp(b1), exp(b1 - tc44*se1), exp(b1 + tc44*se1), 2*pt(-abs(b1/se1), 44),
              exp(b2), exp(b2 - tc44*se2), exp(b2 + tc44*se2), 2*pt(-abs(b2/se2), 44),
              exp(bi), exp(bi - tc44*sei), exp(bi + tc44*sei), rt_t$p, rt_t$df, rt_t$ddf))
}

# ------------------------------------------------------------------------------

# 7. COMPARABLE EL-KHOURY HR & 8. LUNN-MCNEIL CAUSE HETEROGENEITY
# ------------------------------------------------------------------------------
cat("\n=== 7. COMPARABLE EL-KHOURY HR (ANY M-PROTEIN VS ZERO PEAKS) ===\n")
m2_el <- m2_df %>% mutate(
  any_mp = case_when(
    mg5_group == "Zero peaks" ~ "Zero peaks",
    mg5_group %in% c("MGIP", "MS-MGUS") ~ "Any M-protein",
    TRUE ~ as.character(mg5_group)
  ) %>% factor(levels = c("Zero peaks", "Sub-LoQ only", "Light-chain only", "Any M-protein"))
)
des_el <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt_mec_6yr, nest = TRUE, data = m2_el)
f_el_all <- svycoxph(as.formula(paste("Surv(fu_years_pos, MORTSTAT) ~ any_mp +", cov_m2)), design = des_el)
cat("Any M-protein vs Zero peaks (All-cause, full follow-up):\n")
print(as.data.frame(ext_svy(f_el_all, "^any_mpAny")))

sp_el <- survSplit(Surv(fu_years_pos, MORTSTAT) ~ ., data = m2_el, cut = 10, episode = "ep", id = "id_el") %>%
  filter(ep == 1)
des_el10 <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt_mec_6yr, nest = TRUE, data = sp_el)
f_el_10 <- svycoxph(as.formula(paste("Surv(tstart, fu_years_pos, MORTSTAT) ~ any_mp +", cov_m2)), design = des_el10)
cat("Any M-protein vs Zero peaks (All-cause, 0-10 years):\n")
print(as.data.frame(ext_svy(f_el_10, "^any_mpAny")))


# ------------------------------------------------------------------------------
# 9. IPW DIAGNOSTICS & TABLE 1 WEIGHTED MEDIANS / COLUMNS
# ------------------------------------------------------------------------------
cat("\n=== 9. IPW DIAGNOSTICS & TABLE 1 WEIGHTED MEDIANS ===\n")
mec40 <- filter(df, !is.na(wt_mec_6yr) & wt_mec_6yr > 0 & RIDAGEYR >= 40)
ipw_df <- mec40 %>% filter(!is.na(edu) & !is.na(smoking) & !is.na(diabetes) & !is.na(hypertension) & !is.na(base_cvd) & !is.na(base_cancer))
fit_ipw <- glm(has_ms ~ ns(RIDAGEYR, df = 3) + sex + race + cycle + edu + smoking + diabetes + hypertension + base_cvd + base_cancer,
               data = ipw_df, family = binomial())
p_hat <- predict(fit_ipw, type = "response")
sw_obs <- (mean(ipw_df$has_ms) / p_hat)[ipw_df$has_ms == 1]
cat(sprintf("IPW stabilized weights (n=%d): min=%.2f, mean=%.2f, SD=%.2f, max=%.2f\n",
            length(sw_obs), min(sw_obs), mean(sw_obs), sd(sw_obs), max(sw_obs)))
cat("Weighted medians (FLC sum):\n")
for (g in levels(m2_df$mg5_group)) { q <- coef(svyquantile(~flc_sum, subset(des_m2, mg5_group == g), quantiles = c(0.25, 0.5, 0.75), na.rm = TRUE, ci = FALSE)); cat(sprintf("  %-18s: Q25=%.2f | Med=%.2f | Q75=%.2f\n", g, q[1], q[2], q[3])) }
cat("Age >=80 count per group (positivity check):\n")
print(table(m2_df$mg5_group, m2_df$age_grp))
cat("\n=== ALL BLOCKS 5-9 COMPLETE ===\n")


# 4. STRATUM 1 PSU CHECK, SMOKING HR COMPARATOR, IPW AUC & PACKAGE VERSIONS
# 3. STRATUM 1 PSU BY CYCLE & AGE 40-79 POSITIVITY G-FORMULA CHECK
# ------------------------------------------------------------------------------
cat("\n=== 3. STRATUM 1 PSU BY CYCLE & AGE 40-79 POSITIVITY CHECK ===\n")
print(df %>% filter(SDMVSTRA == 1) %>% distinct(cycle, SDMVSTRA, SDMVPSU))

p3_79 <- m2_df %>% filter(mg5_group %in% c("Zero peaks", "MGIP", "MS-MGUS") & RIDAGEYR < 80) %>%
  mutate(mg3 = droplevels(mg5_group))
kn79 <- attr(ns(p3_79$RIDAGEYR, df = 3), "knots"); bk79 <- attr(ns(p3_79$RIDAGEYR, df = 3), "Boundary.knots")
cov79 <- "ns(RIDAGEYR, knots = kn79, Boundary.knots = bk79) + sex + race + cycle + edu + smoking + bmi + diabetes + hypertension + base_cvd + base_cancer"
fc79 <- coxph(as.formula(paste("Surv(fu_years_pos, death_cancer) ~ mg3 +", cov79)), data = p3_79, weights = wt_mec_6yr, model = TRUE)

# 4. SMOKING HR COMPARATOR, IPW AUC, SAVED B=1000 CIs & PACKAGE VERSIONS
# ------------------------------------------------------------------------------
cat("\n=== 4. SMOKING HR COMPARATOR, IPW AUC, SAVED B=1000 CIs & VERSIONS ===\n")
f_m2_can <- svycoxph(as.formula(paste("Surv(fu_years_pos, death_cancer) ~ mg5_group +", cov_m2)), design = des_m2)
cat("Model 2 smoking HRs for Cancer mortality (E-value comparator):\n")
print(as.data.frame(ext_svy(f_m2_can, "smoking")))

mec40 <- filter(df, !is.na(wt_mec_6yr) & wt_mec_6yr > 0 & RIDAGEYR >= 40)
ipw_df <- mec40 %>% filter(!is.na(edu) & !is.na(smoking) & !is.na(diabetes) & !is.na(hypertension) & !is.na(base_cvd) & !is.na(base_cancer))
fit_ipw <- glm(has_ms ~ ns(RIDAGEYR, df = 3) + sex + race + cycle + edu + smoking + diabetes + hypertension + base_cvd + base_cancer,
               data = ipw_df, family = binomial())
p_hat <- predict(fit_ipw, type = "response")
y1 <- p_hat[ipw_df$has_ms == 1]; y0 <- p_hat[ipw_df$has_ms == 0]
auc_ipw <- mean(outer(y1, y0, ">") + 0.5 * outer(y1, y0, "=="))
cat(sprintf("IPW logistic model c-statistic (AUC): %.3f\n", auc_ipw))

if (file.exists("outputs/final_v5/07_coherent_gformula_B1000_summary.csv")) {
  cat("Saved B=1,000 G-formula summary (full CIs):\n")
  print(read.csv("outputs/final_v5/07_coherent_gformula_B1000_summary.csv"))
}

cat(sprintf("Versions -> R: %s | survey: %s | survival: %s | mice: %s\n",
            R.version.string, as.character(packageVersion("survey")),
            as.character(packageVersion("survival")),
            if (requireNamespace("mice", quietly = TRUE)) as.character(packageVersion("mice")) else "NA"))
cat("\n=== ALL FINAL CHECKS COMPLETE ===\n")


# 5. EXACT IPW CANCER SE / CI VERIFICATION
tc44 <- qt(0.975, df = 44)
# 2. QUICK VERIFICATION OF IPW CANCER SE / CI vs PRIMARY (Reviewer #2 COS check)
# ------------------------------------------------------------------------------
mec40 <- filter(df, !is.na(wt_mec_6yr) & wt_mec_6yr > 0 & RIDAGEYR >= 40)
ipw_df <- mec40 %>% filter(!is.na(edu) & !is.na(smoking) & !is.na(diabetes) &
                           !is.na(hypertension) & !is.na(base_cvd) & !is.na(base_cancer))
fit_p <- glm(has_ms ~ ns(RIDAGEYR, df = 3) + sex + race + cycle + edu + smoking +
             diabetes + hypertension + base_cvd + base_cancer, data = ipw_df, family = binomial())
p_marg <- mean(ipw_df$has_ms)
ipw_df$ipw_stab <- ifelse(ipw_df$has_ms == 1, p_marg / predict(fit_p, type = "response"), NA_real_)
ipw_df$wt_ipw   <- ipw_df$wt_mec_6yr * ipw_df$ipw_stab

des_ipw_sub <- subset(
  svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt_ipw, nest = TRUE,
            data = filter(ipw_df, !is.na(wt_ipw))),
  cc_m2
)
f_ipw_can <- svycoxph(as.formula(paste("Surv(fu_years_pos, death_cancer) ~ mg5_group +", cov_m2)),
                      design = des_ipw_sub)
cf_ipw <- summary(f_ipw_can)$coefficients["mg5_groupMS-MGUS", ]
cat(sprintf("IPW Cancer MS-MGUS check: HR=%.2f (95%% CI %.2f-%.2f, SE=%.4f, p=%.4g)\n",
            exp(cf_ipw["coef"]), exp(cf_ipw["coef"] - tc44 * cf_ipw["robust se"]),
            exp(cf_ipw["coef"] + tc44 * cf_ipw["robust se"]), cf_ipw["robust se"],
            2 * pt(-abs(cf_ipw["coef"] / cf_ipw["robust se"]), df = 44)))


# 6. CYCLE-STRATIFIED CANCER HRs, SURVEY-DESIGN FINE-GRAY & MICE (m = 20)
extract_08c <- function(fit, label, pattern) {
  cf    <- coef(fit)
  se    <- sqrt(diag(vcov(fit)))
  df_d  <- max(degf(fit$survey.design) - length(cf), 1)
  tval  <- cf / se
  pval  <- 2 * pt(-abs(tval), df = df_d)
  tcrit <- qt(0.975, df = df_d)
  tibble(
    model   = label,
    term    = names(cf),
    HR      = round(exp(cf), 2),
    CI_low  = round(exp(cf - tcrit * se), 2),
    CI_high = round(exp(cf + tcrit * se), 2),
    p_t     = signif(pval, 3),
    n       = fit$n,
    events  = fit$nevent
  ) %>% filter(grepl(pattern, term))
}
df_cc <- df %>% filter(cc_m2)
# 9. CYCLE-STRATIFIED CANCER HRs (Parsimonious age + sex + race; df = 13-15)
# ==============================================================================
cat("\n=== 9. CYCLE-STRATIFIED CANCER HRs (Age + Sex + Race, Single-Cycle df) ===\n")
res_cy <- lapply(c("1999-2000", "2001-2002", "2003-2004"), function(cy) {
  d_cy <- subset(des_cc3, cycle == cy)
  f_cy <- svycoxph(Surv(fu_years_pos, death_cancer) ~ mg_group + RIDAGEYR + sex + race, design = d_cy)
  extract_08c(f_cy, paste("Cancer", cy), "^mg_group")
}) %>% bind_rows()
print(res_cy, width = Inf)
write.csv(res_cy, "outputs/audit_v2/cycle_stratified_cancer.csv", row.names = FALSE)

# ==============================================================================
# 10. PROPER SURVEY-DESIGN FINE-GRAY (svycoxph on finegray() expanded data)
# ==============================================================================
cat("\n=== 10. SURVEY-DESIGN FINE-GRAY (Cancer Mortality sHR, M2, Clean 5-grp) ===\n")
dat_fg_in <- df %>% filter(cc_m2)
fg_exp <- finegray(Surv(fu_years_pos, cr_status) ~ ., data = dat_fg_in, etype = "Cancer", id = SEQN)
fg_exp$fg_svy_wt <- fg_exp$wt_mec_6yr * fg_exp$fgwt

des_fg <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~fg_svy_wt,
                    nest = TRUE, data = fg_exp)
fit_fg_svy <- svycoxph(
  as.formula(paste0("Surv(fgstart, fgstop, fgstatus) ~ mg5_group + ", cov_m2)),
  design = des_fg
)
res_fg_svy <- extract_08c(fit_fg_svy, "Survey Fine-Gray Cancer (M2, Clean 5-grp)", "^mg5_group")
print(res_fg_svy, width = Inf)
write.csv(res_fg_svy, "outputs/audit_v2/survey_finegray_clean5.csv", row.names = FALSE)

# ==============================================================================
# 11. MULTIPLE IMPUTATION (MICE, m = 20, Full N = 7,797)
# ==============================================================================
cat("\n=== 11. MULTIPLE IMPUTATION (MICE, m = 20, Full N = 7,797) ===\n")
dat_mi <- df %>%
  filter(in_analytic) %>%
  mutate(
    H0_all = nelsonaalen(., fu_years_pos, death_all),
    H0_can = nelsonaalen(., fu_years_pos, death_cancer)
  ) %>%
  select(
    SEQN, SDMVPSU, SDMVSTRA, wt_mec_6yr, fu_years_pos, death_all, death_cancer,
    H0_all, H0_can, mg5_group, RIDAGEYR, sex, race, cycle,
    edu, smoking, bmi, diabetes, hypertension, base_cvd, base_cancer
  )

pred_mat <- make.predictorMatrix(dat_mi)
pred_mat[, c("SEQN", "SDMVPSU", "SDMVSTRA", "wt_mec_6yr", "fu_years_pos")] <- 0
pred_mat[c("SEQN", "SDMVPSU", "SDMVSTRA", "wt_mec_6yr", "fu_years_pos",
           "death_all", "death_cancer", "H0_all", "H0_can",
           "mg5_group", "RIDAGEYR", "sex", "race", "cycle"), ] <- 0

set.seed(20261209)
imp <- mice(dat_mi, m = 20, maxit = 10, predictorMatrix = pred_mat, printFlag = FALSE)

pool_svycox <- function(outcome_var, label) {
  fits <- lapply(1:20, function(i) {
    d_i <- complete(imp, i)
    des_i <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt_mec_6yr,
                       nest = TRUE, data = d_i)
    svycoxph(as.formula(paste0("Surv(fu_years_pos, ", outcome_var, ") ~ mg5_group + ", cov_m2)),
             design = des_i)
  })
  terms_mg <- grep("^mg5_group", names(coef(fits[[1]])), value = TRUE)
  lapply(terms_mg, function(trm) {
    q <- sapply(fits, function(f) coef(f)[trm])
    u <- sapply(fits, function(f) vcov(f)[trm, trm])
    qbar <- mean(q)
    ubar <- mean(u)
    b    <- var(q)
    tvar <- ubar + (1 + 1 / 20) * b
    se   <- sqrt(tvar)
    pval <- 2 * pnorm(-abs(qbar / se))
    tibble(
      model   = label,
      term    = trm,
      HR      = round(exp(qbar), 2),
      CI_low  = round(exp(qbar - 1.96 * se), 2),
      CI_high = round(exp(qbar + 1.96 * se), 2),
      p_value = signif(pval, 3)
    )
  }) %>% bind_rows()
}

res_mice <- bind_rows(
  pool_svycox("death_all",    "MICE m=20 All-cause M2 (N=7,797)"),
  pool_svycox("death_cancer", "MICE m=20 Cancer M2 (N=7,797)")
)
print(res_mice, width = Inf)
write.csv(res_mice, "outputs/audit_v2/mice_pooled_m2.csv", row.names = FALSE)

cat("\n=== ALL AUDIT FIXES COMPLETE ===\n")


# ==============================================================================
# 8. ADDITIONAL TABLE 4 SENSITIVITIES & INTERACTION TESTS (100% --vanilla)
# ==============================================================================
cat("\n=== 8. ADDITIONAL TABLE 4 SENSITIVITIES & INTERACTION TESTS ===\n")

# 8a. Schoenfeld proportional-hazards tests (weighted Cox)
f_ph_all <- coxph(as.formula(paste("Surv(fu_years_pos, death_all) ~ mg5_group +", cov_m2)),
                  data = m2_df, weights = wt_mec_6yr)
f_ph_can <- coxph(as.formula(paste("Surv(fu_years_pos, death_cancer) ~ mg5_group +", cov_m2)),
                  data = m2_df, weights = wt_mec_6yr)
cat("Schoenfeld PH p (mg5_group) -> All-cause:", cox.zph(f_ph_all)$table["mg5_group", "p"],
    "| Cancer:", cox.zph(f_ph_can)$table["mg5_group", "p"], "\n")

# 8b. 5-year landmark (fu_years_pos > 5)
des_lm5 <- subset(des_all, cc_m2 & fu_years_pos > 5)
f_lm5_a <- svycoxph(as.formula(paste("Surv(fu_years_pos, death_all) ~ mg5_group +", cov_m2)), design = des_lm5)
f_lm5_c <- svycoxph(as.formula(paste("Surv(fu_years_pos, death_cancer) ~ mg5_group +", cov_m2)), design = des_lm5)

# 8c. Attained-age time scale
des_age <- update(des_m2, age_exit = RIDAGEYR + fu_years_pos)
cov_noage <- "sex + race + cycle + edu + smoking + bmi + diabetes + hypertension + base_cvd + base_cancer"
f_aa_a  <- svycoxph(as.formula(paste("Surv(RIDAGEYR, age_exit, death_all) ~ mg5_group +", cov_noage)), design = des_age)
f_aa_c  <- svycoxph(as.formula(paste("Surv(RIDAGEYR, age_exit, death_cancer) ~ mg5_group +", cov_noage)), design = des_age)

# 8d. Excluding baseline cancer (base_cancer == 0)
des_nocan <- subset(des_all, cc_m2 & base_cancer == 0)
cov_nocan <- "ns(RIDAGEYR, df = 3) + sex + race + cycle + edu + smoking + bmi + diabetes + hypertension + base_cvd"
f_nc_a  <- svycoxph(as.formula(paste("Surv(fu_years_pos, death_all) ~ mg5_group +", cov_nocan)), design = des_nocan)
f_nc_c  <- svycoxph(as.formula(paste("Surv(fu_years_pos, death_cancer) ~ mg5_group +", cov_nocan)), design = des_nocan)

# 8e. Excluding BMI adjustment
cov_nobmi <- "ns(RIDAGEYR, df = 3) + sex + race + cycle + edu + smoking + diabetes + hypertension + base_cvd + base_cancer"
f_nb_a  <- svycoxph(as.formula(paste("Surv(fu_years_pos, death_all) ~ mg5_group +", cov_nobmi)), design = des_m2)
f_nb_c  <- svycoxph(as.formula(paste("Surv(fu_years_pos, death_cancer) ~ mg5_group +", cov_nobmi)), design = des_m2)

# 8f. Combined Zero + Sub-LoQ reference
des_zs  <- update(des_m2, mg4_zs = factor(ifelse(mg5_group %in% c("Zero peaks", "Sub-LoQ only"),
                  "Zero+SubLoQ", as.character(mg5_group)),
                  levels = c("Zero+SubLoQ", "Light-chain only", "MGIP", "MS-MGUS")))
f_zs_a  <- svycoxph(as.formula(paste("Surv(fu_years_pos, death_all) ~ mg4_zs +", cov_m2)), design = des_zs)
f_zs_c  <- svycoxph(as.formula(paste("Surv(fu_years_pos, death_cancer) ~ mg4_zs +", cov_m2)), design = des_zs)

tbl_sens_extra <- bind_rows(
  ext_svy(f_lm5_a, "^mg5_group(MGIP|MS-MGUS)", "5-yr landmark: All-cause"),
  ext_svy(f_lm5_c, "^mg5_group(MGIP|MS-MGUS)", "5-yr landmark: Cancer"),
  ext_svy(f_aa_a,  "^mg5_group(MGIP|MS-MGUS)", "Attained-age: All-cause"),
  ext_svy(f_aa_c,  "^mg5_group(MGIP|MS-MGUS)", "Attained-age: Cancer"),
  ext_svy(f_nc_a,  "^mg5_group(MGIP|MS-MGUS)", "Excl base_cancer: All-cause"),
  ext_svy(f_nc_c,  "^mg5_group(MGIP|MS-MGUS)", "Excl base_cancer: Cancer"),
  ext_svy(f_nb_a,  "^mg5_group(MGIP|MS-MGUS)", "No BMI: All-cause"),
  ext_svy(f_nb_c,  "^mg5_group(MGIP|MS-MGUS)", "No BMI: Cancer"),
  ext_svy(f_zs_a,  "^mg4_zs(MGIP|MS-MGUS)",    "Zero+SubLoQ ref: All-cause"),
  ext_svy(f_zs_c,  "^mg4_zs(MGIP|MS-MGUS)",    "Zero+SubLoQ ref: Cancer")
)
print(as.data.frame(tbl_sens_extra))
write.csv(tbl_sens_extra, "outputs/final_v5/08_additional_table4_sensitivities.csv", row.names = FALSE)

# 8g. Unified stabilized IPW (complete-case logistic model on MEC >=40y, c = 0.648) for BOTH All-cause and Cancer
f_ipw_all_u <- svycoxph(as.formula(paste("Surv(fu_years_pos, death_all) ~ mg5_group +", cov_m2)), design = des_ipw_sub)
f_ipw_can_u <- svycoxph(as.formula(paste("Surv(fu_years_pos, death_cancer) ~ mg5_group +", cov_m2)), design = des_ipw_sub)
tbl_ipw_u <- bind_rows(
  ext_svy(f_ipw_all_u, "^mg5_group(MGIP|MS-MGUS)", "Unified IPW (c=0.648): All-cause"),
  ext_svy(f_ipw_can_u, "^mg5_group(MGIP|MS-MGUS)", "Unified IPW (c=0.648): Cancer")
)
cat("\nUnified Stabilized IPW (complete-case MEC >=40y, c=0.648, robust se):\n")
print(as.data.frame(tbl_ipw_u))
write.csv(tbl_ipw_u, "outputs/final_v5/04_ipw_selection_sensitivity.csv", row.names = FALSE)

# 8h. Interaction tests (sex x exposure, age_grp x exposure, FLC x exposure)
f_int_sex <- svycoxph(as.formula(paste("Surv(fu_years_pos, death_cancer) ~ mg5_group * sex +",
                      gsub("sex + ", "", cov_m2, fixed = TRUE))), design = des_m2)
f_int_age <- svycoxph(as.formula(paste("Surv(fu_years_pos, death_cancer) ~ mg5_group * age_grp +", cov_m2)),
                      design = des_m2)
des_flc_i <- subset(des_all, cc_m2 & !is.na(flc_abn_renal) & !is.na(egfr) & !is.na(log_flc_sum) &
                    mg5_group %in% c("Zero peaks", "MGIP", "MS-MGUS"))
des_flc_i <- update(des_flc_i, mg3_i = droplevels(mg5_group))
f_int_flc <- svycoxph(as.formula(paste("Surv(fu_years_pos, death_cancer) ~ mg3_i * flc_abn_renal + egfr + log_flc_sum +",
                      cov_m2)), design = des_flc_i)
cat("Interaction p-values (Cancer) -> Sex:", regTermTest(f_int_sex, ~mg5_group:sex)$p,
    "| Age group:", regTermTest(f_int_age, ~mg5_group:age_grp)$p,
    "| Renal FLC:", regTermTest(f_int_flc, ~mg3_i:flc_abn_renal)$p, "\n")
