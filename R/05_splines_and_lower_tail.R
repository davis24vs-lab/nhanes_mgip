# ==============================================================================
# Project:  Mass Spectrometry-Detected Monoclonal Gammopathies and Long-Term
#           All-Cause and Cancer Mortality in U.S. Adults (NHANES 1999-2004)
# Script:   R/05_splines_and_lower_tail.R
# Purpose:  Continuous dose-response natural cubic spline analyses (df = 3 and
#           df = 4) for log10(SSMSMAX) vs. Zero peaks (n = 7,480; 661 cancer
#           deaths), unified regTermTest (4-df, 3-df, 2-df non-linearity),
#           formal 0.20 g/L step test, alternative knot placement, and deep-dive
#           investigation of the 0.015-<0.03 g/L lower tail.
# ==============================================================================

library(dplyr)
library(tibble)
library(survey)
library(survival)
library(splines)

options(survey.lonely.psu = "adjust")

df <- readRDS("data/analytic_full.rds")
m2_df <- df %>% filter(cc_m2)
cov_m2 <- "ns(RIDAGEYR, df = 3) + sex + race + cycle + edu + smoking + bmi + diabetes + hypertension + base_cvd + base_cancer"

des_all <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt_mec_6yr,
                     nest = TRUE, data = filter(df, !is.na(wt_mec_6yr) & wt_mec_6yr > 0))
des_m2  <- subset(des_all, cc_m2)

ext_svy <- function(fit, pat, lbl = "") {
  cf <- summary(fit)$coefficients
  df_d <- degf(fit$survey.design)
  tc <- qt(0.975, df = df_d)
  idx <- grep(pat, rownames(cf))
  tibble(
    model   = lbl,
    term    = rownames(cf)[idx],
    HR      = round(exp(cf[idx, "coef"]), 2),
    CI_low  = round(exp(cf[idx, "coef"] - tc * cf[idx, "robust se"]), 2),
    CI_high = round(exp(cf[idx, "coef"] + tc * cf[idx, "robust se"]), 2),
    p_t     = 2 * pt(-abs(cf[idx, "coef"] / cf[idx, "robust se"]), df = df_d),
    degf    = df_d
  )
}

# 1. UNIFIED SPLINE ddf (SAME 25-COEF MODEL FOR 4-df, 3-df, 2-df) + df=4 CHECK
# ------------------------------------------------------------------------------
cat("\n=== 1. UNIFIED SPLINE WALD F ddf (SAME MODEL) + df=4 SENSITIVITY ===\n")
m2_sp <- m2_df %>%
  mutate(
    is_mpos = as.integer(mg5_group %in% c("MGIP", "MS-MGUS")),
    is_sub_lc = case_when(
      mg5_group == "Sub-LoQ only"     ~ "SubLoQ",
      mg5_group == "Light-chain only" ~ "LConly",
      TRUE                            ~ "Other"
    ) %>% factor(levels = c("Other", "SubLoQ", "LConly")),
    log10_m = if_else(is_mpos == 1, log10(SSMSMAX), log10(0.20)),
    log10_m_c = if_else(is_mpos == 1, log10(SSMSMAX) - log10(0.20), 0)
  )

# Reparameterize df=3 natural cubic spline into linear + 2 nonlinear terms (IDENTICAL fit!)
ns3 <- ns(m2_sp$log10_m, knots = log10(c(0.05, 0.20)), Boundary.knots = log10(c(0.015, 10.0)))
pos_idx <- which(m2_sp$is_mpos == 1)
# Project ns3 onto orthogonal complement of [1, log10_m] within M+
X_lin <- cbind(1, m2_sp$log10_m[pos_idx])
Q_res <- ns3[pos_idx, ] - X_lin %*% solve(crossprod(X_lin), crossprod(X_lin, ns3[pos_idx, ]))
sv <- svd(Q_res)
nl1 <- rep(0, nrow(m2_sp)); nl2 <- rep(0, nrow(m2_sp))
nl1[pos_idx] <- sv$u[, 1] * sv$d[1]
nl2[pos_idx] <- sv$u[, 2] * sv$d[2]
m2_sp$nl1 <- nl1; m2_sp$nl2 <- nl2

des_sp <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt_mec_6yr, nest = TRUE, data = m2_sp)
f_sp_uni <- svycoxph(as.formula(paste("Surv(fu_years_pos, death_cancer) ~ is_mpos + log10_m_c + nl1 + nl2 + is_sub_lc +", cov_m2)),
                     design = des_sp)
rt4 <- regTermTest(f_sp_uni, ~ is_mpos + log10_m_c + nl1 + nl2, method = "Wald")
rt3 <- regTermTest(f_sp_uni, ~ log10_m_c + nl1 + nl2, method = "Wald")
rt2 <- regTermTest(f_sp_uni, ~ nl1 + nl2, method = "Wald")
cat(sprintf("Unified df=3 spline (n=%d, coefs=%d, degf=%d):\n", nrow(m2_sp), length(coef(f_sp_uni)), degf(des_sp)))
cat(sprintf("  4-df joint (positivity + conc): F=%.2f, df=(%d, %d), p=%.4f\n", rt4$Ftest[1], rt4$df, rt4$ddf, rt4$p))
cat(sprintf("  3-df within-M+ concentration:   F=%.2f, df=(%d, %d), p=%.4f\n", rt3$Ftest[1], rt3$df, rt3$ddf, rt3$p))
cat(sprintf("  2-df non-linearity (same fit!): F=%.2f, df=(%d, %d), p=%.4f\n", rt2$Ftest[1], rt2$df, rt2$ddf, rt2$p))

# df=4 sensitivity (knots at 0.04, 0.15, 0.60 g/L)
ns4 <- ns(m2_sp$log10_m, knots = log10(c(0.04, 0.15, 0.60)), Boundary.knots = log10(c(0.015, 10.0)))
Q4 <- ns4[pos_idx, ] - X_lin %*% solve(crossprod(X_lin), crossprod(X_lin, ns4[pos_idx, ]))
sv4 <- svd(Q4)
m2_sp$n4_1 <- 0; m2_sp$n4_2 <- 0; m2_sp$n4_3 <- 0
m2_sp$n4_1[pos_idx] <- sv4$u[, 1] * sv4$d[1]
m2_sp$n4_2[pos_idx] <- sv4$u[, 2] * sv4$d[2]
m2_sp$n4_3[pos_idx] <- sv4$u[, 3] * sv4$d[3]
des_sp4 <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt_mec_6yr, nest = TRUE, data = m2_sp)
f_sp4 <- svycoxph(as.formula(paste("Surv(fu_years_pos, death_cancer) ~ is_mpos + log10_m_c + n4_1 + n4_2 + n4_3 + is_sub_lc +", cov_m2)),
                  design = des_sp4)
rt4_ov <- regTermTest(f_sp4, ~ log10_m_c + n4_1 + n4_2 + n4_3, method = "Wald")
rt4_nl <- regTermTest(f_sp4, ~ n4_1 + n4_2 + n4_3, method = "Wald")
cat(sprintf("df=4 spline sensitivity (coefs=%d): 4-df within-M+ F=%.2f, df=(%d,%d), p=%.4f | 3-df non-lin F=%.2f, df=(%d,%d), p=%.4f\n",
            length(coef(f_sp4)), rt4_ov$Ftest[1], rt4_ov$df, rt4_ov$ddf, rt4_ov$p, rt4_nl$Ftest[1], rt4_nl$df, rt4_nl$ddf, rt4_nl$p))

# ------------------------------------------------------------------------------
# 2. 0.015-<0.03 g/L DEEP-DIVE (CYCLE, COVARIATES, REDEFINED MGIP, CYCLE HRs)
# ------------------------------------------------------------------------------
cat("\n=== 2. 0.015-<0.03 g/L DEEP-DIVE & REDEFINED MGIP ===\n")
m2_low <- m2_df %>%
  mutate(
    is_015_03 = as.integer(mg5_group == "MGIP" & SSMSMAX < 0.03),
    low_str = case_when(
      mg5_group == "Zero peaks" ~ "Zero peaks",
      mg5_group == "MGIP" & SSMSMAX < 0.03 ~ "0.015-<0.03",
      mg5_group == "MGIP" & SSMSMAX < 0.05 ~ "0.03-<0.05",
      mg5_group == "MGIP" ~ "0.05-<0.20",
      mg5_group == "MS-MGUS" ~ "MS-MGUS",
      TRUE ~ "SubLoQ/LC"
    )
  )
des_low <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt_mec_6yr, nest = TRUE, data = m2_low)
cat("Weighted prevalence of 0.015-<0.03 g/L by cycle:\n")
print(svyby(~is_015_03, ~cycle, des_low, svymean))
cat("Cycle Rao-Scott p for 0.015-<0.03 g/L:", svychisq(~is_015_03 + cycle, des_low)$p.value, "\n")

cat("Weighted mean age, % male, % baseline cancer in 0.015-<0.03 vs 0.03-<0.05 vs Zero peaks:\n")
print(svyby(~RIDAGEYR + base_cancer, ~low_str, des_low, svymean))
cat("Unweighted n & % IgM in 0.015-<0.03 vs 0.03-<0.05 vs 0.05-<0.20:\n")
print(m2_low %>% filter(mg5_group == "MGIP") %>% group_by(low_str) %>%
        summarise(n = n(), deaths_can = sum(death_cancer), pct_igm = round(100 * mean(SSMSP1T %in% c(3,8,9), na.rm = TRUE), 1), .groups = "drop"))

# Redefined MGIP sensitivities (Cancer mortality)
m2_re <- m2_df %>%
  mutate(
    mg_re03 = case_when(
      mg5_group == "Zero peaks" ~ "Zero peaks",
      mg5_group == "Sub-LoQ only" | (mg5_group == "MGIP" & SSMSMAX < 0.03) ~ "SubLoQ_plus_015_03",
      mg5_group == "Light-chain only" ~ "LC_only",
      mg5_group == "MGIP" & SSMSMAX >= 0.03 ~ "MGIP_ge03",
      mg5_group == "MS-MGUS" ~ "MS-MGUS"
    ) %>% factor(levels = c("Zero peaks", "SubLoQ_plus_015_03", "LC_only", "MGIP_ge03", "MS-MGUS")),
    mg_re05 = case_when(
      mg5_group == "Zero peaks" ~ "Zero peaks",
      mg5_group == "Sub-LoQ only" | (mg5_group == "MGIP" & SSMSMAX < 0.05) ~ "SubLoQ_plus_lt05",
      mg5_group == "Light-chain only" ~ "LC_only",
      mg5_group == "MGIP" & SSMSMAX >= 0.05 ~ "MGIP_ge05",
      mg5_group == "MS-MGUS" ~ "MS-MGUS"
    ) %>% factor(levels = c("Zero peaks", "SubLoQ_plus_lt05", "LC_only", "MGIP_ge05", "MS-MGUS"))
  )
des_re <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt_mec_6yr, nest = TRUE, data = m2_re)
cat("Redefined MGIP >=0.03-<0.20 (merging 0.015-<0.03 with Sub-LoQ) - Cancer mortality:\n")
print(as.data.frame(ext_svy(svycoxph(as.formula(paste("Surv(fu_years_pos, death_cancer) ~ mg_re03 +", cov_m2)), design = des_re), "^mg_re03")))
cat("Redefined MGIP >=0.05-<0.20 (merging <0.05 with Sub-LoQ) - Cancer mortality:\n")
print(as.data.frame(ext_svy(svycoxph(as.formula(paste("Surv(fu_years_pos, death_cancer) ~ mg_re05 +", cov_m2)), design = des_re), "^mg_re05")))

cat("Cycle-stratified MS-MGUS Cancer HRs:\n")


cat("\n=== FORMAL 0.20 g/L STEP TEST & ALTERNATIVE SPLINE KNOTS ===\n")
# 4. SPLINE AUDIT, 0.20 g/L STEP TEST, FINE LOWER-TAIL & ALT KNOTS
# ------------------------------------------------------------------------------
cat("\n=== 4. SPLINE AUDIT, STEP TEST AT 0.20 g/L & LOWER-TAIL SENSITIVITY ===\n")
m2_sp <- m2_df %>%
  mutate(
    is_mpos = as.integer(mg5_group %in% c("MGIP", "MS-MGUS")),
    is_sub_lc = case_when(
      mg5_group == "Sub-LoQ only"     ~ "SubLoQ",
      mg5_group == "Light-chain only" ~ "LConly",
      TRUE                            ~ "Other"
    ) %>% factor(levels = c("Other", "SubLoQ", "LConly")),
    log10_m_fill = if_else(is_mpos == 1, log10(SSMSMAX), log10(0.20)),
    step_020 = as.integer(is_mpos == 1 & SSMSMAX >= 0.20),
    fine_cat = case_when(
      mg5_group == "Zero peaks"                        ~ "Zero peaks",
      mg5_group == "Sub-LoQ only"                      ~ "Sub-LoQ only",
      mg5_group == "Light-chain only"                  ~ "Light-chain only",
      is_mpos == 1 & SSMSMAX < 0.03                    ~ "0.015-<0.03",
      is_mpos == 1 & SSMSMAX < 0.05                    ~ "0.03-<0.05",
      is_mpos == 1 & SSMSMAX < 0.10                    ~ "0.05-<0.10",
      is_mpos == 1 & SSMSMAX < 0.20                    ~ "0.10-<0.20",
      is_mpos == 1 & SSMSMAX < 1.00                    ~ "0.20-<1.00",
      is_mpos == 1 & SSMSMAX < 5.00                    ~ "1.00-<5.00",
      is_mpos == 1 & SSMSMAX >= 5.00                   ~ ">=5.00",
      TRUE                                             ~ NA_character_
    ) %>% factor(levels = c("Zero peaks", "Sub-LoQ only", "Light-chain only",
                            "0.015-<0.03", "0.03-<0.05", "0.05-<0.10", "0.10-<0.20",
                            "0.20-<1.00", "1.00-<5.00", ">=5.00"))
  )

# Build ns basis on M-protein+ values, zeroed for non-Mpos
ns_mat <- ns(m2_sp$log10_m_fill, knots = log10(c(0.05, 0.20)), Boundary.knots = log10(c(0.015, 10.0)))
m2_sp$sp1 <- ifelse(m2_sp$is_mpos == 1, ns_mat[, 1], 0)
m2_sp$sp2 <- ifelse(m2_sp$is_mpos == 1, ns_mat[, 2], 0)
m2_sp$sp3 <- ifelse(m2_sp$is_mpos == 1, ns_mat[, 3], 0)

des_sp <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt_mec_6yr, nest = TRUE, data = m2_sp)
f_sp_base <- svycoxph(as.formula(paste("Surv(fu_years_pos, death_cancer) ~ is_mpos + sp1 + sp2 + sp3 + is_sub_lc +", cov_m2)), design = des_sp)
cat(sprintf("Spline fit total N = %d, total cancer deaths = %d (M-protein+ n = %d, deaths = %d; coefs = %d)\n",
            nrow(m2_sp), sum(m2_sp$death_cancer), sum(m2_sp$is_mpos), sum(m2_sp$death_cancer[m2_sp$is_mpos == 1]),
            length(coef(f_sp_base))))
rt_all4 <- regTermTest(f_sp_base, ~ is_mpos + sp1 + sp2 + sp3, method = "Wald")
rt_sp3  <- regTermTest(f_sp_base, ~ sp1 + sp2 + sp3, method = "Wald")
cat(sprintf("Wald F (is_mpos + 3 spline terms, 4 df): F=%.2f, df=(%d, %d), p=%.4f\n",
            rt_all4$Ftest[1], rt_all4$df, rt_all4$ddf, rt_all4$p))
cat(sprintf("Wald F (3 spline terms within M+, 3 df): F=%.2f, df=(%d, %d), p=%.4f\n",
            rt_sp3$Ftest[1], rt_sp3$df, rt_sp3$ddf, rt_sp3$p))

# Step-threshold test at 0.20 g/L
f_step <- svycoxph(as.formula(paste("Surv(fu_years_pos, death_cancer) ~ is_mpos + sp1 + sp2 + sp3 + step_020 + is_sub_lc +", cov_m2)), design = des_sp)
cat("Step-threshold indicator I(M-protein >= 0.20 g/L) added to df=3 spline:\n")
print(as.data.frame(ext_svy(f_step, "^step_020$")))

# Fine lower-tail categories
f_fine <- svycoxph(as.formula(paste("Surv(fu_years_pos, death_cancer) ~ fine_cat +", cov_m2)), design = des_sp)
cat("Fine concentration categories (Cancer mortality vs Zero peaks):\n")
print(as.data.frame(ext_svy(f_fine, "^fine_cat")))

# Direct contrast 0.05-<0.20 vs 0.015-<0.05 (exploratory MGIP split)
m2_sp$mgip_split <- case_when(
  m2_sp$mg5_group == "Zero peaks" ~ "Zero",
  m2_sp$mg5_group == "Sub-LoQ only" ~ "SubLoQ",
  m2_sp$mg5_group == "Light-chain only" ~ "LConly",
  m2_sp$is_mpos == 1 & m2_sp$SSMSMAX < 0.05 ~ "MGIP_low",
  m2_sp$is_mpos == 1 & m2_sp$SSMSMAX < 0.20 ~ "MGIP_high",
  m2_sp$is_mpos == 1 ~ "MS_MGUS"
) %>% factor(levels = c("MGIP_low", "Zero", "SubLoQ", "LConly", "MGIP_high", "MS_MGUS"))
des_sp2 <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt_mec_6yr, nest = TRUE, data = m2_sp)
f_msplit <- svycoxph(as.formula(paste("Surv(fu_years_pos, death_cancer) ~ mgip_split +", cov_m2)), design = des_sp2)
cat("Direct exploratory contrast MGIP 0.05-<0.20 vs 0.015-<0.05:\n")
print(as.data.frame(ext_svy(f_msplit, "^mgip_splitMGIP_high$")))

# Alternative spline knots (0.10, 0.50 g/L) at 0.015, 0.03, 0.10, 0.20, 10.0 g/L
ns_alt <- ns(m2_sp$log10_m_fill, knots = log10(c(0.10, 0.50)), Boundary.knots = log10(c(0.015, 10.0)))
m2_sp$a1 <- ifelse(m2_sp$is_mpos == 1, ns_alt[, 1], 0)
m2_sp$a2 <- ifelse(m2_sp$is_mpos == 1, ns_alt[, 2], 0)
m2_sp$a3 <- ifelse(m2_sp$is_mpos == 1, ns_alt[, 3], 0)
des_alt <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt_mec_6yr, nest = TRUE, data = m2_sp)
f_alt <- svycoxph(as.formula(paste("Surv(fu_years_pos, death_cancer) ~ is_mpos + a1 + a2 + a3 + is_sub_lc +", cov_m2)), design = des_alt)
grid_x <- c(0.015, 0.03, 0.10, 0.20, 10.0)
B_alt <- predict(ns_alt, log10(grid_x))
b_alt <- coef(f_alt)[c("is_mpos", "a1", "a2", "a3")]
V_alt <- vcov(f_alt)[c("is_mpos", "a1", "a2", "a3"), c("is_mpos", "a1", "a2", "a3")]
X_alt <- cbind(1, B_alt)
lp_alt <- as.vector(X_alt %*% b_alt)
se_alt <- sqrt(diag(X_alt %*% V_alt %*% t(X_alt)))
tc44 <- qt(0.975, df = 44)
cat("Alternative knots (0.10 & 0.50 g/L) predicted Cancer HRs:\n")
print(tibble(conc = grid_x, HR = round(exp(lp_alt), 2), LCL = round(exp(lp_alt - tc44 * se_alt), 2), UCL = round(exp(lp_alt + tc44 * se_alt), 2)))



# Evaluate at the requested concentrations, independently of plotting grid.
dir.create("outputs/revision",showWarnings=FALSE,recursive=TRUE)
k <- c("is_mpos","sp1","sp2","sp3")
target <- c(.10,.20)
L <- cbind(1,predict(ns_mat,newx=log10(target)))
est <- drop(L%*%coef(f_sp_base)[k])
se <- sqrt(diag(L%*%vcov(f_sp_base)[k,k]%*%t(L)))
write.csv(data.frame(concentration=target,hr=exp(est),lo=exp(est-tc44*se),hi=exp(est+tc44*se)),
    "outputs/revision/05_exact_points.csv",row.names=FALSE)
