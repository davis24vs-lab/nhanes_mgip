# ==============================================================================
# Project:  Mass Spectrometry-Detected Monoclonal Gammopathies and Long-Term
#           All-Cause and Cancer Mortality in U.S. Adults (NHANES 1999-2004)
# Script:   R/04_gformula_raowu_bootstrap.R
# Purpose:  Compute coherent cause-specific piecewise (0-10 vs >10 years)
#           G-formula directly standardized 5-, 10-, and 15-year cumulative
#           incidences and absolute risk differences (ARDs) with B = 1,000
#           Rao-Wu stratified PSU-cluster bootstrap (Table 3), plus sensitivity
#           checks (single-Cox, age-interaction, group calibration, age 40-79).
# Output:   outputs/final_v5/07_coherent_gformula_B1000_ARDs.csv,
#           outputs/final_v5/gformula_curves_B1000.rds (consumed by R/07)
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

# 5. COHERENT CAUSE-SPECIFIC PIECEWISE G-FORMULA (Cancer + CVD + Other = All-Cause)
#    WITH FULL-DESIGN RAO-WU PSU BOOTSTRAP (B = 1,000, seed = 20261209)
# ==============================================================================
cat("\n=== 5. RUNNING FULL-DESIGN RAO-WU PSU BOOTSTRAP (B = 1,000) FOR COHERENT CIFs ===\n")
dat_p1 <- df %>%
  filter(cc_m2, !is.na(mg3_prim)) %>%
  mutate(
    fu_10    = pmin(fu_years_pos, 10),
    ev_c_10  = as.integer(death_cancer == 1 & fu_years_pos <= 10),
    ev_v_10  = as.integer(death_cvd    == 1 & fu_years_pos <= 10),
    ev_o_10  = as.integer(death_other  == 1 & fu_years_pos <= 10),
    is_gt10  = fu_years_pos > 10,
    fu_gt10  = pmax(fu_years_pos - 10, 0.01)
  )

age_sp <- ns(dat_p1$RIDAGEYR, df = 3)
dat_p1$age_s1 <- age_sp[, 1]; dat_p1$age_s2 <- age_sp[, 2]; dat_p1$age_s3 <- age_sp[, 3]
cov_fixed <- "age_s1 + age_s2 + age_s3 + sex + race + cycle + edu + smoking + bmi + diabetes + hypertension + base_cvd + base_cancer"

t1    <- seq(0, 10, by = 0.5)
t2    <- seq(0.5, 5, by = 0.5)
t_all <- c(t1, 10 + t2)
lvls3 <- levels(dat_p1$mg3_prim)

fm_c1 <- as.formula(paste0("Surv(fu_10, ev_c_10) ~ mg3_prim + ", cov_fixed))
fm_c2 <- as.formula(paste0("Surv(fu_gt10, death_cancer) ~ mg3_prim + ", cov_fixed))
fm_v1 <- as.formula(paste0("Surv(fu_10, ev_v_10) ~ mg3_prim + ", cov_fixed))
fm_v2 <- as.formula(paste0("Surv(fu_gt10, death_cvd) ~ mg3_prim + ", cov_fixed))
fm_o1 <- as.formula(paste0("Surv(fu_10, ev_o_10) ~ mg3_prim + ", cov_fixed))
fm_o2 <- as.formula(paste0("Surv(fu_gt10, death_other) ~ mg3_prim + ", cov_fixed))

c0_tmp <- coxph(fm_c1, data = dat_p1, weights = wt_mec_6yr)
X_cf <- lapply(lvls3, function(g) {
  d_tmp <- dat_p1; d_tmp$mg3_prim <- factor(g, levels = lvls3)
  mm <- model.matrix(delete.response(terms(c0_tmp)), data = d_tmp)
  mm[, names(coef(c0_tmp)), drop = FALSE]
})
names(X_cf) <- lvls3

get_H <- function(cfit, tg) {
  bh <- basehaz(cfit, centered = FALSE)
  approx(c(0, bh$time), c(0, bh$hazard), xout = tg, method = "constant", rule = 2)$y
}

fit_coherent_one <- function(w_vec) {
  keep1 <- w_vec > 0
  keep2 <- keep1 & dat_p1$is_gt10
  d1 <- dat_p1[keep1, ]; d1$w_boot <- w_vec[keep1]
  d2 <- dat_p1[keep2, ]; d2$w_boot <- w_vec[keep2]

  env_loc <- environment()
  fc1 <- fm_c1; environment(fc1) <- env_loc
  fc2 <- fm_c2; environment(fc2) <- env_loc
  fv1 <- fm_v1; environment(fv1) <- env_loc
  fv2 <- fm_v2; environment(fv2) <- env_loc
  fo1 <- fm_o1; environment(fo1) <- env_loc
  fo2 <- fm_o2; environment(fo2) <- env_loc

  cc1 <- coxph(fc1, data = d1, weights = w_boot, model = TRUE)
  cc2 <- coxph(fc2, data = d2, weights = w_boot, model = TRUE)
  cv1 <- coxph(fv1, data = d1, weights = w_boot, model = TRUE)
  cv2 <- coxph(fv2, data = d2, weights = w_boot, model = TRUE)
  co1 <- coxph(fo1, data = d1, weights = w_boot, model = TRUE)
  co2 <- coxph(fo2, data = d2, weights = w_boot, model = TRUE)

  if (any(is.na(c(coef(cc1), coef(cc2), coef(cv1), coef(cv2), coef(co1), coef(co2))))) return(NULL)

  Hc1 <- get_H(cc1, t1); Hc2 <- get_H(cc2, t2)
  Hv1 <- get_H(cv1, t1); Hv2 <- get_H(cv2, t2)
  Ho1 <- get_H(co1, t1); Ho2 <- get_H(co2, t2)
  dHc1 <- c(0, diff(Hc1)); dHc2 <- diff(c(0, Hc2))
  dHv1 <- c(0, diff(Hv1)); dHv2 <- diff(c(0, Hv2))
  dHo1 <- c(0, diff(Ho1)); dHo2 <- diff(c(0, Ho2))

  wt_norm <- d1$w_boot / sum(d1$w_boot)
  out_c <- out_v <- out_o <- out_a <- matrix(0, nrow = length(t_all), ncol = 3)
  colnames(out_c) <- colnames(out_v) <- colnames(out_o) <- colnames(out_a) <- lvls3

  for (g in lvls3) {
    Xg  <- X_cf[[g]][keep1, , drop = FALSE]
    ec1 <- exp(as.numeric(Xg %*% coef(cc1))); ec2 <- exp(as.numeric(Xg %*% coef(cc2)))
    ev1 <- exp(as.numeric(Xg %*% coef(cv1))); ev2 <- exp(as.numeric(Xg %*% coef(cv2)))
    eo1 <- exp(as.numeric(Xg %*% coef(co1))); eo2 <- exp(as.numeric(Xg %*% coef(co2)))

    Hc_f <- cbind(outer(ec1, Hc1), outer(ec1, rep(Hc1[length(Hc1)], length(t2))) + outer(ec2, Hc2))
    Hv_f <- cbind(outer(ev1, Hv1), outer(ev1, rep(Hv1[length(Hv1)], length(t2))) + outer(ev2, Hv2))
    Ho_f <- cbind(outer(eo1, Ho1), outer(eo1, rep(Ho1[length(Ho1)], length(t2))) + outer(eo2, Ho2))

    S_tot <- exp(-(Hc_f + Hv_f + Ho_f))
    S_lag <- cbind(1, S_tot[, -ncol(S_tot), drop = FALSE])

    cif_c <- t(apply(S_lag * cbind(outer(ec1, dHc1), outer(ec2, dHc2)), 1, cumsum))
    cif_v <- t(apply(S_lag * cbind(outer(ev1, dHv1), outer(ev2, dHv2)), 1, cumsum))
    cif_o <- t(apply(S_lag * cbind(outer(eo1, dHo1), outer(eo2, dHo2)), 1, cumsum))

    out_c[, g] <- as.numeric(wt_norm %*% cif_c)
    out_v[, g] <- as.numeric(wt_norm %*% cif_v)
    out_o[, g] <- as.numeric(wt_norm %*% cif_o)
    out_a[, g] <- out_c[, g] + out_v[, g] + out_o[, g]
  }
  list(all = out_a, can = out_c, cvd = out_v, oth = out_o)
}

pt_v5 <- fit_coherent_one(dat_p1$wt_mec_6yr)

# Resample PSUs across the FULL NHANES design (all strata & PSUs in df)
all_psus_full <- unique(df$psu_key[!is.na(df$SDMVSTRA) & !is.na(df$SDMVPSU)])
strata_psus   <- split(all_psus_full, sub("_.*", "", all_psus_full))
row_psu       <- dat_p1$psu_key
base_wt       <- dat_p1$wt_mec_6yr

set.seed(20261209)
B_boot <- 1000
arr_a <- arr_c <- arr_v <- arr_o <- array(NA_real_, dim = c(B_boot, length(t_all), 3))

for (b in seq_len(B_boot)) {
  mult_map <- numeric(0)
  for (st in names(strata_psus)) {
    ps <- strata_psus[[st]]
    nh <- length(ps)
    mh <- max(1L, nh - 1L)
    drawn <- sample(ps, size = mh, replace = TRUE)
    tab   <- table(factor(drawn, levels = ps))
    mult_map <- c(mult_map, setNames(as.numeric(tab) * (nh / mh), ps))
  }
  w_b <- base_wt * unname(mult_map[row_psu])
  res_b <- tryCatch(fit_coherent_one(w_b), error = function(e) NULL)
  if (!is.null(res_b)) {
    arr_a[b, , ] <- res_b$all
    arr_c[b, , ] <- res_b$can
    arr_v[b, , ] <- res_b$cvd
    arr_o[b, , ] <- res_b$oth
  }
  if (b %% 200 == 0) cat(sprintf("  Completed full-design Rao-Wu PSU bootstrap %d / %d\n", b, B_boot))
}

cat(sprintf("Valid full-design PSU-bootstrap replicates: %d / %d\n", sum(!is.na(arr_a[, 1, 1])), B_boot))

idx_y <- match(c(5, 10, 15), t_all)
ard_v5 <- list()
for (ti in seq_along(idx_y)) {
  k <- idx_y[ti]; yr <- c(5, 10, 15)[ti]
  for (j in 1:3) {
    fmt_r <- function(pt_m, arr_m) {
      r <- 100 * pt_m[k, j]; ci <- 100 * quantile(arr_m[, k, j], c(0.025, 0.975), na.rm = TRUE)
      sprintf("%.1f (%.1f-%.1f)", r, ci[1], ci[2])
    }
    fmt_d <- function(pt_m, arr_m) {
      if (j == 1) return("Ref")
      d <- 100 * (pt_m[k, j] - pt_m[k, 1])
      ci <- 100 * quantile(arr_m[, k, j] - arr_m[, k, 1], c(0.025, 0.975), na.rm = TRUE)
      sprintf("%+.1f (%+.1f to %+.1f)", d, ci[1], ci[2])
    }
    ard_v5[[length(ard_v5) + 1]] <- tibble(
      year = yr, group = lvls3[j],
      all_risk = fmt_r(pt_v5$all, arr_a), all_ARD = fmt_d(pt_v5$all, arr_a),
      can_risk = fmt_r(pt_v5$can, arr_c), can_ARD = fmt_d(pt_v5$can, arr_c),
      cvd_risk = fmt_r(pt_v5$cvd, arr_v), cvd_ARD = fmt_d(pt_v5$cvd, arr_v),
      oth_risk = fmt_r(pt_v5$oth, arr_o), oth_ARD = fmt_d(pt_v5$oth, arr_o)
    )
  }
}
tbl_ard_v5 <- bind_rows(ard_v5)
cat("\nCoherent Cause-Specific Piecewise G-Formula (B=1,000 Full-Design Rao-Wu):\n")
print(as.data.frame(tbl_ard_v5))
write.csv(tbl_ard_v5, "outputs/final_v5/07_coherent_gformula_B1000_ARDs.csv", row.names = FALSE)



# Save curves & bootstrap arrays so R/07_generate_figures.R renders Figure 1 directly
saveRDS(
  list(t_all = t_all, lvls3 = lvls3, pt_v5 = pt_v5,
       arr_a = arr_a, arr_c = arr_c, arr_v = arr_v, arr_o = arr_o,
       idx_y = idx_y),
  "outputs/final_v5/gformula_curves_B1000.rds"
)
cat("Saved outputs/final_v5/gformula_curves_B1000.rds\n")

# G-formula sensitivity checks (single-Cox, age-interaction, group calibration, age 40-79)
m2_df <- df %>% filter(cc_m2)

# 6. G-FORMULA SENSITIVITIES: SINGLE-COX, AGE-INTERACTION & GROUP CALIBRATION
# ------------------------------------------------------------------------------
cat("\n=== 6. G-FORMULA SENSITIVITY (SINGLE-COX, AGE-INTERACTION & CALIBRATION) ===\n")
p3_df <- m2_df %>% filter(mg5_group %in% c("Zero peaks", "MGIP", "MS-MGUS")) %>%
  mutate(mg3 = droplevels(mg5_group))
kn_age <- attr(ns(p3_df$RIDAGEYR, df = 3), "knots")
bk_age <- attr(ns(p3_df$RIDAGEYR, df = 3), "Boundary.knots")
cov_fix <- "ns(RIDAGEYR, knots = kn_age, Boundary.knots = bk_age) + sex + race + cycle + edu + smoking + bmi + diabetes + hypertension + base_cvd + base_cancer"

calc_single_cif <- function(dat, f_can, f_cvd, f_oth, horiz = c(5, 10, 15)) {
  bh_c <- basehaz(f_can, centered = FALSE); bh_v <- basehaz(f_cvd, centered = FALSE); bh_o <- basehaz(f_oth, centered = FALSE)
  ts <- sort(unique(c(bh_c$time, bh_v$time, bh_o$time))); ts <- ts[ts <= 15]
  dH <- function(bh) { h <- approx(c(0, bh$time), c(0, bh$hazard), xout = ts, method = "constant", rule = 2)$y; diff(c(0, h)) }
  dHc <- dH(bh_c); dHv <- dH(bh_v); dHo <- dH(bh_o)
  w <- dat$wt_mec_6yr / sum(dat$wt_mec_6yr)
  res <- list()
  for (g in levels(dat$mg3)) {
    nd <- dat; nd$mg3 <- factor(g, levels = levels(dat$mg3))
    ec <- exp(predict(f_can, newdata = nd, type = "lp", reference = "zero"))
    ev <- exp(predict(f_cvd, newdata = nd, type = "lp", reference = "zero"))
    eo <- exp(predict(f_oth, newdata = nd, type = "lp", reference = "zero"))
    Hc <- outer(ec, dHc); Hv <- outer(ev, dHv); Ho <- outer(eo, dHo)
    Htot <- Hc + Hv + Ho
    Sprev <- t(apply(Htot, 1, function(x) c(1, exp(-cumsum(x))[-length(x)])))
    cif_c <- t(apply(Sprev * Hc, 1, cumsum))
    cif_all <- 1 - exp(-t(apply(Htot, 1, cumsum)))
    idx <- sapply(horiz, function(h) max(which(ts <= h)))
    res[[g]] <- tibble(group = g, horizon = horiz,
                       all_pct = round(100 * colSums(cif_all[, idx] * w), 1),
                       can_pct = round(100 * colSums(cif_c[, idx] * w), 1))
  }
  bind_rows(res)
}

fc1 <- coxph(as.formula(paste("Surv(fu_years_pos, death_cancer) ~ mg3 +", cov_fix)), data = p3_df, weights = wt_mec_6yr, model = TRUE)
fv1 <- coxph(as.formula(paste("Surv(fu_years_pos, death_cvd) ~ mg3 +", cov_fix)), data = p3_df, weights = wt_mec_6yr, model = TRUE)
fo1 <- coxph(as.formula(paste("Surv(fu_years_pos, death_other) ~ mg3 +", cov_fix)), data = p3_df, weights = wt_mec_6yr, model = TRUE)
cat("Single-Cox (non-piecewise) MEC-weighted G-formula (5, 10, 15y):\n")
print(as.data.frame(calc_single_cif(p3_df, fc1, fv1, fo1)))

fc_ai <- coxph(as.formula(paste("Surv(fu_years_pos, death_cancer) ~ mg3 * age_grp +", cov_fix)), data = p3_df, weights = wt_mec_6yr, model = TRUE)
fv_ai <- coxph(as.formula(paste("Surv(fu_years_pos, death_cvd) ~ mg3 * age_grp +", cov_fix)), data = p3_df, weights = wt_mec_6yr, model = TRUE)
fo_ai <- coxph(as.formula(paste("Surv(fu_years_pos, death_other) ~ mg3 * age_grp +", cov_fix)), data = p3_df, weights = wt_mec_6yr, model = TRUE)
cat("Age-interaction (mg3 * age_grp) MEC-weighted G-formula (5, 10, 15y):\n")
print(as.data.frame(calc_single_cif(p3_df, fc_ai, fv_ai, fo_ai)))

cat("Group-specific calibration at 15y (Observed Weighted KM/AJ vs Model-Predicted on OWN covariates):\n")
p3_df$ev_ms <- factor(case_when(p3_df$death_cancer == 1 ~ "cancer", p3_df$MORTSTAT == 1 ~ "noncancer", TRUE ~ "censor"),
                      levels = c("censor", "cancer", "noncancer"))
for (g in levels(p3_df$mg3)) {
  sub_g <- filter(p3_df, mg3 == g)
  sf_km <- survfit(Surv(fu_years_pos, MORTSTAT) ~ 1, data = sub_g, weights = wt_mec_6yr)
  sf_aj <- survfit(Surv(fu_years_pos, ev_ms) ~ 1, data = sub_g, weights = wt_mec_6yr)
  obs_all <- 100 * (1 - summary(sf_km, times = 15)$surv)
  obs_can <- 100 * summary(sf_aj, times = 15)$pstate[, "cancer"]
  bh_c <- basehaz(fc1, centered = FALSE); bh_v <- basehaz(fv1, centered = FALSE); bh_o <- basehaz(fo1, centered = FALSE)
  ts <- sort(unique(c(bh_c$time, bh_v$time, bh_o$time))); ts <- ts[ts <= 15]
  dH <- function(bh) { h <- approx(c(0, bh$time), c(0, bh$hazard), xout = ts, method = "constant", rule = 2)$y; diff(c(0, h)) }
  ec <- exp(predict(fc1, newdata = sub_g, type = "lp", reference = "zero"))
  ev <- exp(predict(fv1, newdata = sub_g, type = "lp", reference = "zero"))
  eo <- exp(predict(fo1, newdata = sub_g, type = "lp", reference = "zero"))
  Hc <- outer(ec, dH(bh_c)); Hv <- outer(ev, dH(bh_v)); Ho <- outer(eo, dH(bh_o))
  Htot <- Hc + Hv + Ho
  Sprev <- t(apply(Htot, 1, function(x) c(1, exp(-cumsum(x))[-length(x)])))
  wg <- sub_g$wt_mec_6yr / sum(sub_g$wt_mec_6yr)
  pred_all <- 100 * sum((1 - exp(-rowSums(Htot))) * wg)
  pred_can <- 100 * sum(rowSums(Sprev * Hc) * wg)
  cat(sprintf("  %-12s | All-cause Obs=%.1f%% vs Pred=%.1f%% | Cancer Obs=%.1f%% vs Pred=%.1f%%\n",
              g, obs_all, pred_all, obs_can, pred_can))
}

# ------------------------------------------------------------------------------


cat("\n=== AGE 40-79 POSITIVITY RESTRICTION G-FORMULA SENSITIVITY ===\n")
p3_79 <- df %>% filter(cc_m2, !is.na(mg3_prim), RIDAGEYR < 80) %>% mutate(mg3 = mg3_prim)
cov79 <- cov_m2
fc79 <- coxph(as.formula(paste("Surv(fu_years_pos, death_cancer) ~ mg3 +", cov79)), data = p3_79, weights = wt_mec_6yr, model = TRUE)
fv79 <- coxph(as.formula(paste("Surv(fu_years_pos, death_cvd) ~ mg3 +", cov79)), data = p3_79, weights = wt_mec_6yr, model = TRUE)
fo79 <- coxph(as.formula(paste("Surv(fu_years_pos, death_other) ~ mg3 +", cov79)), data = p3_79, weights = wt_mec_6yr, model = TRUE)
bh_c <- basehaz(fc79, centered = FALSE); bh_v <- basehaz(fv79, centered = FALSE); bh_o <- basehaz(fo79, centered = FALSE)
ts <- sort(unique(c(bh_c$time, bh_v$time, bh_o$time))); ts <- ts[ts <= 15]
dH <- function(bh) { h <- approx(c(0, bh$time), c(0, bh$hazard), xout = ts, method = "constant", rule = 2)$y; diff(c(0, h)) }
w79 <- p3_79$wt_mec_6yr / sum(p3_79$wt_mec_6yr)
cat(sprintf("Age 40-79 positivity sensitivity (n=%d), 15-year MEC-weighted G-formula:\n", nrow(p3_79)))
for (g in levels(p3_79$mg3)) {
  nd <- p3_79; nd$mg3 <- factor(g, levels = levels(p3_79$mg3))
  Hc <- outer(exp(predict(fc79, newdata = nd, type = "lp", reference = "zero")), dH(bh_c))
  Hv <- outer(exp(predict(fv79, newdata = nd, type = "lp", reference = "zero")), dH(bh_v))
  Ho <- outer(exp(predict(fo79, newdata = nd, type = "lp", reference = "zero")), dH(bh_o))
  Htot <- Hc + Hv + Ho
  Sprev <- t(apply(Htot, 1, function(x) c(1, exp(-cumsum(x))[-length(x)])))
  cat(sprintf("  %-10s | All-cause 15y = %.1f%% | Cancer 15y = %.1f%%\n",
              g, 100 * sum((1 - exp(-rowSums(Htot))) * w79), 100 * sum(rowSums(Sprev * Hc) * w79)))
}

# ------------------------------------------------------------------------------

