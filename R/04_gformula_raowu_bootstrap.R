# ==============================================================================
# Project:  Mass Spectrometry-Detected Monoclonal Gammopathies and Long-Term
#           All-Cause and Cancer Mortality in U.S. Adults (NHANES 1999-2004)
# Script:   R/04_gformula_raowu_bootstrap.R
# Purpose:  Compute coherent cause-specific piecewise (0-10 vs >10 years)
#           G-formula directly standardized 5-, 10-, and 15-year cumulative
#           incidences and absolute risk differences (ARDs) with B = 1,000
#           Rao-Wu stratified PSU-cluster bootstrap (Table 3), plus sensitivity
#           checks (single-Cox, age-interaction, group calibration, age 40-79).
# Output:   outputs/revision/07_coherent_gformula_B1000_ARDs.csv,
#           outputs/revision/gformula_curves_B1000.rds (consumed by R/07)
# ==============================================================================

library(dplyr)
library(tibble)
library(survey)
library(survival)
library(splines)

options(survey.lonely.psu = "adjust")
sparse_check <- isTRUE(getOption("mgip.sparse.check",FALSE))
output_root <- if(sparse_check)"outputs/sparse_check" else "outputs/revision"
dir.create(output_root, recursive = TRUE, showWarnings = FALSE)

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

if(sparse_check){
 dat_p1$race <- factor(ifelse(dat_p1$race %in% c("Other Hispanic","Other/Multi"),
                         "Other combined",as.character(dat_p1$race)),
        levels=c("Non-Hispanic White","Non-Hispanic Black","Mexican American","Other combined"))
 stopifnot(!anyNA(dat_p1$race))
}
age_sp <- ns(dat_p1$RIDAGEYR, df = 3)
dat_p1$age_s1 <- age_sp[, 1]; dat_p1$age_s2 <- age_sp[, 2]; dat_p1$age_s3 <- age_sp[, 3]
cov_fixed <- "age_s1 + age_s2 + age_s3 + sex + race + cycle + edu + smoking + bmi + diabetes + hypertension + base_cvd + base_cancer"

# Integrate at every distinct follow-up time, report curves at 6-month intervals.
t1 <- sort(unique(c(0,dat_p1$fu_10,seq(0,10,.5))))
t2 <- sort(unique(c(dat_p1$fu_gt10[dat_p1$is_gt10 & dat_p1$fu_gt10<=5],seq(.5,5,.5))))
grid <- c(t1,10+t2)
t_all <- seq(0,15,.5)
stopifnot(nrow(dat_p1)==6741, all(t_all %in% grid))

# Allocate each interval's failure probability between the three causes.
integrate_cif <- function(lp1, dh1, wt, times, report, lp2=NULL, dh2=NULL) {
  S <- rep(1,nrow(lp1))
  acc <- numeric(3)
  out <- matrix(NA_real_,length(report),4)
  pos <- match(times, report)
  wt <- wt/sum(wt)
  for(k in seq_along(times)){
    if(k<=nrow(dh1)){
      E <- lp1
      h <- dh1[k,]
    } else {
      E <- lp2
      h <- dh2[k-nrow(dh1),]
    }
    if(any(h>0)){
      stopifnot(all(h>=0),all(is.finite(h)))
      hc <- E[,1]*h[1]
      hv <- E[,2]*h[2]
      ho <- E[,3]*h[3]
      H <- hc+hv+ho
      stopifnot(all(is.finite(H)))
      fail <- -expm1(-H)
      u <- wt*S*fail/pmax(H,.Machine$double.xmin)
      acc <- acc+c(sum(u*hc),sum(u*hv),sum(u*ho))
      S <- S*(1-fail)
    }
    if(!is.na(pos[k]))out[pos[k],] <- c(sum(wt*(1-S)),acc)
  }
  stopifnot(all(is.finite(out)),all(S>=0 & S<=1),all(out>=-1e-10 & out<=1+1e-10),
            max(abs(out[,1]-rowSums(out[,-1,drop=FALSE])))<1e-9, length(report)==1 || all(apply(out,2,diff)>=-1e-10))
  out
}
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

  cc1 <- coxph(fc1, data = d1, weights = w_boot, model = TRUE, robust = FALSE, ties = "efron")
  cc2 <- coxph(fc2, data = d2, weights = w_boot, model = TRUE, robust = FALSE, ties = "efron")
  cv1 <- coxph(fv1, data = d1, weights = w_boot, model = TRUE, robust = FALSE, ties = "efron")
  cv2 <- coxph(fv2, data = d2, weights = w_boot, model = TRUE, robust = FALSE, ties = "efron")
  co1 <- coxph(fo1, data = d1, weights = w_boot, model = TRUE, robust = FALSE, ties = "efron")
  co2 <- coxph(fo2, data = d2, weights = w_boot, model = TRUE, robust = FALSE, ties = "efron")

  if (any(is.na(c(coef(cc1), coef(cc2), coef(cv1), coef(cv2), coef(co1), coef(co2))))) stop("Singular fit in bootstrap")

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

    est <- integrate_cif(cbind(ec1,ev1,eo1),cbind(dHc1,dHv1,dHo1),wt_norm,grid,t_all,
                         cbind(ec2,ev2,eo2),cbind(dHc2,dHv2,dHo2))
    out_a[,g] <- est[,1]
    out_c[,g] <- est[,2]
    out_v[,g] <- est[,3]
    out_o[,g] <- est[,4]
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

stopifnot(length(strata_psus)==43,length(all_psus_full)==87,all(lengths(strata_psus)>=2))
# Generate all draws serially so that the sequence is independent of worker count.
draws <- lapply(seq_len(B_boot),function(b){
  mult_map <- numeric(0)
  for (st in names(strata_psus)) {
    ps <- strata_psus[[st]]
    nh <- length(ps)
    mh <- max(1L, nh - 1L)
    drawn <- sample(ps, size = mh, replace = TRUE)
    tab   <- table(factor(drawn, levels = ps))
    mult_map <- c(mult_map, setNames(as.numeric(tab) * (nh / mh), ps))
  }
  unname(mult_map[row_psu])
})
worker <- function(b) {
  logs <- character()
  est <- withCallingHandlers(fit_coherent_one(base_wt*draws[[b]]),
             warning=function(w){logs <<- c(logs,conditionMessage(w));invokeRestart("muffleWarning")})
  list(est=est,log=unique(logs))
}
nc <- if(.Platform$OS.type=="windows")1L else as.integer(Sys.getenv("MGIP_CORES","1"))
warnings_b <- list()
for(i in seq(1,B_boot,50)){
  ids <- i:min(i+49,B_boot)
  batch <- parallel::mclapply(ids,worker,mc.cores=nc,mc.set.seed=FALSE)
  for(j in seq_along(ids)){
    b <- ids[j]
    if(inherits(batch[[j]],"try-error"))stop(batch[[j]])
    res_b <- batch[[j]]$est
    arr_a[b,,] <- res_b$all
    arr_c[b,,] <- res_b$can
    arr_v[b,,] <- res_b$cvd
    arr_o[b,,] <- res_b$oth
    if(length(batch[[j]]$log)) warnings_b[[as.character(b)]] <- batch[[j]]$log
  }
  cat("Completed",max(ids),"of",B_boot,"replicates\n")
}
stopifnot(all(is.finite(c(arr_a,arr_c,arr_v,arr_o))))
writeLines(c(paste("Replicates with warnings",length(warnings_b)),capture.output(print(warnings_b))),
           file.path(output_root,"04_bootstrap_checks.txt"))
# Diagnostic only. The main intervals use all finite draws.
ok_b <- !(seq_len(B_boot) %in% as.integer(names(warnings_b)))
check <- bind_rows(lapply(c("all","cancer"),function(y){
 ar <- if(y=="all") arr_a else arr_c
 i <- match(15,t_all)
 v <- 100*(ar[,i,3]-ar[,i,1])
 tibble(endpoint=y,all_n=length(v),nonflagged_n=sum(ok_b),
    lo=quantile(v,.025),hi=quantile(v,.975),lo_nonflagged=quantile(v[ok_b],.025),
    hi_nonflagged=quantile(v[ok_b],.975))
}))
write.csv(check,file.path(output_root,"04_diagnostic.csv"),row.names=FALSE)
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
write.csv(tbl_ard_v5, file.path(output_root,"07_coherent_gformula_B1000_ARDs.csv"), row.names = FALSE)



# Save curves & bootstrap arrays so R/07_generate_figures.R renders Figure 1 directly
saveRDS(
  list(t_all = t_all, lvls3 = lvls3, pt_v5 = pt_v5,
       arr_a = arr_a, arr_c = arr_c, arr_v = arr_v, arr_o = arr_o,
       idx_y = idx_y),
  file.path(output_root,"gformula_curves_B1000.rds")
)
cat("Saved",file.path(output_root,"gformula_curves_B1000.rds"),"\n")

# G-formula sensitivity checks (single-Cox, age-interaction, group calibration, age 40-79)

# Reconcile every point estimate (including direct between-group differences).
short <- c("Zero","MGIP","MS-MGUS")
comp <- list()
for(i in seq_along(idx_y))for(g in 1:3)for(k in 1:4)for(ref in 0:(g-1)){
  time <- idx_y[i]
  pts <- list(pt_v5$all,pt_v5$can,pt_v5$cvd,pt_v5$oth)[[k]]
  arr <- list(arr_a,arr_c,arr_v,arr_o)[[k]]
  est <- pts[time,g]
  boot <- arr[,time,g]
  if(ref>0){
    est <- est-pts[time,ref]
    boot <- boot-arr[,time,ref]
  }
  comp[[length(comp)+1]] <- data.frame(year=t_all[time],group=short[g],
      outcome=c("All","Cancer","CVD","Other")[k],reference=c("",short)[ref+1],
      unit=if(ref>0)"pp" else "%",estimate=100*est,lo=100*quantile(boot,.025,names=FALSE),
      hi=100*quantile(boot,.975,names=FALSE))
}
ans <- bind_rows(comp)
write.csv(ans,file.path(output_root,"Table3_R.csv"),row.names=FALSE)
if(!sparse_check && file.exists("Table3_audit.csv")){
 audit <- read.csv("Table3_audit.csv",colClasses=c(reference="character"),na.strings="NA")
 compare <- inner_join(ans,audit,by=c("year","group","outcome","reference","unit"),suffix=c("_R","_audit")) %>%
    mutate(delta=estimate_R-estimate_audit,delta_lo=lo_R-lo_audit,delta_hi=hi_R-hi_audit)
 write.csv(compare,file.path(output_root,"04_reconciliation.csv"),row.names=FALSE)
 stopifnot(nrow(compare)==72,max(abs(compare$delta))<.001)
}
# Single-period fits for S3. Use the identical event-time integration rule.
s3_fit <- function(d,age_int=FALSE,own=FALSE){
  rhs <- paste(if(age_int)"mg3_prim * age_grp" else "mg3_prim","+",cov_m2)
  fs <- lapply(c("death_cancer","death_cvd","death_other"),function(ev){
    f <- as.formula(paste0("Surv(fu_years_pos,",ev,") ~ ",rhs))
    coxph(f,data=d,weights=wt_mec_6yr,model=TRUE,robust=FALSE,ties="efron")
  })
  ts <- sort(unique(c(0,d$fu_years_pos[d$fu_years_pos<=15],15)))
  dh <- sapply(fs,function(f)c(0,diff(get_H(f,ts))))
  t(sapply(lvls3,function(g){
    nd <- if(own)d[d$mg3_prim==g,] else d
    nd$mg3_prim <- factor(g,levels=lvls3)
    E <- sapply(fs,function(f)exp(predict(f,newdata=nd,type="lp",reference="zero")))
    100*integrate_cif(E,dh,nd$wt_mec_6yr,ts,15)[1,1:2]
  }))
}
obs <- t(sapply(lvls3,function(g){
  z <- dat_p1[dat_p1$mg3_prim==g,]
  km <- survfit(Surv(fu_years_pos,death_all)~1,data=z,weights=wt_mec_6yr)
  aj <- survfit(Surv(fu_years_pos,cr_status)~1,data=z,weights=wt_mec_6yr)
  100*c(1-summary(km,times=15)$surv,summary(aj,times=15)$pstate[1,"Cancer"])
}))
under80 <- filter(dat_p1,RIDAGEYR<80)
s3 <- list(Piecewise=100*cbind(pt_v5$all[idx_y[3],],pt_v5$can[idx_y[3],]),
    Single=s3_fit(dat_p1),Interaction=s3_fit(dat_p1,TRUE),Age40_79=s3_fit(under80),
    Observed=obs,Predicted=s3_fit(dat_p1,own=TRUE))
out <- bind_rows(lapply(names(s3),function(v){
 m <- s3[[v]]
 data.frame(specification=v,n=if(v=="Age40_79")nrow(under80) else nrow(dat_p1),
            group=short,all=m[,1],cancer=m[,2],
            ard_all=if(v %in% c("Observed","Predicted"))NA else m[,1]-m[1,1],
            ard_cancer=if(v %in% c("Observed","Predicted"))NA else m[,2]-m[1,2])
}))
write.csv(out,file.path(output_root,"TableS3_R.csv"),row.names=FALSE)
