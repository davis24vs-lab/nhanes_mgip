# ==============================================================================
# Project:  Mass Spectrometry-Detected Monoclonal Gammopathies and Long-Term
#           All-Cause and Cancer Mortality in U.S. Adults (NHANES 1999-2004)
# Script:   R/02_build_analytic_cohort.R
# Purpose:  Parse NCHS 2019 Linked Mortality Files, merge NHANES 1999-2004
#           demographics, SSMGMS mass spectrometry data, and clinical/lab
#           covariates; apply NCHS 6-year MEC weights, 1999-2000 IDMS creatinine
#           calibration, CKD-EPI 2021 eGFR, stabilized IPW for surplus-serum
#           availability, and all locked v5 exposure definitions.
# Output:   data/clean_phase1.rds, data/analytic_full.rds
# ==============================================================================

library(dplyr)
library(tibble)
library(haven)
library(survey)
library(survival)

# 2. Pure base-R parser for NCHS 2019 Public-Use Linked Mortality Files (.dat)
parse_int <- function(x) {
  x <- trimws(x)
  x[x %in% c("", ".")] <- NA_character_
  as.integer(x)
}

read_mort <- function(path, cycle_label) {
  lines <- readLines(path, warn = FALSE)
  tibble(
    SEQN         = parse_int(substr(lines, 1, 6)),
    ELIGSTAT     = parse_int(substr(lines, 15, 15)),
    MORTSTAT     = parse_int(substr(lines, 16, 16)),
    UCOD_LEADING = parse_int(substr(lines, 17, 19)),
    DIABETES     = parse_int(substr(lines, 20, 20)),
    HYPERTEN     = parse_int(substr(lines, 21, 21)),
    PERMTH_INT   = parse_int(substr(lines, 43, 45)),
    PERMTH_EXM   = parse_int(substr(lines, 46, 48)),
    cycle        = cycle_label
  )
}

# 3. Load and stack 1999-2004 cycles
demo <- bind_rows(
  read_xpt("data/raw/DEMO.xpt")   %>% mutate(cycle = "1999-2000"),
  read_xpt("data/raw/DEMO_B.xpt") %>% mutate(cycle = "2001-2002"),
  read_xpt("data/raw/DEMO_C.xpt") %>% mutate(cycle = "2003-2004")
) %>%
  select(
    SEQN, cycle, RIDSTATR, RIDAGEYR, RIAGENDR, RIDRETH1,
    DMDEDUC2, INDFMPIR, SDMVSTRA, SDMVPSU, WTMEC2YR, WTMEC4YR
  )

ssmgms <- bind_rows(
  read_xpt("data/raw/SSMGMS_A.xpt") %>% mutate(cycle = "1999-2000"),
  read_xpt("data/raw/SSMGMS_B.xpt") %>% mutate(cycle = "2001-2002"),
  read_xpt("data/raw/SSMGMS_C.xpt") %>% mutate(cycle = "2003-2004")
)

mort <- bind_rows(
  read_mort("data/raw/MORT_1999_2000.dat", "1999-2000"),
  read_mort("data/raw/MORT_2001_2002.dat", "2001-2002"),
  read_mort("data/raw/MORT_2003_2004.dat", "2003-2004")
)

# 4. Merge by SEQN and compute official NCHS 6-year MEC weights (1999-2004)
#    Rule: (2/3) * WTMEC4YR for 1999-2002; (1/3) * WTMEC2YR for 2003-2004
df_all <- demo %>%
  left_join(ssmgms, by = c("SEQN", "cycle")) %>%
  left_join(mort,   by = c("SEQN", "cycle")) %>%
  mutate(
    wt_mec_6yr = case_when(
      cycle %in% c("1999-2000", "2001-2002") ~ (2 / 3) * WTMEC4YR,
      cycle == "2003-2004"                   ~ (1 / 3) * WTMEC2YR,
      TRUE ~ NA_real_
    ),
    sex = factor(RIAGENDR, levels = c(1, 2), labels = c("Male", "Female")),
    race = factor(
      RIDRETH1,
      levels = c(3, 4, 1, 2, 5),
      labels = c(
        "Non-Hispanic White", "Non-Hispanic Black",
        "Mexican American", "Other Hispanic", "Other/Multi"
      )
    ),
    mg_group = factor(
      SSMSDIAG,
      levels = c(3, 2, 1),
      labels = c("Negative", "MGIP", "MGUS")
    ),
    has_ms       = !is.na(SSMSDIAG),
    fu_years     = PERMTH_EXM / 12,
    death_all    = as.integer(MORTSTAT == 1),
    death_cancer = as.integer(MORTSTAT == 1 & UCOD_LEADING == 2),
    death_cvd    = as.integer(MORTSTAT == 1 & UCOD_LEADING %in% c(1, 5)),
    in_analytic  = (
      RIDSTATR == 2 & RIDAGEYR >= 40 & has_ms &
      ELIGSTAT == 1 & !is.na(PERMTH_EXM) & wt_mec_6yr > 0
    )
  )


# Assign Phase-1 merged cohort to df1 for Phase-2 covariate harmonization
df1 <- df_all

# 2. Helper to read and harmonize biochemistry (handles LBXSCR vs LBDSCR)
read_biochem <- function(path, cycle_label) {
  d <- read_xpt(path)
  scr_col <- intersect(c("LBXSCR", "LBDSCR"), names(d))[1]
  d %>%
    transmute(
      SEQN    = SEQN,
      cycle   = cycle_label,
      scr_raw = as.numeric(.data[[scr_col]]),
      albumin = if ("LBXSAL" %in% names(d)) as.numeric(LBXSAL) else NA_real_,
      calcium = if ("LBXSCA" %in% names(d)) as.numeric(LBXSCA) else NA_real_
    ) %>%
    mutate(
      # Official NCHS IDMS calibration for NHANES 1999-2000 serum creatinine
      scr_std = if_else(cycle == "1999-2000", 1.013 * scr_raw + 0.147, scr_raw)
    )
}

biochem <- bind_rows(
  read_biochem("data/raw/LAB18.xpt", "1999-2000"),
  read_biochem("data/raw/L40_B.xpt", "2001-2002"),
  read_biochem("data/raw/L40_C.xpt", "2003-2004")
)

bmx <- bind_rows(
  read_xpt("data/raw/BMX.xpt")   %>% mutate(cycle = "1999-2000"),
  read_xpt("data/raw/BMX_B.xpt") %>% mutate(cycle = "2001-2002"),
  read_xpt("data/raw/BMX_C.xpt") %>% mutate(cycle = "2003-2004")
) %>% select(SEQN, cycle, bmi = BMXBMI)

cbc <- bind_rows(
  read_xpt("data/raw/LAB25.xpt") %>% mutate(cycle = "1999-2000"),
  read_xpt("data/raw/L25_B.xpt") %>% mutate(cycle = "2001-2002"),
  read_xpt("data/raw/L25_C.xpt") %>% mutate(cycle = "2003-2004")
) %>% select(SEQN, cycle, hgb = LBXHGB, wbc = LBXWBCSI)

crp <- bind_rows(
  read_xpt("data/raw/LAB11.xpt") %>% mutate(cycle = "1999-2000"),
  read_xpt("data/raw/L11_B.xpt") %>% mutate(cycle = "2001-2002"),
  read_xpt("data/raw/L11_C.xpt") %>% mutate(cycle = "2003-2004")
) %>% select(SEQN, cycle, crp = LBXCRP)

smq <- bind_rows(
  read_xpt("data/raw/SMQ.xpt")   %>% mutate(cycle = "1999-2000"),
  read_xpt("data/raw/SMQ_B.xpt") %>% mutate(cycle = "2001-2002"),
  read_xpt("data/raw/SMQ_C.xpt") %>% mutate(cycle = "2003-2004")
) %>% select(SEQN, cycle, SMQ020, SMQ040)

diq <- bind_rows(
  read_xpt("data/raw/DIQ.xpt")   %>% mutate(cycle = "1999-2000"),
  read_xpt("data/raw/DIQ_B.xpt") %>% mutate(cycle = "2001-2002"),
  read_xpt("data/raw/DIQ_C.xpt") %>% mutate(cycle = "2003-2004")
) %>% select(SEQN, cycle, DIQ010)

bpq <- bind_rows(
  read_xpt("data/raw/BPQ.xpt")   %>% mutate(cycle = "1999-2000"),
  read_xpt("data/raw/BPQ_B.xpt") %>% mutate(cycle = "2001-2002"),
  read_xpt("data/raw/BPQ_C.xpt") %>% mutate(cycle = "2003-2004")
) %>% select(SEQN, cycle, BPQ020)

mcq <- bind_rows(
  read_xpt("data/raw/MCQ.xpt")   %>% mutate(cycle = "1999-2000"),
  read_xpt("data/raw/MCQ_B.xpt") %>% mutate(cycle = "2001-2002"),
  read_xpt("data/raw/MCQ_C.xpt") %>% mutate(cycle = "2003-2004")
) %>% select(SEQN, cycle, MCQ160B, MCQ160C, MCQ160D, MCQ160E, MCQ160F, MCQ220)

# 3. CKD-EPI 2021 (race-free) eGFR function
calc_egfr_2021 <- function(scr, age, sex) {
  is_fem <- sex == "Female"
  kappa  <- ifelse(is_fem, 0.7, 0.9)
  alpha  <- ifelse(is_fem, -0.241, -0.302)
  sex_f  <- ifelse(is_fem, 1.012, 1.000)
  142 * (pmin(scr / kappa, 1)^alpha) * (pmax(scr / kappa, 1)^(-1.200)) * (0.9938^age) * sex_f
}

# 4. Merge everything and derive analytic covariates + MS biological features
df <- df1 %>%
  left_join(bmx,     by = c("SEQN", "cycle")) %>%
  left_join(biochem, by = c("SEQN", "cycle")) %>%
  left_join(cbc,     by = c("SEQN", "cycle")) %>%
  left_join(crp,     by = c("SEQN", "cycle")) %>%
  left_join(smq,     by = c("SEQN", "cycle")) %>%
  left_join(diq,     by = c("SEQN", "cycle")) %>%
  left_join(bpq,     by = c("SEQN", "cycle")) %>%
  left_join(mcq,     by = c("SEQN", "cycle")) %>%
  mutate(
    # Socioeconomic
    edu = case_when(
      DMDEDUC2 %in% c(1, 2) ~ "Less than HS",
      DMDEDUC2 == 3         ~ "High school/GED",
      DMDEDUC2 %in% c(4, 5) ~ "More than HS",
      TRUE                  ~ NA_character_
    ) %>% factor(levels = c("More than HS", "High school/GED", "Less than HS")),
    pir = INDFMPIR,

    # Smoking
    smoking = case_when(
      SMQ020 == 2                     ~ "Never",
      SMQ020 == 1 & SMQ040 == 3       ~ "Former",
      SMQ020 == 1 & SMQ040 %in% c(1,2) ~ "Current",
      TRUE                            ~ NA_character_
    ) %>% factor(levels = c("Never", "Former", "Current")),

    # Comorbidities (0/1)
    diabetes     = as.integer(DIQ010 == 1),
    hypertension = as.integer(BPQ020 == 1),
    base_cancer  = as.integer(MCQ220 == 1),
    base_cvd     = as.integer(
      MCQ160B == 1 | MCQ160C == 1 | MCQ160D == 1 | MCQ160E == 1 | MCQ160F == 1
    ),
    base_cvd     = replace(base_cvd, is.na(base_cvd) & !is.na(MCQ160B), 0L),

    # Labs
    egfr    = calc_egfr_2021(scr_std, RIDAGEYR, sex),
    log_crp = log1p(pmax(crp, 0)),

    # Cause-specific extra outcome: non-cancer, non-CVD mortality
    death_other = as.integer(MORTSTAT == 1 & !UCOD_LEADING %in% c(1, 2, 5)),

    # MS-derived biological features
    flc_abnormal = as.integer(SSMSFLC < 0.26 | SSMSFLC > 1.65),
    oligoclonal  = as.integer(SSMSPN >= 2),
    has_msl      = as.integer(SSMSP1LC %in% c(2, 3)),
    isotype_p1   = case_when(
      mg_group == "Negative"       ~ "Negative",
      SSMSP1T %in% c(2, 6, 7)      ~ "IgG",
      SSMSP1T %in% c(1, 4, 5)      ~ "IgA",
      SSMSP1T %in% c(3, 8, 9)      ~ "IgM",
      SSMSP1T %in% c(10, 11)       ~ "Light-chain",
      TRUE                         ~ NA_character_
    ) %>% factor(levels = c("Negative", "IgG", "IgA", "IgM", "Light-chain")),

    # Immunoparesis: suppression of >=1 polyclonal Ig below standard LLN
    # (IgG < 7.0 g/L, IgA < 0.7 g/L, IgM < 0.4 g/L)
    low_igg = as.integer(SSMSIGG < 7.0),
    low_iga = as.integer(SSMSIGA < 0.7),
    low_igm = as.integer(SSMSIGM < 0.4),
    immunoparesis = as.integer(
      (isotype_p1 != "IgG" & low_igg == 1) |
      (isotype_p1 != "IgA" & low_iga == 1) |
      (isotype_p1 != "IgM" & low_igm == 1)
    ),

    # Combined risk phenotype (MGIP/MGUS stratified by abnormal FLC ratio)
    mg_flc_group = case_when(
      mg_group == "Negative"                        ~ "Negative",
      mg_group == "MGIP" & flc_abnormal == 0        ~ "MGIP (normal FLC)",
      mg_group == "MGIP" & flc_abnormal == 1        ~ "MGIP (abnormal FLC)",
      mg_group == "MGUS" & flc_abnormal == 0        ~ "MGUS (normal FLC)",
      mg_group == "MGUS" & flc_abnormal == 1        ~ "MGUS (abnormal FLC)",
      TRUE                                          ~ NA_character_
    ) %>% factor(levels = c(
      "Negative", "MGIP (normal FLC)", "MGIP (abnormal FLC)",
      "MGUS (normal FLC)", "MGUS (abnormal FLC)"
    ))
  )

# 5. Stabilized IPW for surplus-serum availability (MEC-examined >= 40y)
mec40 <- df %>% filter(RIDSTATR == 2, RIDAGEYR >= 40, wt_mec_6yr > 0)
ipw_mod <- glm(
  has_ms ~ RIDAGEYR + sex + race + cycle + edu,
  data   = mec40,
  family = binomial()
)
p_marg <- mean(mec40$has_ms)
mec40$p_hat <- predict(ipw_mod, newdata = mec40, type = "response")
mec40$ipw_factor <- ifelse(mec40$has_ms, p_marg / mec40$p_hat, NA_real_)

# Trim extreme IPW factors at 1st/99th percentiles (standard practice)
q_ipw <- quantile(mec40$ipw_factor, c(0.01, 0.99), na.rm = TRUE)
mec40$ipw_factor <- pmin(pmax(mec40$ipw_factor, q_ipw[1]), q_ipw[2])

df <- df %>%
  left_join(select(mec40, SEQN, cycle, ipw_factor), by = c("SEQN", "cycle")) %>%
  mutate(wt_ipw_6yr = if_else(!is.na(ipw_factor), wt_mec_6yr * ipw_factor, wt_mec_6yr))



# Add locked v5 exposure partitions, concentration bins, and renal FLC strata
df <- df %>%
  mutate(
    fu_years_pos = pmax(PERMTH_EXM, 0.5) / 12,
    log10_mprot  = if_else(!is.na(SSMSMAX) & SSMSMAX > 0, log10(SSMSMAX), NA_real_),
    flc_sum      = SSMSK + SSMSL,
    log_flc_sum  = if_else(!is.na(flc_sum), log(pmax(flc_sum, 0.1)), NA_real_),
    death_cvd    = as.integer(MORTSTAT == 1 & UCOD_LEADING %in% c(1, 5)),
    death_other  = as.integer(MORTSTAT == 1 & !(UCOD_LEADING %in% c(1, 2, 5))),
    psu_key      = paste0(SDMVSTRA, "_", SDMVPSU),
    has_ms       = as.integer(!is.na(SSMSDIAG)),

    mg5_group = case_when(
      SSMSDIAG == 3 & SSMSPN == 0                           ~ "Zero peaks",
      SSMSDIAG == 3 & SSMSPN > 0 & (SSMSP1T %in% c(10, 11)) ~ "Light-chain only",
      SSMSDIAG == 3 & SSMSPN > 0                            ~ "Sub-LoQ only",
      SSMSDIAG == 2                                         ~ "MGIP",
      SSMSDIAG == 1                                         ~ "MS-MGUS",
      TRUE                                                  ~ NA_character_
    ) %>% factor(levels = c("Zero peaks", "Sub-LoQ only", "Light-chain only", "MGIP", "MS-MGUS")),

    mg3_cdc = case_when(
      SSMSDIAG == 3 ~ "CDC-Negative",
      SSMSDIAG == 2 ~ "MGIP",
      SSMSDIAG == 1 ~ "MS-MGUS",
      TRUE          ~ NA_character_
    ) %>% factor(levels = c("CDC-Negative", "MGIP", "MS-MGUS")),

    mg3_prim = case_when(
      mg5_group == "Zero peaks" ~ "Zero peaks",
      mg5_group == "MGIP"       ~ "MGIP (0.015-<0.20 g/L)",
      mg5_group == "MS-MGUS"    ~ "MS-MGUS (>=0.20 g/L)",
      TRUE                      ~ NA_character_
    ) %>% factor(levels = c("Zero peaks", "MGIP (0.015-<0.20 g/L)", "MS-MGUS (>=0.20 g/L)")),

    mprot_bins = case_when(
      mg5_group == "Zero peaks"                 ~ "Zero peaks",
      mg5_group == "Sub-LoQ only"               ~ "Sub-LoQ only",
      mg5_group == "Light-chain only"           ~ "Light-chain only",
      mg5_group == "MGIP"    & SSMSMAX < 0.05   ~ "0.015-<0.05 g/L",
      mg5_group == "MGIP"    & SSMSMAX >= 0.05  ~ "0.05-<0.20 g/L",
      mg5_group == "MS-MGUS" & SSMSMAX < 1.00   ~ "0.20-<1.00 g/L",
      mg5_group == "MS-MGUS" & SSMSMAX < 5.00   ~ "1.00-<5.00 g/L",
      mg5_group == "MS-MGUS" & SSMSMAX >= 5.00  ~ ">=5.00 g/L",
      TRUE                                      ~ NA_character_
    ) %>% factor(levels = c(
      "Zero peaks", "Sub-LoQ only", "Light-chain only",
      "0.015-<0.05 g/L", "0.05-<0.20 g/L",
      "0.20-<1.00 g/L", "1.00-<5.00 g/L", ">=5.00 g/L"
    )),

    age_grp = case_when(
      RIDAGEYR < 65 ~ "40-64",
      RIDAGEYR < 80 ~ "65-79",
      TRUE          ~ ">=80"
    ) %>% factor(levels = c("40-64", "65-79", ">=80")),

    flc_abn_renal = case_when(
      is.na(SSMSFLC) | is.na(egfr)                   ~ NA_integer_,
      egfr >= 60 & (SSMSFLC < 0.26 | SSMSFLC > 1.65) ~ 1L,
      egfr < 60  & (SSMSFLC < 0.37 | SSMSFLC > 3.10) ~ 1L,
      TRUE                                           ~ 0L
    ),

    mg_flc_pure = case_when(
      mg5_group == "Zero peaks" & flc_abn_renal == 0       ~ "Zero peaks (normal FLC)",
      mg5_group == "Zero peaks" & flc_abn_renal == 1       ~ "Zero peaks (abnormal FLC)",
      mg5_group %in% c("Sub-LoQ only", "Light-chain only") ~ "Sub-LoQ / LC-only",
      mg5_group == "MGIP" & flc_abn_renal == 0             ~ "MGIP (normal renal FLC)",
      mg5_group == "MGIP" & flc_abn_renal == 1             ~ "MGIP (abnormal renal FLC)",
      mg5_group == "MS-MGUS" & flc_abn_renal == 0          ~ "MS-MGUS (normal renal FLC)",
      mg5_group == "MS-MGUS" & flc_abn_renal == 1          ~ "MS-MGUS (abnormal renal FLC)",
      TRUE                                                 ~ NA_character_
    ) %>% factor(levels = c(
      "Zero peaks (normal FLC)", "Zero peaks (abnormal FLC)", "Sub-LoQ / LC-only",
      "MGIP (normal renal FLC)", "MGIP (abnormal renal FLC)",
      "MS-MGUS (normal renal FLC)", "MS-MGUS (abnormal renal FLC)"
    )),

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
    ),
    log_crp_pure = log(pmax(crp, 0.01)),
    any_low_ig   = as.integer((!is.na(SSMSIGG) & SSMSIGG < 7.0) |
                              (!is.na(SSMSIGA) & SSMSIGA < 0.7) |
                              (!is.na(SSMSIGM) & SSMSIGM < 0.4)),
    cc_m2 = in_analytic & !is.na(edu) & !is.na(smoking) & !is.na(bmi) &
            !is.na(diabetes) & !is.na(hypertension) & !is.na(base_cvd) & !is.na(base_cancer),
    cc_m3 = cc_m2 & !is.na(egfr) & !is.na(hgb) & !is.na(albumin) & !is.na(log_crp_pure)
  )

saveRDS(df, "data/analytic_full.rds")

# Sample flow & missingness audit
cat("\n=== SAMPLE FLOW AUDIT (MEC-Examined >= 40 years, 1999-2004) ===\n")
mec_audit <- df %>% filter(RIDSTATR == 2, RIDAGEYR >= 40)
cat(sprintf("MEC >=40y: %d | Missing MS: %d (%.1f%%) | Valid MS: %d | Linked analytic: %d | Primary Model 2: %d\n",
            nrow(mec_audit), sum(mec_audit$has_ms == 0), 100 * mean(mec_audit$has_ms == 0),
            sum(mec_audit$has_ms == 1), sum(df$in_analytic), sum(df$cc_m2)))

cat("\nMissing surplus-serum MS by race/ethnicity (MEC >=40y):\n")
mec_audit %>%
  group_by(race) %>%
  summarise(n_mec = n(), n_miss = sum(has_ms == 0), pct_miss = round(100 * mean(has_ms == 0), 1), .groups = "drop") %>%
  print()
