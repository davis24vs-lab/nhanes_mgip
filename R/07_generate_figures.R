# ==============================================================================
# Project:  Mass Spectrometry-Detected Monoclonal Gammopathies and Long-Term
#           All-Cause and Cancer Mortality in U.S. Adults (NHANES 1999-2004)
# Script:   R/07_generate_figures.R
# Purpose:  Generate all 5 final publication figures (300 DPI) in
#           outputs/final_figures_v5/:
#             - fig1_gformula_v5.png (Coherent Piecewise G-Formula + Risk Table)
#             - fig2_forest_v5_main.png (Primary Cause-Specific & Concentration Forest)
#             - fig3_spline_full_v5.png (Full-Range 0.015-10 g/L Spline; ZERO bars dropped)
#             - figS1_observed_weighted_km_aj.png (Observed Weighted KM & Aalen-Johansen)
#             - figS2_exploratory_flc_v5.png (Exploratory Renal-Adjusted FLC Forest)
# ==============================================================================

library(dplyr)
library(tibble)
library(ggplot2)
library(grid)
library(gtable)
library(patchwork)
library(survey)
library(survival)
library(splines)

options(survey.lonely.psu = "adjust")
dir.create("outputs/final_figures_v5", recursive = TRUE, showWarnings = FALSE)

df <- readRDS("data/analytic_full.rds")
m2_df <- df %>% filter(cc_m2)
cov_m2 <- "ns(RIDAGEYR, df = 3) + sex + race + cycle + edu + smoking + bmi + diabetes + hypertension + base_cvd + base_cancer"

des_all <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt_mec_6yr,
                     nest = TRUE, data = filter(df, !is.na(wt_mec_6yr) & wt_mec_6yr > 0))
des_m2  <- subset(des_all, cc_m2)

dat_p1 <- df %>% filter(cc_m2, !is.na(mg3_prim))

# Load pre-computed B=1,000 Rao-Wu G-formula curves from R/04_gformula_raowu_bootstrap.R
gf <- readRDS("outputs/final_v5/gformula_curves_B1000.rds")
t_all <- gf$t_all; lvls3 <- gf$lvls3; pt_v5 <- gf$pt_v5
arr_a <- gf$arr_a; arr_c <- gf$arr_c; idx_y <- gf$idx_y

# 1. FIGURE 1: COHERENT PIECEWISE G-FORMULA (ALL-CAUSE & CANCER CIF + RISK TABLE)
cat("\n=== 6. GENERATING FINAL PUBLICATION FIGURES v5 ===\n")
mk_df3 <- function(pt_m, arr_m) {
  bind_rows(lapply(1:3, function(j) tibble(
    time  = t_all,
    est   = 100 * pt_m[, j],
    lo    = 100 * apply(arr_m[, , j], 2, quantile, 0.025, na.rm = TRUE),
    hi    = 100 * apply(arr_m[, , j], 2, quantile, 0.975, na.rm = TRUE),
    group = factor(lvls3[j], levels = lvls3)
  )))
}
pal3 <- c("Zero peaks" = "#4D4D4D", "MGIP (0.015-<0.20 g/L)" = "#2B83BA", "MS-MGUS (>=0.20 g/L)" = "#C0392B")
lt3  <- c("Zero peaks" = "solid",   "MGIP (0.015-<0.20 g/L)" = "dashed",  "MS-MGUS (>=0.20 g/L)" = "solid")
rt5  <- c(0, 5, 10, 15)

ard_a15 <- 100 * (pt_v5$all[idx_y[3], 3] - pt_v5$all[idx_y[3], 1])
ard_c15 <- 100 * (pt_v5$can[idx_y[3], 3] - pt_v5$can[idx_y[3], 1])

p1a <- ggplot(mk_df3(pt_v5$all, arr_a), aes(x = time, y = est, color = group, fill = group, linetype = group)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.11, color = NA) +
  geom_line(linewidth = 1.0) +
  annotate("text", x = 14.8, y = 100*pt_v5$all[idx_y[3], 3] + 1.8,
           label = sprintf("15-yr ARD: %+.1f pp", ard_a15), color = "#C0392B", hjust = 1, size = 3.1, fontface = "bold") +
  scale_color_manual(values = pal3, name = NULL) +
  scale_fill_manual(values = pal3, name = NULL) +
  scale_linetype_manual(values = lt3, name = NULL) +
  scale_x_continuous(breaks = rt5, limits = c(0, 15), expand = c(0.04, 0.04)) +
  labs(title = "A. All-Cause Mortality (Coherent Piecewise G-Formula)",
       x = "Follow-up Time (Years)", y = "Standardized Cumulative Incidence (%)") +
  theme_classic(base_size = 10) +
  theme(legend.position = "none", plot.title = element_text(face = "bold", size = 10),
        panel.grid.major.y = element_line(color = "grey90", linewidth = 0.3),
        plot.margin = margin(t = 6, r = 14, b = 4, l = 8))

p1b <- ggplot(mk_df3(pt_v5$can, arr_c), aes(x = time, y = est, color = group, fill = group, linetype = group)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.11, color = NA) +
  geom_line(linewidth = 1.0) +
  annotate("text", x = 14.8, y = 100*pt_v5$can[idx_y[3], 3] + 0.8,
           label = sprintf("15-yr ARD: %+.1f pp", ard_c15), color = "#C0392B", hjust = 1, size = 3.1, fontface = "bold") +
  scale_color_manual(values = pal3, name = NULL) +
  scale_fill_manual(values = pal3, name = NULL) +
  scale_linetype_manual(values = lt3, name = NULL) +
  scale_x_continuous(breaks = rt5, limits = c(0, 15), expand = c(0.04, 0.04)) +
  labs(title = "B. Cancer Mortality (Competing-Risk CIF)",
       x = "Follow-up Time (Years)", y = "Standardized Cancer CIF (%)") +
  theme_classic(base_size = 10) +
  theme(legend.position = "none", plot.title = element_text(face = "bold", size = 10),
        panel.grid.major.y = element_line(color = "grey90", linewidth = 0.3),
        plot.margin = margin(t = 6, r = 14, b = 4, l = 8))

p_leg <- ggplot(mk_df3(pt_v5$all, arr_a), aes(x = time, y = est, color = group, linetype = group)) +
  geom_line(linewidth = 1.1) +
  scale_color_manual(values = pal3, name = NULL) +
  scale_linetype_manual(values = lt3, name = NULL) +
  theme_void() + theme(legend.position = "top", legend.text = element_text(size = 9.8)) +
  guides(color = guide_legend(nrow = 1, keywidth = unit(1.8, "lines")))
g_leg <- gtable_filter(ggplotGrob(p_leg), "guide-box")

sf_u3 <- survfit(Surv(fu_years_pos, death_all) ~ mg3_prim, data = dat_p1)
sr3   <- summary(sf_u3, times = rt5, extend = TRUE)
rdf3  <- tibble(time = sr3$time, n_risk = sr3$n.risk,
                group = factor(gsub("mg3_prim=", "", sr3$strata), levels = rev(lvls3)))

p_risk <- ggplot(rdf3, aes(x = time, y = group, label = n_risk)) +
  geom_text(size = 3.1, color = "grey15") +
  scale_x_continuous(breaks = rt5, limits = c(0, 15), expand = c(0.04, 0.04)) +
  coord_cartesian(clip = "off") +
  labs(x = NULL, y = NULL, title = "Unweighted Number at Risk (Unadjusted; Identical for Panels A and B)") +
  theme_minimal(base_size = 9) +
  theme(panel.grid = element_blank(), axis.text.x = element_blank(), axis.ticks = element_blank(),
        axis.text.y = element_text(size = 8.8, color = "grey15", margin = margin(r = 14)),
        plot.title = element_text(face = "bold", size = 8.5, hjust = 0),
        plot.margin = margin(t = 2, r = 14, b = 4, l = 8))

gA <- ggplotGrob(p1a); gB <- ggplotGrob(p1b); gR <- ggplotGrob(p_risk)
mwA <- grid::unit.pmax(gA$widths, gR$widths); gA$widths <- mwA; gR$widths <- mwA

png("outputs/final_figures_v5/fig1_gformula_v5.png", width = 11.4, height = 6.2, units = "in", res = 300)
grid.newpage()
pushViewport(viewport(layout = grid.layout(3, 2, heights = unit(c(0.45, 4.3, 1.35), "inches"),
                                           widths = unit(c(6.0, 5.4), "inches"))))
pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1:2)); grid.draw(g_leg); popViewport()
pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 1));   grid.draw(gA);    popViewport()
pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 2));   grid.draw(gB);    popViewport()
pushViewport(viewport(layout.pos.row = 3, layout.pos.col = 1));   grid.draw(gR);    popViewport()
dev.off()



# 2. SUPPLEMENTARY FIGURE S1, FIGURE 2 (MAIN), AND SUPPLEMENTARY FIGURE S2 (FLC)
dat_p1$ev_aj <- factor(case_when(
  dat_p1$death_cancer == 1 ~ "cancer",
  dat_p1$death_all == 1    ~ "other",
  TRUE                     ~ "censor"
), levels = c("censor", "cancer", "other"))

sf_w_all <- survfit(Surv(fu_years_pos, death_all) ~ mg3_prim, data = dat_p1, weights = wt_mec_6yr)
sf_w_aj  <- survfit(Surv(fu_years_pos, ev_aj) ~ mg3_prim, data = dat_p1, weights = wt_mec_6yr)

obs_all <- bind_rows(lapply(seq_along(lvls3), function(j) {
  s <- summary(sf_w_all[j], times = t_all, extend = TRUE)
  tibble(time = s$time, risk = 100 * (1 - s$surv), group = factor(lvls3[j], levels = lvls3))
}))
# Multi-state survfit requires 2D indexing [j, ]
obs_can <- bind_rows(lapply(seq_along(lvls3), function(j) {
  s <- summary(sf_w_aj[j, ], times = t_all, extend = TRUE)
  tibble(time = s$time, risk = 100 * s$pstate[, "cancer"], group = factor(lvls3[j], levels = lvls3))
}))

p_leg <- ggplot(obs_all, aes(x = time, y = risk, color = group, linetype = group)) +
  geom_line(linewidth = 1.1) +
  scale_color_manual(values = pal3, name = NULL) + scale_linetype_manual(values = lt3, name = NULL) +
  theme_void() + theme(legend.position = "top", legend.text = element_text(size = 9.8)) +
  guides(color = guide_legend(nrow = 1, keywidth = unit(1.8, "lines")))
g_leg <- gtable_filter(ggplotGrob(p_leg), "guide-box")

ps1a <- ggplot(obs_all, aes(x = time, y = risk, color = group, linetype = group)) +
  geom_line(linewidth = 1.0) +
  scale_color_manual(values = pal3, name = NULL) + scale_linetype_manual(values = lt3, name = NULL) +
  scale_x_continuous(breaks = rt5, limits = c(0, 15)) +
  labs(title = "A. Observed Weighted All-Cause Mortality (Unadjusted KM)",
       x = "Follow-up Time (Years)", y = "Weighted Cumulative Incidence (%)") +
  theme_classic(base_size = 10) + theme(legend.position = "none", plot.title = element_text(face = "bold", size = 9.5))

ps1b <- ggplot(obs_can, aes(x = time, y = risk, color = group, linetype = group)) +
  geom_line(linewidth = 1.0) +
  scale_color_manual(values = pal3, name = NULL) + scale_linetype_manual(values = lt3, name = NULL) +
  scale_x_continuous(breaks = rt5, limits = c(0, 15)) +
  labs(title = "B. Observed Weighted Cancer CIF (Unadjusted Aalen-Johansen)",
       x = "Follow-up Time (Years)", y = "Weighted Cancer CIF (%)") +
  theme_classic(base_size = 10) + theme(legend.position = "none", plot.title = element_text(face = "bold", size = 9.5))

png("outputs/final_figures_v5/figS1_observed_weighted_km_aj.png", width = 10.8, height = 4.8, units = "in", res = 300)
grid.newpage()
pushViewport(viewport(layout = grid.layout(2, 2, heights = unit(c(0.45, 4.35), "inches"))))
pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1:2)); grid.draw(g_leg); popViewport()
pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 1));   print(ps1a, newpage = FALSE); popViewport()
pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 2));   print(ps1b, newpage = FALSE); popViewport()
dev.off()

# 2. Figure 2 v5 (Clean Main Panels A & B) + Supplementary Figure S2 (Exploratory FLC)
tbl_primary <- read.csv("outputs/final_v5/01_primary_outcomes_m2.csv")
cnt_mg5     <- read.csv("outputs/final_v5/01b_counts_by_mg5_m2.csv")
tbl_bins    <- read.csv("outputs/final_v5/04_concentration_bins_m2.csv")
tbl_flc_v3  <- read.csv("outputs/final_v5/02_flc_egfr_reconciliation.csv")

fmt_p   <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
cnt_map <- cnt_mg5 %>% mutate(grp = ifelse(as.character(mg5_group) == "MGUS", "MS-MGUS", as.character(mg5_group)))
get_cnt <- function(g, col) { r <- cnt_map[cnt_map$grp == g, ]; sprintf("%d (%d)", r$n, r[[col]]) }
clean_g <- function(x) ifelse(x == "MGUS", "MS-MGUS", x)

f2_a <- bind_rows(
  tbl_primary %>% filter(model == "All-cause (M2)") %>%
    mutate(g = clean_g(gsub("^mg5_group", "", term)),
           panel = "A. Primary Cause-Specific Mortality (vs. Zero Peaks, n = 3,079)",
           label = paste0("All-Cause: ", g), nev = sapply(g, get_cnt, col = "ev_all")),
  tbl_primary %>% filter(model == "Cancer (M2)") %>%
    mutate(g = clean_g(gsub("^mg5_group", "", term)),
           panel = "A. Primary Cause-Specific Mortality (vs. Zero Peaks, n = 3,079)",
           label = paste0("Cancer: ", g), nev = sapply(g, get_cnt, col = "ev_can")),
  tbl_primary %>% filter(model == "CVD (M2)", grepl("MGIP|MGUS", term)) %>%
    mutate(g = clean_g(gsub("^mg5_group", "", term)),
           panel = "A. Primary Cause-Specific Mortality (vs. Zero Peaks, n = 3,079)",
           label = paste0("CVD: ", g), nev = sapply(g, get_cnt, col = "ev_cvd")),
  tbl_primary %>% filter(model == "Other causes (M2)", grepl("MGIP|MGUS", term)) %>%
    mutate(g = clean_g(gsub("^mg5_group", "", term)),
           panel = "A. Primary Cause-Specific Mortality (vs. Zero Peaks, n = 3,079)",
           label = paste0("Other Causes: ", g), nev = sapply(g, get_cnt, col = "ev_oth"))
) %>% transmute(panel, label, grp = if_else(g %in% c("MGIP", "MS-MGUS"), g, "Other"),
                nev, HR, CI_low, CI_high, p = p_t)

f2_b <- tbl_bins %>%
  transmute(
    panel = "B. Cancer Mortality by M-Protein Concentration (7 Non-Reference Categories vs. Zero Peaks)",
    label = cat,
    grp   = case_when(grepl("0\\.015|0\\.05", cat) ~ "MGIP",
                      grepl("0\\.20|1\\.00|>=5", cat) ~ "MS-MGUS", TRUE ~ "Other"),
    nev   = sprintf("%d (%d)", n_cat, ev_cat),
    HR, CI_low, CI_high, p = p_t
  )

f2_main <- bind_rows(f2_a, f2_b) %>%
  mutate(
    panel  = factor(panel, levels = unique(panel)),
    label  = factor(label, levels = rev(unique(label))),
    hr_txt = sprintf("%.2f (%.2f-%.2f)", HR, CI_low, CI_high),
    p_txt  = fmt_p(p)
  )

hdr_main <- tibble(panel = factor(levels(f2_main$panel)[1], levels = levels(f2_main$panel)), y_pos = 12.65)
p2_main <- ggplot(f2_main, aes(x = HR, y = label, color = grp)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey45") +
  geom_errorbar(aes(xmin = CI_low, xmax = CI_high), orientation = "y", width = 0.22, linewidth = 0.7) +
  geom_point(size = 2.4) +
  geom_text(aes(x = 4.0,  label = nev),    hjust = 0, size = 2.9, color = "grey20") +
  geom_text(aes(x = 6.6,  label = hr_txt), hjust = 0, size = 2.9, color = "black") +
  geom_text(aes(x = 12.8, label = p_txt),  hjust = 0, size = 2.9, color = "black") +
  geom_text(data = hdr_main, aes(x = 4.0,  y = y_pos, label = "n (events)"), inherit.aes = FALSE, hjust = 0, size = 2.9, fontface = "bold") +
  geom_text(data = hdr_main, aes(x = 6.6,  y = y_pos, label = "HR (95% CI)"), inherit.aes = FALSE, hjust = 0, size = 2.9, fontface = "bold") +
  geom_text(data = hdr_main, aes(x = 12.8, y = y_pos, label = "P"),           inherit.aes = FALSE, hjust = 0, size = 2.9, fontface = "bold") +
  facet_wrap(~panel, ncol = 1, scales = "free_y") +
  scale_color_manual(values = c("MGIP" = "#2B83BA", "MS-MGUS" = "#C0392B", "Other" = "#666666"), guide = "none") +
  scale_x_log10(breaks = c(0.5, 1.0, 2.0, 3.0), limits = c(0.42, 17.5)) +
  scale_y_discrete(expand = expansion(add = c(0.6, 1.05))) +
  labs(x = "Adjusted Hazard Ratio (95% t-based CI, df = 44; log scale)", y = NULL) +
  theme_classic(base_size = 9.8) +
  theme(strip.background = element_rect(fill = "grey95", color = NA),
        strip.text = element_text(face = "bold", hjust = 0, size = 9.0),
        panel.grid.major.x = element_line(color = "grey92", linewidth = 0.3))

ggsave("outputs/final_figures_v5/fig2_forest_v5_main.png", p2_main, width = 10.6, height = 8.4, dpi = 300)

cnt_flc <- df %>% filter(cc_m2, !is.na(mg_flc_pure), !is.na(egfr), !is.na(log_flc_sum)) %>%
  group_by(mg_flc_pure) %>% summarise(n_cat = n(), ev_can = sum(death_cancer), .groups = "drop")

f2_c <- tbl_flc_v3 %>%
  filter(model == "Cancer FLC + eGFR (+ log FLC sum)", grepl("^mg_flc_pure(MGIP|MS-MGUS)", term)) %>%
  mutate(cat = gsub("^mg_flc_pure", "", term)) %>%
  left_join(cnt_flc, by = c("cat" = "mg_flc_pure")) %>%
  transmute(
    label  = factor(cat, levels = rev(cat)),
    grp    = if_else(grepl("^MGIP", cat), "MGIP", "MS-MGUS"),
    nev    = sprintf("%d (%d)", n_cat, ev_can),
    HR, CI_low, CI_high,
    hr_txt = sprintf("%.2f (%.2f-%.2f)", HR, CI_low, CI_high),
    p_txt  = fmt_p(p_t)
  )

pS2 <- ggplot(f2_c, aes(x = HR, y = label, color = grp)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey45") +
  geom_errorbar(aes(xmin = CI_low, xmax = CI_high), orientation = "y", width = 0.2, linewidth = 0.7) +
  geom_point(size = 2.6) +
  geom_text(aes(x = 4.0,  label = nev),    hjust = 0, size = 3.0, color = "grey20") +
  geom_text(aes(x = 6.6,  label = hr_txt), hjust = 0, size = 3.0, color = "black") +
  geom_text(aes(x = 12.8, label = p_txt),  hjust = 0, size = 3.0, color = "black") +
  annotate("text", x = 4.0,  y = 4.5, label = "n (events)",  hjust = 0, size = 3.0, fontface = "bold") +
  annotate("text", x = 6.6,  y = 4.5, label = "HR (95% CI)", hjust = 0, size = 3.0, fontface = "bold") +
  annotate("text", x = 12.8, y = 4.5, label = "P",           hjust = 0, size = 3.0, fontface = "bold") +
  scale_color_manual(values = c("MGIP" = "#2B83BA", "MS-MGUS" = "#C0392B"), guide = "none") +
  scale_x_log10(breaks = c(0.5, 1.0, 2.0, 3.0), limits = c(0.40, 17.5)) +
  scale_y_discrete(expand = expansion(add = c(0.5, 0.9))) +
  labs(title = sprintf("Exploratory Cancer Mortality by Renal-Adjusted FLC Ratio (+ eGFR Spline & log FLC Sum; P interaction = %.3f)", subset(read.csv("outputs/final_v5/08b_interaction_pvalues.csv"), interaction == "mg3_i:flc_abn_renal_egfr_spline")$p_value[1]),
       x = "Adjusted Hazard Ratio (95% t-based CI, df = 44; log scale)", y = NULL) +
  theme_classic(base_size = 9.8) +
  theme(plot.title = element_text(face = "bold", size = 9.3),
        panel.grid.major.x = element_line(color = "grey92", linewidth = 0.3))

ggsave("outputs/final_figures_v5/figS2_exploratory_flc_v5.png", pS2, width = 10.4, height = 3.8, dpi = 300)



# 3. FIGURE 3: FULL-RANGE 0.015-10.0 g/L SPLINE WITH ALIGNED HISTOGRAM (ZERO DROPPED BARS)
# 1. FIT FULL-RANGE df = 3 NATURAL CUBIC SPLINE (n = 7,480; 661 cancer deaths)
# ------------------------------------------------------------------------------
m2_sp <- m2_df %>%
  mutate(
    is_mpos = as.integer(mg5_group %in% c("MGIP", "MS-MGUS")),
    is_sub_lc = case_when(
      mg5_group == "Sub-LoQ only"     ~ "SubLoQ",
      mg5_group == "Light-chain only" ~ "LConly",
      TRUE                            ~ "Other"
    ) %>% factor(levels = c("Other", "SubLoQ", "LConly")),
    log10_m = if_else(is_mpos == 1, log10(SSMSMAX), log10(0.20))
  )

kn_sp <- log10(c(0.05, 0.20))
bk_sp <- log10(c(0.015, 10.0))
ns_mat <- ns(m2_sp$log10_m, knots = kn_sp, Boundary.knots = bk_sp)
m2_sp$sp1 <- ifelse(m2_sp$is_mpos == 1, ns_mat[, 1], 0)
m2_sp$sp2 <- ifelse(m2_sp$is_mpos == 1, ns_mat[, 2], 0)
m2_sp$sp3 <- ifelse(m2_sp$is_mpos == 1, ns_mat[, 3], 0)

des_sp <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt_mec_6yr, nest = TRUE, data = m2_sp)
f_sp   <- svycoxph(as.formula(paste("Surv(fu_years_pos, death_cancer) ~ is_mpos + sp1 + sp2 + sp3 + is_sub_lc +", cov_m2)),
                   design = des_sp)

# Predict curve on dense log10 grid [0.015, 10.0]
grid_x <- 10^seq(log10(0.015), log10(10.0), length.out = 300)
ns_g   <- predict(ns_mat, newx = log10(grid_x))
b_vec  <- coef(f_sp)[c("is_mpos", "sp1", "sp2", "sp3")]
V_mat  <- vcov(f_sp)[c("is_mpos", "sp1", "sp2", "sp3"), c("is_mpos", "sp1", "sp2", "sp3")]
X_g    <- cbind(1, ns_g)
lp_g   <- as.numeric(X_g %*% b_vec)
se_g   <- sqrt(diag(X_g %*% V_mat %*% t(X_g)))
tc44   <- qt(0.975, df = 44)

pred_df <- tibble(
  conc = grid_x,
  HR   = exp(lp_g),
  LCL  = exp(lp_g - tc44 * se_g),
  UCL  = exp(lp_g + tc44 * se_g)
)

# Histogram data: strictly 0.015 <= SSMSMAX <= 10.0 (3,630 displayed; 32 > 10.0 omitted)
hist_df <- m2_sp %>% filter(is_mpos == 1 & SSMSMAX <= 10.0)
cat(sprintf("Histogram check: displayed M+ <=10.0 g/L = %d | omitted >10.0 g/L = %d | <0.03 g/L = %d\n",
            nrow(hist_df), sum(m2_sp$is_mpos == 1 & m2_sp$SSMSMAX > 10.0),
            sum(hist_df$SSMSMAX < 0.03)))

# Exact log10 breaks aligned cleanly to [log10(0.015), log10(10.0)] so ZERO bars are clipped
hist_breaks <- seq(log10(0.015), log10(10.0), length.out = 31)
x_ticks <- c(0.015, 0.03, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10)
x_labs  <- c("0.015", "0.03", "0.05", "0.1", "0.2", "0.5", "1", "2", "5", "10")

p_top <- ggplot(pred_df, aes(x = conc, y = HR)) +
  geom_ribbon(aes(ymin = LCL, ymax = UCL), fill = "#9ECAE1", alpha = 0.45) +
  geom_hline(yintercept = 1.0, linetype = "dashed", color = "grey35", linewidth = 0.6) +
  geom_vline(xintercept = 0.20, linetype = "dotted", color = "#B22222", linewidth = 0.9) +
  geom_line(color = "#1B4F72", linewidth = 1.2) +
  annotate("text", x = 0.22, y = 2.85, label = "CDC operational MS-MGUS cutoff (0.20 g/L)",
           hjust = 0, color = "#B22222", size = 3.8, fontface = "plain") +
  scale_x_log10(breaks = x_ticks, labels = x_labs) +
  scale_y_log10(breaks = c(0.35, 0.50, 0.75, 1.00, 1.50, 2.00, 3.00, 4.00),
                labels = sprintf("%.2f", c(0.35, 0.50, 0.75, 1.00, 1.50, 2.00, 3.00, 4.00))) +
  coord_cartesian(xlim = c(0.015, 10.0), ylim = c(0.32, 4.2)) +
  labs(x = NULL, y = "Adjusted Cancer Mortality HR\n(vs. Zero Peaks, log scale)") +
  theme_classic(base_size = 11) +
  theme(
    panel.grid.major = element_line(color = "grey92", linewidth = 0.4),
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    plot.margin = margin(8, 12, 2, 8)
  )

p_bot <- ggplot(hist_df, aes(x = log10(SSMSMAX))) +
  geom_histogram(breaks = hist_breaks, fill = "grey75", color = "white", linewidth = 0.25) +
  geom_vline(xintercept = log10(0.20), linetype = "dotted", color = "#B22222", linewidth = 0.9) +
  scale_x_continuous(breaks = log10(x_ticks), labels = x_labs) +
  coord_cartesian(xlim = log10(c(0.015, 10.0))) +
  labs(x = "Maximum M-Protein Concentration, g/L (log scale)", y = "Unweighted Count") +
  theme_classic(base_size = 11) +
  theme(
    panel.grid.major.y = element_line(color = "grey92", linewidth = 0.4),
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    plot.margin = margin(2, 12, 8, 8)
  )

fig3 <- p_top / p_bot + plot_layout(heights = c(3.2, 1.0))

dir.create("outputs/final_figures_v5", recursive = TRUE, showWarnings = FALSE)
ggsave("outputs/final_figures_v5/fig3_spline_full_v5.png", fig3, width = 9.5, height = 6.0, dpi = 300)
cat("Saved patched outputs/final_figures_v5/fig3_spline_full_v5.png (ZERO bars dropped).\n")

# ------------------------------------------------------------------------------


cat("\nAll 5 final v5 figures saved in outputs/final_figures_v5/\n")
