#!/usr/bin/env Rscript
# ============================================================================
# Diagnostic: does the data support different antecedent windows for
# different event types? (research question b, reframed 2026-12-16)
# ============================================================================
# The window assigns the type, so choosing a window by type is circular. Here
# reference types are fixed independently of any candidate window, from the
# 30-day input (lookback days 1-30):
#   rain-driven : 30-d rain fraction >= 0.8
#   melt-driven : 30-d rain fraction <= 0.2
#   (peaks with 30-d input < 5 mm are dropped)
#
#   T1  Which window length best explains peak size? Within each site, log
#       peak flow and log(1 + input over w days) are centred on the site mean;
#       pooled Spearman correlation by type, w = 1..60. Melt-driven also split
#       by site elevation tercile.
#   T2  How is input spread in time? Share of the 30-day input that falls in
#       the last w days, by type (median over peaks).
#   T3  Asymmetric windows: rain summed over w_r days, melt over w_m days,
#       alpha = R_wr / (R_wr + M_wm), fraction rule 0.80 / 0.20. Network
#       composition and benchmark agreement, w_r in {3..8}, w_m in
#       {8, 10, 14, 21, 30}. Descriptive (benchmark n = 107); not a tuning step.
#
# OUTPUTS: _diagnostics/window_by_type/*.png, window_by_type_summary.rds
# Run from the repo root: Rscript --vanilla _scripts/checks/diag_window_by_type.R
# ============================================================================

suppressMessages({library(dplyr); library(tidyr); library(ggplot2)})
source("functions.R")
OUT <- "_diagnostics/window_by_type"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
W_MAX <- 60L   # curves (T1); reference type and T2/T3 use REF_W
REF_W <- 30L

meta <- readRDS("_data/site_metadata.rds") %>% select(site_no, drain_sqkm, elev_mean_m)
pk <- readRDS("_data/pot_peaks_classified_depth_thresh.rds") %>%
  select(site_no, peak_id, peak_date, peak_flow)

acc <- readRDS("_data/accum_curves_60d.rds") %>%
  filter(lookback_day <= W_MAX) %>%
  select(site_no, peak_id, w = lookback_day, rain_mm_day, melt_mm_day) %>%
  group_by(site_no, peak_id) %>%
  filter(n() == W_MAX, !anyNA(rain_mm_day), !anyNA(melt_mm_day)) %>%
  arrange(w, .by_group = TRUE) %>%
  mutate(R = cumsum(rain_mm_day), M = cumsum(melt_mm_day)) %>% ungroup()

ref <- acc %>% filter(w == REF_W) %>%
  transmute(site_no, peak_id, R30 = R, M30 = M, a30 = R / (R + M)) %>%
  filter(R30 + M30 >= 5) %>%
  mutate(ref_type = case_when(a30 >= 0.8 ~ "rain-driven", a30 <= 0.2 ~ "melt-driven",
                              TRUE ~ "mixed (30 d)"))
el_t <- quantile(meta$elev_mean_m, c(1/3, 2/3), na.rm = TRUE)
d <- acc %>% inner_join(ref, by = c("site_no", "peak_id")) %>%
  inner_join(pk, by = c("site_no", "peak_id")) %>% left_join(meta, by = "site_no") %>%
  mutate(input = case_when(ref_type == "rain-driven" ~ R, ref_type == "melt-driven" ~ M, TRUE ~ R + M),
         elev_cls = cut(elev_mean_m, c(-Inf, el_t, Inf), c("low", "mid", "high")))
message(sprintf("Peaks: %d (%s)", n_distinct(paste(d$site_no, d$peak_id)),
                paste(names(table(ref$ref_type)), table(ref$ref_type), collapse = ", ")))

# ---- T1 -----------------------------------------------------------------------
t1_one <- function(x) x %>% group_by(w) %>%
  group_modify(function(g, k) {
    g <- g %>% group_by(site_no) %>% filter(n() >= 10) %>%
      mutate(lq = log(peak_flow) - mean(log(peak_flow)), li = log1p(input) - mean(log1p(input))) %>% ungroup()
    data.frame(rho = cor(g$lq, g$li, method = "spearman"), n = nrow(g))
  }) %>% ungroup()
t1 <- bind_rows(
  d %>% group_by(group = ref_type) %>% group_modify(~ t1_one(.x)) %>% ungroup(),
  d %>% filter(ref_type == "melt-driven") %>% group_by(group = paste("melt-driven,", elev_cls, "elev")) %>%
    group_modify(~ t1_one(.x)) %>% ungroup(),
  d %>% filter(ref_type == "rain-driven") %>%
    mutate(sz = if_else(drain_sqkm > 1000, "large", "small")) %>%
    group_by(group = paste("rain-driven,", sz, "basins")) %>% group_modify(~ t1_one(.x)) %>% ungroup())
t1_best <- t1 %>% group_by(group) %>%
  summarise(n_peaks = max(n), w_best = w[which.max(rho)], rho_best = max(rho),
            rho_w8 = rho[w == 8], rho_w30 = rho[w == 30], w_95 = min(w[rho >= 0.95 * max(rho)]), .groups = "drop")

# ---- T2 -----------------------------------------------------------------------
t2 <- d %>% filter(ref_type != "mixed (30 d)", w <= REF_W) %>%
  mutate(share = input / if_else(ref_type == "rain-driven", R30, M30)) %>%
  group_by(ref_type, w) %>% summarise(med = median(share), q25 = quantile(share, .25),
                                      q75 = quantile(share, .75), .groups = "drop")

# ---- T3 -----------------------------------------------------------------------
wide <- acc %>% filter(w <= REF_W) %>% select(site_no, peak_id, w, R, M)
Rw <- wide %>% select(site_no, peak_id, w_r = w, Rr = R)
Mw <- wide %>% select(site_no, peak_id, w_m = w, Mm = M)
grid <- expand.grid(w_r = 3:8, w_m = c(8, 10, 14, 21, 30))
t3 <- lapply(seq_len(nrow(grid)), function(i) {
  g <- grid[i, ]
  lab <- Rw %>% filter(w_r == g$w_r) %>% inner_join(Mw %>% filter(w_m == g$w_m), by = c("site_no", "peak_id")) %>%
    mutate(a = if_else(Rr + Mm > 0, Rr / (Rr + Mm), NA_real_),
           flood_type_raw = case_when(is.na(a) | Rr + Mm < 0.1 ~ "unclassified", a >= 0.8 ~ "rainfall",
                                      a >= 0.2 ~ "rain_on_snow", TRUE ~ "snowmelt")) %>%
    inner_join(pk, by = c("site_no", "peak_id"))
  comp <- prop.table(table(factor(lab$flood_type_raw, c("rainfall", "rain_on_snow", "snowmelt", "unclassified"))))
  bm <- benchmark_agreement(lab)
  data.frame(w_r = g$w_r, w_m = g$w_m, R = comp[[1]], M = comp[[2]], S = comp[[3]], U = comp[[4]],
             bm_n = bm$bm_n, agree = bm$bm_agree, kappa = bm$bm_kappa,
             mix_recall = bm$bm_mixed_recall, mix_prec = bm$bm_mixed_precision)
}) %>% bind_rows()

# ---- figures ------------------------------------------------------------------
th <- theme_bw(base_size = 11)
g1 <- ggplot(t1, aes(w, rho, colour = group)) + geom_line() + geom_point(size = .8) +
  geom_vline(xintercept = 8, linetype = 2) + th +
  labs(x = "Window length w (days, incl. peak day)", y = "Spearman rho, within-site centred",
       colour = NULL, title = "T1. How well input over w days explains peak size, by reference type",
       subtitle = "Reference type from 30-d rain fraction (>= 0.8 rain-driven, <= 0.2 melt-driven); input = R, M or R + M")
ggsave(file.path(OUT, "t1_input_peak_correlation.png"), g1, width = 9, height = 5, dpi = 150)
g2 <- ggplot(t2, aes(w, med, colour = ref_type, fill = ref_type)) +
  geom_ribbon(aes(ymin = q25, ymax = q75), alpha = .2, colour = NA) + geom_line() +
  geom_vline(xintercept = 8, linetype = 2) + th +
  labs(x = "Last w days before and including the peak", y = "Share of 30-day input",
       colour = NULL, fill = NULL, title = "T2. Timing of input before the peak (median, IQR)")
ggsave(file.path(OUT, "t2_input_timing.png"), g2, width = 7, height = 4.5, dpi = 150)

saveRDS(list(t1 = t1, t1_best = t1_best, t2 = t2, t3 = t3), file.path(OUT, "window_by_type_summary.rds"))
options(width = 200)
print(as.data.frame(t1_best %>% mutate(across(where(is.double), ~ round(.x, 3)))), row.names = FALSE)
print(as.data.frame(t2 %>% filter(w %in% c(1, 3, 5, 8, 14, 21)) %>% select(ref_type, w, med) %>%
        mutate(med = round(med, 2)) %>% pivot_wider(names_from = w, values_from = med)), row.names = FALSE)
print(as.data.frame(t3 %>% mutate(across(R:mix_prec, ~ round(.x, 2)))), row.names = FALSE)
