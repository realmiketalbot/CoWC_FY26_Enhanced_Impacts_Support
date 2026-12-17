#!/usr/bin/env Rscript
# ============================================================================
# Diagnostic: does basin area call for scaled depth thresholds or a scaled
# antecedent window? (research question b, broadened 2026-12-16)
# ============================================================================
# Not a test of any one equation. Asks whether the data show area dependence
# that a scaled threshold or window could address.
#
# DEPTH (dilution): basin-mean window input falls with area if storms cover a
#   smaller share of large basins. Fixed mm thresholds then get stricter.
#   D1  depth-method Unclassified share per site vs area, split by reason
#   D2  median 8-day basin-mean input (R + M) per site vs area: all peaks, and
#       peaks the fraction method calls Rainfall / Snowmelt (dilution-free label)
#   D3  among fraction-method Rainfall / Snowmelt peaks, share the depth method
#       leaves Unclassified, vs area
# WINDOW (response time):
#   W1  lag (days before the peak) of the largest daily rain in the 20 days
#       before the peak, for rain-dominated peaks (20-day rain fraction >= 0.8,
#       so no 8-day label is assumed) with that day >= 5 mm. The lag mixes a
#       response mode (0-3 d) with a flat background of peaks whose largest rain
#       day is unrelated to the peak, so the site median is not a response time.
#       Reported as the lag distribution by area class and, per site, the mean
#       lag among peaks with lag <= 3 d (the response mode).
#   W2  label stability: share of peaks whose fraction-method label at window w
#       differs from the label at 20 d, by area class, w = 2..20
#   W3  benchmark agreement (fraction and combined rules) by fixed window
#       2..16 d, small vs large basins (descriptive; n = 107)
#
# OUTPUTS: _diagnostics/area_scaling/*.png, area_scaling_summary.rds
# Run from the repo root: Rscript --vanilla _scripts/checks/diag_area_scaling.R
# ============================================================================

suppressMessages({library(dplyr); library(tidyr); library(ggplot2)})
source("functions.R")
OUT <- "_diagnostics/area_scaling"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
W_MAX <- 20L
AREA_BREAKS <- c(0, 100, 1000, 1e4, Inf)
AREA_LABS <- c("< 100", "100-1,000", "1,000-10,000", "> 10,000")

meta  <- readRDS("_data/site_metadata.rds") %>% select(site_no, drain_sqkm, elev_mean_m)
depth <- readRDS("_data/pot_peaks_classified_depth_thresh.rds")
frac  <- readRDS("_data/pot_peaks_classified_frac_thresh_3class.rds") %>%
  select(site_no, peak_id, frac_type = flood_type_raw)
pk <- depth %>% filter(complete_window) %>%
  select(site_no, peak_id, peak_date, peak_flow, search_radius, total_rain_mm, total_melt_mm,
         depth_type = flood_type_raw) %>%
  left_join(frac, by = c("site_no", "peak_id")) %>% left_join(meta, by = "site_no") %>%
  mutate(area_cls = cut(drain_sqkm, AREA_BREAKS, AREA_LABS),
         input = total_rain_mm + total_melt_mm,
         unclass_reason = case_when(
           depth_type != "unclassified" ~ NA_character_,
           total_rain_mm <= 5 & total_melt_mm <= 5 ~ "low input (R, M <= 5)",
           TRUE ~ "one source 5-10 mm, other < 5"))

spear <- function(x, y) { ok <- is.finite(x) & is.finite(y)
  suppressWarnings(cor.test(x[ok], y[ok], method = "spearman")) }
site_tab <- function(d) d %>% group_by(site_no, drain_sqkm, elev_mean_m) %>%
  summarise(n = n(), .groups = "drop")

# ---- D1 ---------------------------------------------------------------------
d1 <- pk %>% group_by(site_no, drain_sqkm, elev_mean_m) %>%
  summarise(n = n(), unclass = mean(depth_type == "unclassified"),
            low_input = mean(unclass_reason %in% "low input (R, M <= 5)"),
            gap = mean(unclass_reason %in% "one source 5-10 mm, other < 5"), .groups = "drop")
# ---- D2 ---------------------------------------------------------------------
d2 <- bind_rows(
  pk %>% mutate(set = "all peaks"),
  pk %>% filter(frac_type == "rainfall") %>% mutate(set = "fraction: Rainfall (R)", input = total_rain_mm),
  pk %>% filter(frac_type == "snowmelt") %>% mutate(set = "fraction: Snowmelt (M)", input = total_melt_mm)) %>%
  group_by(set, site_no, drain_sqkm) %>%
  summarise(n = n(), med_input = median(input), .groups = "drop") %>% filter(n >= 10)
# ---- D3 ---------------------------------------------------------------------
d3 <- pk %>% filter(frac_type %in% c("rainfall", "snowmelt")) %>%
  group_by(frac_type, site_no, drain_sqkm) %>%
  summarise(n = n(), depth_unclass = mean(depth_type == "unclassified"), .groups = "drop") %>%
  filter(n >= 10)

# ---- daily input per peak, lookback days 1..W_MAX ---------------------------
acc <- readRDS("_data/accum_curves_60d.rds") %>%
  filter(lookback_day <= W_MAX) %>%
  select(site_no, peak_id, lookback_day, rain_mm_day, melt_mm_day) %>%
  semi_join(pk, by = c("site_no", "peak_id"))

# ---- W1 ---------------------------------------------------------------------
w1_pk <- acc %>% group_by(site_no, peak_id) %>%
  filter(n() == W_MAX, !anyNA(rain_mm_day), !anyNA(melt_mm_day),
         sum(rain_mm_day) / (sum(rain_mm_day) + sum(melt_mm_day)) >= 0.8) %>%
  slice_max(rain_mm_day, n = 1, with_ties = FALSE) %>% ungroup() %>%
  filter(rain_mm_day >= 5) %>% transmute(site_no, peak_id, lag = lookback_day - 1L)
w1 <- w1_pk %>% left_join(meta, by = "site_no") %>% group_by(site_no, drain_sqkm, elev_mean_m) %>%
  summarise(n = n(), med_lag = median(lag), q75_lag = quantile(lag, 0.75),
            resp_lag = mean(lag[lag <= 3]), share_lag0 = mean(lag == 0),
            share_bg = mean(lag >= 8), .groups = "drop") %>%
  filter(n >= 10)
w1_fit <- lm(resp_lag ~ log(drain_sqkm), data = w1)
w1_dist <- w1_pk %>% left_join(meta, by = "site_no") %>%
  mutate(area_cls = cut(drain_sqkm, AREA_BREAKS, AREA_LABS), lag = pmin(lag, 12L)) %>%
  count(area_cls, lag) %>% group_by(area_cls) %>% mutate(share = n / sum(n)) %>% ungroup()

# ---- W2 / W3: fraction and combined labels by fixed window -------------------
cum <- acc %>% arrange(site_no, peak_id, lookback_day) %>% group_by(site_no, peak_id) %>%
  mutate(R = cumsum(coalesce(rain_mm_day, 0)), M = cumsum(coalesce(melt_mm_day, 0)),
         nd = cumsum(!is.na(rain_mm_day) & !is.na(melt_mm_day))) %>% ungroup() %>%
  rename(w = lookback_day) %>% filter(w >= 2)
lab_fun <- function(R, M, nd, w, combined) {
  a <- ifelse(R + M > 0, R / (R + M), NA_real_)
  ok <- nd >= ceiling(w * 0.9) & !is.na(a) & (R + M) >= 0.1
  if (!combined) return(case_when(!ok ~ "unclassified", a >= 0.8 ~ "rainfall",
                                  a >= 0.2 ~ "rain_on_snow", TRUE ~ "snowmelt"))
  case_when(!ok ~ "unclassified", a >= 0.8 ~ "rainfall",
            a >= 0.2 & R >= 5 ~ "rain_on_snow", a >= 0.5 ~ "rainfall", TRUE ~ "snowmelt")
}
cum <- cum %>% mutate(lab_frac = lab_fun(R, M, nd, w, FALSE), lab_comb = lab_fun(R, M, nd, w, TRUE))
# check: 8-day labels reproduce the committed fraction output
chk <- cum %>% filter(w == 8) %>% inner_join(frac, by = c("site_no", "peak_id"))
message(sprintf("W2 label check vs 6b output at 8 d: %.4f agree", mean(chk$lab_frac == chk$frac_type)))

ref <- cum %>% filter(w == W_MAX) %>% select(site_no, peak_id, ref = lab_frac)
w2 <- cum %>% inner_join(ref, by = c("site_no", "peak_id")) %>% left_join(meta, by = "site_no") %>%
  mutate(area_cls = cut(drain_sqkm, AREA_BREAKS, AREA_LABS)) %>%
  group_by(area_cls, w) %>% summarise(changed = mean(lab_frac != ref), n = n(), .groups = "drop")

pk_dates <- pk %>% select(site_no, peak_id, peak_date, peak_flow)
w3 <- lapply(2:16, function(ww) {
  d <- cum %>% filter(w == ww) %>% inner_join(pk_dates, by = c("site_no", "peak_id"))
  bind_rows(lapply(c(frac = "lab_frac", combined = "lab_comb"), function(col) {
    m <- benchmark_match(d, label_col = col) %>% left_join(meta, by = "site_no") %>%
      mutate(size = if_else(drain_sqkm > 1000, "> 1,000 km2", "<= 1,000 km2"))
    m %>% group_by(size) %>% summarise(n = n(), agree = mean(ours == bm), .groups = "drop") %>%
      bind_rows(data.frame(size = "all", n = nrow(m), agree = mean(m$ours == m$bm),
                           kappa = benchmark_stats(m$ours, m$bm)$bm_kappa))
  }), .id = "rule") %>% mutate(w = ww)
}) %>% bind_rows()

# ---- correlations -------------------------------------------------------------
cors <- bind_rows(
  data.frame(stat = "D1 depth Unclassified share", r = spear(log(d1$drain_sqkm), d1$unclass)$estimate),
  data.frame(stat = "D1 low-input share",          r = spear(log(d1$drain_sqkm), d1$low_input)$estimate),
  data.frame(stat = "D1 5-10 mm gap share",        r = spear(log(d1$drain_sqkm), d1$gap)$estimate),
  d2 %>% group_by(stat = paste("D2 median input,", set)) %>%
    summarise(r = spear(log(drain_sqkm), med_input)$estimate, .groups = "drop"),
  d3 %>% group_by(stat = paste("D3 depth Unclassified among fraction", frac_type)) %>%
    summarise(r = spear(log(drain_sqkm), depth_unclass)$estimate, .groups = "drop"),
  data.frame(stat = "W1 response-mode lag (<= 3 d)", r = spear(log(w1$drain_sqkm), w1$resp_lag)$estimate),
  data.frame(stat = "W1 background share (lag >= 8)", r = spear(log(w1$drain_sqkm), w1$share_bg)$estimate),
  data.frame(stat = "D1 Unclassified vs elevation", r = spear(d1$elev_mean_m, d1$unclass)$estimate),
  data.frame(stat = "W1 lag vs elevation",          r = spear(w1$elev_mean_m, w1$resp_lag)$estimate),
  data.frame(stat = "log area vs elevation",        r = spear(log(meta$drain_sqkm), meta$elev_mean_m)$estimate))
rownames(cors) <- NULL
# Rank regressions with elevation as a control (area and elevation correlate)
rk <- function(x) rank(x) / length(x)
part <- function(d, y) { d <- d[is.finite(d[[y]]), ]
  unname(coef(lm(rk(d[[y]]) ~ rk(log(d$drain_sqkm)) + rk(d$elev_mean_m)))[2:3]) }
d3e <- d3 %>% left_join(meta %>% select(site_no, elev_mean_m), by = "site_no")
pcors <- rbind(
  "D1 depth Unclassified"        = part(d1, "unclass"),
  "D3 depth Unclass | frac Rain" = part(d3e %>% filter(frac_type == "rainfall"), "depth_unclass"),
  "D3 depth Unclass | frac Melt" = part(d3e %>% filter(frac_type == "snowmelt"), "depth_unclass"),
  "W1 response-mode lag"         = part(w1, "resp_lag"),
  "W1 background share"         = part(w1, "share_bg"))
colnames(pcors) <- c("rank_slope_area", "rank_slope_elev")

# ---- figures ------------------------------------------------------------------
th <- theme_bw(base_size = 11)
xa <- scale_x_log10(labels = scales::comma)
g1 <- d1 %>% pivot_longer(c(unclass, low_input, gap)) %>%
  mutate(name = recode(name, unclass = "Unclassified (all)", low_input = "R and M <= 5 mm",
                       gap = "one source 5-10 mm, other < 5")) %>%
  ggplot(aes(drain_sqkm, value)) + geom_point(alpha = .5) + geom_smooth(method = "loess", formula = y ~ x) +
  facet_wrap(~name) + xa + th + labs(x = "Drainage area (km2)", y = "Share of site's peaks",
  title = "D1. Depth method: Unclassified share vs basin area (8-day window, 5/10 mm)")
ggsave(file.path(OUT, "d1_depth_unclassified_vs_area.png"), g1, width = 10, height = 4, dpi = 150)
g2 <- ggplot(d2, aes(drain_sqkm, med_input)) + geom_point(alpha = .5) +
  geom_smooth(method = "loess", formula = y ~ x) + geom_hline(yintercept = c(5, 10), linetype = 2, colour = "red") +
  facet_wrap(~set, scales = "free_y") + xa + scale_y_log10() + th +
  labs(x = "Drainage area (km2)", y = "Site median 8-day basin-mean input (mm)",
       title = "D2. Window input at flood peaks vs basin area (red: 5 and 10 mm)")
ggsave(file.path(OUT, "d2_window_input_vs_area.png"), g2, width = 10, height = 4, dpi = 150)
g3 <- ggplot(d3, aes(drain_sqkm, depth_unclass)) + geom_point(alpha = .5) +
  geom_smooth(method = "loess", formula = y ~ x) + facet_wrap(~frac_type) + xa + th +
  labs(x = "Drainage area (km2)", y = "Share left Unclassified by depth method",
       title = "D3. Peaks the fraction method calls dominant-source, left Unclassified by depth")
ggsave(file.path(OUT, "d3_depth_unclassified_among_dominant.png"), g3, width = 8, height = 4, dpi = 150)
g4 <- ggplot(w1_dist, aes(lag, share)) + geom_col(fill = "#2166ac") + facet_wrap(~area_cls, nrow = 1) +
  geom_vline(xintercept = 7.5, linetype = 2) + th +
  scale_x_continuous(breaks = c(0, 3, 6, 9, 12), labels = c("0", "3", "6", "9", "12+")) +
  labs(x = "Days from largest rain day to peak (12 = 12 or more)", y = "Share of peaks",
       title = "W1. Storm-to-peak lag by basin area (km2)",
       subtitle = "Rain-dominated peaks (20-d rain fraction >= 0.8), largest daily rain >= 5 mm; dashed: 8-day window edge")
ggsave(file.path(OUT, "w1_storm_lag_vs_area.png"), g4, width = 11, height = 3.8, dpi = 150)
g5 <- ggplot(w2, aes(w, changed, colour = area_cls)) + geom_line() + geom_point(size = 1) +
  geom_vline(xintercept = 8, linetype = 2) + th +
  labs(x = "Window length (days, incl. peak day)", y = "Share of labels differing from the 20-day label",
       colour = "Area (km2)", title = "W2. Fraction-method label stability vs window length")
ggsave(file.path(OUT, "w2_label_stability.png"), g5, width = 7, height = 4.5, dpi = 150)
g6 <- ggplot(w3 %>% filter(size != "all"), aes(w, agree, colour = size)) + geom_line() + geom_point(size = 1) +
  facet_wrap(~rule) + geom_vline(xintercept = 8, linetype = 2) + th +
  labs(x = "Window length (days)", y = "Agreement with benchmark", colour = NULL,
       title = "W3. Benchmark agreement by fixed window and basin size")
ggsave(file.path(OUT, "w3_benchmark_by_window.png"), g6, width = 8, height = 4, dpi = 150)

saveRDS(list(cors = cors, pcors = pcors, d1 = d1, d2 = d2, d3 = d3, w1 = w1, w1_dist = w1_dist, w1_fit = coef(w1_fit), w2 = w2, w3 = w3),
        file.path(OUT, "area_scaling_summary.rds"))

options(width = 200)
print(cors %>% mutate(r = round(r, 2)))
print(round(pcors, 2))
message("\nW1 fit: resp_lag = ", paste(round(coef(w1_fit), 2), collapse = " + "), " * ln(A_km2)")
print(w1 %>% mutate(area_cls = cut(drain_sqkm, AREA_BREAKS, AREA_LABS)) %>% group_by(area_cls) %>%
        summarise(sites = n(), resp_lag = round(median(resp_lag), 2), lag0 = round(median(share_lag0), 2),
                  bg = round(median(share_bg), 2)))
print(d1 %>% mutate(area_cls = cut(drain_sqkm, AREA_BREAKS, AREA_LABS)) %>% group_by(area_cls) %>%
        summarise(sites = n(), unclass = round(median(unclass), 2), low_input = round(median(low_input), 2),
                  gap = round(median(gap), 2)))
print(d2 %>% mutate(area_cls = cut(drain_sqkm, AREA_BREAKS, AREA_LABS)) %>% group_by(set, area_cls) %>%
        summarise(sites = n(), med_input = round(median(med_input), 1), .groups = "drop"), n = 20)
print(w2 %>% filter(w %in% c(4, 6, 8, 10, 12, 15)) %>% mutate(changed = round(changed, 3)) %>%
        select(-n) %>% pivot_wider(names_from = w, values_from = changed))
print(w3 %>% mutate(agree = round(agree, 2)) %>% select(rule, size, w, agree) %>%
        pivot_wider(names_from = w, values_from = agree), width = 200)
print(w3 %>% filter(size != "all") %>% distinct(rule, size, n))
