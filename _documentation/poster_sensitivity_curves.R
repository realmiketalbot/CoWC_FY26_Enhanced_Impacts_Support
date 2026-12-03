#!/usr/bin/env Rscript
# ============================================================================
# One-at-a-time sensitivity curves for the poster (AGU 2026 "teaser")
# ============================================================================
# Sweeps each analysis setting on its own, holding the others at baseline,
# and records the 100-year mixture / single-sample ratio at every gage:
#
#   rate       fitting-threshold rate (exceedances per qualifying year), both methods
#   d_high     depth threshold: the "large" total (baseline 10 mm, rain and melt)
#   d_low      depth threshold: the "small" total  (baseline  5 mm, rain and melt)
#   alpha_r    rain fraction: rainfall cutoff       (baseline 0.99), alpha_s fixed
#   alpha_s    rain fraction: snowmelt cutoff       (baseline ~0.31), alpha_r fixed
#
# Peaks are relabeled from the stored 8-day totals (6a) and rain fractions
# (6b) with the same decision trees, then refitted with the Script 7 rules
# (select_threshold_rate, fit_pgpd, MIN_TYPE_COUNT = 20, qualifying years).
# Only the 100-year quantile is computed, so a full sweep takes a few minutes.
#
# Run from the repo root:  Rscript _documentation/poster_sensitivity_curves.R
# OUTPUT: _data/sensitivity_curves_q100.rds
#   param, value, method, site_no, mixture, single_sample, ratio
# ============================================================================

suppressPackageStartupMessages({ library(tidyverse); library(furrr) })
source("functions.R")

MIN_TYPE_COUNT <- 20L
RP             <- 100
TYPES          <- c("rainfall", "snowmelt", "rain_on_snow")

dav  <- readRDS("_data/pot_peaks_classified_depth_thresh.rds")
frac <- readRDS("_data/pot_peaks_classified_frac_thresh_3class.rds")
qual <- readRDS("_data/site_qualifying_years.rds") %>% filter(selected, qualifies)
qual_years <- split(qual$water_year, qual$site_no)

BASE <- list(rate = 1, d_high = 10, d_low = 5, alpha_r = 0.99,
             alpha_s = attr(frac, "mixed_split"))

# ---- Relabeling (same decision trees as Scripts 6a and 6b) -----------------
label_depth <- function(p, hi, lo) {
  case_when(!p$complete_window | is.na(p$total_rain_mm)        ~ "unclassified",
            p$total_rain_mm > hi & p$total_melt_mm < lo        ~ "rainfall",
            p$total_melt_mm > hi & p$total_rain_mm < lo        ~ "snowmelt",
            p$total_rain_mm > lo & p$total_melt_mm > lo        ~ "rain_on_snow",
            TRUE                                               ~ "unclassified")
}
frac_ok <- coalesce(frac$data_sufficient & !is.na(frac$rain_frac) & frac$flux_sufficient, FALSE)
label_frac <- function(p, ar, as) {
  case_when(!frac_ok              ~ "unclassified",
            p$rain_frac >= ar     ~ "rainfall",
            p$rain_frac <  as     ~ "snowmelt",
            TRUE                  ~ "rain_on_snow")
}

# Baseline labels must reproduce the stored ones
stopifnot(identical(label_depth(dav, 10, 5), dav$flood_type_raw),
          identical(label_frac(frac, 0.99, BASE$alpha_s), frac$flood_type_raw))

# ---- Q100 of mixture and single sample, per site (Script 7 rules) ----------
site_q100 <- function(sp, n_years, rate) {
  floor_u <- sp$candidate_threshold_cfs[1]
  fit_one <- function(x) {
    sel <- select_threshold_rate(x, n_years, floor_u, MIN_TYPE_COUNT, rate)
    if (is.null(sel)) return(NULL)
    fit_pgpd(x, sel$u, n_years, min_n = MIN_TYPE_COUNT)
  }
  fits <- purrr::compact(lapply(setNames(TYPES, TYPES), function(t) fit_one(sp$peak_flow[sp$label == t])))
  ss   <- fit_one(sp$peak_flow)
  if (length(fits) < 2L || is.null(ss)) return(NULL)
  c(mixture = pgpd_mixture_quantile(RP, fits), single_sample = pgpd_quantile(RP, ss))
}

pools <- function(p, labels) {
  p %>% mutate(label = labels) %>%
    filter(is.finite(peak_flow), peak_flow > 0, fit_eligible,
           site_no %in% names(qual_years)) %>%
    filter(water_year %in% qual_years[[site_no[1]]], .by = site_no) %>%
    select(site_no, peak_flow, label, candidate_threshold_cfs) %>%
    split(.$site_no)
}

run_scenario <- function(param, value, method) {
  s <- BASE; s[[param]] <- value
  pl <- if (method == "depth_thresh") pools(dav, label_depth(dav, s$d_high, s$d_low))
        else                          pools(frac, label_frac(frac, s$alpha_r, s$alpha_s))
  purrr::imap_dfr(pl, function(sp, site) {
    q <- site_q100(sp, length(qual_years[[site]]), s$rate)
    if (is.null(q)) return(NULL)
    tibble(site_no = site, mixture = q[["mixture"]], single_sample = q[["single_sample"]])
  }) %>% mutate(param = param, value = value, method = method)
}

grid <- bind_rows(
  expand_grid(param = "rate",    value = seq(0.5, 3, 0.25), method = c("depth_thresh", "frac_thresh_3class")),
  expand_grid(param = "d_high",  value = 6:20,               method = "depth_thresh"),
  expand_grid(param = "d_low",   value = 1:9,                method = "depth_thresh"),
  expand_grid(param = "alpha_r", value = seq(0.80, 0.99, 0.01), method = "frac_thresh_3class"),
  expand_grid(param = "alpha_s", value = seq(0.05, 0.60, 0.025), method = "frac_thresh_3class")
)
# include the exact baseline alpha_s
grid <- bind_rows(grid, tibble(param = "alpha_s", value = BASE$alpha_s, method = "frac_thresh_3class")) %>%
  distinct()

message(sprintf("%d scenarios", nrow(grid)))
plan(multisession, workers = max(1L, min(parallelly::availableCores() - 1L, 10L)))
res <- future_pmap_dfr(grid, run_scenario, .progress = TRUE,
                       .options = furrr_options(seed = NULL,
                                                globals = c("BASE", "dav", "frac", "frac_ok", "qual_years",
                                                            "label_depth", "label_frac", "pools",
                                                            "site_q100", "run_scenario", "TYPES", "RP",
                                                            "MIN_TYPE_COUNT", "select_threshold_rate",
                                                            "fit_pgpd", "pgpd_quantile",
                                                            "pgpd_mixture_quantile", "pgpd_cdf",
                                                            "pgpd_mixture_cdf"),
                                                packages = c("dplyr", "tibble", "purrr", "lmomco")))
plan(sequential)

res <- res %>% filter(is.finite(mixture), is.finite(single_sample)) %>%
  mutate(ratio = mixture / single_sample) %>%
  select(param, value, method, site_no, mixture, single_sample, ratio)
attr(res, "baseline") <- BASE
saveRDS(res, "_data/sensitivity_curves_q100.rds")

# Baseline check against Script 7's stored 100-year ratios
stored <- readRDS("_data/ffa_quantiles_pgpd.rds") %>%
  filter(return_period == RP, curve_type %in% c("mixture", "single_sample"),
         method %in% c("depth_thresh", "frac_thresh_3class")) %>%
  select(site_no, method, curve_type, discharge_cfs) %>%
  pivot_wider(names_from = curve_type, values_from = discharge_cfs) %>%
  filter(is.finite(mixture), is.finite(single_sample)) %>%
  mutate(ratio_stored = mixture / single_sample) %>% select(site_no, method, ratio_stored)
chk <- res %>% filter(param == "rate", value == 1) %>% full_join(stored, by = c("site_no", "method"))
message(sprintf("Baseline check: %d rows, %d unmatched, max |diff| = %.2e",
                nrow(chk), sum(is.na(chk$ratio) | is.na(chk$ratio_stored)),
                max(abs(chk$ratio - chk$ratio_stored), na.rm = TRUE)))

res %>% group_by(param, method, value) %>%
  summarise(n = n(), med = round(median(ratio), 3), .groups = "drop") %>%
  print(n = Inf)

# ---- Fine sweep of the lower depth threshold (0.25 mm), for the poster curve ----
fine <- purrr::map_dfr(seq(1, 9, 0.25), ~ run_scenario("d_low", .x, "depth_thresh")) %>%
  filter(is.finite(mixture), is.finite(single_sample)) %>%
  mutate(ratio = mixture / single_sample) %>%
  select(param, value, method, site_no, mixture, single_sample, ratio)
saveRDS(fine, "_data/sensitivity_dlow_fine_q100.rds")
