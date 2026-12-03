#!/usr/bin/env Rscript
# ============================================================================
# Two-way sweeps of the depth thresholds and rain-fraction cutoffs (AGU 2026 poster)
# ============================================================================
# Relabels every peak for each (lower, upper) depth-threshold pair, refits with
# the Script 7 rules (rate 1 per yr, MIN_TYPE_COUNT = 20) and stores, per gage,
# the 100-year mixture and the controlling type (largest 100-year type quantile).
#
# Run from the repo root:  Rscript _documentation/poster_threshold_sweep.R
# OUTPUT: _data/sensitivity_depth_grid_q100.rds
#   d_low, d_high, site_no, mixture, single_sample, control, n_types
#         _data/sensitivity_frac_grid_q100.rds   (a_s, a_r, ...)
# ============================================================================
suppressPackageStartupMessages({ library(tidyverse); library(furrr) })
source("functions.R")
MIN_TYPE_COUNT <- 20L; RP <- 100
TYPES <- c("rainfall", "snowmelt", "rain_on_snow")

dav  <- readRDS("_data/pot_peaks_classified_depth_thresh.rds")
qual <- readRDS("_data/site_qualifying_years.rds") %>% filter(selected, qualifies)
qual_years <- split(qual$water_year, qual$site_no)

# At lo = 0 "below the lower threshold" means a total of exactly 0 (a total cannot be < 0).
label_depth <- function(p, hi, lo) {
  below <- function(x) if (lo == 0) x == 0 else x < lo
  case_when(!p$complete_window | is.na(p$total_rain_mm)        ~ "unclassified",
            p$total_rain_mm > hi & below(p$total_melt_mm)       ~ "rainfall",
            p$total_melt_mm > hi & below(p$total_rain_mm)       ~ "snowmelt",
            p$total_rain_mm > lo & p$total_melt_mm > lo        ~ "rain_on_snow",
            TRUE                                               ~ "unclassified")
}
stopifnot(identical(label_depth(dav, 10, 5), dav$flood_type_raw))

pool <- dav %>%
  filter(is.finite(peak_flow), peak_flow > 0, fit_eligible, site_no %in% names(qual_years)) %>%
  filter(water_year %in% qual_years[[site_no[1]]], .by = site_no) %>%
  select(site_no, peak_flow, candidate_threshold_cfs, complete_window, total_rain_mm, total_melt_mm)
pool <- split(pool, pool$site_no)
grid <- expand_grid(d_low = seq(0, 10, 0.5), d_high = seq(5, 20, 0.5)) %>% filter(d_low <= d_high)

run_site <- function(sp, site) {
  n_years <- length(qual_years[[site]]); floor_u <- sp$candidate_threshold_cfs[1]
  fit_one <- function(x) {
    sel <- select_threshold_rate(x, n_years, floor_u, MIN_TYPE_COUNT, 1)
    if (is.null(sel)) NULL else fit_pgpd(x, sel$u, n_years, min_n = MIN_TYPE_COUNT)
  }
  ss <- fit_one(sp$peak_flow)
  if (is.null(ss)) return(NULL)
  q_ss <- pgpd_quantile(RP, ss)
  memo <- list()     # the same peak set gives the same fit
  purrr::pmap_dfr(grid, function(d_low, d_high) {
    lab <- label_depth(sp, d_high, d_low)
    fits <- list()
    for (t in TYPES) {
      i <- which(lab == t); key <- paste0(t, paste(i, collapse = ","))
      if (is.null(memo[[key]])) { f <- fit_one(sp$peak_flow[i]); memo[[key]] <<- list(f) }
      f <- memo[[key]][[1]]
      if (!is.null(f)) fits[[t]] <- f
    }
    if (length(fits) < 2L) return(NULL)
    qt <- vapply(fits, function(f) as.numeric(pgpd_quantile(RP, f)), numeric(1))
    tibble(d_low, d_high, site_no = site, mixture = as.numeric(pgpd_mixture_quantile(RP, fits)), single_sample = as.numeric(q_ss),
           control = names(which.max(qt)), n_types = length(fits))
  })
}
message(sprintf("%d pairs x %d gages", nrow(grid), length(pool)))
plan(multisession, workers = max(1L, min(parallelly::availableCores() - 1L, 10L)))
res <- future_imap_dfr(pool, run_site, .options = furrr_options(seed = NULL,
  globals = c("grid", "qual_years", "label_depth", "run_site", "TYPES", "RP", "MIN_TYPE_COUNT", "select_threshold_rate",
              "fit_pgpd", "pgpd_quantile", "pgpd_mixture_quantile", "pgpd_cdf", "pgpd_mixture_cdf"),
  packages = c("dplyr", "tibble", "purrr", "lmomco")))
plan(sequential)
saveRDS(res, "_data/sensitivity_depth_grid_q100.rds")

# Check against the one-at-a-time sweep at (5, 10)
old <- readRDS("_data/sensitivity_curves_q100.rds") %>% filter(param == "rate", value == 1, method == "depth_thresh")
chk <- res %>% filter(d_low == 5, d_high == 10, is.finite(mixture)) %>% full_join(old, by = "site_no")
message(sprintf("Check at (5, 10): %d gages, %d unmatched, max diff %.2e", nrow(chk),
                sum(is.na(chk$mixture.x) | is.na(chk$mixture.y)), max(abs(chk$mixture.x / chk$mixture.y - 1), na.rm = TRUE)))

# ---- Rain fraction: snowmelt cutoff a_s by rainfall cutoff a_r ---------------
frac <- readRDS("_data/pot_peaks_classified_frac_thresh_3class.rds")
frac$ok <- coalesce(frac$data_sufficient & !is.na(frac$rain_frac) & frac$flux_sufficient, FALSE)
label_frac <- function(p, ar, as) case_when(!p$ok ~ "unclassified", p$rain_frac >= ar ~ "rainfall",
                                            p$rain_frac < as ~ "snowmelt", TRUE ~ "rain_on_snow")
stopifnot(identical(label_frac(frac, 0.99, attr(frac, "mixed_split")), frac$flood_type_raw))
fpool <- frac %>%
  filter(is.finite(peak_flow), peak_flow > 0, fit_eligible, site_no %in% names(qual_years)) %>%
  filter(water_year %in% qual_years[[site_no[1]]], .by = site_no) %>%
  select(site_no, peak_flow, candidate_threshold_cfs, rain_frac, ok)
fpool <- split(fpool, fpool$site_no)
fgrid <- expand_grid(a_s = round(seq(0.05, 0.60, 0.05), 2), a_r = round(seq(0.75, 0.99, 0.02), 2))
run_site_frac <- function(sp, site) {
  n_years <- length(qual_years[[site]]); floor_u <- sp$candidate_threshold_cfs[1]
  fit_one <- function(x) {
    sel <- select_threshold_rate(x, n_years, floor_u, MIN_TYPE_COUNT, 1)
    if (is.null(sel)) NULL else fit_pgpd(x, sel$u, n_years, min_n = MIN_TYPE_COUNT)
  }
  ss <- fit_one(sp$peak_flow)
  if (is.null(ss)) return(NULL)
  q_ss <- as.numeric(pgpd_quantile(RP, ss))
  purrr::pmap_dfr(fgrid, function(a_s, a_r) {
    lab <- label_frac(sp, a_r, a_s)
    fits <- purrr::compact(lapply(setNames(TYPES, TYPES), function(t) fit_one(sp$peak_flow[lab == t])))
    if (length(fits) < 2L) return(NULL)
    qt <- vapply(fits, function(f) as.numeric(pgpd_quantile(RP, f)), numeric(1))
    tibble(a_s, a_r, site_no = site, mixture = as.numeric(pgpd_mixture_quantile(RP, fits)), single_sample = q_ss,
           control = names(which.max(qt)), n_types = length(fits))
  })
}
plan(multisession, workers = max(1L, min(parallelly::availableCores() - 1L, 10L)))
fres <- future_imap_dfr(fpool, run_site_frac, .options = furrr_options(seed = NULL,
  globals = c("fgrid", "qual_years", "label_frac", "run_site_frac", "TYPES", "RP", "MIN_TYPE_COUNT", "select_threshold_rate",
              "fit_pgpd", "pgpd_quantile", "pgpd_mixture_quantile", "pgpd_cdf", "pgpd_mixture_cdf"),
  packages = c("dplyr", "tibble", "purrr", "lmomco")))
plan(sequential)
saveRDS(fres, "_data/sensitivity_frac_grid_q100.rds")
fold <- readRDS("_data/sensitivity_curves_q100.rds") %>% filter(param == "alpha_s") %>% mutate(a_s = round(value, 3))
fchk <- fres %>% filter(a_r == 0.99, is.finite(mixture)) %>% inner_join(fold, by = c("site_no", "a_s"))
message(sprintf("Rain-fraction check at a_r = 0.99: %d gage-cutoff pairs, max diff %.2e", nrow(fchk), max(abs(fchk$mixture.x / fchk$mixture.y - 1))))
