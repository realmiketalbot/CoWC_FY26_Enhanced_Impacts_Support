#!/usr/bin/env Rscript
# ============================================================================
# Threshold sweeps for the dashboard's "Threshold Sensitivity" sub-tab
# ============================================================================
# Same relabel-and-refit procedure as poster_threshold_sweep.R (Script 7 rules:
# rate 1 peak per year, at least 20 exceedances per type), but instead of the
# 100-year flood it stores the fitted Poisson-GPD parameters of every flood
# type at every threshold pair, so the app can compute any return period, the
# mixture, the controlling type and full frequency curves.
#
#   Depth threshold: lower x upper depth (mm), 0-10 x 5-20 by 0.5, lower <= upper
#   Rain fraction:   snowmelt cutoff a_s (0.05-0.60 by 0.05, plus the default
#                    mixed split) x rainfall cutoff a_r (0.75-0.99 by 0.02)
#
# Run from the repo root:  Rscript _documentation/dashboard_threshold_sweep.R
# OUTPUT: _data/sensitivity_params.rds, a list of
#   fits   : method, site_no, t1, t2, type, u, n_exc, lambda, sigma, xi
#            (t1, t2 = d_low, d_high for depth; a_s, a_r for rain fraction;
#             only types with a fit, i.e. >= 20 exceedances)
#   single : method, site_no, u, n_exc, lambda, sigma, xi (single sample)
#   defaults: method, t1, t2 (the thresholds used everywhere else)
# Copy it to the app repo's _data/ for deployment.
# ============================================================================
suppressPackageStartupMessages({ library(tidyverse); library(furrr) })
source("functions.R")
MIN_TYPE_COUNT <- 20L
TYPES <- c("rainfall", "snowmelt", "rain_on_snow")

qual <- readRDS("_data/site_qualifying_years.rds") %>% filter(selected, qualifies)
qual_years <- split(qual$water_year, qual$site_no)

# One fit, as in Script 7; returns NULL with fewer than MIN_TYPE_COUNT peaks.
fit_one <- function(x, n_years, floor_u) {
  sel <- select_threshold_rate(x, n_years, floor_u, MIN_TYPE_COUNT, 1)
  if (is.null(sel)) NULL else fit_pgpd(x, sel$u, n_years, min_n = MIN_TYPE_COUNT)
}
fit_row <- function(f) tibble(u = f$u, n_exc = f$n_exc, lambda = f$lambda, sigma = f$sigma, xi = f$xi)

# Relabel a site's peaks for every grid pair; fits are memoised on the peak set,
# since many pairs leave a type's peaks unchanged.
sweep_site <- function(sp, site, grid, label_fun) {
  n_years <- length(qual_years[[site]]); floor_u <- sp$candidate_threshold_cfs[1]
  ss <- fit_one(sp$peak_flow, n_years, floor_u)
  if (is.null(ss)) return(NULL)
  memo <- new.env()
  fits <- purrr::pmap_dfr(grid, function(t1, t2) {
    lab <- label_fun(sp, t1, t2)
    purrr::map_dfr(TYPES, function(t) {
      i <- which(lab == t)
      key <- paste(t, paste(i, collapse = ","))
      if (!exists(key, envir = memo, inherits = FALSE)) assign(key, fit_one(sp$peak_flow[i], n_years, floor_u), envir = memo)
      f <- get(key, envir = memo)
      if (is.null(f)) NULL else bind_cols(tibble(t1 = t1, t2 = t2, type = t), fit_row(f))
    })
  })
  list(fits = mutate(fits, site_no = site), single = mutate(fit_row(ss), site_no = site))
}

run_sweep <- function(pool, grid, label_fun, method) {
  plan(multisession, workers = max(1L, min(parallelly::availableCores() - 1L, 10L)))
  on.exit(plan(sequential))
  res <- future_imap(pool, function(sp, site) sweep_site(sp, site, grid, label_fun),
                     .options = furrr_options(seed = NULL, packages = c("dplyr", "tibble", "purrr", "lmomco"),
                       globals = list(grid = grid, label_fun = label_fun, qual_years = qual_years, fit_one = fit_one,
                                      fit_row = fit_row, sweep_site = sweep_site, TYPES = TYPES, MIN_TYPE_COUNT = MIN_TYPE_COUNT,
                                      select_threshold_rate = select_threshold_rate, fit_pgpd = fit_pgpd)))
  res <- purrr::compact(res)
  list(fits = bind_rows(lapply(res, `[[`, "fits")) %>% mutate(method = method),
       single = bind_rows(lapply(res, `[[`, "single")) %>% mutate(method = method))
}

# ---- Depth threshold -----------------------------------------------------------
dav <- readRDS("_data/pot_peaks_classified_depth_thresh.rds")
# At a lower threshold of 0, "below the lower threshold" means a total of exactly 0.
label_depth <- function(p, lo, hi) {
  below <- function(x) if (lo == 0) x == 0 else x < lo
  case_when(!p$complete_window | is.na(p$total_rain_mm)  ~ "unclassified",
            p$total_rain_mm > hi & below(p$total_melt_mm) ~ "rainfall",
            p$total_melt_mm > hi & below(p$total_rain_mm) ~ "snowmelt",
            p$total_rain_mm > lo & p$total_melt_mm > lo  ~ "rain_on_snow",
            TRUE                                         ~ "unclassified")
}
stopifnot(identical(label_depth(dav, 5, 10), dav$flood_type_raw))
pool_of <- function(p, cols) p %>%
  filter(is.finite(peak_flow), peak_flow > 0, fit_eligible, site_no %in% names(qual_years)) %>%
  filter(water_year %in% qual_years[[site_no[1]]], .by = site_no) %>%
  select(site_no, peak_flow, candidate_threshold_cfs, all_of(cols)) %>%
  split(.$site_no)
dgrid <- expand_grid(t1 = seq(0, 10, 0.5), t2 = seq(5, 20, 0.5)) %>% filter(t1 <= t2)
message(sprintf("Depth threshold: %d pairs", nrow(dgrid)))
t0 <- Sys.time()
dres <- run_sweep(pool_of(dav, c("complete_window", "total_rain_mm", "total_melt_mm")), dgrid, label_depth, "depth_thresh")
message(sprintf("  %d gages, %d type fits, %.1f min", n_distinct(dres$single$site_no), nrow(dres$fits),
                as.numeric(difftime(Sys.time(), t0, units = "mins"))))

# ---- Rain fraction (3-class) -----------------------------------------------------
frac <- readRDS("_data/pot_peaks_classified_frac_thresh_3class.rds")
MIXED_SPLIT <- attr(frac, "mixed_split")
frac$ok <- coalesce(frac$data_sufficient & !is.na(frac$rain_frac) & frac$flux_sufficient, FALSE)
label_frac <- function(p, as, ar) case_when(!p$ok ~ "unclassified", p$rain_frac >= ar ~ "rainfall",
                                            p$rain_frac < as ~ "snowmelt", TRUE ~ "rain_on_snow")
stopifnot(identical(label_frac(frac, MIXED_SPLIT, 0.99), frac$flood_type_raw))
fgrid <- expand_grid(t1 = sort(c(round(seq(0.05, 0.60, 0.05), 2), MIXED_SPLIT)), t2 = round(seq(0.75, 0.99, 0.02), 2))
message(sprintf("Rain fraction: %d pairs (default snowmelt cutoff %.4f)", nrow(fgrid), MIXED_SPLIT))
t0 <- Sys.time()
fres <- run_sweep(pool_of(frac, c("rain_frac", "ok")), fgrid, label_frac, "frac_thresh_3class")
message(sprintf("  %d gages, %d type fits, %.1f min", n_distinct(fres$single$site_no), nrow(fres$fits),
                as.numeric(difftime(Sys.time(), t0, units = "mins"))))

out <- list(fits = bind_rows(dres$fits, fres$fits) %>% relocate(method, site_no),
            single = bind_rows(dres$single, fres$single) %>% relocate(method, site_no),
            defaults = tibble(method = c("depth_thresh", "frac_thresh_3class"), t1 = c(5, MIXED_SPLIT), t2 = c(10, 0.99)))
saveRDS(out, "_data/sensitivity_params.rds", compress = "xz")
message(sprintf("Saved _data/sensitivity_params.rds (%.1f MB)", file.size("_data/sensitivity_params.rds") / 1e6))

# ---- Checks against Script 7 at the default thresholds ---------------------------
p7 <- readRDS("_data/ffa_params_pgpd.rds")
chk <- out$fits %>% inner_join(out$defaults, by = c("method", "t1", "t2")) %>%
  inner_join(p7 %>% select(method, site_no, type = curve_type, u7 = u, sigma7 = sigma, xi7 = xi), by = c("method", "site_no", "type"))
n7 <- p7 %>% filter(method %in% out$defaults$method, !curve_type %in% c("mixture", "single_sample")) %>% nrow()
message(sprintf("Default thresholds vs Script 7: %d of %d type fits matched; max rel. diff u %.1e, sigma %.1e, xi %.1e",
                nrow(chk), n7, max(abs(chk$u / chk$u7 - 1)), max(abs(chk$sigma / chk$sigma7 - 1)), max(abs(chk$xi - chk$xi7))))
q100 <- readRDS("_data/sensitivity_depth_grid_q100.rds") %>% filter(d_low == 5, d_high == 10, is.finite(mixture))
s1 <- q100$site_no[1]
f1 <- out$fits %>% filter(method == "depth_thresh", site_no == s1, t1 == 5, t2 == 10)
fl <- lapply(split(f1, f1$type), function(r) list(u = r$u, lambda = r$lambda, para = lmomco::vec2par(c(0, r$sigma, -r$xi), "gpa")))
message(sprintf("Q100 at %s (5, 10): %.2f from parameters vs %.2f in sensitivity_depth_grid_q100", s1,
                pgpd_mixture_quantile(100, fl), q100$mixture[1]))
