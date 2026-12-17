#!/usr/bin/env Rscript
# ============================================================================
# Script 7b: outer bootstrap for the FFA confidence intervals
# ============================================================================
# Design: _planning/bootstrap_ci.md. For every site, resamples its qualifying
# water years BOOT_B2 times and, for each curve Script 7 fitted, reruns EQD and
# refits the GPD. The same resampled years are used for all curves and methods.
# The inner layer is applied afterwards, from these draws.
#
# OUTPUT (not tracked): _data/bootstrap/<site_no>.rds, a list with
#   years   qualifying water years;  idx  N x B2 matrix of positions in years
#   draws   [[method]][[curve]]: B2 x 4 matrix (u, n_exc, sigma, xi)
# Finished sites are skipped, so an interrupted run resumes.
# Env: BOOT_B2 (1000), BOOT_CORES, BOOT_OUT, BOOT_SITES (comma list).
# Run from the repo root: Rscript --vanilla _scripts/7b_bootstrap_draws.R
suppressMessages({library(dplyr); library(parallel)}); source("functions.R")
B2 <- env_value("BOOT_B2", 1000); CORES <- env_value("BOOT_CORES", max(1, detectCores() - 2))
OUT <- env_value("BOOT_OUT", "_data/bootstrap"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
METHODS <- c("depth_thresh", "frac_thresh_3class", "frac_depth_3class")
qual <- readRDS("_data/site_qualifying_years.rds") %>% filter(selected, qualifies)
fl <- readRDS("_data/ffa_fit_log.rds") %>% filter(status == "fitted", method %in% METHODS)
P <- lapply(setNames(METHODS, METHODS), function(m) readRDS(sprintf("_data/pot_peaks_classified_%s.rds", m)) %>%
  filter(is.finite(peak_flow), peak_flow > 0) %>% select(site_no, water_year, peak_flow, candidate_threshold_cfs, flood_type_raw, fit_eligible))
P <- lapply(P, function(p) split(p, p$site_no))
run_site <- function(s) {
  f <- file.path(OUT, paste0(s, ".rds")); if (file.exists(f)) return("cached")
  key <- utf8ToInt(paste("boot", s)); set.seed(sum(key * seq_along(key)))
  wy <- sort(qual$water_year[qual$site_no == s]); N <- length(wy); idx <- matrix(sample.int(N, N * B2, TRUE), N)
  draws <- lapply(setNames(METHODS, METHODS), function(m) {
    p <- P[[m]][[s]]; u0 <- p$candidate_threshold_cfs[1]; p <- p[p$fit_eligible & p$water_year %in% wy, ]
    cv <- fl$curve_type[fl$site_no == s & fl$method == m]
    lapply(setNames(cv, cv), function(c) {
      d <- if (c == "single_sample") p else p[p$flood_type_raw == c, ]
      by <- split(d$peak_flow, factor(d$water_year, wy))
      t(apply(idx, 2, function(i) fit_resample(unlist(by[i], use.names = FALSE), u0))) }) })
  saveRDS(list(site_no = s, years = wy, idx = idx, draws = draws), f); "done"
}
sites <- sort(unique(fl$site_no)); only <- env_value("BOOT_SITES", ""); if (nzchar(only)) sites <- intersect(sites, strsplit(as.character(only), ",")[[1]])
t0 <- Sys.time(); r <- mclapply(sites, function(s) tryCatch(run_site(s), error = function(e) paste("ERROR", conditionMessage(e))), mc.cores = CORES, mc.preschedule = FALSE)
print(table(unlist(r))); cat(sprintf("%d sites, %.1f min\n", length(sites), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
