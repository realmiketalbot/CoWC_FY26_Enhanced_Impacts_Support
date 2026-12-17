#!/usr/bin/env Rscript
# ============================================================================
# Antecedent window vs the Hamshaw et al. (2026) benchmark (research question b)
# ============================================================================
# Design and reading rule: _planning/classification_sensitivity.md
# ("Antecedent window"). For each method at its default thresholds, classifies
# the peaks with the 8-day, 7-day and adaptive windows, matches each to the
# benchmark, and estimates the kappa difference against 8 d with a paired
# bootstrap over benchmark peaks (peaks matched under all three windows).
#
# OUTPUT: _data/sensitivity/window_benchmark_bootstrap.rds
# Run from the repo root: Rscript --vanilla _scripts/checks/window_benchmark_bootstrap.R
# Env: WIN_WORK_DIR (scratch for classified peaks; default tempdir())
# ============================================================================

suppressMessages(library(dplyr))
source("functions.R")

WORK <- env_value("WIN_WORK_DIR", file.path(tempdir(), "win_bm"))
B    <- 2000L
dir.create(WORK, recursive = TRUE, showWarnings = FALSE)

METHODS <- list(
  depth_thresh       = list("_scripts/6a_classify_usgs_unit_data_peaks_depth_thresh.R",
                            c(CLASS_DEPTH_LOW_MM = 5, CLASS_DEPTH_HIGH_MM = 10)),
  frac_thresh_3class = list("_scripts/6b_classify_usgs_unit_data_peaks_frac_thresh.R",
                            c(CLASS_ALPHA_R = 0.8, CLASS_ALPHA_S = 0.2)),
  frac_depth_3class  = list("_scripts/6c_classify_usgs_unit_data_peaks_frac_depth.R",
                            c(CLASS_ALPHA_R = 0.8, CLASS_ALPHA_S = 0.2, CLASS_RAIN_MIN_MM = 5)))
WINDOWS <- c("8", "7", "adaptive")

matched <- list()
for (m in names(METHODS)) for (w in WINDOWS) {
  od <- file.path(WORK, paste(m, w, sep = "_")); dir.create(od, showWarnings = FALSE)
  f <- file.path(od, sprintf("pot_peaks_classified_%s.rds", m))
  if (!file.exists(f)) {
    env <- c(METHODS[[m]][[2]], CLASS_WINDOW_DAYS = w, CLASS_OUT_DIR = od)
    st <- system2("Rscript", c("--vanilla", METHODS[[m]][[1]]),
                  env = paste0(names(env), "=", env), stdout = FALSE, stderr = FALSE)
    if (st != 0) stop(m, " / ", w, " failed")
  }
  matched[[paste(m, w)]] <- benchmark_match(readRDS(f)) %>% mutate(method = m, window = w)
}
mm <- bind_rows(matched)

radius <- readRDS("_data/pot_peaks_all.rds") %>% distinct(site_no, search_radius)
wide <- mm %>% tidyr::pivot_wider(id_cols = c(method, site_no, bdate, bm),
                                  names_from = window, values_from = ours, names_prefix = "w") %>%
  filter(!is.na(w8), !is.na(w7), !is.na(wadaptive)) %>%
  left_join(radius, by = "site_no")

kap <- function(o, b) benchmark_stats(o, b)$bm_kappa
set.seed(20261216)
res <- wide %>% group_by(method) %>% group_modify(function(d, k) {
  idx <- replicate(B, sample.int(nrow(d), replace = TRUE))
  boot <- function(alt) apply(idx, 2, function(i) kap(d[[alt]][i], d$bm[i]) - kap(d$w8[i], d$bm[i]))
  out <- lapply(c("w7", "wadaptive"), function(alt) {
    bt <- boot(alt)
    data.frame(alt = alt, n = nrow(d), kappa_8 = kap(d$w8, d$bm), kappa_alt = kap(d[[alt]], d$bm),
               dkappa = kap(d[[alt]], d$bm) - kap(d$w8, d$bm),
               lo = unname(quantile(bt, 0.025)), hi = unname(quantile(bt, 0.975)),
               n_changed = sum(d[[alt]] != d$w8),
               agree_small = mean(d[[alt]][d$search_radius <= 10] == d$bm[d$search_radius <= 10]) -
                 mean(d$w8[d$search_radius <= 10] == d$bm[d$search_radius <= 10]),
               agree_large = mean(d[[alt]][d$search_radius > 10] == d$bm[d$search_radius > 10]) -
                 mean(d$w8[d$search_radius > 10] == d$bm[d$search_radius > 10]),
               n_small = sum(d$search_radius <= 10), n_large = sum(d$search_radius > 10))
  })
  bind_rows(out)
}) %>% ungroup()

attr(res, "design") <- "_planning/classification_sensitivity.md"
saveRDS(res, "_data/sensitivity/window_benchmark_bootstrap.rds")
options(width = 200)
print(as.data.frame(res %>% mutate(across(where(is.double), ~ round(.x, 3)))), row.names = FALSE)
