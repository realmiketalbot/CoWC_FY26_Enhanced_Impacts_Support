#!/usr/bin/env Rscript
# Does flood type matter, or only the act of splitting? At each site x method the
# type labels are shuffled among the fit-pool peaks (type counts kept), EQD and the
# GPD are refitted per shuffled type, and the mixture / single-sample ratio is
# recomputed. The single-sample estimate does not change. Readings were fixed
# before the run: _planning/bootstrap_ci.md. Env: PERM_N (400).
suppressMessages({library(dplyr); library(parallel)}); source("functions.R")
NP <- env_value("PERM_N", 400); CORES <- max(1, detectCores() - 2); RI <- c(10, 100, 500)
METHODS <- c("depth_thresh", "frac_thresh_3class", "frac_depth_3class")
qual <- readRDS("_data/site_qualifying_years.rds") %>% filter(selected, qualifies)
Q <- readRDS("_data/ffa_quantiles_pgpd.rds"); L <- readRDS("_data/ffa_fit_log.rds")
P <- lapply(setNames(METHODS, METHODS), function(m) { p <- readRDS(sprintf("_data/pot_peaks_classified_%s.rds", m)) %>%
  filter(is.finite(peak_flow), peak_flow > 0); split(p, p$site_no) })
jobs <- Q %>% filter(curve_type == "mixture", method %in% METHODS) %>% distinct(site_no, method)
one <- function(j) {
  s <- jobs$site_no[j]; m <- jobs$method[j]; p <- P[[m]][[s]]; u0 <- p$candidate_threshold_cfs[1]
  wy <- qual$water_year[qual$site_no == s]; N <- length(wy); p <- p[p$fit_eligible & p$water_year %in% wy, ]
  ty <- L$curve_type[L$site_no == s & L$method == m & L$status == "fitted"]; ty <- setdiff(ty, "single_sample")
  key <- utf8ToInt(paste("perm", s, m)); set.seed(sum(key * seq_along(key)))
  F <- lapply(setNames(ty, ty), function(t) matrix(NA_real_, NP, 4))
  for (b in seq_len(NP)) { lab <- sample(as.character(p$flood_type_raw)); for (t in ty) F[[t]][b, ] <- fit_resample(p$peak_flow[lab %in% t], u0) }
  X <- lapply(F, function(f) list(u = f[, 1], lambda = f[, 2] / N, sigma = f[, 3], xi = f[, 4]))
  bind_rows(lapply(RI, function(T) { g <- function(c) Q$discharge_cfs[Q$site_no == s & Q$method == m & Q$curve_type == c & Q$return_period == T]
    if (!length(g("single_sample"))) return(NULL)
    tibble(site_no = s, method = m, return_period = T, log_ratio = log(g("mixture") / g("single_sample")), perm = list(log(pgpd_mix_q_draws(T, X) / g("single_sample")))) }))
}
t0 <- Sys.time(); r <- mclapply(seq_len(nrow(jobs)), function(j) tryCatch(one(j), error = function(e) conditionMessage(e)), mc.cores = CORES, mc.preschedule = FALSE)
bad <- vapply(r, is.character, TRUE); if (any(bad)) print(table(unlist(r[bad]))); stopifnot(!any(bad))
d <- bind_rows(r) %>% filter(is.finite(log_ratio)) %>% rowwise() %>% mutate(n_ok = sum(is.finite(perm)), null_median = median(perm, na.rm = TRUE),
  p_high = (1 + sum(perm >= log_ratio, na.rm = TRUE)) / (1 + n_ok), p_low = (1 + sum(perm <= log_ratio, na.rm = TRUE)) / (1 + n_ok), p = min(1, 2 * min(p_high, p_low))) %>% ungroup() %>%
  group_by(method, return_period) %>% mutate(q = p.adjust(p, "BH")) %>% ungroup()
saveRDS(select(d, -perm), "_data/bootstrap_perm_ratio.rds")
cat(sprintf("%d site x method, %.1f min, min n_ok %d\n", nrow(jobs), as.numeric(difftime(Sys.time(), t0, units = "mins")), min(d$n_ok)))
print(as.data.frame(d %>% group_by(method, return_period) %>% group_modify(~{ M <- apply(do.call(rbind, .x$perm), 2, median, na.rm = TRUE)
  tibble(n = nrow(.x), obs_median = exp(median(.x$log_ratio)), null_median = exp(median(M)), null_lo = exp(quantile(M, .025)), null_hi = exp(quantile(M, .975)),
         higher = sum(.x$p < .05 & .x$p_high < .5), lower = sum(.x$p < .05 & .x$p_low < .5), expect_each = .025 * nrow(.x), fdr10 = sum(.x$q < .10)) }) %>% ungroup()), digits = 3, row.names = FALSE)
