#!/usr/bin/env Rscript
# ============================================================================
# Script 7c: confidence intervals from the bootstrap draws of Script 7b
# ============================================================================
# Design and the tests behind it: _planning/bootstrap_ci.md.
#   Return levels: two-layer bootstrap (Murphy et al. 2025, Alg. 2), percentile.
#   Mixture / single-sample ratio: outer layer only (the WS5c rule); `paired`
#   (inner layer resamples years for all curves together) is kept alongside.
# Point estimates are Script 7's. Run after Scripts 7 and 7b.
# OUTPUT: _data/ffa_ci_pgpd.rds     site x method x curve x return period: est, lo, hi
#         _data/ffa_ratio_ci.rds    site x method x return period: log ratio, intervals
#         _data/ffa_xi_boot.rds     site x method x curve: outer-layer var(xi)
# Env: CI_B1 (50), CI_B1_PAIRED (20), BOOT_CORES, CI_OUT (_data).
suppressMessages({library(dplyr); library(parallel)}); source("functions.R")
B1 <- env_value("CI_B1", 50); B1P <- env_value("CI_B1_PAIRED", 20)
CORES <- env_value("BOOT_CORES", max(1, detectCores() - 2)); OUT <- env_value("CI_OUT", "_data")
RI <- c(2, 5, 10, 25, 50, 100, 200, 500); A <- c(.025, .975)
Q0 <- readRDS("_data/ffa_quantiles_pgpd.rds")
files <- list.files("_data/bootstrap", "\\.rds$", full.names = TRUE)
METHODS <- c("depth_thresh", "frac_thresh_3class", "frac_depth_3class")
P <- lapply(setNames(METHODS, METHODS), function(m) { p <- readRDS(sprintf("_data/pot_peaks_classified_%s.rds", m)) %>%
  filter(is.finite(peak_flow), peak_flow > 0, fit_eligible); split(p, p$site_no) })
rgpd0 <- function(n, s, xi) if (abs(xi) < 1e-10) rexp(n, 1 / s) else s / xi * (runif(n)^(-xi) - 1)
qt <- function(v) if (mean(is.na(v)) > .05) c(NA, NA) else quantile(v, A, na.rm = TRUE, names = FALSE)

one <- function(f) {
  z <- readRDS(f); s <- z$site_no; N <- length(z$years); B2 <- ncol(z$idx)
  key <- utf8ToInt(paste("ci", s)); set.seed(sum(key * seq_along(key)))
  asv <- function(F) list(u = F[, 1], lambda = F[, 2] / N, sigma = F[, 3], xi = F[, 4])
  refit <- function(F) { r <- lapply(seq_len(B2), function(b) { if (anyNA(F[b, ])) return(matrix(NA_real_, B1, 4))
      n <- F[b, 2]; e <- matrix(rgpd0(n * B1, F[b, 3], F[b, 4]), n); e <- matrix(e[order(col(e), e, method = "radix")], n)
      g <- gpd_fit_cols(e); cbind(F[b, 1], n, g$sigma, g$xi) }); asv(do.call(rbind, r)) }
  ypos <- lapply(seq_len(B2), function(b) matrix(z$idx[sample.int(N, N * B1P, TRUE), b], N))
  out <- lapply(names(z$draws), function(m) {
    D <- z$draws[[m]]; types <- setdiff(names(D), "single_sample"); q0 <- Q0[Q0$site_no == s & Q0$method == m, ]
    pk <- P[[m]][[s]]; pk <- pk[pk$water_year %in% z$years, ]
    two <- lapply(D, refit); out1 <- lapply(D, asv)
    paired <- if ("mixture" %in% q0$curve_type && "single_sample" %in% names(D)) lapply(setNames(names(D), names(D)), function(c) {
      d <- if (c == "single_sample") pk else pk[pk$flood_type_raw == c, ]; by <- split(d$peak_flow, factor(d$water_year, z$years)); F <- D[[c]]
      asv(do.call(rbind, lapply(seq_len(B2), function(b) { u <- F[[b, 1]]; if (is.na(u)) return(matrix(NA_real_, B1P, 4))
        ex <- lapply(by, function(v) v[v > u] - u)
        t(apply(ypos[[b]], 2, function(i) { y <- sort(unlist(ex[i], use.names = FALSE)); n <- length(y)
          if (n < 5) return(rep(NA_real_, 4)); g <- gpd_fit_cols(matrix(y)); c(u, n, g$sigma, g$xi) })) }))) })
    lev <- function(X, c, T) if (c == "mixture") pgpd_mix_q_draws(T, X[types]) else do.call(pgpd_q_draws, c(T, X[[c]]))
    lr <- function(X, T) log(lev(X, "mixture", T) / lev(X, "single_sample", T))
    ci <- bind_rows(lapply(unique(q0$curve_type), function(c) bind_rows(lapply(RI, function(T) {
      v <- lev(two, c, T); r <- qt(v); e <- q0$discharge_cfs[q0$curve_type == c & q0$return_period == T]
      tibble(site_no = s, method = m, curve_type = c, return_period = T, est = if (length(e)) e else NA_real_, lo = r[1], hi = r[2], na_share = mean(is.na(v))) }))))
    ra <- if (is.null(paired)) NULL else bind_rows(lapply(RI, function(T) {
      g <- function(c) q0$discharge_cfs[q0$curve_type == c & q0$return_period == T]
      o <- lr(out1, T); p <- lr(paired, T); r <- qt(o); w <- qt(p)
      tibble(site_no = s, method = m, return_period = T, log_ratio = log(g("mixture") / g("single_sample")),
             lo = r[1], hi = r[2], lo_paired = w[1], hi_paired = w[2], boot_median = median(o, na.rm = TRUE), na_share = mean(is.na(o))) }))
    xi <- bind_rows(lapply(names(D), function(c) tibble(site_no = s, method = m, curve_type = c,
      xi_mean = mean(D[[c]][, 4], na.rm = TRUE), xi_var = var(D[[c]][, 4], na.rm = TRUE), n_ok = sum(!is.na(D[[c]][, 4])))))
    list(ci = ci, ra = ra, xi = xi) })
  list(ci = bind_rows(lapply(out, `[[`, "ci")), ra = bind_rows(lapply(out, `[[`, "ra")), xi = bind_rows(lapply(out, `[[`, "xi")))
}
t0 <- Sys.time(); r <- mclapply(files, function(f) tryCatch(one(f), error = function(e) paste(basename(f), conditionMessage(e))), mc.cores = CORES, mc.preschedule = FALSE)
bad <- !vapply(r, is.list, TRUE); if (any(bad)) print(head(unlist(r[bad])))
stopifnot(!any(bad))
stopifnot(mean(is.na(bind_rows(lapply(r, `[[`, "ci"))$lo)) < .25)   # catches a broken inner layer
nm <- c(ci = "ffa_ci_pgpd.rds", ra = "ffa_ratio_ci.rds", xi = "ffa_xi_boot.rds")
for (k in names(nm)) saveRDS(bind_rows(lapply(r, `[[`, k)), file.path(OUT, nm[[k]]))
cat(sprintf("%d sites, %.1f min\n", length(files), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
