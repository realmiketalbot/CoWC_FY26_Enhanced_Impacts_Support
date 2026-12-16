#!/usr/bin/env Rscript
# WS5: EQD threshold selection at this network's sample sizes.
# Design and results: _planning/ws5_eqd_simulation.md
#
# Questions: (1) does EQD beat the interim rule (top max(20, N) peaks) on
# 100- and 500-yr return-level error at pool sizes n = 40-320? (2) L-moment
# vs MLE inside EQD, and for the final fit?
#
# Data-generating cases follow Murphy, Tawn & Varty (2025, Sec. 6), scaled to
# our pool sizes. True GPD threshold u0 = 1, tail GPD(sigma = 0.5, xi).
#   A (their Cases 1-3): 1/6 of the sample is a U(0.5, 1) body below u0.
#   B (their Case 4): GPD from 0 with values below u0 kept only above a
#     Beta(1, 2) censoring level, 27.9% of the sample above u0; there is no
#     sharp break at u0.
# Shapes xi = -0.15, 0.10, 0.35: about the quartiles of the shapes fitted in
# Script 7 (25%, 50%, 75% = -0.14, 0.09, 0.35). Record length N = 35 years.
#
# Return level at annual return period T (as in pgpd_quantile):
#   x_T = u + G^{-1}(1 - (-log(1 - 1/T)) / lambda),  lambda = exceedances of u / N.
# Truth uses u0 and the expected tail count; estimates use the selected u.
# Error is log(x_hat / x_T).
#
# Env: WS5_REPS (default 200), WS5_CORES (default all - 2), WS5_OUT_DIR (_data/ws5).
# Run from the repo root: Rscript --vanilla _scripts/ws5_eqd_simulation.R

suppressMessages(library(parallel))
source("functions.R")

REPS    <- env_value("WS5_REPS", 200)
CORES   <- env_value("WS5_CORES", max(1, detectCores() - 2))
OUT_DIR <- env_value("WS5_OUT_DIR", "_data/ws5")
N_YEARS <- 35
T_RP    <- c(100, 500)
U0 <- 1; SIGMA <- 0.5

rgpd0 <- function(n, s, xi) if (abs(xi) < 1e-10) rexp(n, 1 / s) else s / xi * ((1 - runif(n))^(-xi) - 1)

simulate <- function(case, n, xi) {
  if (case == "A") {
    n_body <- round(n / 6)
    return(c(runif(n_body, 0.5, U0), U0 + rgpd0(n - n_body, SIGMA, xi)))
  }
  # Case B: reparameterize so the tail above u0 is GPD(SIGMA, xi):
  # a GPD(s0, xi) from 0 has scale s0 + xi * u0 above u0.
  s0 <- SIGMA - xi * U0
  n_above <- round(0.279 * n); n_below <- n - n_above
  above <- U0 + rgpd0(n_above, SIGMA, xi)
  below <- numeric(0)
  while (length(below) < n_below) {
    z <- rgpd0(4 * n_below, s0, xi)
    keep <- z <= U0 & z > rbeta(length(z), 1, 2)
    below <- c(below, z[keep])
  }
  c(below[seq_len(n_below)], above)
}

tail_share <- function(case) if (case == "A") 5 / 6 else 0.279

return_level <- function(T, u, lambda, sigma, xi) {
  p_exc <- -log(1 - 1 / T) / lambda
  ifelse(p_exc > 0 & p_exc <= 1, u + vapply(1 - p_exc, gpd_q, numeric(1), sigma = sigma, xi = xi), NA_real_)
}

one_series <- function(case, n, xi) {
  x <- simulate(case, n, xi)
  truth <- return_level(T_RP, U0, tail_share(case) * n / N_YEARS, SIGMA, xi)
  out <- list()
  add <- function(method, sel, fit_est) {
    if (is.null(sel)) { out[[method]] <<- data.frame(method, u = NA, k = NA, T = T_RP, x_hat = NA, truth); return() }
    par <- gpd_fit_excess(x[x > sel$u] - sel$u, fit_est)
    x_hat <- if (anyNA(par) || par[1] <= 0) rep(NA_real_, length(T_RP)) else
      return_level(T_RP, sel$u, sel$k / N_YEARS, par[1], par[2])
    out[[method]] <<- data.frame(method, u = sel$u, k = sel$k, T = T_RP, x_hat, truth)
  }
  add("interim_lmom", select_threshold_rate(x, N_YEARS, floor_u = min(x)), "lmom")
  sel_l <- select_threshold_eqd(x, estimator = "lmom")
  add("eqd_lmom", sel_l, "lmom")
  sel_m <- select_threshold_eqd(x, estimator = "mle")
  add("eqd_mle", sel_m, "mle")
  add("eqd_mle_fit_lmom", sel_m, "lmom")
  do.call(rbind, out)
}

grid <- expand.grid(case = c("A", "B"), n = c(40, 80, 160, 320), xi = c(-0.15, 0.10, 0.35),
                    rep = seq_len(REPS), stringsAsFactors = FALSE)
cat(sprintf("WS5: %d series on %d cores\n", nrow(grid), CORES))
RNGkind("L'Ecuyer-CMRG"); set.seed(20261216)
t0 <- Sys.time()
res <- mclapply(seq_len(nrow(grid)), function(i) {
  g <- grid[i, ]
  r <- tryCatch(one_series(g$case, g$n, g$xi), error = function(e) NULL)
  if (is.null(r)) return(NULL)
  cbind(g[rep(1, nrow(r)), c("case", "n", "xi", "rep")], r)
}, mc.cores = CORES, mc.preschedule = FALSE)
res <- do.call(rbind, res); rownames(res) <- NULL
cat(sprintf("Done in %.1f min; %d of %d series returned\n",
            as.numeric(difftime(Sys.time(), t0, units = "mins")),
            nrow(unique(res[, c("case", "n", "xi", "rep")])), nrow(grid)))

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
saveRDS(res, file.path(OUT_DIR, "ws5_results.rds"))

res$err <- log(res$x_hat / res$truth)
summ <- do.call(rbind, lapply(split(res, list(res$case, res$n, res$xi, res$method, res$T), drop = TRUE), function(d)
  data.frame(case = d$case[1], n = d$n[1], xi = d$xi[1], method = d$method[1], T = d$T[1],
             fail = mean(is.na(d$err)), med_k = median(d$k, na.rm = TRUE),
             bias = mean(d$err, na.rm = TRUE), rmse = sqrt(mean(d$err^2, na.rm = TRUE)),
             mae = median(abs(d$err), na.rm = TRUE))))
summ <- summ[order(summ$case, summ$xi, summ$n, summ$T, summ$method), ]
saveRDS(summ, file.path(OUT_DIR, "ws5_summary.rds"))
print(format(summ, digits = 3), row.names = FALSE)
