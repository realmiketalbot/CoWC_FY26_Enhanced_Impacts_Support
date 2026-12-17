#!/usr/bin/env Rscript
# WS5c: false differences between mixture and single-sample return levels.
# Design and decision rule: _planning/bootstrap_ci.md
# One population (WS5 cases A, B) is split at random into two types, so the true
# mixture / single ratio is 1. Env: WS5C_REPS (150), WS5C_B2 (200), WS5C_B1 (50).
suppressMessages(library(parallel)); source("functions.R")
REPS <- env_value("WS5C_REPS", 150); B2 <- env_value("WS5C_B2", 200); B1 <- env_value("WS5C_B1", 50)
CORES <- max(1, detectCores() - 2); OUT <- env_value("WS5C_OUT", "_data/ws5"); N <- 31L; T_RP <- c(100, 500)
src <- parse("_scripts/ws5b_bootstrap_coverage.R")       # reuse the simulators and helpers only
for (e in src) if (is.call(e) && identical(e[[1]], as.name("<-")) && as.character(e[[2]])[1] %in%
                   c("U0", "SIGMA", "rgpd0", "simulate", "refit", "stack", "asvec")) eval(e)
U0 <- 1; SIGMA <- 0.5

refit_years <- function(by, yrs, F, b) {                 # paired inner layer for one curve
  u <- F[[b, "u"]]; if (is.na(u)) return(matrix(NA_real_, B1, 4, dimnames = list(NULL, colnames(F))))
  ex <- lapply(by, function(v) v[v > u] - u)
  t(apply(yrs, 2, function(i) { y <- sort(unlist(ex[i], use.names = FALSE)); n <- length(y)
    if (n < 5) return(c(u = u, n_exc = NA, sigma = NA, xi = NA)); f <- gpd_fit_cols(matrix(y)); c(u = u, n_exc = n, sigma = f$sigma, xi = f$xi) }))
}
cells <- expand.grid(case = c("A", "B"), n = c(100, 200), small = c(.5, .25), xi = c(.10, .35), stringsAsFactors = FALSE)
one_rep <- function(j) {
  g <- cells[j, ]
  repeat { x <- simulate(g$case, rpois(1, g$n), g$xi); ty <- runif(length(x)) < g$small; if (sum(ty) >= 20 && sum(!ty) >= 20) break }
  y <- sample.int(N, length(x), TRUE); fl <- min(x) * .99
  by <- lapply(list(ss = rep(TRUE, length(x)), a = ty, b = !ty), function(k) split(x[k], factor(y[k], seq_len(N))))
  est <- lapply(by, function(z) t(fit_resample(unlist(z), fl))); if (anyNA(unlist(est))) return(NULL)
  idx <- matrix(sample.int(N, N * B2, TRUE), N)
  outer <- lapply(by, function(z) t(apply(idx, 2, function(i) fit_resample(unlist(z[i], use.names = FALSE), fl))))
  ok <- which(!is.na(rowSums(do.call(cbind, outer))))
  indep <- lapply(outer, function(F) stack(lapply(ok, function(b) refit(F[b, ]))))
  inner <- lapply(ok, function(b) matrix(idx[sample.int(N, N * B1, TRUE), b], N))   # same years for all curves
  paired <- lapply(names(by), function(k) asvec(do.call(rbind, Map(function(b, yr) refit_years(by[[k]], yr, outer[[k]], b), ok, inner))))
  names(paired) <- names(by)
  P <- list(outer = lapply(outer, asvec), indep = indep, paired = paired); P0 <- lapply(est, asvec)
  lr <- function(P, T) log(pgpd_mix_q_draws(T, P[c("a", "b")]) / do.call(pgpd_q_draws, c(T, P$ss)))
  cbind(g, do.call(rbind, lapply(T_RP, function(T) do.call(rbind, lapply(names(P), function(m) {
    r <- quantile(lr(P[[m]], T), c(.025, .975), na.rm = TRUE, names = FALSE)
    data.frame(method = m, T = T, est = lr(P0, T), lo = r[1], hi = r[2]) })))), row.names = NULL)
}
RNGkind("L'Ecuyer-CMRG"); set.seed(20261218); t0 <- Sys.time(); job <- rep(seq_len(nrow(cells)), REPS)
res <- mclapply(job, function(i) tryCatch(one_rep(i), error = function(e) conditionMessage(e)), mc.cores = CORES, mc.preschedule = FALSE)
bad <- vapply(res, is.character, TRUE); if (any(bad)) print(table(unlist(res[bad])))
cat(sprintf("%d jobs, %d failed or NULL, %.1f min\n", length(job), sum(bad | vapply(res, is.null, TRUE)), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
res <- do.call(rbind, res[!bad]); res$mix_higher <- res$lo > 0; res$mix_lower <- res$hi < 0; res$false_diff <- res$mix_higher | res$mix_lower; res$width <- res$hi - res$lo
saveRDS(res, file.path(OUT, "ws5c_ratio.rds"))
cat("\nOverall\n"); print(format(aggregate(cbind(false_diff, mix_higher, mix_lower, width, est) ~ method + T, res, mean), digits = 3), row.names = FALSE)
cat("\nBy shape and size\n"); print(format(aggregate(cbind(false_diff, width, est) ~ method + T + xi + n, res, mean), digits = 2), row.names = FALSE)
