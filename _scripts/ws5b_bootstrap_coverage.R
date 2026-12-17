#!/usr/bin/env Rscript
# WS5b: coverage of bootstrap confidence intervals for return levels.
# Design and decision rule: _planning/bootstrap_ci.md
#
# Methods (percentile intervals unless noted):
#   fixed      threshold held fixed; parametric bootstrap (Murphy et al. Alg. 1)
#   one_layer  resample years, redo EQD, refit
#   one_basic  one_layer draws, reflected about the estimate on the log scale
#   one_bc     one_layer draws, bias-corrected percentiles (Efron)
#   two_layer  one_layer plus a parametric refit from each resample (Alg. 2)
# Series: WS5 cases A and B (see ws5_eqd_simulation.R), N = 31 years, Poisson pool
# sizes, peaks assigned to years at random. Mixtures: two independent types.
#
# Env: WS5B_REPS (250), WS5B_B2 (200), WS5B_B1 (200), WS5B_CORES, WS5B_OUT.
# Run from the repo root: Rscript --vanilla _scripts/ws5b_bootstrap_coverage.R
suppressMessages(library(parallel)); source("functions.R")
REPS <- env_value("WS5B_REPS", 250); B2 <- env_value("WS5B_B2", 200); B1 <- env_value("WS5B_B1", 200)
CORES <- env_value("WS5B_CORES", max(1, detectCores() - 2)); OUT <- env_value("WS5B_OUT", "_data/ws5")
N <- 31L; T_RP <- c(100, 500); U0 <- 1; SIGMA <- 0.5; LEVELS <- c(.80, .90, .95)

rgpd0 <- function(n, s, xi) if (abs(xi) < 1e-10) rexp(n, 1 / s) else s / xi * ((1 - runif(n))^(-xi) - 1)
simulate <- function(case, n, xi) {            # as in ws5_eqd_simulation.R
  if (case == "A") { nb <- round(n / 6); return(c(runif(nb, 0.5, U0), U0 + rgpd0(n - nb, SIGMA, xi))) }
  s0 <- SIGMA - xi * U0; na <- round(0.279 * n); nb <- n - na; below <- numeric(0)
  while (length(below) < nb) { z <- rgpd0(4 * nb, s0, xi); below <- c(below, z[z <= U0 & z > rbeta(length(z), 1, 2)]) }
  c(below[seq_len(nb)], U0 + rgpd0(na, SIGMA, xi))
}
share <- c(A = 5 / 6, B = 0.279)

# Parametric refits from a fit f (u, n_exc, sigma, xi): list of vectors, length B1
refit <- function(f) {
  n <- f[["n_exc"]]; e <- matrix(rgpd0(n * B1, f[["sigma"]], f[["xi"]]), n)
  e <- matrix(e[order(col(e), e, method = "radix")], n); g <- gpd_fit_cols(e)
  list(u = rep(f[["u"]], B1), lambda = rep(n / N, B1), sigma = g$sigma, xi = g$xi)
}
stack <- function(L) lapply(setNames(names(L[[1]]), names(L[[1]])), function(k) unlist(lapply(L, `[[`, k)))
asvec <- function(F) list(u = F[, "u"], lambda = F[, "n_exc"] / N, sigma = F[, "sigma"], xi = F[, "xi"])

# x: list of types; each a list(v = peaks, y = year index). Returns draws per method.
intervals <- function(x) {
  K <- length(x); est <- lapply(x, function(d) fit_resample(d$v, min(d$v) * .99))
  if (anyNA(unlist(est))) return(NULL)
  idx <- matrix(sample.int(N, N * B2, TRUE), N)
  one <- lapply(x, function(d) {
    by <- split(d$v, factor(d$y, seq_len(N)))
    t(apply(idx, 2, function(i) fit_resample(unlist(by[i], use.names = FALSE), min(d$v) * .99))) })
  two <- lapply(one, function(F) stack(lapply(which(!is.na(F[, "xi"])), function(b) refit(F[b, ]))))
  if (K > 1) { m <- min(vapply(two, function(z) length(z$u), 1)); two <- lapply(two, function(z) lapply(z, `[`, seq_len(m))) }
  par <- list(fixed = lapply(est, refit), one_layer = lapply(one, asvec), two_layer = two)
  lev <- function(T, P) if (K == 1) do.call(pgpd_q_draws, c(T, P[[1]])) else pgpd_mix_q_draws(T, P)
  pe <- lapply(est, function(f) list(u = f[["u"]], lambda = f[["n_exc"]] / N, sigma = f[["sigma"]], xi = f[["xi"]]))
  do.call(rbind, lapply(T_RP, function(T) {
    Q <- lapply(par, function(P) lev(T, P)); q0 <- lev(T, pe)
    ci <- function(m, l) {
      a <- c((1 - l) / 2, (1 + l) / 2); q1 <- Q$one_layer
      if (m == "one_basic") return(rev(q0^2 / quantile(q1, a, na.rm = TRUE, names = FALSE)))
      if (m == "one_bc") { z <- qnorm(min(max(mean(q1 < q0, na.rm = TRUE), 1 / B2), 1 - 1 / B2)); return(quantile(q1, pnorm(2 * z + qnorm(a)), na.rm = TRUE, names = FALSE)) }
      quantile(Q[[m]], a, na.rm = TRUE, names = FALSE)
    }
    do.call(rbind, lapply(c("fixed", "one_layer", "one_basic", "one_bc", "two_layer"), function(m) do.call(rbind, lapply(LEVELS, function(l) {
      r <- ci(m, l); data.frame(method = m, T = T, level = l, lo = r[1], hi = r[2], est = q0,
                                na = mean(is.na(Q[[if (m %in% names(Q)) m else "one_layer"]]))) }))))
  }))
}

cells <- rbind(
  transform(expand.grid(case = c("A", "B"), n1 = c(40, 80, 160), xi1 = c(-.15, .10, .35), stringsAsFactors = FALSE), n2 = NA, xi2 = NA),
  transform(expand.grid(case = c("A", "B"), n1 = c(40, 120), stringsAsFactors = FALSE), xi1 = 0, n2 = 40, xi2 = .30)[, c("case", "n1", "xi1", "n2", "xi2")])
cells$cell <- seq_len(nrow(cells))
one_rep <- function(i) {
  g <- cells[i, ]; K <- if (is.na(g$n2)) 1 else 2; n <- c(g$n1, g$n2)[1:K]; xi <- c(g$xi1, g$xi2)[1:K]
  x <- lapply(1:K, function(k) { repeat { m <- rpois(1, n[k]); if (m >= 20) break }
    v <- simulate(g$case, m, xi[k]); list(v = v, y = sample.int(N, length(v), TRUE)) })
  tr <- lapply(1:K, function(k) list(u = U0, lambda = share[[g$case]] * n[k] / N, sigma = SIGMA, xi = xi[k]))
  r <- intervals(x); if (is.null(r)) return(NULL)
  r$truth <- vapply(r$T, function(T) if (K == 1) do.call(pgpd_q_draws, c(T, tr[[1]])) else pgpd_mix_q_draws(T, tr), 0)
  cbind(g, r, row.names = NULL)
}
RNGkind("L'Ecuyer-CMRG"); set.seed(20261217); t0 <- Sys.time()
job <- rep(cells$cell, REPS)
res <- mclapply(job, function(i) tryCatch(one_rep(i), error = function(e) conditionMessage(e)), mc.cores = CORES, mc.preschedule = FALSE)
bad <- vapply(res, is.character, TRUE); if (any(bad)) print(table(unlist(res[bad])))
cat(sprintf("%d jobs, %d failed or NULL, %.1f min\n", length(job), sum(bad | vapply(res, is.null, TRUE)), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
res <- do.call(rbind, res[!bad]); res$hit <- res$truth >= res$lo & res$truth <= res$hi; res$below <- res$truth < res$lo; res$above <- res$truth > res$hi
res$lw <- log(res$hi / pmax(res$lo, 1e-9))
saveRDS(res, file.path(OUT, "ws5b_coverage.rds"))
a <- aggregate(cbind(hit, below, above, lw) ~ method + T + level, res, mean); cat("\nOverall\n"); print(format(a, digits = 3), row.names = FALSE)
b <- aggregate(hit ~ cell + case + n1 + xi1 + method + T, res[res$level == .95, ], mean); b$id <- paste(b$method, b$T)
w <- reshape(b[, c("cell", "case", "n1", "xi1", "id", "hit")], idvar = c("cell", "case", "n1", "xi1"), timevar = "id", direction = "wide")
names(w) <- sub("hit.", "", names(w)); cat("\n95% coverage by cell (cells 19+ are mixtures)\n"); print(format(w[order(w$cell), ], digits = 2), row.names = FALSE)
