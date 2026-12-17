#!/usr/bin/env Rscript
# WS6: which is closer to the truth, the flood-type mixture or the single sample?
# Design, scenarios and decision rule: _planning/mixture_accuracy_simulation.md
# Env: WS6_REPS (500), WS6_CORES, WS6_OUT (_data/ws6).
suppressMessages(library(parallel)); source("functions.R")
REPS <- env_value("WS6_REPS", 500); CORES <- env_value("WS6_CORES", max(1, detectCores() - 2)); OUT <- env_value("WS6_OUT", "_data/ws6")
N <- 31; U0 <- 1; S_RAIN <- 1; XI_RAIN <- .30; T_RP <- c(100, 500); ABOVE <- c(A = 5 / 6, B = .279)
# Label errors: combined method vs the expert benchmark (107 peaks). Rows = expert type,
# columns = our label; order rain, snow, mixed. With two types the mixed column is dropped.
CONF <- rbind(c(21, 1, 1), c(5, 46, 11), c(7, 6, 9))
rgpd0 <- function(n, s, xi) if (abs(xi) < 1e-10) rexp(n, 1 / s) else s / xi * (runif(n)^(-xi) - 1)
simulate <- function(case, n, s, xi) {                      # WS5 cases, any scale
  if (n == 0) return(numeric(0))
  if (case == "A") { nb <- round(n / 6); return(c(runif(nb, .5, U0), U0 + rgpd0(n - nb, s, xi))) }
  s0 <- s - xi * U0; stopifnot(s0 > 0); na <- round(.279 * n); nb <- n - na; b <- numeric(0)
  while (length(b) < nb) { z <- rgpd0(4 * nb + 20, s0, xi); b <- c(b, z[z <= U0 & z > rbeta(length(z), 1, 2)]) }
  c(b[seq_len(nb)], U0 + rgpd0(na, s, xi))
}
pars <- function(g) {                                       # share, shape, scale by type
  mr <- S_RAIN / (1 - XI_RAIN); ms <- mr / g$scale; mm <- if (g$scale == 1) ms else 1.4 * ms
  xi <- c(rain = XI_RAIN, snow = g$xi_snow, mixed = (XI_RAIN + g$xi_snow) / 2); m <- c(mr, ms, mm)
  sh <- if (g$K == 2) c(.70, .30) else c(.50, .30, .20); k <- seq_len(g$K)
  data.frame(share = sh, xi = xi[k], sigma = (m * (1 - xi))[k])
}
mix <- function(v, lab, K, fl) {                            # types < 20 peaks left out, as in Script 7
  f <- lapply(seq_len(K), function(k) { x <- v[lab == k]; if (length(x) < 20) NULL else fit_resample(x, fl) })
  f <- Filter(Negate(is.null), f); if (length(f) < 2 || anyNA(unlist(f))) return(c(NA, NA))
  P <- lapply(f, function(z) list(u = z[["u"]], lambda = z[["n_exc"]] / N, sigma = z[["sigma"]], xi = z[["xi"]]))
  vapply(T_RP, function(T) pgpd_mix_q_draws(T, P), 0)
}
cells <- expand.grid(xi_snow = c(.30, .15, 0, -.20), scale = c(.45, .70, 1, 1.75), n = c(140, 250, 410), K = 2:3, case = c("A", "B"), stringsAsFactors = FALSE)
cells$cell <- seq_len(nrow(cells))
one <- function(i) {
  g <- cells[i, ]; p <- pars(g); nk <- rpois(g$K, g$n * p$share)
  v <- unlist(lapply(seq_len(g$K), function(k) simulate(g$case, nk[k], p$sigma[k], p$xi[k]))); lab <- rep(seq_len(g$K), nk); fl <- min(v) * .99
  lab_e <- integer(length(lab)); for (k in seq_len(g$K)) { j <- which(lab == k); lab_e[j] <- sample.int(g$K, length(j), TRUE, prob = CONF[k, seq_len(g$K)]) }
  s <- fit_resample(v, fl); if (anyNA(s)) return(NULL)
  truth <- vapply(T_RP, function(T) pgpd_mix_q_draws(T, lapply(seq_len(g$K), function(k) list(u = U0, lambda = ABOVE[[g$case]] * g$n * p$share[k] / N, sigma = p$sigma[k], xi = p$xi[k]))), 0)
  single <- vapply(T_RP, function(T) pgpd_q_draws(T, s[["u"]], s[["n_exc"]] / N, s[["sigma"]], s[["xi"]]), 0)
  data.frame(g, T = T_RP, truth, single, mix = mix(v, lab, g$K, fl), mix_err = mix(v, lab_e, g$K, fl), mix_shuf = mix(v, sample(lab), g$K, fl), row.names = NULL)
}
RNGkind("L'Ecuyer-CMRG"); set.seed(20261219); t0 <- Sys.time(); job <- rep(cells$cell, REPS)
r <- mclapply(job, function(i) tryCatch(one(i), error = function(e) conditionMessage(e)), mc.cores = CORES)
bad <- vapply(r, is.character, TRUE); if (any(bad)) print(table(unlist(r[bad])))
cat(sprintf("%d jobs, %d errors, %d without a single fit, %.1f min\n", length(job), sum(bad), sum(vapply(r, is.null, TRUE)), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
d <- do.call(rbind, r[!bad]); cat(sprintf("share of rows without an estimate: mix %.3f, mix_err %.3f\n", mean(is.na(d$mix)), mean(is.na(d$mix_err))))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE); saveRDS(d, file.path(OUT, "ws6_accuracy.rds"))
