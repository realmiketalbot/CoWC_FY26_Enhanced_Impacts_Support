#!/usr/bin/env Rscript
# Known-answer tests for the EQD helpers in functions.R
# (gpd_fit_excess, gpd_q, select_threshold_eqd).
# Run from the repo root: Rscript _scripts/checks/test_eqd.R
#
# Validation against the authors' reference code (Murphy, Tawn & Varty 2025;
# github.com/conor-murphy4/automated_threshold_selection, Cases 1-4, 10
# series each) was run outside the repo because that code carries no
# license. With estimator = "mle" and the same seed, the selected threshold
# matched in 40/40 series; in the series inspected in full, the EQD curves
# agreed to ~1e-5 at every candidate threshold.

source("functions.R")
ok <- function(cond, msg) { cat(if (isTRUE(cond)) "PASS" else "FAIL", "-", msg, "\n"); if (!isTRUE(cond)) quit(status = 1) }
rgpd0 <- function(n, s, xi) s / xi * ((1 - runif(n))^(-xi) - 1)

# Closed-form L-moment fit equals lmomco's pargpa(lmoms(y), xi = 0)
for (xi in c(0.2, -0.2)) {
  set.seed(1); y <- rgpd0(200, 50, xi)
  p <- lmomco::pargpa(lmomco::lmoms(y), xi = 0)$para
  g <- gpd_fit_excess(y, "lmom")
  ok(isTRUE(all.equal(g, unname(c(p["alpha"], -p["kappa"])), tolerance = 1e-10)),
     sprintf("closed-form L-moment fit equals lmomco (xi = %+.1f)", xi))
}

# MLE recovers parameters on a large sample, including xi < 0 where the
# L-moment start can be infeasible (upper endpoint below max(y))
for (xi in c(0.2, -0.3)) {
  set.seed(2); y <- rgpd0(20000, 50, xi)
  g <- gpd_fit_excess(y, "mle")
  ok(abs(g[1] - 50) < 2 && abs(g[2] - xi) < 0.03,
     sprintf("MLE recovers sigma = 50, xi = %+.1f (got %.1f, %+.3f)", xi, g[1], g[2]))
}
set.seed(3); y <- rgpd0(100, 1, -0.4)
g_m <- gpd_fit_excess(y, "mle")
ok(g_m[1] / -g_m[2] >= max(y), "MLE fit is feasible (upper endpoint >= max(y)) for xi < 0")

# Quantile function: closed form and exponential limit
ok(isTRUE(all.equal(gpd_q(0.9, 2, 0.1), 2 / 0.1 * (0.1^(-0.1) - 1))), "gpd_q closed form")
ok(isTRUE(all.equal(gpd_q(0.9, 2, 0), -2 * log(0.1))), "gpd_q exponential limit at xi = 0")

# EQD picks a threshold near the true one: below u0 = 1 the data are a
# non-GPD body, above it a GPD tail
set.seed(4)
x <- c(runif(700, 0, 1), 1 + rgpd0(300, 0.5, 0.1))
sel <- select_threshold_eqd(x, B = 50, m = 200)
ok(!is.null(sel) && sel$u > 0.6 && sel$u < 1.3,
   sprintf("EQD selects u near the true 1.0 (got %.2f, k = %d)", sel$u, sel$k))
ok(all(is.na(sel$d[sel$n_exc < 20])), "candidates with < min_count excesses are skipped")
ok(is.null(select_threshold_eqd(runif(15), B = 10, m = 50)), "returns NULL when no candidate has min_count excesses")
