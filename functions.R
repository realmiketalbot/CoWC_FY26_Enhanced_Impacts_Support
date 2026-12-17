## lmomco is called via `::` throughout (rather than library(lmomco) at the
## top) so that scripts sourcing this file only for the shared utility
## helpers below are not forced to have lmomco installed.

## ── Poisson–GPD helpers (Proposal Eq. 1.3–1.5 and App. A.1; Beguería 2005) ──
##
## For flood type i with fitting threshold u_i:
##   H_i(y)   GPD CDF of excesses y = x - u_i, fit by L-moments with the
##            lower bound FIXED at 0: lmomco::pargpa(lmoms(y), xi = 0).
##   lambda_i exceedances of u_i per qualifying water year (Script 2b).
##   F_i(x) = exp(-lambda_i * (1 - H_i(x - u_i)))   annual-maximum CDF, x >= u_i
##   T(x)   = 1 / (1 - F(x))                        ANNUAL return period
## Mixture (Eq. 1.5): F_mix(x) = prod_i F_i(x). Below u_i, F_i is floored at
## exp(-lambda_i) (decision D4). Quantiles are reported only where valid:
## per type for x >= u_i, mixture for x >= max_i u_i; otherwise NA.
##
## lmomco convention: pargpa() returns para = c(xi = location, alpha = scale,
## kappa), with kappa = -shape in the Coles (2001) convention the proposal
## uses. CDF and quantile evaluation goes through lmomco's cdfgpa()/quagpa()
## so the sign convention is handled in one place.
##
## The initial-results fit_gpd() called pargpa() WITHOUT xi = 0, so lmomco
## estimated a location from the excesses that the code then discarded
## (plan §2). These helpers replace fit_gpd(), the LP3 helpers and the
## family dispatch; the old code is at tag initial-results-prelim-proposal.

## Interim fitting threshold (plan D-A, stand-in for EQD).
## Rate-based: keep the k largest peaks, k = min(n, max(min_count,
## round(rate * n_years))), the closest analogue to the Yu et al. (2022)
## top-n sample. u is placed midway between the k-th largest peak and the
## next lower DISTINCT peak value (or floor_u, the site's candidate
## threshold, when no lower peak exists). Peaks tied with the k-th value are
## therefore all included, so the returned k (the number of peaks above u)
## can exceed the target slightly when there are ties.
## Returns NULL when fewer than min_count peaks are available.
select_threshold_rate <- function(x, n_years, floor_u, min_count = 20L, rate = 1) {
  x <- sort(x[is.finite(x)], decreasing = TRUE)
  n <- length(x)
  k <- min(n, max(min_count, round(rate * n_years)))
  if (k < min_count) return(NULL)
  lower <- x[x < x[k]]
  next_lower <- if (length(lower) > 0) lower[1] else min(floor_u, x[k])
  u <- (x[k] + next_lower) / 2
  list(u = u, k = sum(x > u), rule = sprintf("rate_%g_per_yr", rate))
}

## ── EQD threshold selection (Murphy, Tawn & Varty 2025, Technometrics) ─────
##
## For each candidate u: draw B bootstrap resamples of the excesses x - u,
## fit a GPD (lower bound 0) to each, and take the mean absolute difference
## between model and sample quantiles at p_j = j / (m + 1), j = 1..m (sample
## quantiles by linear interpolation, R type 7). The EQD d_E(u) is the mean
## over the B resamples. The selected u minimizes d_E(u). Defaults follow
## the paper: B = 100, m = 500, candidates at the 0-95% sample quantiles in
## 5% steps. Candidates with fewer than min_count excesses are skipped.
##
## estimator = "lmom" (the proposal's choice; validated by the WS5 simulation
## study) or "mle" (the paper's choice). Bootstrap resamples are drawn in the
## same order as the authors' reference code, so with estimator = "mle" and
## the same seed the two implementations see identical resamples.
## Implemented from the paper; the reference code
## (github.com/conor-murphy4/automated_threshold_selection) carries no
## license and is used only for validation.

## GPD (lower bound 0) fitted to excesses y. Returns c(sigma, xi) in the
## Coles (2001) convention, or c(NA, NA) when the fit is invalid.
## "lmom": closed form for a known lower bound (Hosking & Wallis 1987):
##   xi = 2 - l1 / l2,  sigma = l1 * (l1 / l2 - 1); identical to
##   lmomco::pargpa(lmoms(y), xi = 0) (checked in test_eqd.R), but fast.
## "mle": Nelder-Mead on the GPD log-likelihood from two starts, keeping the
##   better: the L-moment estimate (with sigma raised, if needed, so the
##   upper endpoint lies above max(y); otherwise the start sits in the flat
##   penalty region and Nelder-Mead never moves) and the reference code's
##   start c(mean(y), 0.1).
gpd_fit_excess <- function(y, estimator = c("lmom", "mle")) {
  estimator <- match.arg(estimator)
  n <- length(y)
  if (n < 3) return(c(NA_real_, NA_real_))
  ys <- sort(y)
  b0 <- mean(ys)
  b1 <- sum((seq_len(n) - 1) / (n - 1) * ys) / n
  l1 <- b0; l2 <- 2 * b1 - b0
  start <- if (l2 > 0 && l1 / l2 > 1) c(l1 * (l1 / l2 - 1), 2 - l1 / l2) else c(NA_real_, NA_real_)
  if (estimator == "lmom") return(start)
  nll <- function(par) {
    s <- par[1]; xi <- par[2]
    if (s <= 0) return(1e10)
    if (abs(xi) < 1e-8) return(n * log(s) + sum(y) / s)
    z <- 1 + xi * y / s
    if (any(z <= 0)) return(1e10)
    n * log(s) + (1 + 1 / xi) * sum(log(z))
  }
  starts <- list(c(mean(y), 0.1))
  if (!anyNA(start)) {
    if (start[2] < 0) start[1] <- max(start[1], -start[2] * max(y) * 1.01)
    starts <- c(list(start), starts)
  }
  fits <- lapply(starts, function(s) tryCatch(optim(s, nll), error = function(e) NULL))
  fits <- Filter(function(f) !is.null(f) && f$convergence == 0 && f$value < 1e9, fits)
  if (length(fits) == 0) return(c(NA_real_, NA_real_))
  fits[[which.min(vapply(fits, `[[`, numeric(1), "value"))]]$par
}

## GPD quantile function (lower bound 0), Coles convention.
gpd_q <- function(p, sigma, xi) {
  if (abs(xi) < 1e-10) -sigma * log(1 - p) else sigma / xi * ((1 - p)^(-xi) - 1)
}

## EQD selection over candidate thresholds for the sample x.
## Returns list(u, k = number of excesses at u, rule, candidates, n_exc, d),
## or NULL when no candidate has min_count excesses.
select_threshold_eqd <- function(x, candidates = NULL, probs = seq(0, 0.95, by = 0.05),
                                 B = 100L, m = 500L, estimator = c("lmom", "mle"),
                                 min_count = 20L) {
  estimator <- match.arg(estimator)
  x <- x[is.finite(x)]
  if (is.null(candidates)) candidates <- unname(quantile(x, probs))
  p <- seq_len(m) / (m + 1)
  n_exc <- vapply(candidates, function(u) sum(x > u), integer(1))
  d <- rep(NA_real_, length(candidates))
  for (i in seq_along(candidates)) {
    if (n_exc[i] < min_count) next
    excess <- x[x > candidates[i]] - candidates[i]
    dist <- numeric(B)
    for (j in seq_len(B)) {
      X <- sample(excess, n_exc[i], replace = TRUE)
      par <- gpd_fit_excess(X, estimator)
      dist[j] <- if (anyNA(par) || par[1] <= 0) NA_real_ else
        mean(abs(quantile(X, probs = p, names = FALSE) - gpd_q(p, par[1], par[2])))
    }
    d[i] <- mean(dist, na.rm = TRUE)
  }
  if (all(is.na(d))) return(NULL)
  best <- which.min(d)
  list(u = candidates[best], k = n_exc[best], rule = paste0("eqd_", estimator),
       candidates = candidates, n_exc = n_exc, d = d)
}

## ── Bootstrap confidence intervals (_planning/bootstrap_ci.md) ─────────────
##
## Vectorized L-moment versions of the functions above, for use inside the
## bootstrap. Checked against them in _scripts/checks/test_bootstrap.R.

## GPD L-moment fit to each column of X (columns sorted ascending).
gpd_fit_cols <- function(X) {
  n <- nrow(X); l1 <- colMeans(X)
  l2 <- 2 * colSums(X * ((seq_len(n) - 1) / (n - 1))) / n - l1
  r <- ifelse(l2 > 0 & l1 / l2 > 1, l1 / l2, NA_real_)
  list(sigma = l1 * (r - 1), xi = 2 - r)
}

## EQD selection with L-moments; same resamples and same choice as
## select_threshold_eqd(estimator = "lmom"), several times faster.
select_threshold_eqd_fast <- function(x, candidates, B = 100L, m = 500L, min_count = 20L) {
  p <- seq_len(m) / (m + 1); lp <- log1p(-p)
  d <- rep(NA_real_, length(candidates))
  for (i in seq_along(candidates)) {
    e <- x[x > candidates[i]] - candidates[i]; n <- length(e)
    if (n < min_count || n < 3L) next
    X <- sample(e, n * B, replace = TRUE)
    X <- matrix(X[order(rep(seq_len(B), each = n), X, method = "radix")], n)
    f <- gpd_fit_cols(X); ok <- which(!is.na(f$sigma) & f$sigma > 0)
    if (length(ok) == 0L) next
    h <- (n - 1) * p; lo <- pmin(floor(h), n - 2); g <- h - lo
    Xo <- X[, ok, drop = FALSE]
    Qs <- (1 - g) * Xo[lo + 1, , drop = FALSE] + g * Xo[lo + 2, , drop = FALSE]
    xi <- ifelse(abs(f$xi[ok]) < 1e-10, 1e-10, f$xi[ok])
    Qm <- sweep(expm1(outer(-lp, xi)), 2, f$sigma[ok] / xi, `*`)
    d[i] <- mean(colMeans(abs(Qs - Qm)))
  }
  if (all(is.na(d))) return(NULL)
  b <- which.min(d)
  list(u = candidates[b], k = sum(x > candidates[b]), d = d)
}

## Return levels for many parameter draws at one T (vectors recycle); NA where
## the level falls below u, as in pgpd_quantile().
pgpd_q_draws <- function(T, u, lambda, sigma, xi) {
  pe <- -log(1 - 1 / T) / lambda
  xi <- ifelse(abs(xi) < 1e-10, 1e-10, xi)
  ifelse(pe <= 1, u + sigma / xi * expm1(-xi * log(pe)), NA_real_)
}

## Mixture return levels for many draws at one T. par: list with one entry per
## type, each a list of vectors u, lambda, sigma, xi. Bisection on the exceedance
## rate sum_i lambda_i (1 - H_i(x)) = -log(1 - 1/T), equivalent to prod F_i.
pgpd_mix_q_draws <- function(T, par, iter = 60L) {
  target <- -log(1 - 1 / T)
  rate <- function(x) Reduce(`+`, lapply(par, function(f) {
    xi <- ifelse(abs(f$xi) < 1e-10, 1e-10, f$xi)
    f$lambda * pmax(1 + xi * pmax(x - f$u, 0) / f$sigma, 0)^(-1 / xi)
  }))
  lb <- do.call(pmax, lapply(par, `[[`, "u"))
  ## Upper bracket: each type alone at rate target / K; the largest of these
  ## has a total rate at or below target.
  K <- length(par)
  ub <- do.call(pmax, lapply(par, function(f) {
    xi <- ifelse(abs(f$xi) < 1e-10, 1e-10, f$xi); pe <- pmin(target / K / f$lambda, 1)
    f$u + f$sigma / xi * expm1(-xi * log(pe)) }))
  bad <- !is.finite(lb) | !is.finite(ub) | rate(lb) <= target
  for (i in seq_len(iter)) {
    mid <- (lb + ub) / 2; up <- rate(mid) > target
    up[is.na(up)] <- FALSE
    lb <- ifelse(up, mid, lb); ub <- ifelse(up, ub, mid)
  }
  q <- (lb + ub) / 2; q[bad | is.na(bad)] <- NA_real_
  q
}

## Threshold and GPD fit for one (re)sample: EQD as in Script 7, but a pool
## under min_count uses all its peaks. Returns c(u, n_exc, sigma, xi) or NAs.
fit_resample <- function(x, floor_u, B = 100L, m = 500L, probs = seq(0, 0.95, 0.05), min_count = 20L) {
  na <- c(u = NA_real_, n_exc = NA_real_, sigma = NA_real_, xi = NA_real_)
  if (length(x) < 5L) return(na)
  cand <- unname(quantile(x, probs))
  if (is.finite(floor_u) && floor_u < min(x)) cand <- c(floor_u, cand)
  sel <- select_threshold_eqd_fast(x, unique(cand), B, m, min(min_count, length(x)))
  if (is.null(sel)) return(na)
  y <- sort(x[x > sel$u] - sel$u); f <- gpd_fit_cols(matrix(y))
  if (is.na(f$sigma)) return(na)
  c(u = sel$u, n_exc = length(y), sigma = f$sigma, xi = f$xi)
}

## ── Benchmark agreement (Hamshaw et al. 2026 manual flood types) ──────────
##
## Matches classified POT peaks to the benchmark's annual-maximum peaks at the
## same site within +/- 1 day (WY >= 1986; the largest POT peak if several
## match). All matched peaks count; Unclassified counts as disagreement.
## Returns n, agreement, Cohen's kappa (over Rainfall/Mixed/Snowmelt/
## Unclassified), and Mixed recall and precision.
benchmark_match <- function(peaks, label_col = "flood_type_raw",
                            bm_file = "_data/benchmark/hamshaw2026_upper_colorado_manual_flood_typing.csv") {
  bm <- utils::read.csv(bm_file, colClasses = c(sta_id = "character"), fileEncoding = "UTF-8-BOM")
  bm <- data.frame(site_no = bm$sta_id, bdate = as.Date(bm$peak_date), bm = bm$flood_type)[bm$water_year >= 1986, ]
  lab <- c(rainfall = "Rainfall", rain_on_snow = "Mixed", snowmelt = "Snowmelt", unclassified = "Unclassified")
  p <- peaks[peaks$site_no %in% bm$site_no, c("site_no", "peak_date", "peak_flow", label_col)]
  m <- merge(bm, p, by = "site_no")
  m <- m[abs(as.numeric(as.Date(m$peak_date) - m$bdate)) <= 1, ]
  m <- m[order(m$site_no, m$bdate, -m$peak_flow), ]
  m <- m[!duplicated(m[, c("site_no", "bdate")]), ]
  data.frame(site_no = m$site_no, bdate = m$bdate,
             ours = unname(lab[as.character(m[[label_col]])]), bm = m$bm)
}

## Agreement statistics for matched label vectors (Unclassified counts as disagreement).
benchmark_stats <- function(ours, bm) {
  lv <- c("Rainfall", "Mixed", "Snowmelt", "Unclassified")
  t <- table(factor(ours, lv), factor(bm, lv))
  po <- sum(diag(t)) / sum(t); pe <- sum(rowSums(t) * colSums(t)) / sum(t)^2
  data.frame(bm_n = length(ours), bm_agree = po, bm_kappa = (po - pe) / (1 - pe),
             bm_mixed_recall = t["Mixed", "Mixed"] / sum(t[, "Mixed"]),
             bm_mixed_precision = if (sum(t["Mixed", ]) > 0) t["Mixed", "Mixed"] / sum(t["Mixed", ]) else NA_real_)
}

benchmark_agreement <- function(peaks, label_col = "flood_type_raw", ...) {
  m <- benchmark_match(peaks, label_col, ...)
  benchmark_stats(m$ours, m$bm)
}

## Fit the Poisson–GPD to the peaks x above u, over n_years qualifying years.
fit_pgpd <- function(x, u, n_years, min_n = 20L) {
  y <- x[is.finite(x) & x > u] - u
  if (length(y) < min_n || !is.finite(n_years) || n_years <= 0) return(NULL)
  pars <- tryCatch(lmomco::pargpa(lmomco::lmoms(y), xi = 0), error = function(e) NULL)
  if (is.null(pars) || anyNA(pars$para) || any(!is.finite(pars$para))) return(NULL)
  list(
    u      = u,
    n_exc  = length(y),
    n_years = n_years,
    lambda = length(y) / n_years,
    sigma  = unname(pars$para["alpha"]),
    xi     = -unname(pars$para["kappa"]),   # Coles (2001) shape
    para   = pars
  )
}

## Annual-maximum CDF of one Poisson–GPD fit, floored below u (D4).
pgpd_cdf <- function(x, fit) {
  h <- ifelse(x >= fit$u, lmomco::cdfgpa(pmax(x - fit$u, 0), fit$para), 0)
  exp(-fit$lambda * (1 - h))
}

## Quantile at annual return period(s) T; NA where the quantile falls below u
## (i.e., where -log(1 - 1/T) > lambda).
pgpd_quantile <- function(T, fit) {
  p_exc <- -log(1 - 1 / T) / fit$lambda       # = 1 - H(y_T)
  q <- rep(NA_real_, length(T))
  ok <- is.finite(p_exc) & p_exc <= 1 & p_exc > 0
  q[ok] <- fit$u + lmomco::quagpa(1 - p_exc[ok], fit$para)
  q
}

## Mixture annual-maximum CDF across a list of fits (Eq. 1.5).
pgpd_mixture_cdf <- function(x, fits) Reduce(`*`, lapply(fits, function(f) pgpd_cdf(x, f)))

## Mixture quantile(s) by root-finding; NA where the quantile would fall below
## max_i u_i (D4) or the root cannot be bracketed.
pgpd_mixture_quantile <- function(T, fits) {
  lb <- max(vapply(fits, `[[`, numeric(1), "u"))
  vapply(T, function(t) {
    target <- 1 - 1 / t
    if (pgpd_mixture_cdf(lb, fits) >= target) return(NA_real_)
    ub <- max(lb * 2, lb + 1)
    for (i in seq_len(60)) {
      if (pgpd_mixture_cdf(ub, fits) >= target) break
      ub <- lb + (ub - lb) * 2
    }
    if (pgpd_mixture_cdf(ub, fits) < target) return(NA_real_)
    tryCatch(uniroot(function(x) pgpd_mixture_cdf(x, fits) - target,
                     lower = lb, upper = ub, tol = 1e-6 * ub)$root,
             error = function(e) NA_real_)
  }, numeric(1))
}

## ── Empirical annual return periods for exceedances ─────────────────────────
##
## For the m-th largest of the peaks above u over N qualifying years, the
## partial-duration recurrence interval is T_pds = (N + 1) / m (Weibull).
## It is converted to an annual return period with Langbein's relation,
## T = 1 / (1 - exp(-1 / T_pds)), the same Poisson link used by F_i(x).
empirical_annual_rp <- function(x, u, n_years) {
  x <- sort(x[is.finite(x) & x > u], decreasing = TRUE)
  m <- seq_along(x)
  t_pds <- (n_years + 1) / m
  data.frame(peak_flow = x, rank = m, ri = 1 / (1 - exp(-1 / t_pds)))
}

## ── Flood-type remap (Script 7, report_figures.R, App) ──────────────────────
##
## Collapses the 3-class rain-fraction labels to 2 classes: snowmelt and
## rain_on_snow become snow_influenced. Works from flood_type_raw, the only
## label column after M1, and overwrites flood_type with the 2-class label.
remap_2class <- function(peaks) {
  snow_influenced_types <- c("rain_on_snow", "snowmelt")
  raw <- as.character(peaks$flood_type_raw)
  peaks$flood_type <- factor(
    ifelse(raw %in% snow_influenced_types, "snow_influenced",
           ifelse(raw == "rainfall", "rainfall", "unclassified")),
    levels = c("rainfall", "snow_influenced", "unclassified")
  )
  peaks
}

## ── Shared utility helpers (Scripts 6a, 6b, 8, 9) ─────────────────────────────

## Water year: WY Y runs Oct 1 of (Y-1) through Sep 30 of Y.
water_year <- function(d) {
  yr <- as.integer(format(d, "%Y"))
  mo <- as.integer(format(d, "%m"))
  ifelse(mo >= 10L, yr + 1L, yr)
}

## Antecedent-window features shared by the rain-fraction (Script 6b) and
## combined (Script 6c) classifications, so both use one window and one
## eligibility rule.
##   accum       : Script 5 accum curves (site_no, peak_id, lookback_day,
##                 rain_mm_day, melt_mm_day, n_days_data); lookback_day 1 is
##                 the peak day
##   peaks       : one row per peak, with search_radius
##   window_days : integer (window ends on the peak day), or "adaptive" for
##                 each site's search_radius
## Returns peaks with short_window, total_rain_flux, total_melt_flux,
## total_flux, n_days_window, rain_frac = R / (R + M) (NA when R + M = 0),
## regulated, data_sufficient, flux_sufficient, fit_eligible and water_year.
antecedent_window_features <- function(accum, peaks, meta, window_days,
                                       min_days_frac = 0.90,
                                       noise_floor_mm = 0.1) {
  stopifnot(identical(window_days, "adaptive") ||
              (is.numeric(window_days) && window_days >= 1))
  peaks <- dplyr::mutate(peaks, short_window = if (identical(window_days, "adaptive"))
    as.integer(search_radius) else as.integer(window_days))

  # n_days_window counts window days with WLDAS data. (Through AGU 2026,
  # Script 6b checked n_days_data, which counts days over the whole 60-day
  # curve and so almost never failed.)
  feat <- accum |>
    dplyr::inner_join(dplyr::select(peaks, site_no, peak_id, short_window),
                      by = c("site_no", "peak_id")) |>
    dplyr::filter(lookback_day <= short_window) |>
    dplyr::group_by(site_no, peak_id) |>
    dplyr::summarise(
      total_rain_flux = sum(rain_mm_day, na.rm = TRUE),
      total_melt_flux = sum(melt_mm_day, na.rm = TRUE),
      total_flux      = total_rain_flux + total_melt_flux,
      n_days_window   = sum(!is.na(rain_mm_day) & !is.na(melt_mm_day)),
      n_days_data     = dplyr::first(n_days_data),
      .groups = "drop"
    ) |>
    dplyr::mutate(rain_frac = dplyr::if_else(total_flux > 0,
                                             total_rain_flux / total_flux,
                                             NA_real_))

  peaks |>
    dplyr::left_join(feat, by = c("site_no", "peak_id")) |>
    dplyr::left_join(dplyr::select(meta, site_no, regulated), by = "site_no") |>
    dplyr::mutate(
      data_sufficient = dplyr::coalesce(
        n_days_window >= ceiling(short_window * min_days_frac), FALSE),
      flux_sufficient = dplyr::coalesce(total_flux >= noise_floor_mm, FALSE),
      fit_eligible    = data_sufficient & !is.na(rain_frac) & flux_sufficient,
      water_year      = water_year(peak_date)
    )
}

## Env-var override used by the classification scripts' sensitivity runs:
## unset returns default; numeric strings become numbers.
env_value <- function(name, default) {
  v <- Sys.getenv(name, "")
  if (v == "") return(default)
  num <- suppressWarnings(as.numeric(v))
  if (is.na(num)) v else num
}

## Mann-Kendall trend test + Theil-Sen slope, NA-safe (drops NA before
## testing; returns NA fields rather than erroring if a test fails or too
## few points remain). Callers apply their own eligibility threshold to
## n_years before trusting the result.
mk_sens_test <- function(vals) {
  vals_ok <- vals[!is.na(vals)]
  mk_res  <- tryCatch(Kendall::MannKendall(vals_ok), error = function(e) NULL)
  ss_res  <- tryCatch(trend::sens.slope(vals_ok),    error = function(e) NULL)
  list(
    n_years   = length(vals_ok),
    tau       = if (!is.null(mk_res)) unname(mk_res$tau[1])    else NA_real_,
    mk_pvalue = if (!is.null(mk_res)) unname(mk_res$sl[1])     else NA_real_,
    sen_slope = if (!is.null(ss_res)) unname(ss_res$estimates) else NA_real_
  )
}

## Pettitt change-point test, NA-safe. pettitt_index is the 1-based index of
## the most probable change point WITHIN THE NA-STRIPPED SERIES — to map it
## back to a label (e.g. a water year), apply the same `vals[!is.na(vals)]`
## filter to the label vector before indexing, e.g.
##   labels[!is.na(vals)][pettitt_index]
pettitt_shift_test <- function(vals) {
  vals_ok <- vals[!is.na(vals)]
  pt_res  <- tryCatch(trend::pettitt.test(vals_ok), error = function(e) NULL)
  list(
    pettitt_pvalue = if (!is.null(pt_res)) unname(pt_res$p.value)     else NA_real_,
    pettitt_index  = if (!is.null(pt_res)) unname(pt_res$estimate[1]) else NA_integer_
  )
}