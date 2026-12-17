# Checks the vectorized bootstrap helpers against the Script 7 functions on real
# pools. Run from the repo root: Rscript --vanilla _scripts/checks/test_bootstrap.R
suppressMessages(library(dplyr)); source("functions.R"); options(warn = 1)
chk <- function(nm, ok) cat(if (isTRUE(ok)) "PASS" else "FAIL", nm, "\n")
pk <- readRDS("_data/pot_peaks_classified_frac_thresh_3class.rds") %>% filter(fit_eligible, flood_type_raw != "unclassified")
pools <- split(pk$peak_flow, paste(pk$site_no, pk$flood_type_raw)); pools <- pools[lengths(pools) >= 20]
set.seed(1); pools <- pools[sample(length(pools), 40)]
cand <- lapply(pools, function(x) unique(c(min(x) * .99, unname(quantile(x, seq(0, .95, .05))))))
t1 <- system.time(a <- Map(function(x, c) { set.seed(7); select_threshold_eqd(x, c) }, pools, cand))[3]
t2 <- system.time(b <- Map(function(x, c) { set.seed(7); select_threshold_eqd_fast(x, c) }, pools, cand))[3]
chk("EQD: same threshold on 40 real pools", all(mapply(function(p, q) identical(p$u, q$u), a, b)))
chk("EQD: same distances", max(mapply(function(p, q) max(abs(p$d - q$d) / p$d, na.rm = TRUE), a, b)) < 1e-8)
cat(sprintf("     speed-up %.1fx (%.1f s vs %.1f s)\n", t1 / t2, t1, t2))
fits <- Map(function(x, s) fit_pgpd(x, s$u, 31), pools, a); fits <- fits[!vapply(fits, is.null, TRUE)]
v <- function(f) list(u = f$u, lambda = f$lambda, sigma = f$sigma, xi = f$xi)
TT <- c(2, 10, 100, 500); eq <- function(x, y) identical(is.na(x), is.na(y)) && max(abs(x / y - 1), na.rm = TRUE) < 1e-5
chk("return levels match pgpd_quantile", all(vapply(fits, function(f) eq(pgpd_quantile(TT, f), vapply(TT, function(T) do.call(pgpd_q_draws, c(T, v(f))), 0)), TRUE)))
key <- sub(" .*", "", names(fits)); ms <- names(which(table(key) >= 2)); if (length(ms) < 5) { ms <- as.list(1:15); g <- lapply(ms, function(i) fits[c(i, i + 1, i + 2)]) } else g <- lapply(ms, function(k) fits[key == k])
chk(sprintf("mixture levels match pgpd_mixture_quantile (%d mixtures)", length(g)), all(vapply(g, function(f) eq(pgpd_mixture_quantile(TT, f), vapply(TT, function(T) pgpd_mix_q_draws(T, lapply(f, v)), 0)), TRUE)))
