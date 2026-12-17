#!/usr/bin/env Rscript
# ============================================================================
# Diagnostic T4: do rain and melt need separate antecedent windows?
# ============================================================================
# Design and decision rule: _planning/classification_sensitivity.md
# ("Separate windows for rain and melt"). Non-overlapping periods and season
# removal follow the approach of Froidevaux et al. (2015, HESS), adapted: they
# use climatological percentiles; here season is removed with site-specific
# harmonics of day of year, because daily forcing is held only before peaks.
#
#   A  partial correlation of log peak flow with near (d 1-8) and early
#      (d 9-30) rain and melt, entered together
#   B  the same with finer early bins (9-14, 15-21, 22-30, 31-60)
#   C  T1 curves (nested windows) with and without season removed
#   E  power check: share of within-site variance left in each input after
#      season is removed (melt-driven peaks)
#   F  why T3's split windows agreed better with the benchmark: the same split
#      with totals vs daily rates (rates remove the effect of unequal lengths)
#
# OUTPUT: _diagnostics/window_by_type/window_increment.rds, t4_*.png
# Run from the repo root: Rscript --vanilla _scripts/checks/diag_window_increment.R
# ============================================================================
suppressMessages({library(dplyr); library(tidyr); library(ggplot2)})
source("functions.R")
OUT <- "_diagnostics/window_by_type"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
B <- 1000L; MIN_N <- 20L; set.seed(20261217)

meta <- readRDS("_data/site_metadata.rds") %>% select(site_no, elev_mean_m)
pk <- readRDS("_data/pot_peaks_classified_depth_thresh.rds") %>%
  select(site_no, peak_id, peak_date, peak_flow, water_year, regulated)
acc <- readRDS("_data/accum_curves_60d.rds") %>% filter(lookback_day <= 60) %>%
  select(site_no, peak_id, k = lookback_day, r = rain_mm_day, m = melt_mm_day) %>%
  arrange(site_no, peak_id, k)
acc <- acc %>% group_by(site_no, peak_id) %>% filter(n() == 60L, !anyNA(r), !anyNA(m)) %>% ungroup()
key <- acc %>% filter(k == 1) %>% select(site_no, peak_id)
Rm <- matrix(acc$r, nrow = 60); Mm <- matrix(acc$m, nrow = 60)      # day x peak
stopifnot(ncol(Rm) == nrow(key), all(matrix(acc$k, nrow = 60)[60, ] == 60))
S <- function(X, a, b) colSums(X[a:b, , drop = FALSE])
d <- key %>% mutate(
  Rn = S(Rm, 1, 8), Mn = S(Mm, 1, 8), Re = S(Rm, 9, 30), Me = S(Mm, 9, 30),
  R1 = S(Rm, 9, 14), R2 = S(Rm, 15, 21), R3 = S(Rm, 22, 30), R4 = S(Rm, 31, 60),
  M1 = S(Mm, 9, 14), M2 = S(Mm, 15, 21), M3 = S(Mm, 22, 30), M4 = S(Mm, 31, 60),
  col = row_number()) %>%
  inner_join(pk, by = c("site_no", "peak_id")) %>% left_join(meta, by = "site_no") %>%
  mutate(th = 2 * pi * as.integer(format(peak_date, "%j")) / 365.25, lq = log(peak_flow),
         a30 = (Rn + Re) / (Rn + Re + Mn + Me), a8 = Rn / (Rn + Mn),
         t30 = case_when(Rn + Re + Mn + Me < 5 ~ NA, a30 >= .8 ~ "rain", a30 <= .2 ~ "melt", TRUE ~ "mixed"),
         t8  = case_when(Rn + Mn < 5 ~ NA, a8 >= .8 ~ "rain", a8 <= .2 ~ "melt", TRUE ~ "mixed")) %>%
  filter(is.finite(lq))

# Residualize y and X on site controls; return per-site cross-product matrices
xprod <- function(x, vars, control) {
  x <- x %>% group_by(site_no) %>% filter(n() >= MIN_N) %>% ungroup()
  out <- lapply(split(x, x$site_no), function(g) {
    Z <- cbind(lq = g$lq, log1p(as.matrix(g[vars])))
    H <- cbind(1, sin(g$th), cos(g$th), sin(2 * g$th), cos(2 * g$th))
    C <- switch(control, none = H[, 1, drop = FALSE], season = H,
                season_year = if (n_distinct(g$water_year) > 1) cbind(H, model.matrix(~ factor(g$water_year))[, -1]) else H)
    crossprod(qr.resid(qr(C), Z))
  })
  list(cp = out, n = nrow(x), sites = length(out))
}
pcor1 <- function(A) { P <- solve(A); -P[1, -1] / sqrt(P[1, 1] * diag(P)[-1]) }
boot <- function(xp) {
  arr <- simplify2array(xp$cp); s <- dim(arr)[3]
  flat <- matrix(arr, ncol = s); p <- dim(arr)[1]; nm <- dimnames(arr)[[1]]
  f <- function(w) pcor1(matrix(flat %*% w, p, p, dimnames = list(nm, nm)))
  list(est = f(rep(1, s)), b = t(replicate(B, f(tabulate(sample.int(s, s, TRUE), s)))))
}
tidy_b <- function(x, xp, ...) data.frame(..., var = names(x$est), est = unname(x$est),
  lo = apply(x$b, 2, quantile, .025), hi = apply(x$b, 2, quantile, .975), n = xp$n, sites = xp$sites, row.names = NULL)

V <- c("Rn", "Mn", "Re", "Me")
am <- d %>% group_by(site_no, water_year) %>% slice_max(peak_flow, n = 1, with_ties = FALSE) %>% ungroup()
el <- quantile(meta$elev_mean_m, 2/3, na.rm = TRUE)
cases <- list(
  list("main (30-d types)", d, "t30", "season"),   list("season not removed", d, "t30", "none"),
  list("8-d types", d, "t8", "season"),            list("within site-year", d, "t30", "season_year"),
  list("annual maxima", am, "t30", "season"),      list("unregulated", d %>% filter(!regulated), "t30", "season"),
  list("high elevation third", d %>% filter(elev_mean_m > el), "t30", "season"))
A <- list(); D <- list()
for (cs in cases) {
  bb <- list()
  for (ty in c("melt", "rain", "mixed", "all peaks")) {
    x <- if (ty == "all peaks") cs[[2]] else cs[[2]][cs[[2]][[cs[[3]]]] %in% ty, ]
    xp <- xprod(x, V, cs[[4]]); if (xp$sites < 10) next
    bb[[ty]] <- boot(xp); A[[length(A) + 1]] <- tidy_b(bb[[ty]], xp, case = cs[[1]], type = ty)
  }
  dd <- bb$melt$b[, "Me"] - bb$rain$b[, "Re"]      # type-specific contrast (rule part 2)
  da <- bb[["all peaks"]]$b[, "Me"] - bb[["all peaks"]]$b[, "Re"]
  D[[length(D) + 1]] <- data.frame(case = cs[[1]], contrast = c("melt early (melt) - rain early (rain)", "early melt - early rain, all peaks"),
    est = c(bb$melt$est["Me"] - bb$rain$est["Re"], bb[["all peaks"]]$est["Me"] - bb[["all peaks"]]$est["Re"]),
    lo = c(quantile(dd, .025), quantile(da, .025)), hi = c(quantile(dd, .975), quantile(da, .975)))
}
A <- bind_rows(A); D <- bind_rows(D)

VB <- c("Rn", "R1", "R2", "R3", "R4", "Mn", "M1", "M2", "M3", "M4")
Bt <- bind_rows(lapply(c("melt", "rain", "mixed"), function(ty) bind_rows(lapply(c("season", "season_year"), function(ct) {
  xp <- xprod(d[d$t30 %in% ty, ], VB, ct); tidy_b(boot(xp), xp, type = ty, control = ct) }))))

ws <- c(1:10, 12, 14, 17, 21, 25, 30, 35, 40, 50, 60)
C1 <- bind_rows(lapply(ws, function(w) bind_rows(lapply(c("melt", "rain"), function(ty) {
  x <- d %>% mutate(inp = (if (ty == "melt") S(Mm, 1, w) else S(Rm, 1, w))[col]) %>% filter(t30 == ty)
  bind_rows(lapply(c("none", "season", "season_year"), function(ct) {
    P <- Reduce(`+`, xprod(x, "inp", ct)$cp)
    data.frame(type = ty, w = w, control = ct, r = P[1, 2] / sqrt(P[1, 1] * P[2, 2])) })) }))))

xv <- d[d$t30 %in% "melt", ]
vr <- function(ct) diag(Reduce(`+`, xprod(xv, V, ct)$cp))
E <- rbind(season = vr("season"), season_year = vr("season_year")) / rep(vr("none"), each = 2)
FF <- bind_rows(lapply(list(c(8, 8), c(7, 7), c(5, 5), c(3, 3), c(8, 14), c(5, 14), c(3, 14), c(3, 10), c(5, 10)), function(w)
  bind_rows(lapply(c("total", "rate"), function(sc) {
    R <- S(Rm, 1, w[1])[d$col]; M <- S(Mm, 1, w[2])[d$col]
    a <- if (sc == "total") R / (R + M) else (R / w[1]) / (R / w[1] + M / w[2])
    lab <- d %>% mutate(flood_type_raw = case_when(is.na(a) | R + M < 0.1 ~ "unclassified", a >= .8 ~ "rainfall",
                                                   a >= .2 ~ "rain_on_snow", TRUE ~ "snowmelt"))
    data.frame(w_r = w[1], w_m = w[2], scale = sc, benchmark_agreement(lab)) }))))

saveRDS(list(power = E, rates = FF, A = A, D = D, bins = Bt, curves = C1), file.path(OUT, "window_increment.rds"))
g <- ggplot(C1, aes(w, r, colour = control)) + geom_line() + geom_point(size = .8) + facet_wrap(~type) +
  geom_vline(xintercept = 8, linetype = 2) + theme_bw(base_size = 11) +
  labs(x = "Window length (days)", y = "Within-site correlation with log peak flow", colour = "Removed",
       title = "T4. Input-peak correlation by window length, with and without season")
ggsave(file.path(OUT, "t4_curves_season_removed.png"), g, width = 9, height = 4.2, dpi = 150)

options(width = 200); r2 <- function(x) mutate(x, across(where(is.double), ~ round(.x, 3)))
cat("\nA. Partial correlations\n"); print(as.data.frame(r2(A) %>% mutate(v = sprintf("%.2f [%.2f, %.2f]", est, lo, hi)) %>%
  select(case, type, n, sites, var, v) %>% pivot_wider(names_from = var, values_from = v)), row.names = FALSE)
cat("\nContrasts\n"); print(r2(D), row.names = FALSE)
cat("\nB. Finer bins\n"); print(as.data.frame(r2(Bt) %>% mutate(v = sprintf("%.2f [%.2f, %.2f]", est, lo, hi)) %>%
  select(type, control, var, v) %>% pivot_wider(names_from = var, values_from = v)), row.names = FALSE)
cat("\nC. Curves\n"); print(as.data.frame(C1 %>% mutate(r = round(r, 2)) %>% filter(w %in% c(1, 3, 5, 8, 14, 21, 30, 40, 60)) %>%
  pivot_wider(names_from = w, values_from = r)), row.names = FALSE)
cat("\nPeak window by curve\n"); print(as.data.frame(C1 %>% group_by(type, control) %>% summarise(w_best = w[which.max(r)], r_best = round(max(r), 2), w95 = min(w[r >= .95 * max(r)]), .groups = "drop")), row.names = FALSE)
cat("\nE. Share of within-site variance left\n"); print(round(E, 2))
cat("\nF. Totals vs rates\n"); print(r2(FF), row.names = FALSE)
