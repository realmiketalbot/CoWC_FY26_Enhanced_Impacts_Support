#!/usr/bin/env Rscript
# WS6 summary: applies the decision rule in _planning/mixture_accuracy_simulation.md.
suppressMessages(library(dplyr)); OUT <- Sys.getenv("WS6_OUT", "_data/ws6")
d <- readRDS(file.path(OUT, "ws6_accuracy.rds")); M <- c("mix", "mix_err", "mix_shuf")
cat("rows missing an estimate:\n"); print(colMeans(is.na(d[, c("single", M)])))
d <- d[complete.cases(d[, c("single", M)]), ]; for (m in c("single", M)) d[[m]] <- log(d[[m]] / d$truth)
rmse <- function(x) sqrt(mean(x^2)); set.seed(1)
summ <- function(x) bind_rows(lapply(M, function(m) { a <- x[[m]]^2; b <- x$single^2; n <- nrow(x)
  bs <- replicate(2000, { i <- sample.int(n, n, TRUE); sqrt(mean(a[i]) / mean(b[i])) })
  data.frame(est = m, sims = n, rmse_single = rmse(x$single), rmse = rmse(x[[m]]), ratio = rmse(x[[m]]) / rmse(x$single), lo = quantile(bs, .025), hi = quantile(bs, .975),
             bias_single = mean(x$single), bias = mean(x[[m]]), closer = mean(a < b), med_ratio = exp(median(x[[m]] - x$single)), row.names = NULL) }))
show <- function(x, ...) print(as.data.frame(x %>% group_by(...) %>% group_modify(~ summ(.x)) %>% ungroup()), digits = 3, row.names = FALSE)
ty <- d %>% filter(xi_snow == 0, scale == .70, n == 250)
cat("\nDECISION: typical site\n"); show(ty, T); cat("\nTypical, by type set and threshold case\n"); show(ty, T, K, case)
e <- d %>% select(-cell); cat("\nBy snowmelt shape and size ratio (100 yr, all n, K, case)\n"); show(filter(e, T == 100), xi_snow, scale)
cat("\nBy record size (xi_snow 0, scale .70)\n"); show(filter(d, xi_snow == 0, scale == .70), T, n)
cells <- d %>% group_by(xi_snow, scale, n, K, case, T) %>% group_modify(~ summ(.x)) %>% ungroup(); saveRDS(cells, file.path(OUT, "ws6_summary.rds"))
cat("\nCells better / unclear / worse than the single sample\n"); print(as.data.frame(cells %>% group_by(est, T) %>% summarise(better = sum(hi < 1), unclear = sum(lo <= 1 & hi >= 1), worse = sum(lo > 1), .groups = "drop")))

cat("\nRealism check: cells where real labels raise the estimate less than shuffled ones (median ratios)\n")
w <- cells %>% filter(est != "mix") %>% select(xi_snow, scale, n, K, case, T, est, med_ratio, ratio) %>% tidyr::pivot_wider(names_from = est, values_from = c(med_ratio, ratio)) %>%
  mutate(like_ours = med_ratio_mix_err < med_ratio_mix_shuf)
print(as.data.frame(w %>% group_by(T, like_ours) %>% summarise(cells = n(), real = median(med_ratio_mix_err), shuffled = median(med_ratio_mix_shuf), max_shuffled = max(med_ratio_mix_shuf),
  err_ratio = median(ratio_mix_err), err_min = min(ratio_mix_err), err_max = max(ratio_mix_err), .groups = "drop")), digits = 3)
print(as.data.frame(w %>% filter(T == 100) %>% count(xi_snow, scale, wt = like_ours)))
cat("\nRange of error ratio over cells, realistic mixture\n"); print(as.data.frame(cells %>% filter(est == "mix_err") %>% group_by(T) %>% summarise(min = min(ratio), q10 = quantile(ratio, .1), med = median(ratio), q90 = quantile(ratio, .9), max = max(ratio))), digits = 3)
print(as.data.frame(cells %>% filter(est == "mix_err") %>% group_by(T, xi_snow) %>% summarise(med = median(ratio), better = sum(hi < 1), worse = sum(lo > 1), .groups = "drop")), digits = 3)
