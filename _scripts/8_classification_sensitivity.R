#!/usr/bin/env Rscript

# ============================================================================
# Script 8: Classification threshold sensitivity (research question a; WS4.2)
# ============================================================================
# Design, grid sources and reading rule: _planning/classification_sensitivity.md
#
# For each grid run: re-runs the method's classification script (6a/6b/6c) with
# the run's thresholds, then Script 7 for that method only, and keeps a compact
# record (composition, benchmark agreement, quantiles at 100/500 yr, fit log).
# Per-run records are cached in OUT_DIR/runs/, so an interrupted grid resumes.
#
# OUTPUTS (OUT_DIR, default _data/sensitivity):
#   classification_grid_runs.rds       one row per run: settings and summary metrics
#   classification_grid_quantiles.rds  site x run x curve_type x T (100, 500)
#   classification_grid_fit_log.rds    Script 7 fit log for every run
#   runs/<run_id>.rds                  per-run cache
#
# Run from the repo root: Rscript --vanilla _scripts/8_classification_sensitivity.R
# Env: SENS_OUT_DIR, SENS_WORK_DIR (scratch for full per-run outputs, deleted
#      after each run), SENS_RUNS (comma-separated run_ids to restrict to).
# ============================================================================

suppressMessages(library(dplyr))
source("functions.R")

OUT_DIR  <- env_value("SENS_OUT_DIR", "_data/sensitivity")
WORK_DIR <- env_value("SENS_WORK_DIR", file.path(tempdir(), "sens_work"))
ONLY     <- env_value("SENS_RUNS", "")
T_KEEP   <- c(100, 500)
dir.create(file.path(OUT_DIR, "runs"), recursive = TRUE, showWarnings = FALSE)
dir.create(WORK_DIR, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# GRID (see the design note for sources; * = default)
# ---------------------------------------------------------------------------
METHOD_INFO <- list(
  depth_thresh       = list(script = "_scripts/6a_classify_usgs_unit_data_peaks_depth_thresh.R", peaks_env = "FFA_PEAKS_DEPTH_FILE"),
  frac_thresh_3class = list(script = "_scripts/6b_classify_usgs_unit_data_peaks_frac_thresh.R",  peaks_env = "FFA_PEAKS_FRAC_FILE"),
  frac_depth_3class  = list(script = "_scripts/6c_classify_usgs_unit_data_peaks_frac_depth.R",   peaks_env = "FFA_PEAKS_FRAC_DEPTH_FILE")
)
f3 <- function(x) sprintf("%.10g", x)
AR <- c("0.80" = 0.80, "0.90" = 0.90, "0.95" = 0.95, "0.99" = 0.99)
AS <- c("0.20" = 0.20, "1/3" = 1/3, "0.50" = 0.50)
ROLE_AR <- c("0.80" = "pub", "0.90" = "step", "0.95" = "tuned", "0.99" = "ref")
ROLE_AS <- c("0.20" = "pub", "1/3" = "pub", "0.50" = "tuned")

runs <- list()
add_run <- function(run_id, method, env, label, role, is_default = FALSE, window = "8")
  runs[[run_id]] <<- list(run_id = run_id, method = method, label = label, role = role,
                          is_default = is_default, window = window,
                          env = c(env, CLASS_WINDOW_DAYS = window))

# Depth threshold: low / high (mm)
add_run("depth_5_10",  "depth_thresh", c(CLASS_DEPTH_LOW_MM = 5,  CLASS_DEPTH_HIGH_MM = 10), "low 5 / high 10",  "pub", TRUE)
add_run("depth_3_10",  "depth_thresh", c(CLASS_DEPTH_LOW_MM = 3,  CLASS_DEPTH_HIGH_MM = 10), "low 3 / high 10",  "pub")
add_run("depth_10_10", "depth_thresh", c(CLASS_DEPTH_LOW_MM = 10, CLASS_DEPTH_HIGH_MM = 10), "low 10 / high 10", "pub")

# Rain fraction and combined: alpha_r x alpha_s cross (combined at R_min = 5)
for (m in c("frac_thresh_3class", "frac_depth_3class")) {
  pre <- if (m == "frac_thresh_3class") "frac" else "combo"
  extra <- if (m == "frac_depth_3class") c(CLASS_RAIN_MIN_MM = 5) else NULL
  for (r in names(AR)) for (s in names(AS)) {
    role <- if (ROLE_AR[r] == "pub" && ROLE_AS[s] == "pub") "pub" else
      paste(unique(setdiff(c(ROLE_AR[r], ROLE_AS[s]), "pub")), collapse = "+")
    add_run(sprintf("%s_ar%s_as%s", pre, sub("0\\.", "", r), sub("/", "of", sub("0\\.", "", s))), m,
            c(CLASS_ALPHA_R = f3(AR[[r]]), CLASS_ALPHA_S = f3(AS[[s]]), extra),
            sprintf("alpha_r %s / alpha_s %s%s", r, s, if (is.null(extra)) "" else ", R_min 5"),
            role, r == "0.80" && s == "0.20")
  }
  add_run(paste0(pre, "_stein"), m, c(CLASS_ALPHA_R = f3(2/3), CLASS_ALPHA_S = f3(1/3), extra),
          paste0("Stein: alpha_r 2/3 / alpha_s 1/3", if (is.null(extra)) "" else ", R_min 5"), "pub")
}
add_run("frac_agu", "frac_thresh_3class", c(CLASS_ALPHA_R = 0.99, CLASS_ALPHA_S = "median"),
        "AGU: alpha_r 0.99 / alpha_s network median", "ref")
# Combined: rain-depth gate
add_run("combo_rmin3",  "frac_depth_3class", c(CLASS_ALPHA_R = 0.80, CLASS_ALPHA_S = 0.20, CLASS_RAIN_MIN_MM = 3),
        "alpha_r 0.80 / alpha_s 0.20, R_min 3", "pub")
add_run("combo_rmin10", "frac_depth_3class", c(CLASS_ALPHA_R = 0.80, CLASS_ALPHA_S = 0.20, CLASS_RAIN_MIN_MM = 10),
        "alpha_r 0.80 / alpha_s 0.20, R_min 10", "pub")

# Antecedent window (research question b): each method at its default thresholds.
# 7 d: Kampf & Lefsky (2016), Stein et al. (2020). Adaptive: ceiling(5 + ln A_mi2)
# days (6-15 here), the peak-independence time; a candidate with no published
# precedent as an antecedent window.
WIN_BASE <- list(
  depth = list("depth_thresh", c(CLASS_DEPTH_LOW_MM = 5, CLASS_DEPTH_HIGH_MM = 10)),
  frac  = list("frac_thresh_3class", c(CLASS_ALPHA_R = 0.80, CLASS_ALPHA_S = 0.20)),
  combo = list("frac_depth_3class", c(CLASS_ALPHA_R = 0.80, CLASS_ALPHA_S = 0.20, CLASS_RAIN_MIN_MM = 5)))
for (pre in names(WIN_BASE)) {
  add_run(paste0(pre, "_win7"), WIN_BASE[[pre]][[1]], WIN_BASE[[pre]][[2]],
          "default thresholds, 7-day window", "window", window = "7")
  add_run(paste0(pre, "_winadapt"), WIN_BASE[[pre]][[1]], WIN_BASE[[pre]][[2]],
          "default thresholds, adaptive window (5 + ln A)", "window", window = "adaptive")
}

if (nzchar(ONLY)) runs <- runs[intersect(names(runs), trimws(strsplit(ONLY, ",")[[1]]))]
message(sprintf("%d runs", length(runs)))

# ---------------------------------------------------------------------------
# ONE RUN
# ---------------------------------------------------------------------------
run_rscript <- function(script, env, log) {
  envs <- paste0(names(env), "=", unname(env))
  st <- system2("Rscript", c("--vanilla", script), env = envs, stdout = log, stderr = log)
  if (st != 0) stop(sprintf("%s failed (exit %d); see %s", script, st, log))
}

do_run <- function(r) {
  cache <- file.path(OUT_DIR, "runs", paste0(r$run_id, ".rds"))
  if (file.exists(cache)) return(readRDS(cache))
  t0 <- Sys.time()
  info <- METHOD_INFO[[r$method]]
  wd <- file.path(WORK_DIR, r$run_id); dir.create(wd, showWarnings = FALSE)
  run_rscript(info$script, c(r$env, CLASS_OUT_DIR = wd), file.path(wd, "classify.log"))
  pfile <- file.path(wd, sprintf("pot_peaks_classified_%s.rds", r$method))
  ffa_env <- c(FFA_METHODS = r$method, FFA_OUT_DIR = wd)
  ffa_env[info$peaks_env] <- pfile
  run_rscript("_scripts/7_compile_ffa_results.R", ffa_env, file.path(wd, "ffa.log"))

  peaks <- readRDS(pfile)
  comp <- as.list(prop.table(table(factor(peaks$flood_type_raw,
                                          c("rainfall", "rain_on_snow", "snowmelt", "unclassified")))))
  names(comp) <- paste0("share_", names(comp))
  q <- readRDS(file.path(wd, "ffa_quantiles_pgpd.rds")) %>%
    filter(return_period %in% T_KEEP) %>%
    transmute(run_id = r$run_id, site_no, curve_type, T = return_period, Q = discharge_cfs)
  fl <- readRDS(file.path(wd, "ffa_fit_log.rds")) %>% mutate(run_id = r$run_id)
  out <- list(
    run = data.frame(run_id = r$run_id, method = r$method, label = r$label, role = r$role,
                     is_default = r$is_default, window = r$window, as.data.frame(comp), benchmark_agreement(peaks),
                     minutes = as.numeric(difftime(Sys.time(), t0, units = "mins"))),
    quantiles = q, fit_log = fl)
  saveRDS(out, cache)
  unlink(wd, recursive = TRUE)
  message(sprintf("  %-22s done in %.1f min", r$run_id, out$run$minutes))
  out
}

res <- lapply(runs, function(r) { message("Run ", r$run_id); do_run(r) })
run_tab <- bind_rows(lapply(res, `[[`, "run"))
if (!"window" %in% names(run_tab)) run_tab$window <- NA_character_
run_tab$window <- dplyr::coalesce(run_tab$window, "8")   # runs cached before the window column
q_all   <- bind_rows(lapply(res, `[[`, "quantiles"))
fl_all  <- bind_rows(lapply(res, `[[`, "fit_log"))

# ---------------------------------------------------------------------------
# SUMMARY METRICS (per run, and against the method's default run)
# ---------------------------------------------------------------------------
types <- c("rainfall", "rain_on_snow", "snowmelt")
wide <- q_all %>% tidyr::pivot_wider(names_from = curve_type, values_from = Q)
site_m <- wide %>% mutate(ratio = mixture / single_sample)
upper <- q_all %>% filter(T == 100, curve_type %in% types, is.finite(Q)) %>%
  group_by(run_id, site_no) %>% slice_max(Q, n = 1, with_ties = FALSE) %>% ungroup() %>%
  select(run_id, site_no, upper_type = curve_type)
fits <- fl_all %>% filter(curve_type %in% types) %>% group_by(run_id) %>%
  summarise(sites_rainfall = sum(curve_type == "rainfall" & status == "fitted"),
            sites_mixed    = sum(curve_type == "rain_on_snow" & status == "fitted"),
            sites_snowmelt = sum(curve_type == "snowmelt" & status == "fitted"),
            sites_mixture  = n_distinct(site_no[mixture_built]), .groups = "drop")
ffa_run <- site_m %>% filter(is.finite(ratio)) %>% group_by(run_id, T) %>%
  summarise(med_ratio = median(ratio), share_ge1 = mean(ratio >= 1), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = T, values_from = c(med_ratio, share_ge1))

defaults <- run_tab %>% filter(is_default) %>% select(method, default_run = run_id)
vs_def <- run_tab %>% select(run_id, method) %>% left_join(defaults, by = "method") %>%
  rowwise() %>% do({
    rr <- .
    a <- site_m %>% filter(run_id == rr$run_id) %>% select(site_no, T, Q = mixture)
    b <- site_m %>% filter(run_id == rr$default_run) %>% select(site_no, T, Q0 = mixture)
    d <- inner_join(a, b, by = c("site_no", "T")) %>% filter(is.finite(Q), is.finite(Q0))
    ua <- upper %>% filter(run_id == rr$run_id); ub <- upper %>% filter(run_id == rr$default_run)
    u <- inner_join(ua, ub, by = "site_no")
    data.frame(run_id = rr$run_id,
               dmix_100 = median(abs(log(d$Q[d$T == 100] / d$Q0[d$T == 100]))),
               dmix_500 = median(abs(log(d$Q[d$T == 500] / d$Q0[d$T == 500]))),
               upper_type_agree = if (nrow(u)) mean(u$upper_type.x == u$upper_type.y) else NA_real_,
               n_sites_compared = n_distinct(d$site_no))
  }) %>% ungroup()

run_tab <- run_tab %>% left_join(fits, by = "run_id") %>% left_join(ffa_run, by = "run_id") %>%
  left_join(vs_def, by = "run_id")
attr(run_tab, "design") <- "_planning/classification_sensitivity.md"

saveRDS(run_tab, file.path(OUT_DIR, "classification_grid_runs.rds"))
saveRDS(q_all,   file.path(OUT_DIR, "classification_grid_quantiles.rds"))
saveRDS(fl_all,  file.path(OUT_DIR, "classification_grid_fit_log.rds"))

show <- run_tab %>% transmute(run_id, role, mixed = round(share_rain_on_snow, 3), sites_mixed,
                              kappa = round(bm_kappa, 2), mixR_100 = round(med_ratio_100, 2),
                              mixR_500 = round(med_ratio_500, 2), dmix_100 = round(dmix_100, 3),
                              upper_agree = round(upper_type_agree, 2))
message(paste(capture.output(print(as.data.frame(show), row.names = FALSE)), collapse = "\n"))
message("\nScript 8 complete.")
