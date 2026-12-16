#!/usr/bin/env Rscript

# ============================================================================
# Script 6b: Flood Type Classification — Rain Fraction (Kampf & Lefsky 2016)
# ============================================================================
# Classifies each POT peak by its rain fraction alpha = R / (R + M) over the
# antecedent window (R = summed WLDAS rainfall, M = summed WLDAS snowmelt
# flux, both in mm). SWE is not used.
#
# Rules (evaluated in order), key frac_thresh_3class:
#   1. Unclassified : window data incomplete, alpha NA, or R + M below the
#                     noise floor (fit_eligible == FALSE)
#   2. Rainfall     : alpha >= ALPHA_R (0.80)
#   3. Mixed        : ALPHA_S <= alpha < ALPHA_R   (ALPHA_S = 0.20)
#   4. Snowmelt     : alpha <  ALPHA_S
# The cutoffs are Kampf & Lefsky's (2016): rainfall-dominated if the snow
# fraction of input is < 0.2, snowmelt-dominated if > 0.8.
#
# Antecedent window: 8 days ending on the peak day (lookback_day 1-8;
# Davenport et al. 2020), shared with Scripts 6a and 6c so the three methods
# differ only in their rules. "adaptive" uses each site's search_radius =
# ceiling(5 + ln A) days, the catchment-size window tested in M2 (it was the
# default through AGU 2026).
#
# Through AGU 2026 the rule was alpha_r = 0.99, alpha_s = the network median
# of mixed peaks (0.31), adaptive window. Those are now sensitivity cases:
# CLASS_ALPHA_S = "median" restores the median split. Sources for every
# default: _planning/m2_literature_notes.md sections 6-8.
#
# Mixed is stored under the code key "rain_on_snow" (display label "Mixed").
# The rename is deferred to the manuscript release.
#
# Overrides for sensitivity runs (environment variables; unset = default):
#   CLASS_WINDOW_DAYS  integer or "adaptive"
#   CLASS_ALPHA_R      number
#   CLASS_ALPHA_S      number or "median"
#   CLASS_OUT_DIR      output directory (default _data)
#
# This script only LABELS peaks. It does no sample selection. Magnitude
# filtering happens in Script 7, through each flood type's fitting threshold.
# fit_eligible defines the single-sample pool in Script 7.
#
# The 2-class output (frac_thresh_2class: rainfall vs. snow_influenced) is
# derived downstream with remap_2class() in functions.R.
#
# INPUTS:
#   - _data/accum_curves_60d.rds  : daily rain/melt per peak (Script 5)
#   - _data/pot_peaks_all.rds     : candidate peaks with search_radius (Script 3)
#   - _data/site_metadata.rds     : regulated flag, basin attributes
#
# OUTPUT:
#   - <CLASS_OUT_DIR>/pot_peaks_classified_frac_thresh_3class.rds
#     flood_type is an exact factor copy of flood_type_raw, kept so existing
#     consumers keep working. short_window holds the window length used.
#
# Author : Mike Talbot, PhD Student, Colorado State University
# Date   : 2026-05-21 (rules revised 2026-12-16 for M2)
# ============================================================================

library(tidyverse)

source("functions.R")

# ============================================================================
# CONFIGURATION
# ============================================================================
accum_file <- "_data/accum_curves_60d.rds"
peaks_file <- "_data/pot_peaks_all.rds"
meta_file  <- "_data/site_metadata.rds"

CLASS_CONFIG <- list(
  # Days ending on the peak day (Davenport et al. 2020), or "adaptive".
  window_days      = env_value("CLASS_WINDOW_DAYS", 8),
  # alpha_r: Rainfall if rain_frac >= this (Kampf & Lefsky 2016).
  rain_frac_thresh = env_value("CLASS_ALPHA_R", 0.80),
  # alpha_s: Snowmelt if rain_frac < this (Kampf & Lefsky 2016). "median" =
  # network median of rain_frac among eligible peaks below alpha_r.
  mixed_split      = env_value("CLASS_ALPHA_S", 0.20),
  # Data quality: window R + M below this is unclassified.
  noise_floor_mm   = 0.1,
  # Data quality: minimum fraction of window days with WLDAS data (all 8 of 8).
  min_days_frac    = 0.90
)

OUT_DIR     <- env_value("CLASS_OUT_DIR", "_data")
output_file <- file.path(OUT_DIR, "pot_peaks_classified_frac_thresh_3class.rds")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

stopifnot(is.numeric(CLASS_CONFIG$rain_frac_thresh),
          identical(CLASS_CONFIG$mixed_split, "median") || is.numeric(CLASS_CONFIG$mixed_split))
ALPHA_R <- CLASS_CONFIG$rain_frac_thresh

# ============================================================================
# LOAD DATA AND COMPUTE WINDOW FEATURES
# ============================================================================
message("Loading data...")
accum <- readRDS(accum_file)
meta  <- readRDS(meta_file)
# pot_peaks_all.rds is one row per (peak, window day): deduplicate.
# ASSUMPTION: peak_id uniquely identifies each independent peak within a site.
peaks <- readRDS(peaks_file) %>%
  mutate(peak_date = as.Date(peak_date)) %>%
  distinct(site_no, peak_id, peak_date, peak_flow, candidate_threshold_cfs,
           search_radius, antecedent_runoff_mm, antecedent_days_used)

message(sprintf("Peaks: %d across %d sites", nrow(peaks), n_distinct(peaks$site_no)))

classified <- antecedent_window_features(accum, peaks, meta,
                                         window_days    = CLASS_CONFIG$window_days,
                                         min_days_frac  = CLASS_CONFIG$min_days_frac,
                                         noise_floor_mm = CLASS_CONFIG$noise_floor_mm)

below_r <- classified %>% filter(fit_eligible, rain_frac < ALPHA_R) %>% pull(rain_frac)
ALPHA_S <- if (identical(CLASS_CONFIG$mixed_split, "median")) median(below_r) else
  CLASS_CONFIG$mixed_split
stopifnot(ALPHA_S < ALPHA_R)

message(sprintf("Window: %s | alpha_r = %.3f | alpha_s = %.4f%s",
                CLASS_CONFIG$window_days, ALPHA_R, ALPHA_S,
                if (identical(CLASS_CONFIG$mixed_split, "median")) " (network median)" else ""))

# ============================================================================
# CLASSIFY
# ============================================================================
classified <- classified %>%
  mutate(
    flood_type_raw = case_when(
      !fit_eligible         ~ "unclassified",
      rain_frac >= ALPHA_R  ~ "rainfall",
      rain_frac >= ALPHA_S  ~ "rain_on_snow",
      TRUE                  ~ "snowmelt"
    ),
    flood_type = factor(flood_type_raw,
                        levels = c("rainfall", "snowmelt", "rain_on_snow", "unclassified"))
  )

# ============================================================================
# SUMMARY AND SAVE
# ============================================================================
message("\n=== CLASSIFICATION SUMMARY (frac_thresh_3class) ===")
type_counts <- count(classified, flood_type) %>% mutate(pct = n / sum(n) * 100)
for (i in seq_len(nrow(type_counts)))
  message(sprintf("  %-14s : %5d  (%5.1f%%)", type_counts$flood_type[i],
                  type_counts$n[i], type_counts$pct[i]))

# For reference only. The minimum-count rule is applied in Script 7.
site_type_counts <- classified %>% filter(flood_type_raw != "unclassified") %>%
  count(site_no, flood_type_raw)
for (t in c("rainfall", "snowmelt", "rain_on_snow"))
  message(sprintf("Sites with >= 20 %-12s peaks (all magnitudes): %d", t,
                  sum(site_type_counts$flood_type_raw == t & site_type_counts$n >= 20)))

attr(classified, "method_key")       <- "frac_thresh_3class"
attr(classified, "rain_frac_thresh") <- ALPHA_R
attr(classified, "mixed_split")      <- ALPHA_S
attr(classified, "n_mixed_events")   <- length(below_r)
attr(classified, "class_config")     <- CLASS_CONFIG

saveRDS(classified, output_file)
message(sprintf("\nSaved %d classified peaks to %s", nrow(classified), output_file))
message(sprintf("  Config : %s",
                paste(names(CLASS_CONFIG), unlist(CLASS_CONFIG), sep = "=", collapse = ", ")))
