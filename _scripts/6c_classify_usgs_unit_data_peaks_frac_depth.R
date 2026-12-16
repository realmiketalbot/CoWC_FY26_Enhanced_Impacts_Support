#!/usr/bin/env Rscript

# ============================================================================
# Script 6c: Flood Type Classification — Combined Rain Fraction + Rain Depth
#            (Hamshaw et al. 2026)
# ============================================================================
# The rain-fraction rule of Script 6b, plus a minimum rain depth for Mixed.
# alpha = R / (R + M) over the antecedent window (R = summed WLDAS rainfall,
# M = summed WLDAS snowmelt flux, both in mm). SWE is not used.
#
# Rules (evaluated in order), key frac_depth_3class:
#   1. Unclassified : window data incomplete, alpha NA, or R + M below the
#                     noise floor (fit_eligible == FALSE)
#   2. Rainfall     : alpha >= ALPHA_R (0.80)
#   3. Mixed        : ALPHA_S <= alpha < ALPHA_R AND R >= RAIN_MIN_MM (5 mm)
#   4. Rainfall     : alpha >= DOMINANT_SPLIT (0.5)  } band peaks with too
#   5. Snowmelt     : otherwise                      } little rain, and alpha < ALPHA_S
#
# Hamshaw et al. (2026), Upper Colorado River basin: "A threshold of 80% for
# the contribution of rain versus snow ... as well as a threshold of a
# minimum of 5-10 mm ... of rain was found to be indicative of a mixed or
# rainfall classification." The fraction cutoffs are Kampf & Lefsky's (2016),
# as in Script 6b. A band peak that fails the rain minimum goes to its
# dominant source, so the gate never creates Unclassified peaks (unlike the
# depth-threshold method, Script 6a).
#
# Antecedent window: 8 days ending on the peak day (Davenport et al. 2020),
# shared with Scripts 6a and 6b; "adaptive" uses search_radius. Window
# features and the eligibility rule come from antecedent_window_features()
# in functions.R, the same call as Script 6b, so the two scripts always
# share a fit pool for the same settings.
#
# Mixed is stored under the code key "rain_on_snow" (display label "Mixed").
#
# Overrides for sensitivity runs (environment variables; unset = default):
#   CLASS_WINDOW_DAYS  integer or "adaptive"
#   CLASS_ALPHA_R      number
#   CLASS_ALPHA_S      number or "median"
#   CLASS_RAIN_MIN_MM  number
#   CLASS_OUT_DIR      output directory (default _data)
#
# This script only LABELS peaks. It does no sample selection.
#
# INPUTS:
#   - _data/accum_curves_60d.rds  : daily rain/melt per peak (Script 5)
#   - _data/pot_peaks_all.rds     : candidate peaks with search_radius (Script 3)
#   - _data/site_metadata.rds     : regulated flag, basin attributes
#
# OUTPUT:
#   - <CLASS_OUT_DIR>/pot_peaks_classified_frac_depth_3class.rds
#     Same columns as Script 6b's output.
#
# Author : Mike Talbot, PhD Student, Colorado State University
# Date   : 2026-12-16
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
  # alpha_r and alpha_s (Kampf & Lefsky 2016), as in Script 6b.
  rain_frac_thresh = env_value("CLASS_ALPHA_R", 0.80),
  mixed_split      = env_value("CLASS_ALPHA_S", 0.20),
  # Minimum window rainfall for Mixed (Hamshaw et al. 2026: 5-10 mm).
  rain_min_mm      = env_value("CLASS_RAIN_MIN_MM", 5),
  # Band peaks below rain_min_mm: Rainfall if rain_frac >= this, else
  # Snowmelt (dominant source).
  dominant_split   = 0.5,
  # Data quality, as in Script 6b.
  noise_floor_mm   = 0.1,
  min_days_frac    = 0.90
)

OUT_DIR     <- env_value("CLASS_OUT_DIR", "_data")
output_file <- file.path(OUT_DIR, "pot_peaks_classified_frac_depth_3class.rds")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

stopifnot(is.numeric(CLASS_CONFIG$rain_frac_thresh), is.numeric(CLASS_CONFIG$rain_min_mm),
          identical(CLASS_CONFIG$mixed_split, "median") || is.numeric(CLASS_CONFIG$mixed_split))
ALPHA_R        <- CLASS_CONFIG$rain_frac_thresh
RAIN_MIN_MM    <- CLASS_CONFIG$rain_min_mm
DOMINANT_SPLIT <- CLASS_CONFIG$dominant_split

# ============================================================================
# LOAD DATA AND COMPUTE WINDOW FEATURES
# ============================================================================
message("Loading data...")
accum <- readRDS(accum_file)
meta  <- readRDS(meta_file)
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

message(sprintf("Window: %s | alpha_r = %.3f | alpha_s = %.4f%s | rain_min = %g mm",
                CLASS_CONFIG$window_days, ALPHA_R, ALPHA_S,
                if (identical(CLASS_CONFIG$mixed_split, "median")) " (network median)" else "",
                RAIN_MIN_MM))

# ============================================================================
# CLASSIFY
# ============================================================================
classified <- classified %>%
  mutate(
    flood_type_raw = case_when(
      !fit_eligible                                         ~ "unclassified",
      rain_frac >= ALPHA_R                                  ~ "rainfall",
      rain_frac >= ALPHA_S & total_rain_flux >= RAIN_MIN_MM ~ "rain_on_snow",
      rain_frac >= DOMINANT_SPLIT                           ~ "rainfall",
      TRUE                                                  ~ "snowmelt"
    ),
    flood_type = factor(flood_type_raw,
                        levels = c("rainfall", "snowmelt", "rain_on_snow", "unclassified"))
  )

n_gate <- sum(classified$fit_eligible & classified$rain_frac >= ALPHA_S &
                classified$rain_frac < ALPHA_R & classified$total_rain_flux < RAIN_MIN_MM)
message(sprintf("Band peaks reassigned by the rain minimum: %d", n_gate))

# ============================================================================
# SUMMARY AND SAVE
# ============================================================================
message("\n=== CLASSIFICATION SUMMARY (frac_depth_3class) ===")
type_counts <- count(classified, flood_type) %>% mutate(pct = n / sum(n) * 100)
for (i in seq_len(nrow(type_counts)))
  message(sprintf("  %-14s : %5d  (%5.1f%%)", type_counts$flood_type[i],
                  type_counts$n[i], type_counts$pct[i]))

site_type_counts <- classified %>% filter(flood_type_raw != "unclassified") %>%
  count(site_no, flood_type_raw)
for (t in c("rainfall", "snowmelt", "rain_on_snow"))
  message(sprintf("Sites with >= 20 %-12s peaks (all magnitudes): %d", t,
                  sum(site_type_counts$flood_type_raw == t & site_type_counts$n >= 20)))

attr(classified, "method_key")       <- "frac_depth_3class"
attr(classified, "rain_frac_thresh") <- ALPHA_R
attr(classified, "mixed_split")      <- ALPHA_S
attr(classified, "rain_min_mm")      <- RAIN_MIN_MM
attr(classified, "n_gate_reassigned") <- n_gate
attr(classified, "class_config")     <- CLASS_CONFIG

saveRDS(classified, output_file)
message(sprintf("\nSaved %d classified peaks to %s", nrow(classified), output_file))
message(sprintf("  Config : %s",
                paste(names(CLASS_CONFIG), unlist(CLASS_CONFIG), sep = "=", collapse = ", ")))
