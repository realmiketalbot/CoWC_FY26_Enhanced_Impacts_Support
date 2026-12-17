# Classification threshold sensitivity (research question a; WS4.2)

Status: design fixed 2026-12-16, before any grid results were seen.
Script: `_scripts/8_classification_sensitivity.R` → `_data/sensitivity/`.

## Question

How do the three primary classification methods compare, and how sensitive are
the flood-type composition and the FFA results to each method's thresholds?

## Held fixed

- 8-day window (7 days before + peak day). The 7-day and adaptive windows are
  research question (b) and get their own runs.
- EQD threshold selection (L-moments), `MIN_TYPE_COUNT` = 20, unconstrained ξ.
- Peaks, qualifying years and data-quality guards (noise floor 0.1 mm, 90% of
  window days present).

## Grid

Defaults are marked *. Source roles: **pub** = a published rule; **tuned** =
chosen against our benchmark (allowed only in the grid); **ref** = an AGU-era
reference for continuity; **step** = an intermediate step with no source.

**Depth threshold** (`depth_thresh`; low = Mixed and "other source < low", high = "dominant source > high")

| low / high (mm) | Role | Source |
|---|---|---|
| 5 / 10 * | pub | Davenport et al. (2020); Yu et al. (2022) |
| 3 / 10 | pub | Rain ≥ 3 mm in the ROS definition of Freudiger et al. (2014); Li et al. (2019) |
| 10 / 10 | pub | 10 mm rain in Musselman et al. (2018); upper end of Hamshaw et al.'s 5–10 mm |

**Rain fraction** (`frac_thresh_3class`): full cross of α_r × α_s, plus two packages

| α_r | Role / source | | α_s | Role / source |
|---|---|---|---|---|
| 0.80 * | pub: Kampf & Lefsky (2016); Hamshaw et al. (2026) | | 0.20 * | pub: Kampf & Lefsky (2016) |
| 0.90 | step | | 1/3 | pub: Stein et al. (2020), each source > ⅓ |
| 0.95 | tuned: benchmark quartile (§4 of the literature notes) | | 0.50 | tuned/weak: benchmark LOSO optimum; Huang et al. (2022) repurposed |
| 0.99 | ref: AGU rule ("negligible snowmelt") | | | |

Packages: **Stein** (α_r = 2/3, α_s = 1/3; pub) and **AGU** (α_r = 0.99, α_s =
network median; ref).

**Combined** (`frac_depth_3class`): R_min ∈ {3 (pub: Freudiger/Li), 5 * (pub:
Hamshaw; Davenport), 10 (pub: Hamshaw upper; Musselman)} at the default α, plus
the same α_r × α_s cross and the Stein package at R_min = 5.

In total, 3 depth runs, 14 fraction runs and 15 combined runs: 32 runs, each
re-running Scripts 6a/6b/6c and then 7 for that method only.

## Outcomes (each run, compared with its method's default)

1. **Composition:** network shares of Rainfall, Mixed, Snowmelt and Unclassified;
   sites with a fitted curve per type; sites with a mixture.
2. **Benchmark:** agreement, Cohen's κ, and Mixed recall and precision against
   Hamshaw et al. (2026), n ≈ 107 matched peaks (WY ≥ 1986, ±1 day).
3. **FFA:**
   - median mixture/single ratio and the share of sites ≥ 1, at 100 and 500 yr;
   - median absolute change of the site mixture quantile from the default, |log(Q/Q_default)|,
     at 100 and 500 yr;
   - upper-tail type: the type with the largest 100-yr quantile at each site, and its
     agreement with the default.

## Reading rule (set before results)

A threshold "matters" for a method if moving it to a published alternative
changes the median site mixture quantile at 100 yr by more than 10%, or the
upper-tail type at more than 20% of sites. The 10% matches the scale of
differences that WS5 treated as noise per cell. Tuned and reference values are
reported, but a default does not change on their account.

## Results (run 2026-12-16; 32/32 runs, ~0.7 min each)

Both default runs reproduce the committed `_data` outputs exactly. "Δ100" is the
median across sites of |log(Q_mix / Q_mix,default)| at 100 yr (0.095 ≈ 10%).
"Upper agree" is the share of sites whose largest-100-yr type matches the default.

**Published alternatives against the reading rule**

| Method | Alternative | Δ100 | Δ500 | Upper agree | Mixed sites (default) | Matters? |
|---|---|---|---|---|---|---|
| Depth | low 3 mm | 0.074 | 0.111 | 0.81 | 146 (120) | no (borderline) |
| Depth | low 10 mm | 0.094 | 0.135 | **0.74** | **36** (120) | **yes** (upper-tail type) |
| Fraction | α_s ⅓ | 0.031 | 0.047 | 0.83 | 134 (173) | no |
| Fraction | Stein ⅔/⅓ | 0.080 | 0.139 | **0.76** | 90 (173) | **yes** (upper-tail type) |
| Combined | α_s ⅓ | 0.013 | 0.002 | 0.85 | 60 (86) | no |
| Combined | Stein ⅔/⅓ | 0.050 | 0.088 | 0.83 | 30 (86) | no |
| Combined | R_min 3 mm | 0.028 | 0.030 | 0.87 | 113 (86) | no |
| Combined | R_min 10 mm | 0.035 | 0.054 | 0.86 | 36 (86) | no |

Tuned and reference values move results more: Δ100 up to 0.107, Δ500 up to 0.203,
upper agreement down to 0.61. The largest moves come from α_r = 0.99 (AGU-era) and α_r = 0.95.

**Findings**

1. **The headline contrast is robust.** The median mixture/single ratio stays at
   1.01–1.08 at 100 yr in all 32 runs (share of sites ≥ 1: 0.53–0.66), and at 1.06–1.35 at
   500 yr. Mixed-population estimates are modestly larger than single-sample
   estimates under every threshold choice.
2. **The combined method is the most robust.** No published alternative crosses the
   rule. Its 500-yr ratio (1.06–1.15) is also the narrowest range.
3. **Depth and fraction are sensitive in which type controls the upper tail**, not in
   the size of the mixture quantile (Δ100 < 10% everywhere for published values).
4. **The number of sites with a fitted Mixed component is the most sensitive outcome**:
   depth 36–146, fraction 63–198, combined 27–170. Mixed-specific results (and the
   Mixed vs Snowmelt analysis) must state their threshold.
5. **Benchmark agreement trades off against Mixed coverage.** Higher κ comes with
   fewer Mixed sites and higher Mixed precision. Best published: combined α_s ⅓
   or R_min 10 (κ 0.56) and fraction α_s ⅓ (κ 0.52), vs defaults 0.52 / 0.45; depth
   0.30–0.36. Best tuned: combined 0.90/0.50 (κ 0.61), which a tuned value should
   achieve. Per the external-motivation principle, defaults are unchanged.
6. **Between methods vs within methods.** The spread between the three defaults (500-yr
   ratio 1.12–1.28) is about as large as the spread within each method's grid, so method
   choice and threshold choice matter about equally for the 500-yr contrast.

# Antecedent window (research question b)

Status: design written 2026-12-16, before the window runs. Not fully blind: the
benchmark agreement of the 7-day window at default thresholds was already seen
(`m2_literature_notes.md` §7; 7 d agreed slightly better for all three methods),
and an older adaptive-window configuration had lower agreement (§6).

## Runs

Each method at its default thresholds (depth 5/10 mm; fraction 0.80/0.20;
combined 0.80/0.20, R ≥ 5 mm), compared with its 8-day default run:

| Window | Days | Role | Source |
|---|---|---|---|
| 8 d * | 7 before + peak day | pub | Davenport et al. (2020); Yu et al. (2022) |
| 7 d | 6 before + peak day | pub | Kampf & Lefsky (2016); Stein et al. (2020) |
| Adaptive | ceiling(5 + ln A_mi²), 6–15 here (median 11) | candidate | Peak-independence time (USWRC 1976; Lang et al. 1999); no published use as an antecedent window |

Caveat for depth and combined: their thresholds are window totals in mm. A
longer window makes them easier to reach, so the adaptive window also shifts the
effective thresholds at large basins. No published rule scales them with window
length; we do not scale them.

## Reading rule

1. **Does the window matter?** Same rule as the threshold grid: median |Δ log
   Q_mix,100| > 0.095, or upper-tail type changed at > 20% of sites.
2. **Does the data support the adaptive window?** Supported only if it improves
   benchmark agreement over the 8-day window, with a paired bootstrap 95% CI
   (resampling the matched benchmark peaks, 2,000 resamples) for the κ difference
   that excludes zero, in at least two of the three methods. If the benchmark
   cannot separate them, the answer is "not supported by this benchmark", not
   "rejected". The same test is reported for 7 d vs 8 d.
3. Benchmark peaks are also split by basin size (adaptive window ≤ 10 d vs > 10 d),
   where the adaptive window should help if it helps anywhere. This split is
   descriptive only (n is small).

## Results (run 2026-12-16)

Window runs are in `classification_grid_runs.rds` (`window` column; run IDs
`*_win7`, `*_winadapt`). The bootstrap is `_scripts/checks/window_benchmark_bootstrap.R`
→ `window_benchmark_bootstrap.rds`. All 107 benchmark peaks match under every window.

**1. Does the window matter for the FFA? No.**

| Method | Window | Δ100 | Δ500 | Upper agree | Mixed sites (8 d) | Ratio 100 / 500 yr |
|---|---|---|---|---|---|---|
| Depth | 7 d | 0.061 | 0.081 | 0.88 | 103 (120) | 1.06 / 1.25 |
| Depth | adaptive | 0.074 | 0.109 | 0.84 | 136 (120) | 1.04 / 1.21 |
| Fraction | 7 d | 0.035 | 0.049 | 0.90 | 167 (173) | 1.07 / 1.21 |
| Fraction | adaptive | 0.047 | 0.058 | 0.83 | 172 (173) | 1.07 / 1.19 |
| Combined | 7 d | 0.037 | 0.051 | 0.87 | 78 (86) | 1.04 / 1.11 |
| Combined | adaptive | 0.051 | 0.069 | 0.85 | 107 (86) | 1.05 / 1.14 |

8-day ratios for comparison: depth 1.03 / 1.24, fraction 1.08 / 1.28, combined 1.04 / 1.12.
No window run crosses either limit. The window moves results less than the
published threshold alternatives do.

**2. Does the data support the adaptive window? No.** κ difference against 8 d
(paired bootstrap, 95% CI):

| Method | 7 d − 8 d | Adaptive − 8 d |
|---|---|---|
| Depth (κ₈ 0.30) | **+0.056 [0.009, 0.110]** | −0.020 [−0.081, 0.045] |
| Fraction (κ₈ 0.45) | **+0.084 [0.025, 0.160]** | −0.015 [−0.091, 0.059] |
| Combined (κ₈ 0.52) | +0.044 [−0.026, 0.120] | −0.031 [−0.116, 0.058] |

The adaptive window's point estimate is lower than the 8-day window's for all
three methods, and no CI excludes zero. It is not supported by this benchmark.

**The 7-day window passes the test set for the adaptive window** (CI excludes
zero for depth and fraction, 2 of 3). The changes rest on 6–9 relabelled peaks
out of 107, and this direction was seen before the design was written (see
Status). The 8-day default stays unless the user decides otherwise; both windows
are published.

**3. By basin size (descriptive).** On large-basin benchmark peaks (adaptive
window > 10 d, n = 72), the adaptive window changes agreement by −0.042 (depth),
−0.014 (fraction) and −0.028 (combined). The adaptive window is meant to help
large basins, and it does not.

## Broadened question: does the data support any area-scaled window or depth threshold? (2026-12-16)

The test above checks one equation (5 + ln A, the peak-independence time). The
broader question (user, 2026-12-16) is whether the data show area dependence that
*some* scaled window or scaled depth threshold could address. Earlier diagnostics
(`_diagnostics/threshold_calibration/fig06`) showed strong spatial dilution: the
basin-mean/max-cell ratio of event rain falls from ~0.9 at 10 km² to ~0.15 at
40,000 km². Diagnostics: `_scripts/checks/diag_area_scaling.R` → figures in
`_diagnostics/area_scaling/` (not tracked). 215 sites, current pipeline (8 d, M2
defaults). "Rank slope" = rank regression on log area and mean elevation together,
because the two correlate (Spearman −0.43; large basins are lower).

### Depth thresholds

| Diagnostic | vs log area (Spearman) | Rank slope: area / elevation |
|---|---|---|
| D1 depth-method Unclassified share per site | 0.00 | −0.29 / **−0.68** |
| D2 median 8-d rain at fraction-Rainfall peaks | +0.29 | |
| D2 median 8-d melt at fraction-Snowmelt peaks | −0.43 | |
| D3 depth Unclassified among fraction-Rainfall peaks | −0.28 | −0.53 / −0.59 |
| D3 depth Unclassified among fraction-Snowmelt peaks | +0.32 | −0.06 / **−0.73** |

- **Rain: no dilution at the scale of the classification.** Basin-mean 8-day rain
  at rain-driven peaks *rises* with area (site medians 11.9 mm at < 100 km² to
  16.1 mm at > 10,000 km²). Large basins flood only when rain is widespread, so
  peak-producing storms are not diluted below the 10 mm threshold. Max-cell
  dilution describes the storms, not the floods.
- **Melt: the apparent area effect is elevation.** Melt at snowmelt peaks falls
  from 49 mm (< 100 km²) to 10–11 mm (> 1,000 km²), and the depth method leaves
  more of these peaks Unclassified at large basins. With elevation in the model,
  the area effect vanishes (−0.06) and elevation dominates (−0.73). Low basins
  hold less snow, so basin-mean melt is small.
- **Unclassified share follows elevation, not area** (D1). It is about 0.4 in
  every area class.

**Reading:** an area-scaled depth threshold is not supported. If any scaling is
worth testing, it is a melt threshold scaled by snow-covered area or elevation,
which is a different hypothesis. A published route for areal scaling, if wanted
later, is an areal reduction factor (ARF) curve (externally motivated); the data
above suggest it would not help.

### Window length

- **W1, storm-to-peak lag** (rain-dominated peaks, 20-day rain fraction ≥ 0.8,
  largest daily rain ≥ 5 mm). The lag distribution has a response mode at 0–3 days
  plus a flat background of peaks whose largest rain day is unrelated (no storm
  near the peak). The response mode widens with area: lag 0 dominates below
  1,000 km²; above 10,000 km², days 1–2 carry 0.13 and 0.09 of peaks. It ends
  within ~3 days in every class, well inside a 7- or 8-day window. Mean lag within
  the mode: 0.6–0.7 d, with no trend with area (Spearman 0.09). The background
  share (largest rain ≥ 8 d before the peak) is *higher* at small basins (0.51 vs
  0.36), which longer windows would not fix.
- **W2, label stability** (fraction labels at w = 2–20 d vs 20 d). The share of
  labels still changing at each w is the same in every area class (e.g. 0.14–0.15
  at 8 d). Large basins do not need a longer window for labels to settle.
- **W3, benchmark agreement by fixed window** (descriptive; n = 35 / 72). Large
  basins (> 1,000 km²) agree best at 4–5 d (fraction 0.76, combined 0.78) and drop
  to 0.62–0.69 at 8–16 d. Small basins improve with longer windows (0.74–0.80 at
  12–16 d). This runs *opposite* to 5 + ln A. The small-basin sample is
  35 peaks in the Upper Colorado, mostly high-elevation snowmelt sites, so this
  likely reflects elevation as much as area.

**Reading:** the response time that would justify an area-scaled window is
visible, but short (0 → ~2 days over four orders of magnitude of area). It fits
inside any of the published fixed windows. No scaled window (5 + ln A, or a
rescaled version of it) is supported, because no area class needs more than
~3 days to capture the storm. If anything, the benchmark hints that large basins
prefer *shorter* windows, which is worth one more look only if it holds outside
the Upper Colorado.

## Open directions (user, 2026-12-16)

1. **Melt threshold scaled by snow-covered or melting area (explore).** Hypothesis:
   basin-mean melt is diluted by the snow-free part of the basin, so a fixed mm
   threshold is stricter at low and large basins. Physical normalization, with no
   tuned parameter: melt depth over the melting area = basin-mean melt / melting
   fraction.
   - Data: Script 4 already writes `qsm_flux_wet_frac` (share of cells melting
     > 1 mm/d) and `qsm_flux_max` to the WLDAS daily parquet files. These live on
     `/davenport-scratch` (not mounted locally). Script 5 would need to carry them into
     `accum_curves_60d.rds`. No SWE-cover fraction is extracted. Adding one
     (cells with SWE > 0) would need a Script 4 re-run.
   - Feasibility check (old end-member set, `_diagnostics/threshold_calibration/endmember_peaks.rds`,
     496 melt end-members, 8 d): median basin-mean melt rises with elevation quartile
     (10 → 27 mm). Normalized by the mean daily melting fraction (median 0.19), it is
     flat (105–126 mm). The normalization removes the elevation gradient.
   - Open issue: Davenport's 10 mm is a basin-mean threshold. On a normalized
     scale every melt end-member passes it, so a normalized melt threshold needs its own
     published source, or the rule must be recast (e.g. normalize rain by its own
     wetted fraction too). Note that the rain fraction α is already a ratio of
     basin-mean volumes, so the fraction and combined methods are less exposed to this.
2. **Peaks with no storm near them (later; needs a second forcing dataset).** 30–50% of
   rain-dominated peaks have their largest daily rain ≥ 8 days before the peak
   (W1). Suspected cause: the WLDAS forcing/model (e.g. missed or misplaced
   convective rain). Compare against PRISM daily precipitation at the same
   peaks before drawing conclusions.

## Reframed: different windows for different event types? (2026-12-16)

> **Superseded 2026-12-17 by T4 (below):** the long melt window found here was a
> seasonal signal. With season removed, melt also peaks at 7 d.

Question (user): does the data support different antecedent windows for rain-
and melt-driven events? The window assigns the type, so reference types are fixed
independently from the 30-day input: rain-driven (30-d rain fraction ≥ 0.8;
35,324 peaks), melt-driven (≤ 0.2; 11,635), and mixed (the rest; 11,538). Script:
`_scripts/checks/diag_window_by_type.R` → `_diagnostics/window_by_type/`.

**T1. Over what window does input best explain peak size?** Spearman ρ between
log peak flow and log(1 + input over w days), both centred within site (input = R for
rain-driven, M for melt-driven, R + M for mixed):

| Group | w = 3 | 8 | 14 | 21 | 30 | 40 | 60 | Best w | w reaching 95% of best |
|---|---|---|---|---|---|---|---|---|---|
| Rain-driven | 0.31 | 0.38 | 0.39 | 0.37 | 0.34 | 0.31 | 0.23 | 10 | 8 |
| — large basins (> 1,000 km²) | 0.37 | 0.44 | 0.46 | 0.44 | 0.42 | 0.39 | 0.32 | 11 | 9 |
| — small basins | 0.28 | 0.35 | 0.34 | 0.33 | 0.30 | 0.26 | 0.18 | 10 | 7 |
| Melt-driven | 0.18 | 0.30 | 0.44 | 0.55 | 0.64 | 0.67 | 0.70 | ≥ 60 | 38 |
| — high elevation | 0.13 | 0.27 | 0.43 | 0.58 | 0.68 | 0.72 | 0.74 | ≥ 60 | 35 |
| — low elevation | 0.30 | 0.31 | 0.36 | 0.40 | 0.44 | 0.46 | 0.50 | 58 | 48 |
| Mixed (30 d) | 0.31 | 0.39 | 0.47 | 0.53 | 0.59 | 0.63 | 0.62 | 48 | 31 |

- **Rain-driven peaks** are best explained by about a week of rain (95% of the
  best ρ by 7–9 d), and longer windows dilute the signal. The 7- and 8-day windows fit.
- **Melt-driven peaks** are explained by melt accumulated over 5+ weeks. At 8 d,
  ρ is 0.30, less than half its value at 40 d. The effect is strongest at high
  elevation.
- Caveat: long-window melt partly tracks how far the melt season has progressed (soil
  and storage filling as the season goes on). That is a physical mechanism, but it
  means "melt over 40 d" is partly a seasonal index, not only event input.

**T2. Timing.** Input is spread across the 30 days for both types: the last 8 days
hold a median 0.29 (rain) and 0.33 (melt) of the 30-day input. This doesn't separate
the types; T1 does.

**T3. Asymmetric windows in the fraction rule** (rain over w_r, melt over w_m;
0.80/0.20; descriptive, 30 combinations against n = 107, so the best cell is
optimistic). The 8/8 cell reproduces the default (κ 0.45).

| w_r \ w_m | 8 | 10 | 14 | 21 | 30 |
|---|---|---|---|---|---|
| 3 | 0.61 | 0.64 | **0.67** | 0.59 | 0.55 |
| 5 | 0.61 | 0.60 | 0.58 | 0.59 | 0.59 |
| 8 | 0.45 | 0.51 | 0.59 | 0.58 | 0.57 |

A short rain window with a longer melt window lifts κ to about 0.6 across a broad
area of the grid (vs 0.45 at the default, and 0.61 for the best tuned threshold). The
benchmark does not favour the very long melt windows T1 picks. Network shares
move toward Snowmelt (0.20 → 0.25–0.39).

**Reading:** the data support different windows for rain and melt: about a week for
rain, several weeks for melt. That holds independent of the benchmark (T1), and the
benchmark agrees in direction (T3). This is a stronger signal than any of the
area-based scalings. Before it can become a default, it needs:
(1) a published basis for type-specific windows (literature check; not yet done);
(2) a rule that is not circular. One option is to compute α with rain over a short
window and melt over a long one, which is what T3 does. This changes what α means,
so the 0.80/0.20 thresholds would need re-justifying.
(3) a decision on Mixed: with asymmetric windows, "mixed" means "rain this week on
top of weeks of melt", which is closer to the physical rain-on-snow definition but
differs from Davenport et al. and Hamshaw et al.

### Literature check: type-specific windows (2026-12-16)

Principle (user): the external-source rule applies to *arbitrary* choices. A
data-informed choice (T1) is legitimate; if no precedent exists, this is a
contribution to publish. Sources: passages on windows in the Zotero full texts
(Stein 2020, Merz & Blöschl 2003, Berghuijs 2016/2019, Keller 2018, Jiang 2022 ×2;
added 2026-12-17: Collins 2014, Froidevaux 2015, Bai 2026, Sikorska 2015, Tarasova
2020, Waylen & Woo 1982) plus web search. Not a systematic review.

**Corrected 2026-12-17 after reading Collins et al. (2014).** One study does use a
longer look-back for melt than for rain, qualitatively and for one mixed class
(below). No study found does so quantitatively, for all types, or with window
lengths derived from data. The other fixed windows are shared by all types:

| Window | Source |
|---|---|
| 1 d and 3 d rain/melt indicators | Merz & Blöschl (2003) |
| 3 d centred on the flood (day before, flood day, day after) | Collins et al. (2014); plus a 2-week melt look-back for one class |
| 3–4 d before the flood, precipitation only | Froidevaux et al. (2015), Switzerland |
| 4 d | Waylen & Woo (1982) |
| 7 d | Berghuijs et al. (2016) ("3 to 10 days yielded comparable results"); Stein et al. (2020); Kampf & Lefsky (2016); Bai et al. (2026, GRL; 4 and 10 d gave "largely consistent" types) |
| 8 d | Davenport et al. (2020); Yu et al. (2022) |
| 5–7 d (manual review) | Hamshaw et al. benchmark |
| 7 d recent + 8–180 d antecedent (attribution, not typing) | Jiang et al. (2022, HESS) |
| Event-specific: rain and melt summed over the separated runoff event | Sikorska et al. (2015); Tarasova et al. (2020) |

**Support for a longer melt window:**
- Merz & Blöschl (2003, §3.5): "Snowmelt usually occurs over a period of one or two
  weeks in sequence, saturating the soils, continuously raising the flows and
  finally causing a flood." Also (§6): antecedent soil moisture "as controlled by
  weekly or bi-weekly snowmelt".
- Stein et al. (2020, §4.1): "Snowmelt and rain-on-snow floods can lead to a slow
  reaction of the catchment … Therefore, 3 days might be too short to recognize
  the influence of snowmelt on flood generation." They chose one 7-day window "to
  cover multi-day rain or snowmelt events even in large catchments", checked only
  against catchment area (their Fig. S4), not against type.
- **Collins et al. (2014, pp. 206–207), the closest precedent.** "Rain/snowmelt" floods
  "occur when there is rain during the three-day analysis window and snowmelt has been
  documented qualitatively during the previous two weeks". That is T3's structure
  (short rain window, longer melt window) for one mixed class. Their pure snowmelt and
  rain-on-snow classes use the 3-day window only. Melt is read from station snow depth,
  with no SWE, and the two weeks is not justified from data.
- Tarasova et al. (2019) review: no study with type-specific accumulation windows;
  "fast response to flash and short rain and slower response to long rain and
  snowmelt floods" (Sikorska et al. 2015 context).

**Closest methods to T1:**
- **Froidevaux et al. (2015)** tested accumulation periods from 0–1 to 4–30 d against
  flood occurrence and magnitude (101 catchments, > 4,000 annual floods). Days 0–3
  matter; precipitation 4–30 d before has only a weak, region-specific effect. This
  supports a short *rain* window. They did not analyse melt accumulation. Two design
  features T1 lacks: (i) **non-overlapping periods** (0–3 d, then 4–30 d), so the early
  days are tested on their own; (ii) **climatological percentiles** (3-month moving
  window), which remove the season.
- **Event-based windows** (Sikorska 2015; Tarasova 2020) are an alternative to fixed
  ones: the window is the runoff event itself. Tarasova et al. report longer event time
  scales for rain-on-snow and rain/melt mixtures than for rain. Needs continuous flow.

**Gap (restated):** Collins et al. apply a longer melt look-back by judgement. Not found:
window lengths for rain and melt derived from the input–peak relationship, or used
in a quantitative classification.

**Consequence for T1:** its windows are nested and not deseasonalized, so the rise in
melt ρ out to 40–60 d could be mostly season. Before using it to set a melt window,
repeat T1 with Froidevaux's two features: does melt in days 9–30 explain peak size
beyond days 1–8, with season removed?

## Separate windows for rain and melt: increment test (T4; design 2026-12-17)

Question (user): does the data support separate antecedent windows for rainfall and
snowmelt? T1 could not say, because its windows are nested and season is not removed.

**Split by input, not by event type.** A window per event type is circular, treats
types inconsistently, and leaves Mixed without a natural window. A window per input
gives every peak the same rule: rain over w_r days, melt over w_m days.

**Test** (`_scripts/checks/diag_window_increment.R`). Log peak flow against log(1 + mm)
of near (days 1–8) and early (days 9–30) rain and melt, entered together. Season is
removed by residualizing every variable on site-specific annual and semi-annual
harmonics of day of year. Partial correlations; 95% CIs from resampling sites.

**Rule, set before the run.** Separate windows are supported if, with season removed,
(1) early melt has a partial correlation with peak size above zero (95% CI) given near
melt and rain, for melt-driven peaks; and (2) it exceeds that of early rain for
rain-driven peaks (95% CI of the difference above zero). Effect sizes are reported,
because with this many peaks a trivial effect can pass.

**Checks:** reference types from 8-d instead of 30-d input; all peaks pooled, with no
types; annual maxima only; unregulated sites only; and a strict version comparing
peaks within the same site and water year, which also removes snowpack size.

### T4 results (2026-12-17)

**Rule not met: no support for a longer melt window.** Partial correlation with log peak
flow, season removed, near and early rain and melt entered together [95% CI]:

| Peaks (30-d reference type) | Own input, days 1–8 | Own input, days 9–30 |
|---|---|---|
| Melt-driven (11,130) | 0.31 [0.28, 0.33] | **−0.01 [−0.03, 0.01]** |
| Rain-driven (35,292) | 0.28 [0.26, 0.31] | 0.10 [0.09, 0.12] |

- Part 1 fails (early melt adds nothing). Part 2 fails with the opposite sign: early melt
  minus early rain = −0.12 [−0.14, −0.08].
- Part 1 and part 2 also fail in every check with season removed (8-d types, annual
  maxima, unregulated, high-elevation third, within site-year).
- **T1's long melt window was season.** Unadjusted, melt ρ climbs to 60 d (0.67). With
  season removed it peaks at 7 d (0.31) and falls to 0.14 at 60 d. Rain peaks at 10 d
  (0.29), and is within 5% of that from 7 d. This supersedes T1's reading above.
- **A shared 7–8 d window is therefore data-supported for both inputs,** not only published.

**Limits.**
- Accumulated melt and day of year are closely tied, so removing season may also remove
  some real storage-filling effect. 39% of early melt's within-site variance remains, so
  the test has power, but it cannot separate the two fully. What it shows is that early
  melt adds nothing beyond the site's usual seasonal cycle.
- With all peaks pooled (no types), early melt does matter: 0.13 [0.12, 0.15], and 0.27 at
  high elevation, vs 0.08 and 0.13 for near melt. Pooling mixes types, so part of this is
  melt-season peaks being larger than summer rain peaks. It suggests early melt as an
  antecedent-wetness covariate (relevant to continuous typing), not as event input.
- **The benchmark still leans toward split windows.** κ: 8/8 0.45, 7/7 0.54, 5/5 0.54,
  3/14 0.67. Using daily rates to cancel the unequal lengths, 3/14 is 0.62 and 5/14 is
  0.61. So the gain over 8/8 is mostly not an artefact of window length, though the gain
  over 5/5 is small, n = 107, and the best of many combinations is optimistic. T4 asks what
  explains peak size; the benchmark asks what experts labelled. They need not agree.

**On consistency (user, 2026-12-17).** Windows by event type would judge rain and melt
events by different rules. Splitting by input gives every peak one rule, but unequal
totals still bias α toward melt: at equal daily rates, 3/14 gives α = 0.18, i.e. Snowmelt.
Daily rates would fix that. T4 gives no reason to take on this complexity.

## Pinned: continuous flood typing (user, 2026-12-16)

Discussed conceptually with Frances: replace discrete flood types with functional
relationships, i.e. describe each peak by continuous process variables (e.g. rain
and melt over type-appropriate windows, rain fraction) and relate them to flood
magnitude directly, with no class boundaries. The window-by-type diagnostics (T1)
already point that way: they relate input to peak size without needing a class.
Not started. Revisit after the type-specific window work. It would affect how
the mixed-population FFA is framed (e.g. covariate-dependent or conditional
frequency models instead of a mixture over classes).
