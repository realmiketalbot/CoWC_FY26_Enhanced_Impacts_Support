# M2 Literature Notes: Murphy et al. (2025) and Hamshaw et al. (2026)

> **Created:** 2026-12-16 · Sources are in Zotero.
> Closes the open item in `chapter1_methods_alignment_plan.md` §4: "Murphy et al. (2025) procedural
> details … are not yet captured here."

## 1. Murphy, Tawn & Varty (2025): EQD threshold selection

*Technometrics* 67(2): 215–224, doi:10.1080/00401706.2024.2421744.
Code: https://github.com/conor-murphy4/automated_threshold_selection (R). The paper's supplement
holds the derivations, the full simulation tables, and the code for Figs. 1–2 and Tables 5 and 7.

### Procedure

**Candidate grid C_u.** Sample quantiles at equally spaced probabilities. The default range is the
0–95% quantiles of all the data, with k = 20 in the main simulations. Scenario 2 used 50–95% in 5%
steps. Variants that use only the data above the mode are explored too. The method is shown to be
robust to the choice of grid (River Nidd, Table 7).

**EQD metric** (Eq. 2). For each candidate u, with excesses x_u (n_u values):
1. Draw B bootstrap resamples x_u^b of the excesses, sampling with replacement.
2. Fit a GPD to each resample by **MLE**, giving (σ̂_b, ξ̂_b).
3. d_b(u) = (1/m) Σ_j | (σ̂_b/ξ̂_b)[(1 − p_j)^(−ξ̂_b) − 1] − Q(p_j; x_u^b, q) |,
   with p_j = j/(m+1), j = 1..m. Here Q is the sample quantile function, interpolated linearly over
   q_i = (i−1)/(n_u−1), which is R's `quantile()` type 7.
4. d̂_E(u) = mean over b of d_b(u). **Select the u that minimizes d̂_E(u).**

The data are kept on their original scale. EQD beat the exponential-scale "Varty" variant for high
quantiles. Mean absolute deviation was chosen over squared and maximum deviation. The bootstraps
reduce variance and stop over-fitting from pushing u upward.

**Tuning defaults.** B = 100 and m = 500, keeping m ≥ max n_u. Results are insensitive to both.

**Uncertainty.**
- **Alg. 1** (u known): a parametric bootstrap. Simulate B1 samples of n_u GPD excesses from the
  fit, refit each, and compute the return levels.
- **Alg. 1b**: Alg. 1 with n_u ~ Binomial(n, λ̂_u), which adds rate uncertainty. It makes almost no
  difference.
- **Alg. 2** (double bootstrap, u unknown): resample the full data with replacement B2 times,
  rerun EQD on each resample, then run Alg. 1 above each selected û. **B1 = B2 = 200.** Cost:
  B2 × (B·k + B1) GPD fits for each series.
- Payoff: Alg. 1 alone under-covers badly (e.g., 0.61 at nominal 0.80). Alg. 2 reaches nominal
  coverage with CIs about 43–62% wider. On the River Nidd, the CIs widen by ×1.38 at 100 yr and
  ×1.52 at 1000 yr.

### What this means for our pipeline

| Issue | Murphy et al. | Our setting | Action |
|---|---|---|---|
| Estimator | MLE throughout | Proposal specifies L-moments | WS5 has to justify the swap. L-moment fits are closed-form, which also cuts the Alg. 2 cost a lot (below). |
| Sample size | Smallest realistic case is the River Nidd (n = 154). Simulations use n_u in the hundreds to thousands. | ~30–150 candidate peaks per (site, type) | **WS5 must cover n_u ≈ 20–150.** That range is untested in the paper. |
| Grid floor | Up to the 95% quantile | `MIN_TYPE_COUNT` = 20 | Cap the grid so every candidate keeps n_u ≥ 20. Decide whether `MIN_TYPE_COUNT` becomes a grid constraint or stays a post-filter. |
| iid assumption | Assumed | Declustered POT peaks, but with seasonal clustering by water year | In Alg. 2, resample **water years** (blocks), not single peaks, so λ and within-year structure survive. This departs from the paper and needs a sentence of justification. |
| Mixture | Single series | One EQD per type, plus one for the single sample | Thresholds are independent per type. The double bootstrap must resample years *jointly* across types so the mixture CI keeps any dependence between types. |
| Software | Published R code | Our `functions.R` | **Start from their repository**: check our EQD against theirs with MLE first, then swap in L-moments. |

**Compute estimate (Alg. 2, full network).** With k = 20, B = 100 and B1 = B2 = 200, each series needs
200 × (2,000 + 200) = 440k fits. There are about 215 sites × 4 series (3 types + single) × 3 methods
≈ 2,600 series, or about 1.1 × 10⁹ GPD fits. With L-moments that's tens of CPU-hours, which the HPC
handles easily. With MLE it would be roughly 10× more. EQD alone (no CIs) needs about 5 × 10⁶ fits
and runs locally.

## 2. Hamshaw et al. (2026): manual flood-type benchmark

*J. Hydrol. Eng.* 31(4): 04026030, doi:10.1061/JHYEFF.HEENG-6758. Data release: Hamshaw et al.
(2026), doi:10.5066/P13G2ZJW (ScienceBase child item `687a985cd4be020457c7b253`, CC0). Zotero has
this paper twice, as items LQFG9MJQ and UFS9JMHI, with identical PDFs.

### What it is

Experts classified 1,763 **annual-maximum** peaks by hand at 18 gages in 6 basins, as Rainfall,
Snowmelt or Mixed. Mixed has an optional Rain-on-Snow subtype. The experts weighed several lines of
evidence: gridded precipitation and SWE in 1,000-ft elevation bands, precipitation phase from
temperature, daily weather maps, and storm reports.

**Upper Colorado gages: 09047500 (Snake R. nr Montezuma), 09149500 (Uncompahgre R. at Delta) and
09166500 (Dolores R. at Dolores). All three are in our 215 sites.** Basin totals: Rainfall 22%,
Snowmelt 54%, Mixed 18%. In the Upper Colorado, rain-on-snow Mixed events were almost always
monsoonal.

### The thresholds (p. 7, Upper Colorado section, verbatim)

> "A threshold of 80% for the contribution of rain versus snow (based on watershed-average depths)
> as well as a threshold of a minimum of 5–10 mm (0.2–0.4 in.) of rain was found to be indicative of
> a mixed or rainfall classification."

The experts examined accumulation windows of 3, 5, 7, 10 and 14 days, in elevation bands. These
thresholds were **guidance, not a rule**: "final determinations of flood classifications were based
on the domain experts determination given all available evidence." Table S1 (the supplement, which
isn't in Zotero) lists indicators by basin. The data-release metadata gives no numeric rule.

The per-peak justifications show the experts overriding the rain share when precipitation fell as
snow at elevation. One Snowmelt peak had a "rain contribution 58% … but fell as snow at all
elevations" (2002). A Mixed peak had a 73% rain share (2001). Another peak was called Snowmelt
because the rain share "is <20%" (2017).

The paper also says: "flood typing by automated or modeled methods may not reliably differentiate
between snowmelt and mixed events." This bears directly on `mixed_vs_snowmelt_plan.md`.

### Our classifications compared with the benchmark (run 2026-12-16)

111 benchmark annual-maximum peaks fall in WY1986–2022 at the three gages, and 107 of them match one
of our POT peaks within ±1 day. Each method is compared with the expert labels:

| Rule | Agreement | Cohen's κ |
|---|---|---|
| Depth threshold (8-day, 5/10 mm) | 0.47 | — (25% Unclassified) |
| **Current rain fraction: α_r = 0.99, α_s = 0.31** | 0.66 | 0.44 |
| Hamshaw literal: Rainfall α ≥ 0.80, Snowmelt α < 0.20 | 0.64 | 0.44 |
| α ≥ 0.80 → Rainfall, otherwise Mixed if R ≥ 10 mm, else Snowmelt | 0.65 | — |
| α_r = 0.95, α_s = 0.31 | 0.72 | 0.53 |
| α_r = 0.95, α_s = 0.40 (best of the grid tried) | 0.74 | 0.55 |

Current confusion (rows = benchmark, columns = ours):

|  | Mixed | Rainfall | Snowmelt |
|---|---|---|---|
| Mixed (22) | 14 | 0 | 8 |
| Rainfall (23) | **13** | 10 | 0 |
| Snowmelt (62) | 15 | 0 | 47 |

- **α_r = 0.99 is too strict.** The benchmark's Rainfall peaks have median α = 0.988 and lower
  quartile 0.95. 13 of 23 fall just below 0.99 and are labelled Mixed.
- **α_s is roughly right.** The upper quartile of α for benchmark Snowmelt peaks is 0.30.
  Benchmark Mixed peaks spread widely (α from 0.18 to 0.79 across the interquartile range), so no α
  cutoff isolates them.
- **Applying Hamshaw's thresholds literally doesn't help** (κ = 0.44). Their 80%/20% are expert
  heuristics for elevation-banded data with precipitation phase, which our basin-mean WLDAS
  rain/melt fluxes don't capture.
- **The depth-threshold method does worst.** It calls 24 of 62 benchmark Snowmelt peaks Mixed and
  leaves 18 unclassified.

**Caveats:** n = 107 at 3 high-elevation, western-slope gages. Annual maxima only, while our samples
are POT. The experts used different forcing data (Livneh, PRISM, AORC, CONUS404, UA SWE). The gaps
between the top rules come down to a few peaks, so picking the best grid point would be over-fitting.
If the benchmark is used to choose thresholds, use leave-one-site-out validation and state it as
evidence, not optimization.

## 3. Combined depth + fraction rules (added 2026-12-16)

### Literature: who combines a depth and a fraction condition

| Source | Rule | Window / data | Form |
|---|---|---|---|
| Hamshaw et al. (2026), Upper Colorado | 80% rain share plus a minimum of 5–10 mm rain "indicative of a mixed or rainfall classification" | 3–14 d, elevation bands, expert guidance | **Fraction + rain depth** |
| Musselman et al. (2018) | ROS: rain ≥ 10 mm d⁻¹ on SWE ≥ 10 mm, with melt ≥ 20% of rain + melt | Daily, WRF/SNODAS | **Depth + SWE + fraction** |
| Li et al. (2019), after Freudiger et al. (2014) | ROS: rain ≥ 3 mm on SWE ≥ 10 mm, melt ≥ 20% | Daily, VIC | **Depth + SWE + fraction** |
| Huang et al. (2022) | ROS: rain ≥ 25 mm d⁻¹ on SWE ≥ 10 mm, ROS melt ≥ 25%, isothermal pack. Otherwise snowmelt if melt ≥ 50%, else rainfall. | Daily, Livneh-VIC | **Depth + SWE + fraction**, then fraction |
| Stein et al. (2020) | Rain/snow (mixed) if rain and melt are each > ⅓ of the total. Heavy rain/melt set by p90 depths. | 7 d | Fraction, with percentile depths for other classes |
| Kampf & Lefsky (2016) | Rainfall if f_snow < 0.2, snowmelt if > 0.8, otherwise mixed | 7 d | Fraction only |
| Davenport et al. (2020); Yu et al. (2022) | Rainfall R > 10 and M < 5; snowmelt M > 10 and R < 5; ROS both > 5 mm | 8 d | Depth only |

Kampf & Lefsky's 0.2/0.8 cutoffs are the apparent source of Hamshaw's 80% figure. The ROS
literature (Freudiger → Li → Musselman → Huang) consistently defines the mixed class by **rain
depth on an existing snowpack with a minimum melt share**. That is a depth gate on top of a fraction
band.

### Tested against the Upper Colorado benchmark (n = 107, exploratory)

Script: scratch `combo_eval.R`, to be moved into the repo with WS2.6. Every rule uses window totals
over the existing adaptive window. "Dominant" means a peak that fails the Mixed condition goes to
Rainfall if α ≥ 0.5, otherwise Snowmelt.

| Rule | Agree | κ | Mixed recall | Mixed precision | Network Mixed share | Sites with Mixed fittable* |
|---|---|---|---|---|---|---|
| Fraction, current (0.99/0.31) | 0.66 | 0.44 | 0.64 | 0.33 | 24% | 180 |
| Fraction, new (0.95/0.31) | 0.72 | 0.53 | 0.59 | 0.39 | 19% | 157 |
| **Band [0.31, 0.95) + R ≥ 5 mm** | **0.76** | **0.59** | 0.59 | **0.48** | 13% | 91 |
| Band + R ≥ 10 mm | 0.76 | 0.59 | 0.55 | 0.50 | 9% | 52 |
| Band + R ≥ 5 and M ≥ 5 | 0.73 | 0.54 | 0.41 | 0.43 | 7% | 35 |
| ROS Li/Freudiger (R ≥ 3, SWE ≥ 10, melt ≥ 20%) | 0.66 | 0.46 | 0.36 | 0.32 | 9% | — |
| ROS Musselman (R ≥ 10, SWE ≥ 10, melt ≥ 20%) | 0.70 | 0.51 | 0.32 | 0.37 | 5% | — |
| Stein (each > ⅓) | 0.68 | 0.46 | 0.23 | 0.31 | 8% | — |
| Kampf & Lefsky (0.8/0.2) | 0.64 | 0.44 | 0.45 | 0.29 | 17% | — |

\*Out of 215 sites, the number with at least max(20, n qualifying years) eligible Mixed peaks: the
interim rate rule's requirement. This approximates Script 7, which gives 197 for the current rule
where this gives 180. Under EQD with `MIN_TYPE_COUNT` = 20, more sites would qualify.

**Reading.** A rain-depth gate on the fraction band (the Hamshaw form) gives the best agreement. It
raises Mixed precision from 0.39 to 0.48 with no loss of recall. It also gives Mixed a physical
definition (rain fell, and the snowpack contributed) instead of a median split, which answers the
circularity concern in `mixed_vs_snowmelt_plan.md`. Daily ROS definitions that require SWE do worse
on 7–14-day windows: Mixed recall falls to about 0.3. **The cost: Mixed becomes rarer, and the
number of sites where Mixed can be fitted drops sharply (157 → 91 at R ≥ 5).** Precision is still
only about 0.5, which fits Hamshaw's warning that Mixed versus Snowmelt is hard to type
automatically.

## 4. Decisions

**Decided (2026-12-16, user):** L1 α_r = 0.95. L2 α_s becomes a fixed value checked against the
benchmark, leaving out one site at a time. L3 the benchmark becomes the standard validation check
(WS2.6).

**Decided (2026-12-16, user):**

- **Three primary classification methods**, each with its own sensitivity analysis:

  | Method | Key | Default rule | Precedent |
  |---|---|---|---|
  | Depth threshold | `depth_thresh` | 8-day window. Rainfall R > 10, M < 5. Snowmelt M > 10, R < 5. Mixed R > 5, M > 5. Otherwise Unclassified. (Unchanged.) | Davenport et al. (2020); Yu et al. (2022) |
  | Rain fraction | `frac_thresh_3class` | Adaptive window. Rainfall α ≥ 0.95. Mixed α_s ≤ α < 0.95. Snowmelt α < α_s. α_s fixed, chosen against the benchmark. | Kampf & Lefsky (2016) |
  | Combined (fraction + depth) | new, e.g. `frac_depth_3class` | Rainfall α ≥ 0.95. Mixed α_s ≤ α < 0.95 **and** R ≥ 5 mm. Band peaks below 5 mm go to the dominant source (α ≥ 0.5 → Rainfall, else Snowmelt). Snowmelt otherwise. | Hamshaw et al. (2026); ROS literature (Freudiger, Li, Musselman, Huang) |

- C1 the rain-depth gate is 5 mm, with 10 mm as a sensitivity case. C2 band peaks that fail the gate
  go to the dominant source. C3 no SWE in the primary rules; a Rain-on-Snow subtype is possible
  later. C4 **the depth threshold stays a primary method** (a change from the recommendation, on the
  strength of its precedent). Its benchmark agreement (0.47) is reported as a finding, not used to
  demote it.
- The 2-class (Rainfall vs Snow-influenced) variant stays a derived diagnostic for the Mixed vs
  Snowmelt question, not a fourth primary method.

**Sensitivity grids (WS4.2), one for each method:**
- Depth: the R/M thresholds (5/10 mm and neighbours) and the window (8 d versus adaptive).
- Rain fraction: α_r ∈ {0.90, 0.95, 0.99}, α_s across the benchmark-supported range, plus the
  network median as the AGU-era reference.
- Combined: R_min ∈ {3, 5, 10} mm, crossed with α_r and α_s.

**Still open:** C5, whether fewer Mixed-fittable sites are acceptable. Revisit under EQD.

### α_s calibration, leaving out one benchmark site at a time (2026-12-16)

Grid α_s = 0.15–0.60 in steps of 0.01, with α_r = 0.95. Each fold picks the α_s with the highest κ
on two sites and is scored on the third.

| Method | Pooled best α_s | Within 0.02 κ of best | α_s chosen per fold | Held-out agreement, chosen vs 0.31 |
|---|---|---|---|---|
| Rain fraction | 0.52 (κ 0.62) | 0.49–0.54 | 0.49, 0.52, 0.52 | 0.83/0.72/0.78 vs 0.77/0.67/0.72 |
| Combined (R ≥ 5) | 0.52 (κ 0.66) | 0.49–0.54 | 0.52, 0.52, 0.52 | 0.83/0.81/0.78 vs 0.83/0.72/0.72 |

**Candidate default α_s = 0.50.** It is stable across folds, and rounding to a physically
interpretable value avoids fitting to the grid. It matches Huang et al. (2022), who call a peak
snowmelt-driven when melt is ≥ 50% of the input. Network effect, with fittable-site counts under
the interim rate rule:

| Method, α_s | Benchmark agreement (κ) | Network share R/M/S | Sites fittable R/M/S |
|---|---|---|---|
| Fraction, 0.31 | 0.72 (0.53) | 0.57/0.19/0.24 | 210/157/166 |
| **Fraction, 0.50** | 0.78 (0.61) | 0.57/0.14/0.29 | 210/**102**/184 |
| Combined, 0.31 | 0.76 (0.59) | 0.61/0.13/0.26 | 212/91/177 |
| **Combined, 0.50** | 0.79 (0.64) | 0.61/0.10/0.29 | 212/**54**/184 |

With α_s = 0.50, the fraction and combined rules agree with the benchmark almost equally well
(κ 0.61 vs 0.64). They differ mainly in how many sites keep a fittable Mixed class. Decide α_s
together with C5.

## 5. Decisions this raises (from §1–2)

| # | Decision | Options |
|---|---|---|
| L1 | Default α_r | Keep 0.99 · **0.95 (benchmark-supported)** · 0.80 (Hamshaw literal) |
| L2 | Default α_s | Keep the network median (0.31) · **a fixed value, 0.31–0.40, chosen against the benchmark** · 0.20 (Hamshaw literal) |
| L3 | Role of the benchmark | **Validation and threshold evidence (WS2.6, promoted from optional)** · validation only |
| L4 | EQD estimator | **L-moments per the proposal, gated on WS5, with MLE via Murphy's code as the reference** · MLE as in the paper |
| L5 | Alg. 2 resampling unit | **Water-year blocks, joint across types** · individual peaks (as in the paper) |

A fixed α_s (L2) also changes `mixed_vs_snowmelt_plan.md`. Mixed and Snowmelt would no longer be
equal in size by construction, and the permutation tests (A2/A3) stay as planned.

## 6. Source audit of default thresholds (2026-12-16)

Principle (user, 2026-12-16): defaults need external motivation, meaning a published rule. Values
tuned on our data, or kept only for continuity, go to the sensitivity grid.

| Default | Value | Source | Status |
|---|---|---|---|
| Candidate POT threshold | Median daily max | Yu et al. (2022) | ✓ |
| Peak independence | θ = 5 + ln(A mi²), 75% recession | USWRC (1976); Lang et al. (1999) | ✓ |
| `MIN_TYPE_COUNT` | 20 | Yu et al. (2022): "If the number of a particular type is less than 20, it is neglected" | ✓ |
| Interim FFA threshold | k = max(20, n years) | Yu et al. (2022) selection rule. EQD replaces it (Murphy et al. 2025). | ✓ (interim) |
| Depth method | 8 d; 5/10 mm | Davenport et al. (2020); Yu et al. (2022) | ✓ |
| Combined depth gate | R ≥ 5 mm | Hamshaw et al. (2026), 5–10 mm; Davenport 5 mm | ✓ |
| **α_r (fraction)** | 0.95 (agreed earlier today) | **None: taken from the benchmark quartile** | ✗ belongs in the sensitivity grid |
| **α_s (fraction)** | 0.50 (agreed earlier today) | Huang et al. (2022). **But in Huang, 0.5 separates snowmelt- from rainfall-driven floods; their Mixed (ROS) class is defined separately with SWE.** Using it as the Mixed/Snowmelt boundary repurposes it. | Weak |
| **Fraction window** | Adaptive, 5 + ln A d | Reuses the independence time θ. No published antecedent-window source. | ✗ |
| Noise floor; WLDAS completeness | 0.1 mm; 90% of window days | Data-quality guards, not classification thresholds | State as data QC |
| Station screen | May–Sep ≥ 90% observed, ≥ 95% approved, ≥ 20 yr | Data-quality design (D-E) | State as data QC |

### Published packages taken whole (benchmark n = 107; fittable counts under the interim rule)

| Rule | κ | Mixed recall / precision | Network share R/M/S | Mixed fittable |
|---|---|---|---|---|
| **Kampf & Lefsky (2016) as published: 7 d, Rainfall α ≥ 0.8, Snowmelt α < 0.2** | 0.54 | 0.50 / 0.38 | 0.64/0.15/0.21 | 124 |
| Same, adaptive window | 0.44 | 0.45 / 0.29 | 0.64/0.17/0.20 | 142 |
| **Kampf & Lefsky + Hamshaw R ≥ 5 mm, 7 d** | 0.57 | 0.45 / 0.56 | 0.67/0.07/0.26 | 40 |
| Same, adaptive window | 0.49 | 0.45 / 0.34 | 0.66/0.10/0.24 | 65 |
| α_r 0.99 ("negligible snowmelt") / α_s 0.5, adaptive | 0.51 | 0.59 / 0.38 | 0.52/0.19/0.29 | 151 |
| α_r 0.95 / α_s 0.5, adaptive (benchmark-tuned) | 0.61 | 0.55 / 0.48 | 0.57/0.14/0.29 | 102 |

The benchmark-tuned rule still scores highest, as expected of a rule tuned on the benchmark. Taken
whole, Kampf & Lefsky's published 7-day rule comes within κ ≈ 0.07 of it, and it keeps more
Mixed-fittable sites (124 vs 102). Kampf & Lefsky is also the method's existing citation, from the
Colorado Front Range, and Hamshaw's Upper Colorado experts used the same 80% figure.

## 7. Decisions after the audit (2026-12-16, user)

- **Rain fraction default: α_r = 0.80, α_s = 0.20** (Kampf & Lefsky 2016; Hamshaw et al. 2026's
  80%). This supersedes §4's 0.95/0.50, which move to the sensitivity grid along with 0.99 and ⅓.
- **The adaptive window (5 + ln A) is not a default.** It has no published precedent, so it is
  presented as a candidate improvement and tested in the sensitivity analysis.
- **All three methods share one fixed window.** That way differences between methods reflect the
  rules, not the windows (key question Q2).

### Window: 7 or 8 days?

The sources count windows differently. Davenport et al. (2020): "an 8‐day response window … begins
7 days before the streamflow peak and ends on the day of the streamflow peak." Yu et al. (2022)
adopt it. Kampf & Lefsky (2016): "7 day periods leading up to and including the day of peak flow."
Stein et al. (2020) also use 7 d. **The two differ by one day before the peak.**

Benchmark (n = 107), all at α 0.8/0.2 and R ≥ 5 mm:

| Window | Depth agree | Fraction agree (κ) | Combined agree (κ) | Depth Unclassified (network) | Mixed fittable D/F/C |
|---|---|---|---|---|---|
| 7 d (6 before + peak) | 0.52 | 0.71 (0.54) | 0.74 (0.57) | 46% | 56/124/40 |
| 8 d (7 before + peak) | 0.47 | 0.65 (0.45) | 0.71 (0.52) | 43% | 77/133/47 |

The 7-day window agrees slightly better for all three methods, but the gap is a handful of peaks.
Under the external-motivation principle, it is a result to report, not a reason to choose.

**Decided (2026-12-16, user): 8-day window** (7 days before + peak day; Davenport et al. 2020,
Yu et al. 2022) for all three methods. The 7-day window (Kampf & Lefsky 2016; Stein et al. 2020)
and the adaptive window go in the sensitivity analysis.

## 8. Research framing for M2+ (user draft, 2026-12-16)

- **(a) Classification:** how do the three methods compare, and how sensitive are the results to
  their thresholds? Uses the three primary methods, the per-method threshold grids, the
  Hamshaw benchmark, and the Mixed vs Snowmelt analysis.
- **(b) Antecedent window:** does the data support a dynamic window length based on catchment size
  (5 + ln A), and how does it change the results? Compare it with the fixed 8-day (and 7-day)
  window, using the benchmark and the FFA outcomes.
- **(c) Frequency analysis:** EQD threshold selection (Murphy et al. 2025, gated on the WS5
  simulation study), double-bootstrap uncertainty, and the mixture vs single-sample comparison.

### Defaults (final)

| Method | Window | Rule | Source |
|---|---|---|---|
| Depth threshold | 8 d | Rainfall R > 10, M < 5; Snowmelt M > 10, R < 5; Mixed R > 5, M > 5; else Unclassified | Davenport et al. (2020) |
| Rain fraction | 8 d | Rainfall α ≥ 0.80; Mixed 0.20 ≤ α < 0.80; Snowmelt α < 0.20 | Kampf & Lefsky (2016) |
| Combined | 8 d | As rain fraction, but Mixed also requires R ≥ 5 mm; band peaks below 5 mm go to the dominant source (α ≥ 0.5 → Rainfall) | Hamshaw et al. (2026) |
