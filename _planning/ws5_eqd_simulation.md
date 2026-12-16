# WS5: EQD threshold selection at this network's sample sizes

Status: design fixed 2026-12-16; first run 2026-12-16 (results below).
Script: `_scripts/ws5_eqd_simulation.R` → `_data/ws5/ws5_results.rds`, `ws5_summary.rds`.

## Why

Murphy, Tawn & Varty (2025) validated EQD with MLE fits on samples of
480–2,400. Two things are untested for us:

1. **Sample size.** Our per-site, per-type pools of POT peaks are much smaller
   (from the M2 outputs; medians across sites):

   | method | rainfall | snowmelt | mixed |
   |---|---|---|---|
   | depth | 99 | 38 | 27 |
   | fraction | 147 | 56 | 39 |
   | combined | 155 | 75 | 19 |

   The 10th percentiles fall to 3–70 peaks. With the `min_count = 20` floor,
   a pool of 40 leaves EQD only the lower half of its candidate grid.
2. **Estimator.** The proposal fits the GPD by L-moments. EQD with L-moments is
   much cheaper than with MLE (a closed form versus an iterative optimizer), which matters for the bootstrap CIs
   (about 10⁹ fits network-wide), but it has not been validated.

## Questions

- Q1. Does EQD reduce 100- and 500-yr return-level error compared with the
  interim rule (top max(20, N) peaks, N = qualifying years)?
- Q2. Inside EQD, L-moments or MLE? And for the final fit after selection?
- Q3. Below what pool size is EQD no better than the interim rule (a
  candidate `min_count` / fallback rule for Script 7)?

## Design

- **Data-generating cases**, from Murphy et al. Sec. 6, scaled down. True
  threshold u0 = 1; tail above u0 is GPD(σ = 0.5, ξ).
  - A (their Cases 1–3): 1/6 of the sample is a U(0.5, 1) body below u0, with a sharp break.
  - B (their Case 4): no sharp break. Values below u0 come from the same
    GPD, kept above a Beta(1, 2) censoring level, and 27.9% of the sample lies above u0.
- **Shapes** ξ ∈ {−0.15, 0.10, 0.35}: about the 25th, 50th and 75th
  percentiles of the shapes fitted in Script 7 (−0.14, 0.09, 0.35).
- **Pool sizes** n ∈ {40, 80, 160, 320}, covering the medians above.
- **Record length** N = 35 years (network median of qualifying years 32, max 37).
- **Methods**
  - `interim_lmom`: the current Script 7 rule, fit by L-moments.
  - `eqd_lmom`: EQD selection and fit by L-moments.
  - `eqd_mle`: EQD selection and fit by MLE (the paper's method).
  - `eqd_mle_fit_lmom`: MLE selection, then an L-moment fit (what Script 7
    would do if the threshold came from the paper's method).
- EQD settings are the paper's defaults: B = 100, m = 500, candidates at the
  0–95% sample quantiles in 5% steps; `min_count = 20`.
- **Metric:** error in the annual return level, log(x̂_T / x_T), at T = 100
  and 500 yr, using the same Poisson–GPD link as `pgpd_quantile`. Summaries
  per cell: bias, RMSE, median |error|, failure rate.
- 200 replicates per cell; 2 × 3 × 4 = 24 cells; 4,800 series. Seeded
  (L'Ecuyer, 20261216).

## Decision rule (set before the full run; only a 2-replicate smoke test had been seen)

- **Adopt EQD in Script 7** if `eqd_lmom` (or `eqd_mle_fit_lmom`) has lower
  RMSE than `interim_lmom` at T = 100 and 500 in most cells at n ≥ 80.
- **Estimator inside EQD:** L-moments unless MLE selection lowers RMSE by
  more than about 10% in most cells. The cost difference makes this the bar.
- **Small pools:** the smallest n at which EQD stops beating the interim rule
  sets the fallback: below it, use the interim rule.

## Limitations

- Return-level truth assumes the expected tail count; the Poisson rate is
  estimated from the same sample, as in Script 7.
- The cases are generic shapes, not fitted to our flows. A follow-up could
  resample from real site series.
- Independence between types and declustering are not tested here.

## Results (run 2026-12-16; 4,800/4,800 series, 7.6 min on 12 cores, no failures)

Error is log(x̂/x), so an RMSE of 0.20 means roughly ±20%. The Monte Carlo
standard error of each cell's RMSE is about 5% of its value, so differences
under about 10% within a single cell are noise. Read the counts across cells.

**Q1: EQD vs interim rule. Adopt EQD.** EQD with L-moments has the lower RMSE in
13/18 cells at T = 100 and 15/18 at T = 500 (n ≥ 80), which meets the rule.
Median RMSE ratio, EQD-L / interim:

| n | T = 100 | T = 500 |
|---|---|---|
| 40 | 0.85 | 0.85 |
| 80 | 0.92 | 0.86 |
| 160 | 0.98 | 0.89 |
| 320 | 0.89 | 0.76 |

The interim rule wins mainly at ξ = 0.35 (both cases) and in Case B at
ξ = 0.10 with n ≥ 160, i.e. heavy tails without a sharp break, where every
method's error is large (RMSE 0.23–0.82).

**Q2: estimator. Keep L-moments.** MLE selection beats L-moment selection by
more than 10% in 13/48 cells, all at n ≥ 80 and 12 of them at n ≥ 160. The
median ratio is 1.03, 0.97, 0.90, 0.89 for n = 40, 80, 160, 320, so the rule
is not met. MLE selection followed by an L-moment fit is 5–7% better than
EQD-L in the median, within noise per cell, and it costs as much as MLE.

**Q3: small pools. No fallback needed above `min_count`.** EQD-L still beats
the interim rule at n = 40 (10/12 cells, median ratio 0.85). The interim rule
remains only where EQD has no candidate with 20 excesses, i.e. pools under 20.

**Caveat: bias.** All methods underestimate here, and EQD more than the
interim rule. Median bias is −6% (EQD-L) vs −3% (interim) at T = 100, and
−12% vs −8% at T = 500. EQD-MLE is the worst (−10%, −17%). EQD's lower RMSE
comes from lower variance, not lower bias. For design floods, underestimation
is the non-conservative direction, so this should be reported alongside the
mixture results and examined before the bootstrap CIs are built.

**Proposed next step:** wire `select_threshold_eqd(estimator = "lmom")` into
Script 7 per site and type, falling back to the interim rule only for pools
under 20. Report how many fits use each, and compare return levels against
the current outputs.

## Applied in Script 7 (2026-12-16)

EQD with L-moments now sets every fitting threshold. Candidates are the site's
POT candidate threshold plus the 0–95% sample quantiles; there is no fallback
rule. `FFA_THRESH_RULE=rate` reproduces the M1/AGU outputs exactly. The same
2,777 fits are produced, and two runs give identical outputs (fixed seeds).

- Peaks per fit: median 77 (types 58, single sample 139) vs 31 under the interim rule.
- 648 of 2,777 fits (23%) chose the lowest candidate, i.e. all peaks in the pool.
- Return levels (EQD / interim, median): types 1.00 at 100 yr and 500 yr;
  single sample 1.05 and 1.09; mixture 1.02 and 1.06. The 500-yr IQRs are wide (0.84–1.53).
- 2-yr quantiles are undefined (NA) for 155 curves vs 34, where EQD picks a
  high threshold with fewer than ~0.7 exceedances per year.
- **The mixture vs single-sample contrast shrinks.** Share of sites with
  mixture ≥ single at 100 yr, interim → EQD: depth 0.81 → 0.57, fraction
  0.88 → 0.65, combined 0.79 → 0.61. Median ratio at 500 yr: depth 1.60 → 1.24,
  fraction 1.51 → 1.28, combined 1.27 → 1.12. Most of the change comes from the
  single-sample fit, which the interim rule fitted to only the top ~31 of
  several hundred peaks.

## Follow-up checks (2026-12-16)

**"L-moments are invalid" warning.** One curve: 09019500 (Colorado River near
Granby, regulated, below Lake Granby), combined method, Mixed type, 23 peaks.
The peaks are bimodal (7 at 1,980–2,520 cfs, 16 at 75–153 cfs; likely
spills vs. base releases). lmomco rejects the sample, and `fit_pgpd()`
returns NULL, so the curve is **silently dropped**. The site's combined
mixture is then built from Rainfall and Snowmelt only, although 6 of its 7
largest peaks are Mixed. This also happened under the interim rule.
Fixed (2026-12-16): Script 7 logs every fit attempt to `_data/ffa_fit_log.rds`
and builds no mixture when a type with ≥ 20 peaks failed. In the current
run this is the only failure, and only this site's combined mixture is removed.

**Very heavy tails.** Fits with ξ > 0.5 (infinite variance): 466 of 2,777 at 105
sites under EQD, vs 311 under the interim rule. Their regulated share (0.69)
matches the network's (0.68), so regulation is not the driver. Many are flashy
Front Range, foothill and plains streams and arroyos.

**Lowest-candidate picks.** The 648 fits where EQD took the lowest candidate
are the heavy-tailed series. Their median ξ is 0.38 under EQD and was
already 0.26 under the interim rule with only the top 31 peaks; for other fits
it is 0.02. 32% of them have ξ > 0.5, against 12% of the other fits. Of the 248
fits that newly exceed ξ = 0.5 under EQD, 44% are lowest-candidate picks.
So EQD's low picks fall mostly on series that already look heavy-tailed.
Open: whether to constrain the shape (e.g. a prior or penalty, as in
Martins & Stedinger 2000, or a regional shape) before the bootstrap CIs.
