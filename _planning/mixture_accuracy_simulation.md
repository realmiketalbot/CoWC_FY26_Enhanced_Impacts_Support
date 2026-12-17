# Mixture or single sample: which is closer to the truth? (WS6)

**Status: design approved by the user and run 2026-12-17. Results at the end.** Before the
run only short timing trials were done; their estimates were not looked at.

## Question

When flood types really differ, at record lengths like ours, does fitting each type
separately give more accurate 100- and 500-yr floods than one fit to all peaks?

Why now: shuffled labels raise the mixture estimate as much as real ones or more
(`bootstrap_ci.md`), so the mixture / single ratio cannot show which estimate is better.

## Simulated sites

Each has 31 years and known flood types, so the true 100- and 500-yr floods are known.

| Setting | Values | Source |
|---|---|---|
| Peaks per record | 140, 250, 410 | our 10th, 50th, 90th percentiles |
| Types (share of peaks) | Rainfall + Snowmelt (70/30); plus Mixed (50/30/20) | median shares, combined method |
| Rainfall tail shape ξ | 0.30 | our median, 0.32 |
| Snowmelt tail shape ξ | 0.30 (same), 0.15, **0** (typical), −0.20 (strong contrast) | our median, about 0; the others are assumed |
| Mean flood size, rain / snow | 0.45, **0.70**, 1, 1.75 | close to our quartiles and median; 1 = same size |
| Below the threshold | sharp break, or gradual (WS5 cases A, B) | Murphy et al. (2025) |

Mixed has a shape midway between the other two and a mean 1.4 times Snowmelt's (observed
1.2–1.5), except at size ratio 1, where all are equal. All combinations: 192 cells x 500 sites.

ξ contrasts come from medians across sites: single-site fits are too noisy (standard error
0.23–0.35) to give the true spread.

## Estimates compared at each simulated site

All use Script 7's method (EQD, L-moments, types under 20 peaks left out).

1. Single sample.
2. Mixture, correct labels: the best case.
3. **Mixture, realistic label errors:** labels changed at the rates at which our combined
   method disagrees with the expert benchmark (107 peaks). The main comparison.
4. Mixture, shuffled labels.

## Measure

Root-mean-square error of log(estimate / truth), which counts a factor of 2 too high and 2 too
low equally. Average bias is reported beside it, because being too low is the worse
error for flood hazard.

## Decision rule

Typical site: snowmelt ξ = 0, size ratio 0.70, 250 peaks; both type sets and both threshold
cases pooled (2,000 sites). Compare estimate 3 with estimate 1 at 100 yr, with a
bootstrap 95% interval for the ratio of the two errors:

- **entirely below 1:** separating types is more accurate at a typical site;
- **entirely above 1:** it is less accurate;
- **includes 1:** no detectable difference.

500 yr is reported the same way, as secondary. The other cells are descriptive: they show
where the answer changes (contrast, record size, label errors). If estimates 2 and 3
disagree, label errors are the reason.

**Realism check:** at the typical site, compare the simulated median ratios with the combined method's (1.04
real labels, 1.09 shuffled, at 100 yr). If the simulation does not put real labels below
shuffled ones, it misses something about our sites, and the result is reported with that warning.

## Limits

- Types are independent and peaks fall in random years; real types cluster within years.
- Label errors come from 3 gages and do not depend on flood size.
- Each true tail is exactly a GPD above a common threshold, so a pool of different types is not
  exactly a GPD. This favours the mixture.

Script: `_scripts/ws6_mixture_accuracy.R`; about 35 minutes.

## Results (2026-12-17; 96,000 simulated sites, no failures)

**Typical site (2,000 sites).** Error relative to the single sample (ratio of RMSEs, 95% interval):

| Mixture | 100 yr | 500 yr |
|---|---|---|
| **Realistic label errors** | **1.00 (0.99–1.02)** | **1.04 (1.02–1.06)** |
| Correct labels | 1.04 (1.02–1.06) | 1.09 (1.07–1.11) |
| Shuffled labels | 1.00 (0.98–1.01) | 1.03 (1.01–1.05) |

Single-sample RMSE: 0.29 log units at 100 yr, 0.44 at 500 yr. Mean bias (log), single / realistic
mixture: +0.01 / +0.03 at 100 yr, +0.01 / +0.09 at 500 yr.

- **Decision rule, 100 yr: no detectable difference.** 500 yr (secondary): the mixture is
  slightly less accurate.
- **Label errors are not the reason.** Correct labels do worse than realistic ones here.
- **Across all 192 cells** (realistic labels; better / unclear / worse): 51/117/24 at 100 yr,
  31/102/59 at 500 yr. Median error ratio 0.99 and 1.01; range 0.86–1.12 and 0.78–1.34.
  Intervals are per cell, not adjusted for the number of cells.
- **Where separating helps most:** bounded snowmelt tail (−0.20) with rain floods as large as or
  larger than snowmelt floods: 4–6% lower error at 100 yr with realistic labels, 5–8% with
  correct ones. Shuffled labels also gain 4% there, so part of the gain is not about type.

**Realism check: failed.** At the typical site the simulated median ratios are 1.02 (real labels)
and 1.01 (shuffled) at 100 yr; ours are 1.04 and 1.09. Real labels fall below shuffled ones in
97 of 192 cells, mostly where snowmelt floods are larger than rain floods, but the shuffled
ratio reaches 1.08 at most. So the simulated typical site misses something about our sites, and
the result carries that warning. In the 97 cells that do show our ordering the median
error ratio is similar: 1.00 at 100 yr, 1.03 at 500 yr.
Possible causes, untested: a wide mix of sites, types clustered in years, tails that are
not exactly GPD, a few very large floods.
