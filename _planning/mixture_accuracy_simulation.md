# Mixture or single sample: which is closer to the truth? (WS6)

**Status: design for review, 2026-12-17. Not run.** Only a short timing trial was done;
its estimates were not looked at.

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
