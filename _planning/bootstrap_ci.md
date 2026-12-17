# Bootstrap confidence intervals for the FFA (WS3.5)

Status: design written 2026-12-17, before any results.

## Questions

1. How uncertain is each return level (single sample, each type, mixture)?
2. Is the mixture vs single-sample difference larger than that uncertainty?
3. What is the sampling variance of each site's ξ? (Needed for shape option C.)

## Design

- **Resample water years, not peaks.** Draw N qualifying years with replacement and keep
  all their peaks, unclassified included. Murphy et al. (2025) resample single values. Years
  keep within-year clustering and make the number of peaks (λ) vary.
- **Same years for everything at a site:** all types, the single sample and all three
  methods. Differences (mixture vs single; method vs method) are then paired.
- **Redo EQD in every resample,** so threshold choice is part of the uncertainty.
- **Fixed set of types.** A resample refits the types fitted in the original data. If a
  type falls below 20 peaks in a resample, all its peaks are used (candidates need
  min(20, n) excesses). Dropping it would remove its floods from the mixture; redrawing
  would favour resamples with many peaks of that type.
- **Percentile intervals.** Draws are kept, so the level can be changed.
- **Key output:** the interval of log(Q_mixture / Q_single) at each site.

## One layer or two? (settled below: two)

Murphy et al.'s Algorithm 2 adds a second layer: from each resample's fit, simulate new
excesses and refit (B2 = B1 = 200). Resampling already makes σ and ξ vary, so the second
layer may count parameter uncertainty twice. They compare Algorithm 2 only with methods
that hold the threshold fixed, not with resampling alone.

**Test** (`_scripts/ws5b_bootstrap_coverage.R`): simulated series with known return levels
(WS5 cases A and B, three shapes, 31 years, mean pool 40, 80, 160), plus mixtures of two
types. Count how often each interval contains the truth.

**Rule, set before the run:** use the method whose 95% intervals cover closest to 95% on
average over the cells, at 100 and 500 yr. If they are within 2 points of each other, use
the narrower one. If neither reaches 90%, stop and review before the network run.
For var(ξ), use the one-layer draws in either case.

*Added after a 4-replicate smoke test, before the full run:* the one-layer intervals missed
the truth on the high side only, so two standard corrections of the one-layer draws were
added as candidates (log-scale basic interval; Efron's bias-corrected percentile). The
rule is unchanged.

### Result (2026-12-17; 5,500 simulated series, 250 per cell)

**Two layers, as published.** The layers do different jobs (user): the outer one carries
threshold uncertainty, the inner one GPD parameter uncertainty given the threshold. The
outer layer alone cannot do both. Coverage of nominal 95% intervals:

| Method | 100 yr | 500 yr |
|---|---|---|
| Two layers (Murphy et al. Alg. 2) | **0.94** | **0.93** |
| Threshold fixed (Alg. 1) | 0.86 | 0.85 |
| Outer layer only | 0.78 | 0.78 |
| Outer only, log-basic / bias-corrected | 0.78 / 0.78 | 0.73 / 0.77 |

- Mixtures do as well as single series (0.95 and 0.94).
- **Coverage depends on the tail.** ξ = −0.15: 0.98–1.00 (too wide). ξ = 0.10: 0.91–0.99.
  ξ = 0.35: 0.80–0.94 at 100 yr, 0.75–0.94 at 500 yr. So intervals at heavy-tailed
  sites are too short.
- **Misses are always on the high side:** the true level was above the interval, never
  below it. Upper limits are the less reliable end.
- Intervals are wide: at ξ = 0.35 the 500-yr upper limit is typically 7–11 times the lower.

## Interval for the mixture / single-sample ratio

Alg. 2's inner layer simulates the single sample and each type separately, so their inner
errors are unrelated, although the real estimates share the same peaks. That should make
the ratio's interval too wide. Candidates:
- `outer`: outer layer only (paired by construction);
- `indep`: Alg. 2 inner layer (unpaired);
- `paired`: inner layer resamples years from each outer resample and refits every curve at
  its selected threshold (nonparametric, paired).

**Test** (`_scripts/ws5c_ratio_coverage.R`): one population split at random into two
"types", so the two models have the same truth and the ratio should be 1. Count how often the
95% interval excludes 1 (false differences).

**Rule, set before the run:** use the method whose false-difference rate is closest to 5%
without exceeding 7.5% on average at 100 and 500 yr; if several qualify, the narrowest.
If none qualifies, report the ratio with the most conservative and say so.
