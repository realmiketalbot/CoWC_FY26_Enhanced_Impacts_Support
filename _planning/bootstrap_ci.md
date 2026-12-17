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

### Result (2026-12-17; 2,400 simulated series)

| Method | False differences, 100 / 500 yr | Mean width (log), 100 / 500 yr |
|---|---|---|
| `outer` | 0.1% / 0.3% | 0.50 / 0.88 |
| `paired` | 0 / 0 | 0.63 / 1.08 |
| `indep` (Alg. 2) | 0 / 0 | 1.51 / 2.24 |

**Rule outcome: `outer`.** It is far more cautious than the 5% target, so it will miss
real differences. The test says nothing about coverage when the true ratio is not 1, and
the outer layer alone under-covers return levels, so `paired` is kept alongside.

**Unexpected: splitting alone raises the estimate.** With types assigned at random, the
median mixture / single ratio was 1.03 at 100 yr and 1.08 at 500 yr (above 1 in 65% and 72%
of series). A ratio above 1 is therefore not by itself evidence that flood type matters.

## Shuffled-label baseline (added after seeing the result above)

`_scripts/checks/permutation_ratio.R` shuffles type labels within each site and refits the
types, giving the ratio expected from splitting alone at that site. Readings, fixed before
the run:
- **Network:** flood type matters on average if the observed median ratio is above the 95%
  range of shuffled network medians (shuffles are independent by site, so spatial
  dependence is ignored and that range is somewhat narrow).
- **Sites:** two-sided p < 0.05, with the count compared to the 5% expected by chance, and
  the count at a 10% false discovery rate.

### Result (2026-12-17; 400 shuffles, 512 site x method pairs)

Median mixture / single ratio across sites, with the 95% range of shuffled medians:

| Method (sites) | 100 yr observed | shuffled | 500 yr observed | shuffled |
|---|---|---|---|---|
| Depth (136) | 1.03 | 1.16 (1.12–1.22) | 1.24 | 1.48 (1.37–1.63) |
| Rain fraction (189) | 1.08 | 1.13 (1.10–1.16) | 1.28 | 1.32 (1.25–1.40) |
| Combined (187) | 1.04 | 1.09 (1.07–1.12) | 1.12 | 1.22 (1.17–1.28) |

Sites with p < 0.05, above / below their own shuffled range (about 2.5% each by chance:
3.4, 4.7, 4.7 sites): 100 yr 6/23, 10/22, 9/19; 500 yr 7/28, 15/27, 13/26.
At a 10% false discovery rate: 100 yr 0, 11, 0; 500 yr 14, 23, 19.

- **The network reading is not met.** No method's median ratio is above the shuffled range
  at 100 or 500 yr; five of six are below it (rain fraction at 500 yr is inside).
  The average excess of the mixture over the single sample is no evidence for flood type.
- **Flood type is not irrelevant.** More sites differ from their shuffled range than chance
  allows, mostly on the low side: real types raise the estimate less than arbitrary ones.
- **Not shown:** that the mixture is biased high with the real types, or that the single
  sample is right. Shuffling measures the effect of arbitrary splits only.
- The pattern holds for rain fraction and combined at sites where < 5% of peaks are left out
  of the mixture. Depth leaves out a median 32% (unclassified or too few to fit), so its
  ratio also reflects missing floods. That may be why its 10-yr ratio is above the shuffled
  range (0.99 vs 0.92) though both are below 1; not tested.
- Shuffles are independent by site (ranges somewhat narrow) and ignore clustering of types
  within years.

## Network intervals (Script 7c)

1,000 resamples at 215 sites. Every fitted curve has an interval from 5 to 500 yr; 547 of
2,659 have none at 2 yr (level below the threshold in > 5% of draws). Median upper / lower:
single sample 3.8–3.9 (100 yr), 6.8–6.9 (500 yr); mixture 3.7–4.2 and 7.9–9.4.
Ratio intervals excluding 1 (`outer`), mixture higher / lower: 100 yr depth 8/5, fraction
5/1, combined 1/3; 500 yr 18/4, 15/1, 11/3. These compare with 1, which the shuffled
baseline shows is the wrong reference for the upward direction. `lo`/`hi` in Script 7's
outputs are still NA; the intervals are in `_data/ffa_ci_pgpd.rds`.
