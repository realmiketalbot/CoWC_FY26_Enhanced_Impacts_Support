# Manuscript notes

Points to carry into the paper. Details and numbers live in the linked planning docs.

## Comparison with expert flood types (user: include, 2026-12-17)

**Source.** Hamshaw et al. (2026), manual flood types; data in `_data/benchmark/`. 107
annual-maximum peaks (WY 1986–2022) at **three** Upper Colorado gages (09047500, 09149500,
09166500), matched to our peaks within ±1 day. Computed by `benchmark_agreement()`.

**Result at the defaults** (8-day window; Unclassified counts as disagreement):

| Method | Agreement | κ | Disagreements | Mixed vs Snowmelt | Mixed vs Rainfall | Rainfall vs Snowmelt | Left Unclassified |
|---|---|---|---|---|---|---|---|
| Depth threshold | 0.47 | 0.30 | 57 | 25 | 8 | 0 | 24 |
| Rain fraction | 0.65 | 0.45 | 37 | 26 | 9 | 2 | 0 |
| Combined | 0.71 | 0.52 | 31 | 17 | 8 | 6 | 0 |

**Points worth making**
1. The methods rarely confuse Rainfall with Snowmelt (0–6 of 107). Most disagreement is
   about Mixed, chiefly Mixed vs Snowmelt. Hamshaw et al. warn of the same problem: automated
   typing "may not reliably differentiate between snowmelt and mixed events".
2. The benchmark is a check, not a tuning target. Settings tuned to it scored higher
   (κ up to 0.61 for thresholds, 0.67 for split windows) and were not adopted.
3. It can disagree with a physical diagnostic. Experts lean toward a short rain and longer
   melt window; the input–peak test (T4) finds no support for one. They ask different
   questions: what experts label vs what explains peak size.

**Limits to state**
- Three gages, one region. Peaks at a gage are not independent, so the bootstrap CIs in
  `classification_sensitivity.md`, which resample peaks, are probably too narrow.
- Annual maxima only; our samples are peaks over threshold.
- Not fully independent of our rules: the combined method's R ≥ 5 mm comes from Hamshaw
  et al.'s own 5–10 mm guidance, so its higher agreement is partly expected.
- The experts looked at 3–14 day windows, elevation bands, precipitation phase and weather
  maps, with other forcing data. Labels are expert judgement, not ground truth.

## Antecedent window (research question b, closed 2026-12-17)

**Decision (user): 8 days for all methods and inputs; 7 days is a sensitivity case.**
- Published (Davenport et al. 2020; Yu et al. 2022) and data-supported: with season removed,
  the input–peak correlation is highest at 7 d for melt and 10 d for rain (T4).
- Tested and not supported: 5 + ln A, any area scaling, separate rain and melt windows.
- Without removing season, melt appears to need a 5+ week window. Worth reporting as a
  caution to others.
- Precedents: Collins et al. (2014), Froidevaux et al. (2015). See
  `classification_sensitivity.md`.

## Mixture vs single sample: compare with shuffled labels, not with 1 (2026-12-17)

Splitting a record into arbitrary types raises the fitted 100- and 500-yr floods by itself.
At 100 yr the observed median ratios (1.03–1.08) are below those from shuffled labels
(1.09–1.16), so "mixture > single" must not be presented as an effect of flood type.
Details, limits and interval coverage: `bootstrap_ci.md`.

## Accuracy of the mixture vs the single sample (2026-12-17)

In simulation at a typical site, the two are equally accurate at 100 yr and the mixture is about 4%
worse at 500 yr. The simulation did not reproduce our shuffled-label pattern, so state this with
that caveat. Do not claim the mixture improves accuracy. Details: `mixture_accuracy_simulation.md`.
