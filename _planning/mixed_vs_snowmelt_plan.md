# Are Mixed and Snowmelt Distinct Populations?

> **Created:** 2026-12-16 · **Status:** draft, not started
> **Origin:** AGU 2026 poster, "Next steps" bullet 2
> **Parent plan:** `_planning/chapter1_methods_alignment_plan.md` (covers WS2.4, the 3-class vs
> 2-class diagnostic, and WS4.3, inter-type independence)
> **Depends on:** M1 outputs only (`agu2026-m1`). It needs no EQD, so it can run while M2 waits for
> Murphy et al. (2025).
> Display label "Mixed" = code key `rain_on_snow` (rename deferred).

## 1. Why this question matters

On the poster, Mixed events control the 100-year flood at 38% of gages, and the largest
mixture/single increases come where Mixed controls (100-yr median +25%). If Mixed and Snowmelt are one
population, those findings partly reflect splitting a population in two rather than physical
processes.

**The boundary is a median split.** αₛ = 0.31 is the network median of α among peaks with α < 0.99.
The two classes are therefore the same size by construction: 14,578 Mixed and 14,577 Snowmelt
fit-eligible peaks. The 3-class scheme doesn't find a gap in α. It places a cutoff on a continuum.
The question is whether that cutoff separates peaks that behave differently.

**Splitting alone can inflate the mixture.** F_mix = ∏ F_k is exact for independent types. But if
one population is split at random into two samples, each fitted separately, the product of the two
fitted tails tends to be driven by whichever fit came out heavier. That pushes upper quantiles above
the single-sample fit even when nothing physical differs. The size of this effect under the interim
rule (k ≈ 1 exceedance/yr, ~32 exceedances per type) is unknown. Analysis C1 measures it, and the
result bears on the poster headline (mixture > single at 85% of gages) as well as on Mixed vs
Snowmelt.

**External evidence (added 2026-12-16).** Hamshaw et al. (2026) note that automated typing "may not
reliably differentiate between snowmelt and mixed events". At their three Upper Colorado gages, all
of which are in our network, our rain-fraction labels miss 8 of 22 expert-Mixed annual maxima and
call 15 of 62 expert-Snowmelt peaks Mixed. See `m2_literature_notes.md` §2. If α_s changes from the
network median to a fixed value (decision L2), rerun A1 before the permutation tests.

## 2. Analyses

Primary method: rain fraction, 3-class. Data: `pot_peaks_classified_frac_thresh_3class.rds`
(`fit_eligible`, qualifying years) and `ffa_params_pgpd.rds`. Mixed and Snowmelt are both fitted at
**181 sites**.

### A. Does the split change the FFA result? (decisive; do first)

| # | Analysis | Notes |
|---|---|---|
| A1 | **3-class vs 2-class, using existing fits.** Script 7 already fits `frac_thresh_2class` (Rainfall + Snow-influenced, 206 sites). Per gage and return period, compare the mixture quantiles of the 3-class and 2-class fits. Report: median ratio by return period, the share of gages where merging moves Q100 by more than 10%, and whether those gages are the ones where Mixed controls. | Costs nothing: it reads files that already exist. |
| A2 | **Label-permutation null.** At each site, randomly reassign the Mixed/Snowmelt labels among non-rainfall peaks, keeping class sizes. Refit with the Script 7 code (same interim rule), R = 200 times. That gives a null distribution of Q_T mixture/single, of the share where Mixed controls, and of the 3- vs 2-class difference. Compare the observed values with it. | This is the core test. The observed split is meaningful only where it stands out from this null. |
| A3 | **Same null for all three types** (shuffle all labels within a site, keeping counts). This measures how much of mixture > single comes purely from splitting under this fitting setup. | Same code as A2. It tests the poster headline, so it's worth knowing before M2 builds on it. |

Permutation design (decision P1 below): shuffle by **water-year block** or by **individual peak**.
Peak-level shuffling breaks the within-year clustering that the real labels carry, so the null would
look more independent than the data are.

Cost: Script 7 fits 215 sites × 3 methods in ~90 s locally, so one rep for a single method takes
~30 s. 200 reps ≈ 1.5–2 h locally per null, or minutes on the HPC with `furrr`.

### B. Do the two classes behave differently? (descriptive; cheap)

| # | Analysis | Notes |
|---|---|---|
| B1 | **Magnitude vs α as a continuum.** For peaks with α < 0.99 at each site, compute Kendall τ between α and peak flow scaled by the site median. Summarize across the network, by elevation band and east/west of the Divide. | No cutoff is needed. If magnitude doesn't vary with α, the αₛ split can't be separating different magnitude distributions. |
| B2 | **Two-sample magnitude test** for Mixed vs Snowmelt at each site, on the fitted exceedance samples and on all candidates. Use the k-sample Anderson–Darling test (`kSamples`) with a water-year block permutation for p-values. Report the network p-value histogram and the share rejected at BH-FDR 0.1. | Expect low power with ~32 exceedances. The network-level pattern is the result, not individual sites. |
| B3 | **GPD parameters:** the network distribution of Δξ and Δσ/u, Mixed minus Snowmelt, at the paired 181 sites. Is Mixed systematically heavier-tailed? | Point estimates only until M3. Treat as context. |
| B4 | **Timing:** peak day of water year for each class at each site. Use a two-sample circular test (Watson U²), or KS on day of year since both classes fall in spring and summer. | Gives a physical reading. Mixed peaks happening later in the melt season than Snowmelt peaks would support a real distinction. |

Don't test α itself or antecedent rain/melt totals: the classes are defined by them, so any
difference is circular.

### C. Are the two types independent? (WS4.3)

The mixture product assumes types are independent. Mixed and Snowmelt both occur in the spring melt
season, so this assumption is most likely to fail for this pair, more than for either paired with
Rainfall.

| # | Analysis |
|---|---|
| C1 | **Co-occurrence:** a Fisher exact test on annual presence or absence of exceedances above u_i, for each type pair at each site |
| C2 | **Magnitude association:** Kendall τ between type-specific annual maxima in years where both types occur |
| C3 | Network summary for all three pairs, so the Mixed–Snowmelt result is read against Rainfall–Mixed and Rainfall–Snowmelt |

## 3. Reading the outcomes

| Result | Interpretation for the manuscript |
|---|---|
| A2 observed values fall outside the null; B1/B4 show structure | Mixed is a distinct population. Keep 3-class as primary. |
| A2 within the null; A1 shows that merging changes little | The split is arbitrary but harmless. Report 2-class as primary, or both. |
| A2 within the null; A1 shows a large change from merging | The "Mixed controls" result is a splitting artifact. Lead with 2-class and revise the poster claims in the paper. |
| A3 shows a large splitting inflation | Matters for the whole chapter. Correct the RQ4 comparison against the A3 null and raise it with the advisor before M2. |
| C1/C2 show strong Mixed–Snowmelt dependence | The product rule is questionable for that pair, which supports merging regardless of the other results. |

## 4. Implementation

- New script `_scripts/10_mixed_vs_snowmelt.R`, reusing the Script 7 fitting functions from
  `functions.R`. Refactor `run_site_method()` so it accepts a peaks table, letting the
  permutation call it with relabelled peaks. Script 7's output must stay the same, and
  `test_pgpd_functions.R` must still pass.
- Outputs: `_data/mvs_{compare_2v3,perm_null,magnitude_tests,independence}.rds`
- Figures: `_documentation/mvs_figures.R` → `_documentation/mvs_figures/`
- Seed every permutation run and record R, the seed and the block design in output attributes.
- Branch: start a new `m2` branch from `agu2026-m1`.

Order: A1 → B1, B4 → A2 → A3 → C → B2, B3. A1 and B1 take about a day together and will show
whether the rest is urgent.

## 5. Decisions needed

| # | Decision | Recommendation |
|---|---|---|
| P1 | Permutation unit | **Water-year blocks**, with peak-level shuffling as a sensitivity check |
| P2 | Number of reps | **200** for the network summaries; raise to 1,000 only if the share near the decision boundary is ambiguous |
| P3 | Run A3 (all-type null)? | **Yes.** Same code, and it tests the headline. |
| P4 | Include depth threshold? | **No, for now.** Its Mixed class is defined by joint thresholds, not a median split, and only ~120 sites have both types fitted. Add it if the rain-fraction results are interesting. |
