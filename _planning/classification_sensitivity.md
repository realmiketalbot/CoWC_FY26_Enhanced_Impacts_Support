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
