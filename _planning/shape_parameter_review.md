# GPD shape parameter: should it be constrained? (supplemental review)

Status: first pass 2026-12-16. **Decision (2026-12-16): proceed unconstrained
(option A) for now; ξ uncertainty goes into the bootstrap CIs. Revisit after
reading the priors literature and discussing with Frances.** Items marked **[verify]** come from abstracts or
secondary sources and need the full text before they are cited.
Motivation: `_planning/ws5_eqd_simulation.md` ("Follow-up checks").

## The problem in our data

Under EQD (L-moments), 466 of 2,777 fits have ξ > 0.5 (infinite variance) at
105 sites; under the interim rule there were 311. Shape by flood type (median,
IQR; three primary methods):

| type | depth | fraction | combined |
|---|---|---|---|
| Rainfall | 0.32 (0.10–0.46) | 0.32 (0.12–0.47) | 0.32 (0.11–0.49) |
| Snowmelt | −0.02 (−0.23–0.18) | −0.01 (−0.28–0.35) | −0.04 (−0.28–0.36) |
| Mixed | −0.23 (−0.43–0.01) | 0.11 (−0.23–0.45) | −0.12 (−0.35–0.15) |
| Single sample | 0.05 | 0.05 | 0.08 |

The share of fits with ξ > 0.5 is 21–23% for Rainfall and 4–15% for Snowmelt.
**The type contrast is strong and physically plausible:** snowmelt is limited
by the snowpack, while convective rainfall is heavy-tailed (Smith et al.
2018). It is also the signal the mixture approach relies on.

## What the literature says

**1. Type-specific shapes are the point of the method.** Yu et al. (2022, GRL)
fit GPDs by L-moments per flood type and use "estimated shape parameters to
reflect differences in tail behavior among different flood types" (Key
Points). Their bootstrap over sample sizes 25–41 gave "very similar shape
parameters" (SI Figs. S2–S5). They did not constrain ξ. Any constraint we add
must not erase between-type differences.

**2. Small-sample MLE/GPD shape estimates can be absurd; priors fix this.**
- Martins & Stedinger (2000, WRR 36(3):737–744; read in full 2026-12-16) introduced
  generalized maximum likelihood (GML) for the GEV: MLE times a prior on the shape.
  - The "geophysical prior" is on Hosking's κ = −ξ: Beta(p = 6, q = 9) on
    [−0.5, +0.5], E[κ] = −0.10 (ξ = +0.10), SD 0.122.
  - It is expert judgment, not fitted to data: "thought to describe reasonable
    values of κ consistent with worldwide experience for ... rainfall depths and
    flood flows."
  - "Hydrologic experience indicates that −0.30 ≤ κ ≤ 0 is the most likely range"
    (0 ≤ ξ ≤ 0.30). Outside −0.4 ≤ κ ≤ 0.2 (−0.2 ≤ ξ ≤ 0.4), GEV densities are
    "not consistent with flood flows and rainfall" (p. 739).
  - The conclusion: if the shape is known to be positive in a region, "a more
    appropriate prior should be adopted"; regional pooling gives "a more
    informative prior" (Madsen & Rosbjerg 1997).
- Martins & Stedinger (2001, WRR 37(10):2551–2557; read in full) extend GML to the
  Poisson–GPD partial-duration model, i.e. our model.
  - "This prior is used to estimate both the GEV and GP shape parameters."
    Under Poisson–GPD the annual maxima are GEV with the same shape.
  - "MLE of the GP shape parameter can result in absurd estimates in small
    samples... resolved by addition of a prior."
  - For ξ ≥ 0 (κ ≤ 0), GML with POT matches GML with AMS and beats MOM and L-moments.
  - They note that other estimators carry implicit constraints too: L-moments only
    require ξ < 1, MOM ξ < 0.5.
  - **Implication for us:** the prior gives zero density to ξ > 0.5, so it would
    remove all 466 such fits by construction, and pull Rainfall (median 0.32)
    toward 0.10. The prior was set for all-type flood series.
- Coles & Dixon (1999, Extremes 2:5–23): a penalized likelihood that keeps ξ < 1
  and favors smaller ξ. They frame it as making explicit what PWM/L-moments
  assume implicitly (penalty form confirmed; see second batch below).
- Kjeldsen et al. (2023, UK national POT, in Zotero) use L-moments over MLE, citing
  MLE non-convergence at small samples (Martins & Stedinger 2000).

**3. L-moment/PWM GPD estimators are themselves limited at heavy tails.**
PWM estimators are usually restricted to ξ < 0.5 (Diebolt et al. 2008, REVSTAT),
and GPD estimation is generally poor for ξ > 0.5 (Chen, Ye & Zhao 2017,
Technometrics) **[verify]**. Hosking & Wallis (1987, Technometrics 29:339–349)
compare MLE, MOM and PWM for the GPD (read; see second batch below). Implication: our ξ > 0.5 fits are where our estimator is least
reliable, independent of any physical argument.

**4. Regional information as a prior (the hydrologic standard).**
- Bulletin 17B/17C weight the at-site LP3 skew (its shape) with a regional skew,
  inversely to their precisions (Stedinger & Griffis 2008, in Zotero). This is
  the U.S. precedent for regularizing shape with regional information.
- Ribatet et al. (2007, SERRA) regional Bayesian POT/GPD for short records:
  regional data form the prior, not a shared distribution, and outperform index
  flood and at-site estimates (shape treatment confirmed; see second batch below).
- Smith's extreme-order-statistics regional model assumes one shape per region.
  That is too restrictive for us: it would remove type differences.

**5. Physical upper bounds in Colorado.** Paleoflood work (Jarrett 1990;
Jarrett & Tomlinson 2000; Pruess, Wohl & Jarrett 1998) finds no evidence of
rainfall floods much above bankfull above about 2,300 m in Colorado over about
10,000 years. Rainfall floods dominate below about 2,300 m and snowmelt above.
This supports light or bounded tails for high-elevation rainfall and Mixed
types, and heavy tails for foothill and plains rainfall. It is a candidate
prior covariate (elevation), and also a check on our results.

**6. Caution about tails generally.** Klemeš (2000, Tall Tales I/II, in Zotero):
the lower tail drives the extrapolated upper tail, and many models fit a
moderate sample equally well. This argues for reporting ξ uncertainty, not
for any particular constraint. Papalexiou & Koutsoyiannis (2013, WRR): record
length strongly biases GEV shape estimates for rainfall extremes; after
correcting, ξ varies in a narrow range **[verify values]**.

## Options

| | Option | Precedent | Keeps type contrast? | Cost / risk |
|---|---|---|---|---|
| A | Leave unconstrained; report ξ > 0.5 sites and their ξ uncertainty in the bootstrap | Yu 2022 | yes | 500-yr estimates unstable where ξ > 0.5; the estimator is least reliable there |
| B | GML with the Martins–Stedinger prior, the same for all types | Martins & Stedinger 2000/2001 | **no**: pulls Rainfall (median 0.32) toward 0.10 | prior built from AMS GEV floods, not type-specific POT; needs MLE (EQD cost) |
| C | GML with **type-specific** priors (e.g. centered on each type's regional median ξ, or regressed on elevation) | M&S 2001 + B17C regional skew + Ribatet 2007 | yes | prior estimated from our own data (empirical Bayes); must be done out of sample to avoid circularity |
| D | Fixed cap (e.g. ξ ≤ 0.5) or the Coles–Dixon penalty | Coles & Dixon 1999 | partly | ad hoc cap; a penalty is less arbitrary but has no type structure |

## Assessment (for discussion with Frances)

- A is the minimum and is defensible for now, if ξ uncertainty is reported.
- B conflicts with the project's premise (type-specific tails) and with the
  external-motivation principle in practice: the prior was calibrated for a
  different quantity (AMS GEV, all flood types).
- C is the most principled. It is the POT/GPD analogue of B17C regional skew,
  with types kept separate. Because the prior comes from our own data, it needs
  leave-one-site-out estimation, like the α_s calibration in
  `m2_literature_notes.md`.
- Under every option, ξ uncertainty should feed into the bootstrap CIs.

## Reading list (priority order)

Citations not yet in Zotero are from memory: check volume and pages on import.

**Core: shape priors and penalties**
1. ~~Martins & Stedinger (2000), WRR 36(3):737–744~~ (read 2026-12-16; see above).
2. ~~Martins & Stedinger (2001), WRR 37(10):2551–2557~~ (read 2026-12-16; see above).
3. Madsen, H., and D. Rosbjerg (1997). Generalized least squares and empirical
   Bayes estimation in regional partial duration series index-flood modeling.
   Water Resources Research 33(4), 771–781 (doi 10.1029/96WR03850). (Citation from the reference list of
   Martins & Stedinger 2000.) POT data with a regional prior built by empirical
   Bayes: M&S's stated route beyond the geophysical prior, and the template for
   option C. Related: Madsen, Pearson & Rosbjerg (1997), Comparison of annual
   maximum series and partial duration series methods for modeling extreme
   hydrologic events, 2, Regional modeling, WRR 33(4).
4. Bücher, Lilienthal, Kinsvater & Fried (2021), Extremes 24:325–348. Penalized
   quasi-ML that shrinks each site's shape toward a regional value, applied to
   floods. Read for how the penalty strength is chosen.
5. Coles & Dixon (1999), Extremes 2(1):5–23. Penalized likelihood keeping ξ < 1,
   and the argument that PWM/L-moments carry an implicit shape restriction.
6. Ribatet, Sauquet, Grésillon & Ouarda (2007), SERRA 21:327–339. Regional
   Bayesian POT/GPD for short records. How is the shape prior built from regional data?
7. England et al. (2019), Bulletin 17C, USGS TM 4-B5: the regional-skew
   weighting section (operational precedent for blending at-site and regional shape).

**Estimator behavior at heavy tails**
8. Hosking & Wallis (1987), Technometrics 29(3):339–349 (in Zotero, no PDF).
   Which GPD estimator to trust over which ξ range. Most relevant while unconstrained.

**Physical context (Colorado)**
9. Jarrett (1990), Geomorphology 3:181–195. The ~2,300 m limit on rainfall floods;
   a candidate covariate for a type-specific prior.
10. Yu et al. (2022, GRL) and Smith et al. (2018, WRR), both in Zotero. Reread for
    the type contrast in ξ and for U.S. upper-tail heaviness.

**Optional**
11. Papalexiou & Koutsoyiannis (2013), WRR 49(1). Record-length bias in shape estimates.

## Sources found online (2026-12-16)

- Martins & Stedinger 2001 abstract: https://zendy.io/title/10.1029/2000wr000009 ; https://earthref.org/ERR/64360
- Prior parameters (secondary): https://arxiv.org/pdf/1907.04763
- PWM limits for ξ ≥ 0.5: https://www.ine.pt/revstat/pdf/rs080103.pdf ; https://www.polyu.edu.hk/ama/staff/zhaoxq/Papers/Chen-Ye-Zhao-Technometrics2017.pdf
- Coles & Dixon penalty (secondary): https://www.rdocumentation.org/packages/GLmom/versions/1.3.1/topics/mle.gev.CD ; https://link.springer.com/content/pdf/10.1007/s10687-020-00379-y.pdf
- Ribatet et al. 2007: https://ar5iv.arxiv.org/html/0802.0433
- Papalexiou & Koutsoyiannis 2013: https://www.itia.ntua.gr/en/docinfo/1306/
- Jarrett, 2,300 m limit: https://pubs.usgs.gov/publication/70016235 ; https://www.engr.colostate.edu/%7Epierre/ce_old/Projects/Paperspdf/England%20et%20al-Geomorph2010.pdf
- Villarini & Smith (eastern US): https://collaborate.princeton.edu/en/publications/flood-peak-distributions-for-the-eastern-united-states/

## Read in full, second batch (2026-12-16)

Conventions: these papers use k or κ = −ξ; ranges below are converted to ξ.

- **Hosking & Wallis (1987), Technometrics 29(3):339–349.** They restrict
  attention to |ξ| < ½ "for both practical and theoretical reasons."
  PWM (= L-moment) estimators are asymptotically normal only for ξ < ½.
  MLE "does not clearly display its efficiency even in samples as large as 500";
  MOM is reliable except for ξ > 0.2; PWM "may be recommended if it seems likely
  that [ξ > 0]." **Implication:** L-moments are the right choice at our n, but the
  466 fits with ξ > 0.5 are outside the range where the estimator's asymptotics
  hold. Their bootstrap CIs need a caveat.
- **Coles & Dixon (1999), Extremes 2(1):5–23.** PWM's small-sample edge over MLE
  comes from implicitly assuming ξ < 1. Penalized MLE: P(ξ) = 1 for ξ ≤ 0;
  exp{−λ[1/(1−ξ) − 1]^α} for 0 < ξ < 1; 0 for ξ ≥ 1 (λ = overall weight, α =
  severity near 1). It restrains only heavy tails and has no regional or type
  structure: a milder alternative to the M&S prior (option D, principled form).
- **Bücher, Lilienthal, Kinsvater & Fried (2021), Extremes 24:325–348.** Generic
  penalty λ(ξ − ξc)² toward a reference shape. The main estimator is an index-flood-style
  penalty that shrinks sites toward the regional model, with the degree of
  regionalization "controlled gradually." λ is chosen by 10-fold cross-validation
  on empirical cross-entropy (LOO was no better). Good for homogeneous and
  heterogeneous groups. GEV/AMS, not GPD/POT. **The template for setting the
  strength of a type-specific prior (option C).**
- **Ribatet, Sauquet, Grésillon & Ouarda (2007), SERRA 21:327–339.** Regional
  Bayesian POT/GPD for short records. Hyperparameters of the shape prior are the
  mean and variance of the other sites' estimates; "information from the target
  site sample is not used to elicit the prior." It beat index flood and local
  estimators, and larger, reasonably homogeneous regions did better than small,
  highly homogeneous ones. **The template for building the prior (option C):**
  leave-one-site-out, per flood type, pooled network-wide.
- **Madsen, Rasmussen & Rosbjerg (1997), WRR 33(4):747–757 (Part 1, at-site).**
  Not the paper on the list. With ML, POT is the most efficient T-year estimator;
  "heavy-tailed distributions ... are far the most common in hydrology," so POT is
  generally preferred. It supports the framework but not priors. See below for Madsen & Rosbjerg (1997) and Part 2.

**Synthesis.** If option C is pursued: build the prior per flood type from the
other sites (Ribatet), set its strength by cross-validation (Bücher), on the
Poisson–GPD likelihood (M&S 2001). Option D (Coles–Dixon) is the lighter
alternative. Under A (current), report the |ξ| < ½ caveat (Hosking & Wallis).

## Read in full, third batch (2026-12-16)

- **Madsen & Rosbjerg (1997), WRR 33(4):771–781 (doi 10.1029/96WR03850).**
  Empirical Bayes POT/GP index-flood model.
  - Prior distributions of the PDS/GP parameters, including the GP shape, are
    inferred from regional data by GLS regression. This is either "data-based"
    (other sites' estimates) or a "regression model" on catchment characteristics.
  - GLS accounts for sampling error and intersite correlation. If intersite
    dependence is ignored, "the uncertainty of the regional estimator may be
    seriously underestimated."
  - Index flood is the special case of a delta-function prior; its homogeneity
    assumption "is almost certain not to hold." Empirical Bayes allows heterogeneity.
  - A linear Bayes T-year estimator (prior mean and variance only) is
    "generally adequate." Application: 48 New Zealand catchments.
  - **Relevance:** the template for a type-specific ξ prior with covariates (flood
    type, elevation; cf. Jarrett's ~2,300 m limit), estimated by GLS. It is the
    POT/GPD analogue of the B17C regional skew (B-GLS).
- **Madsen, Pearson & Rosbjerg (1997), WRR 33(4):759–769 (Part 2, regional).**
  The regional PDS/GP index-flood estimator is more efficient than AMS/GEV under
  realistic heterogeneity, and more robust to violations of homogeneity. On
  L-moment ratio diagrams, PDS data "provide an unambiguous interpretation,
  supporting a GP distribution."

**Option C recipe (if pursued):** a prior on ξ per flood type, with covariates via
GLS (Madsen & Rosbjerg 1997); built leave-one-site-out (Ribatet et al. 2007);
prior weight or penalty strength by cross-validation (Bücher et al. 2021); fitted
by GML on the Poisson–GPD likelihood (Martins & Stedinger 2001).

## Preferred route for option C: L-moments throughout (2026-12-16)

The likelihood-based methods (M&S GML, Coles–Dixon, Bücher, Ribatet) need a
likelihood to multiply by a prior. L-moments have none. The linear Bayes estimator
of Madsen & Rosbjerg (1997, eq. 22) does not need one:

    ξ_final = (ξ_site / var_site + ξ_prior / var_prior) / (1 / var_site + 1 / var_prior)

then σ = l₁(1 − ξ_final) from the mean excess (GPD, lower bound 0).

- ξ_site: the at-site L-moment estimate (current pipeline). var_site: from the bootstrap.
- ξ_prior, var_prior: GLS regression of site ξ̂ on flood type and covariates (e.g.
  elevation) across the other sites (leave-one-site-out, as in Ribatet et al. 2007).
  var_prior is the GLS model error variance.
- Precedent: Madsen & Rosbjerg's linear Bayes estimator ("generally adequate"; best
  linear estimator under quadratic loss irrespective of the distributions, Kuczera
  1983). Bulletin 17B/17C weight the at-site skew against the regional skew by
  precision; the regional skew is estimated by B-GLS (Reis, Stedinger & Martins 2005).
- Why preferred over GML/MLE: consistent with EQD (L-moments) and the WS5
  validation; cheap inside the bootstrap; L-moments are more robust than MLE at our n.
- Costs: linear (not fully Bayesian) combination, and no hard upper bound on ξ (a
  Coles–Dixon-style rail could be added).

**Bootstrap variance: design notes.**
1. ξ̂_site and its bootstrap variance are correlated: heavy-tailed sites get
   larger variances, so they are shrunk more. That is partly intended, but it can bias true
   heavy tails downward. B17B avoided the analogous skew problem by computing the
   at-site MSE from record length and the regional skew, not from the site's own estimate.
   Candidate: a smoothed var_site = f(n_exc, ξ_prior) fitted to the bootstrap
   variances. Compare raw vs smoothed in a small WS5-style simulation.
2. Each bootstrap resample must rerun EQD threshold selection, so that var_site
   includes threshold uncertainty.
3. With n ≈ 20–50, bootstrap variances are noisy (another reason for smoothing).
