# Method notes: the statistical rulings behind the defaults

Where the WP-N9 spec settled a question it is cited as such. Everything else below is a ruling made
while building the module, with the reason, so that a reviewer or a later maintainer can disagree with
a specific line instead of with the module.

## Model and scale

The estimator is the Koenker-Bassett (1978) regression quantile, `quantreg::rq(formula, tau, data)`,
fitted separately at every requested tau and for every covariate tier. A coefficient is the difference
in the tau-th CONDITIONAL quantile of the outcome, in outcome units, per 1-unit increase of a
continuous predictor or against the reference level of a categorical one (a numeric 0/1 column is a
two-level factor, reference 0). Quantile regression is equivariant to monotone transformations of the
outcome: to get a ratio of quantiles, log the outcome before the run; the module does not transform
it and does not offer a back-transformation, because the coefficient scale is part of what the
Methods says.

The simplex fit (`method = "br"`) is used up to 5,000 participants and Frisch-Newton (`"fn"`) above.

## Rulings beyond the spec

1. **The equality test is a bootstrap Wald test with common random numbers; `anova.rq` is a
   cross-check, not the engine.** The spec names `anova.rq(joint = TRUE)`. Three facts decided
   otherwise. (a) With `joint = TRUE` the test is of ALL slope coefficients at once, covariates
   included, so it answers "does anything differ across tau", not "does the exposure coefficient
   differ". (b) `anova.rq` cannot cluster, so under `--cluster` or a survey design it would be
   anti-conservative exactly where the data are dependent. (c) A categorical exposure has several
   coefficients and `anova.rq(joint = FALSE)` reports them one at a time. The module therefore tests
   H0: every exposure coefficient is the same at every fitted tau, from adjacent-tau contrasts
   (df = k x (T - 1) for k exposure coefficients and T levels), with the covariance of the stacked
   estimates taken from the bootstrap replicates of the same run, all drawn from the same seed so that
   the same observations (or the same cluster perturbations) are used at every tau. That respects
   weights, clusters and factors. For an unweighted, unclustered run the Koenker-Bassett test is also
   computed with `anova.rq(joint = FALSE, iid = FALSE)` (one F test per exposure coefficient) and
   `anova.rq(joint = TRUE, iid = FALSE)` (all slopes), and both are listed in
   `<prefix>_equality_test` marked as cross-checks; the smoke test asserts that they agree in
   decision with the bootstrap test on a heterogeneous and a homogeneous fixture. A row for all
   covariates jointly from the bootstrap test sits beside the exposure row, which is the closest
   analogue of the spec's `joint = TRUE` and is informational only: QR-02 reads the exposure row. The
   bootstrap covariance of the contrasts is estimated from R replicates, so the chi-square reference
   is slightly liberal at small R; QR-07 warns below 200 replicates and the test refuses to run
   when R is not larger than df + 1.
2. **Default standard errors: the xy-pairs bootstrap.** `summary(fit, se = "boot", R = --n-boot,
   bsmethod = "xy", covariance = TRUE)`, R = 500 by default. The seed (`--seed`) is set immediately
   before each bootstrap call, so every tau and every tier uses the same resampling draws and a run is
   exactly reproducible (asserted: a `--spec` replay reproduces every interval to 1e-10).
3. **Cluster bootstrap name and meaning, verified in quantreg 6.1.** `?summary.rq` and `?boot.rq`:
   supplying `cluster =` (a vector of cluster ids the length of the data) to `summary.rq(se = "boot")`
   switches `boot.rq` to `bsmethod = "cluster"`, the cluster-robust bootstrap of Hagemann (2017). It
   perturbs the cluster-level score contributions with random weights and re-solves; it does not
   resample whole clusters of rows. The old option name `bsmethod = "cluster"` is therefore never
   passed by the module: the presence of `cluster` is the switch. Only the (cluster) bootstrap is
   allowed with clusters or weights; `--se nid` or `rank` with `--cluster` or a survey design is a
   typed `MS_INVALID_PARAMETER`.
4. **Wald intervals from the bootstrap SE, not percentile intervals.** The Hagemann replicates are
   perturbation draws, not resampled estimates, so percentile intervals from them are not calibrated;
   a symmetric Wald interval (normal critical value) is used for every bootstrap flavour so that the
   interval, the P value and the equality test all rest on the same covariance matrix. `--se nid` uses
   t with n - p degrees of freedom (as `summary.rq` does). `--se rank` takes the interval from the rank
   inversion (`summary(se = "rank", iid = FALSE, alpha = --alpha)`, heteroskedasticity-robust; the
   default `iid = TRUE` assumes the error scale does not depend on the covariates, which is the very
   thing a quantile analysis exists to question) and reports the Wald P implied by the interval
   half-width, because rank inversion gives no P value; QR-07 says so.
5. **Survey route.** The sampling weight enters `rq(weights = )` (quantreg multiplies the design
   matrix and the response by the weight, which is the weighted check-function objective) and the PSU is
   the bootstrap cluster; when strata are declared and `--nest true` the cluster id is
   `stratum::PSU`, so a PSU label reused across strata is not collapsed. The strata are NOT used by the
   bootstrap: the perturbation is over all PSUs, which ignores the variance reduction from stratification
   (conservative) and uses no finite-population correction. This is a weighted estimator with a
   cluster-bootstrap SE, not a design-based variance; the drafted Methods and QR-07 say so (Lumley and
   Scott 2017 give the weighted-estimating-equation view). Design-based degrees of freedom are not used
   for the quantile fits (the interval is normal); with fewer than 30 clusters QR-07 warns. Zero-weight
   rows are removed through `safe_domain()` after the design is built once on all rows (suite rule), and
   the number removed is part of the stated exclusion count. A design with strata only, weights without a
   PSU, or a PSU without weights is refused (`MS_SURVEY_INCOMPLETE`): nothing could be resampled, or the
   analysis is a plain clustered one and `--cluster` is the honest flag.
6. **OLS reference line.** The reference is the OLS mean difference of the same model: HC1
   heteroskedasticity-robust SEs (unweighted), CR1 cluster-robust SEs with G - 1 degrees of freedom
   (`--cluster`), and `survey::svyglm` on the design domain (survey route; design-based, unlike the
   quantile fits). The asymmetry is deliberate: the mean has a mature design-based estimator and the
   quantile coefficient does not, so each is given the best one available and the Methods names both.
7. **Predicted quantiles.** `X0 beta` with Wald intervals `sqrt(X0 V X0')`, V the coefficient covariance
   from the chosen SE method (the nid covariance under `--se rank`, which has none of its own). The
   exposure values are the 25th and 75th percentiles of the analysed sample for a continuous exposure
   (weighted quantiles on the survey route), every level for a categorical one, or `--predict-at`. Every
   other covariate is at its mean (weighted mean under a design) or its reference level, so the
   predictions are conditional, not marginally standardised, as in `ordinal-regression`.
8. **QR-01 threshold.** 30 / min(tau, 1 - tau) is the spec's rule of thumb, applied to the unweighted
   analysed n, and evaluated before any model is fitted. It guards the bootstrap against a tail with too
   few observations to resample; it is a heuristic, not a coverage guarantee.
9. **QR-04 threshold and QR-03.** Fewer than 10 distinct outcome values is refused (blocking, `--force`);
   more than 20% at one value warns. The threshold of 10 is a floor for "not an ordinal scale in
   disguise", not a claim that 10 distinct values suffice.
9b. **QR-12 (degenerate vertex).** `rq.fit.br` returns a vertex of the LP. On an integer outcome with integer
    covariates that vertex can pass through p data points exactly, giving coefficients such as 6, 1e-15, 1e-16, 1,
    while the xy-pairs bootstrap (which resamples and refits) still yields a positive SE; the Wald P is then ~1 and
    QR-02/03/04 all pass. Detected after the fit from the coefficients and SEs (tolerance 1e-8; "few" distinct
    values = at most 20, the band above the QR-04 floor of 10). Tiers without a covariate are skipped on purpose.
10. **Crossing is counted, not repaired.** QR-08 evaluates the fitted quantile at every analysed row of the
    primary model across the sorted taus and counts rows where it decreases. The module applies no
    rearrangement (Chernozhukov et al. 2010); the predicted-quantile table is therefore the raw one.
11. **Effect-table layout.** The spec fixes `level = "tau=0.5"`. A categorical exposure's own level would
    then have nowhere to go, so it is written to `stratum` with `stratum_var = "factor_level"`; `term` is
    always the variable name. Quantile rows are `effect_type = "beta"` at every tau (a median difference
    is the tau = 0.5 case of the same quantity, and mixing `median_diff` and `beta` rows in one table would
    force a consumer to filter by type to plot one curve); the OLS mean rows are `mean_diff` under
    `analysis_id = "<tier>_ols"`. `n_unweighted` is the analysed n; `weighted` is TRUE on the survey route.
12. **Decimals.** `--digits` default is chosen from the outcome's standard deviation, 2 - floor(log10(SD))
    clamped to 0..4, so that a difference prints with about two or three significant figures whatever the
    outcome's units (days, dollars, mmol/L). It is an output convenience and never touches an estimate.
13. **Hand-rolled pieces and why.** `quantreg` supplies the estimator, the bootstrap and the Koenker-Bassett
    test. The module writes only the pieces quantreg does not offer: the stacked-contrast Wald test, the
    OLS sandwich variances, the weighted percentile used to pick exposure values, and the crossing count.
    Each is checked in the smoke test against an independent computation (`lm`, `predict.rq`,
    `anova.rq`, a replicated-row fit for integer weights).

## Cross-checks run while building (not part of the smoke test)

- Weighted cluster bootstrap against a hand-written one. 40 clusters of about 37 rows, a cluster-level
  exposure, random sampling weights, tau = 0.5, unadjusted: the quantreg cluster bootstrap (`cluster =`,
  Hagemann 2017) gave an SE of 0.61 for the exposure coefficient; a hand-written weighted bootstrap that
  resamples whole clusters of rows (300 draws) gave 0.71; the naive xy-pairs bootstrap, which ignores the
  clustering, gave 0.20. The two cluster-aware answers agree in order of magnitude (the Hagemann draws
  are about 14% narrower at 40 clusters) and both are several times the naive one, which is the property
  the smoke test asserts (cluster-bootstrap SE well above the naive SE for a cluster-level exposure).

## What was not validated

- **Coverage of the survey cluster bootstrap against a design-based truth.** The smoke test asserts the
  route runs, labels itself correctly and returns sensible estimates; the cluster bootstrap is checked on a
  cluster-level exposure (its SE must exceed the naive SE by a wide margin). No simulation of
  nominal coverage under a complex design was run, which is why the module will not call the route
  design-based.
- **Behaviour with very small n per tau beyond QR-01.** The 30-observation rule is a screen.
