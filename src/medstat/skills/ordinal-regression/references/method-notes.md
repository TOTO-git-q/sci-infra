# Method notes: the statistical rulings behind the defaults

Where the WP-N1 spec settled a question it is cited as such. Everything else below is a ruling made
while building the module, with the reason, so that a reviewer or a later maintainer can disagree
with a specific line instead of with the module.

## Model and sign convention

All three cumulative-logit engines (`ordinal::clm`, `MASS::polr`, `survey::svyolr`) use
logit P(Y <= j) = theta_j - x'beta, so exp(beta) is the odds ratio for a higher category. The
module reports exp(beta) throughout and says so in the Methods. The partial proportional odds
model in `clm(nominal = ~ z)` enters threshold-specific effects as theta_j(z) = alpha_j + gamma_j z,
so the threshold-specific odds ratio for a higher category is exp(-gamma_j). This was checked
against independent binary logistic regressions of I(Y > j) on the same covariates (agreement to
about 1e-2 in the smoke test; they differ slightly by construction because the partial model keeps
the other covariates proportional).

## Rulings beyond the spec

1. **Delta method for predicted probabilities on every engine; bootstrap is optional.** The spec
   allowed `predict(clm, type = "prob", se.fit = TRUE)` with a parametric bootstrap fallback. A
   numerical-Jacobian delta method over the stacked parameter vector (coefficients and thresholds)
   works for `clm`, `polr`, `svyolr` and `multinom` alike and reproduces `predict.clm`'s `se.fit` to
   about 5e-12 (asserted in the smoke test). So there is one code path, and `--pred-ci bootstrap`
   (500 parametric draws from the estimated normal distribution of the parameters, seeded by
   `--seed`) is an opt-in alternative rather than a fallback.
2. **Intervals for probabilities are computed on the logit scale and back-transformed,** so they stay
   inside (0, 1). A probability within 1e-8 of 0 or 1 gets no interval rather than a degenerate one.
3. **Predicted-probability contrast for a continuous exposure is the 25th versus the 75th
   percentile** of the exposure among the analysed participants (survey-weighted quantiles under a
   design). A binary or categorical exposure uses each level. Other covariates are at their mean
   (survey-weighted mean under a design) or reference level. These are conditional predictions, not
   marginal standardisation; the footnote and Methods say so (OR-10).
4. **Predicted probabilities always come from the primary proportional odds model.** When the
   exposure itself fails the PO test, the table still shows PO-model probabilities and the Results
   points at the threshold-specific table beside them. A partial-PO probability table was not added:
   it doubles the output surface and the question the reader needs answered (is one odds ratio
   enough?) is answered by OR-03.
5. **Primary tier.** Model 1 (exposure plus `--model1`, default none) is always fitted; Model 2 and
   Model 3 are fitted when given; the highest tier given is the primary model. Tiers must be nested.
   Every tier uses the same complete-case participants so that the columns of the progression table
   differ only by adjustment.
6. **Predictor typing.** A numeric variable with more than two distinct values is a linear term
   (shared `classify_variable` rule: never infer a category from a small number of distinct values);
   a variable with two distinct values, a character, logical or factor variable is an unordered
   factor with the first level (numeric-aware order) as reference unless `--predictor-ref` says
   otherwise; `--categorical` forces a numeric code to be a factor. Ordered factors are treated as
   unordered factors rather than polynomial contrasts. No interaction or spline terms.
7. **PO tests.** The likelihood-ratio test of a nominal effect (`ordinal::nominal_test`) is run on
   the primary tier only, once per covariate term, and a term is flagged when its P is below
   `--alpha` (default 0.05). There is no multiplicity adjustment: the house rule is that FDR defaults
   off, and the number of tests equals the number of covariates, so the user sees the raw P values and
   decides. The Brant test is reported but does not drive OR-03, because the spec names
   `nominal_test` as the trigger; the single exception is that when `ordinal` is unavailable and the
   Brant test is, flagging falls back to the per-covariate Brant P (smallest P across a factor's
   dummy columns), because otherwise the assumption would go unassessed.
8. **Partial proportional odds relaxes only the flagged terms.** `clm(nominal = ~ flagged)`; every
   other covariate keeps one common odds ratio. A factor covariate that is flagged is relaxed across
   all its dummy columns.
9. **Two-engine agreement.** `clm` is primary; `MASS::polr` is fitted to every tier and the largest
   absolute difference in log odds ratios must be at most 1e-4 (observed 1e-5 to 1e-6 on the smoke
   fixtures). A difference above tolerance is a warning, not a stop. Without `ordinal` the engine is
   `polr` alone and the QC message says no second engine was available. Under a survey design the
   second engine is `ordinal::clm` with case weights, compared on point estimates only (its
   standard errors are not design-based).
10. **Survey route.** `survey::svyolr` on a design built once from the full data by `build_design()`
    and reached through `safe_domain()` (a `subset()`), never a row-filtered rebuild. Confidence
    intervals and P values use `qt(., degf(domain))`. The lonely-PSU option follows the design's
    recorded default (`adjust`) and is restored on exit. The likelihood-ratio test of nominal effects
    is run on the unweighted complete cases as a screening device only; where it flags a covariate,
    the threshold-specific odds ratios come from one `svyglm(quasibinomial)` per cumulative split
    (all covariates in the model, flagged ones reported), which is design-based and needs no extra
    package.
11. **Multinomial.** `nnet::multinom` with `Hess = TRUE`; relative risk ratios and Wald intervals from
    the observed information. The default reference is, in order: `--reference-level`, the first of
    `--outcome-levels`, the most frequent category (the Stata `mlogit` default). The rule used is
    printed in the Methods.
12. **Convergence is not negotiable.** A non-zero convergence code from any engine is
    `MS_MODEL_FAILED`; an aliased design column is `MS_RANK_DEFICIENT`. Neither is overridable with
    `--force`, because there is no honest number to release.
13. **Effect table.** Ordinal rows use `effect_type = "OR"`. `RRR` is not in the shared vocabulary and
    `_shared` is read-only for this module, so multinomial rows are `effect_type = "other"` with
    `contrast = "multinomial_RRR"` and `stratum_var = "outcome_category"`. Partial proportional odds
    rows carry `analysis_id = "<tier>_ppo"`, `stratum_var = "threshold"`.
14. **Formatting.** Table P values use the shared `format_p` rule, prose uses `fmt_p`
    (CONVENTIONS 7.2: consistent within each artifact). Confidence intervals are written "a to b".
    Reader-facing labels are never lower-cased, because lower-casing breaks names such as
    "Modified Rankin Scale" or "NIHSS".
15. **OR-01 counts categories among complete cases,** not among all rows, because a category that only
    exists in rows lost to missing covariates cannot support the model. With `--force` the two-category
    model is fitted by the same cumulative-logit code (equivalent to logistic regression) and the
    proportional odds checks are skipped as meaningless (no nominal effect exists with one threshold).
16. **Test hook.** `MEDSTAT_ORDINAL_SIMULATE_MISSING=ordinal,brant,nnet` makes the module behave as if
    the named packages were absent, so the typed dependency paths are tested on a platform where
    they are installed.

## WP-M1 rulings (2026-10-04): marginal standardisation, trend test, subgroups, E-values

17. **Marginal standardisation.** For each exposure value (each level of a factor; the 25th and 75th
    percentile of a continuous exposure, as for the conditional table) every analysed row's exposure is
    set to that value, the primary model's category probabilities are predicted at the row's own
    covariates, and the predictions are averaged over the analysed rows (survey: weighted by the sampling
    weight). Interval: the delta method on the logit scale applied to the averaged function (numerical
    Jacobian, the model's covariance matrix, design df under a survey), or with `--pred-ci bootstrap` a
    nonparametric percentile interval: rows are resampled with replacement, the primary model is refitted
    in each resample, the average is recomputed over the resampled rows, and the `alpha/2` and `1 - alpha/2`
    quantiles are taken. Resamples whose fit fails or does not converge are not counted; fewer than 90%
    converged refits refuses the interval and keeps the point estimates (OR-12). `--n-boot` defaults to 200
    (matching the hand-written analysis that motivated this option; a refit is far more expensive than the
    500 parametric draws of the conditional bootstrap) with a floor of 20. The conditional bootstrap is
    unchanged. A nonparametric bootstrap is not design-valid, so it is refused under a survey design.
18. **Trend test.** The exposure is entered as the factor and as an integer score 1..K (rank in the
    declared order, equal spacing) in every covariate tier, on the same complete-case rows; the
    likelihood-ratio statistic is twice the log-likelihood difference with df = (K-2) x (J-1) (nominal) or
    K-2 (cumulative). The df is checked against the fitted parameter counts and a mismatch is
    `MS_MODEL_FAILED`. The overall (factor against no exposure) and trend (score against no exposure)
    tests are reported alongside because they complete the usual three-test table. The order of the levels
    is a declaration (`--exposure-order`); numeric levels are ordered numerically, anything else is refused.
19. **Subgroups.** Exposure-by-subgroup interaction uses ONE exposure term: the exposure itself when it is
    continuous or two-level, else the integer score. The reduced model holds the exposure term, the
    primary-tier covariates (minus the subgroup variable when it is one of them) and the subgroup main
    effect; the full model adds the product. df = (levels - 1) x (J - 1) (nominal) or levels - 1 (cumulative),
    checked against the fitted counts (a shortfall means an empty cell and the test is reported as not
    estimable, never as P = 1). Benjamini-Hochberg runs across the subgroup variables. Within-stratum
    ratios refit the primary model in each stratum without the stratifying variable; constant covariates in
    a stratum are dropped from that stratum only. A continuous column is refused as in assoc-workflow.
    Subgroup rows with missing values in the subgroup column are excluded from that variable's tests and
    strata only, and counted.
20. **E-values.** For each primary-tier exposure ratio (and the per-level score ratio) the ratio is used as a
    risk ratio when `--outcome-rare true`, else converted by its square root (VanderWeele and Ding 2017);
    the E-value is `RR + sqrt(RR (RR - 1))` after inverting a ratio below 1, and the CI-limit E-value uses
    the limit nearer the null (1 when the interval includes the null). The EValue package is used when it
    is installed and the closed form otherwise; both give the same numbers and the Methods says which ran.
    `--outcome-rare` defaults to false because treating a common outcome as rare overstates the E-value; for
    a baseline-category contrast the relevant prevalence is that of the two categories in the contrast.
21. **Default output frozen.** Without the new flags every table, drafted sentence, figure, QC row and
    provenance file is byte-identical to the pre-WP-M1 module (only `--help` and the QC rule table
    gained text). The QC report keeps 11 rows unless an option adds OR-12..OR-15.
22. **Test hook.** `MEDSTAT_ORDINAL_SIMULATE_BOOT_FAIL=0.2` marks the first 20% of bootstrap resamples as
    non-converged so the 90% refusal rule can be exercised.

## What was checked numerically

- `clm` versus `polr`: coefficients agree to 1e-5 or better on 2,000-observation, 7-category fixtures.
- Delta-method standard errors versus `predict.clm(se.fit = TRUE)`: agree to 5e-12.
- Threshold-specific odds ratios versus separate logistic regressions: agree to about 1e-2 on the
  smoke fixture.
- True common odds ratio 0.6 recovered within the 0.15 tolerance at n = 2,000 on the proportional
  fixture, and under survey weights.
- Multinomial: true relative risk ratios (2.01 and 0.61) recovered within 0.35 and 0.25.
- WP-M1: marginal probabilities equal an independent `nnet::multinom` + `predict` + column means to 1e-5;
  trend and interaction LRTs equal hand-fitted deviance differences to 1e-4; E-values equal the closed form
  to 1e-8 with and without the EValue package; a planted sex-by-level heterogeneity is found (P < 0.001) and a
  null subgroup is not.
