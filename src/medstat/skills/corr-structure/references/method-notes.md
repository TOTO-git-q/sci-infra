# Method notes: the statistical rulings behind the defaults

The WP-N11 spec settled the route list, the gates (CS-01 to CS-04), the outputs and the fixtures.
Everything below is a ruling made while building the module, with the reason, so that a reviewer
or a later maintainer can disagree with a specific line instead of with the module.

## Reliability route

1. **Alpha comes from `psych::alpha(check.keys = FALSE)`; a second engine is coded here.**
   `check.keys = TRUE` would reverse items silently, which the module never does (reversal is the
   user's declared `--reverse-items`). The covariance formulas in `cs_alpha_cov()` (raw alpha,
   standardised alpha, corrected item-total r, alpha if deleted) agree with psych to about 1e-16 on
   complete data, are asserted in the smoke test and recorded by CS-14. They are also the only
   engine under a survey design, where psych cannot take weights.
2. **Feldt interval by default, bootstrap on request.** The Feldt (1965) interval is the F-based
   interval `psych::alpha.ci` uses; it assumes tau-equivalence and normality. `--alpha-ci
   bootstrap` puts the percentile bootstrap interval (resampling participants, type 6 quantiles)
   behind the headline number; the table always carries both. Under pairwise deletion the Feldt n
   is the smallest pairwise N; under a survey design it is the Kish effective sample size.
3. **Omega total and hierarchical come from `psych::omega(flip = FALSE, fm = "minres")` on the
   Pearson correlation matrix.** The number of group factors g is the number of components
   parallel analysis retained, clipped to the range 1 to floor(items / 2) (`--omega-groups`
   overrides). With g = 1 psych states that omega hierarchical is not meaningful and equals omega
   total, so only omega total is reported. With g = 2 psych fixes the general-factor loadings equal
   ("three factors are required for identification"); the drafted text reports g so a reader can
   see which structure the coefficient assumes. Omega is the preferred coefficient when items are
   not tau-equivalent (McDonald 1999; Revelle and Zinbarg 2009), and the drafted Methods says so.
   The interval for omega is always a percentile bootstrap: psych gives none, and a delta-method
   interval would need the full factor solution.
4. **Bootstrap cost is paid per resample by `psych::omega`.** About 40 ms for one group factor and
   100 to 150 ms for two or more, so the default 500 resamples takes between 20 and 75 seconds.
   `--boot 0` skips it and the tables then carry no omega interval (never an invented one).
5. **Split-half uses `psych::splitHalf`:** all splits for up to 16 items, 10 000 random splits
   beyond that. The mean equals the standardised alpha to about 1e-3 on tau-equivalent data; the
   worst and best splits are reported because the spread, not the mean, is the information.
6. **Reversal is (max + min) - x.** The range is `--scale-range lo,hi` when declared, else the
   observed range of the item, and CS-16 and the Methods say which. A constant shift cannot change
   alpha or any correlation; the rule matters for item means and for the reader's trust.
7. **Reliability always uses Pearson covariances,** also when `--method spearman` is chosen for
   the structure route. Spearman-based alpha is not a standard quantity; the Methods says so.

## Structure route

8. **Heatmap order is average linkage on 1 - abs(r).** The usual 1 - r separates a strongly
   negative pair as far as possible; for a panel where the sign of a marker is arbitrary (higher
   is better for one, worse for another) the absolute distance keeps one domain together. `--order
   given` keeps the supplied order; the tables follow the figure.
9. **The significance marker is Bonferroni-adjusted, the interval in the table is not.** The spec
   asked for CI-based markers; a plain interval over 45 or 190 pairs flags about one pair in
   twenty by chance, so the marker uses the interval at level 1 - alpha / m (m = number of pairs).
   The pair table carries the plain Fisher interval, the adjusted interval, the plain and the
   Bonferroni-adjusted P values, so the reader can apply any other rule.
10. **Fisher z with SE 1 / sqrt(n - 3) for Pearson; sqrt((1 + r^2 / 2) / (n - 3)) for Spearman**
    (Bonett and Wright 2000; Fieller, Hartley and Pearson 1957 give the 1.06 / (n - 3) variance).
    The Pearson interval equals `cor.test` (asserted).
11. **Parallel analysis is `psych::fa.parallel(fa = "pc")` on the correlation matrix with simulated
    normal data of the same size; the retained count is computed here** as the number of leading
    observed eigenvalues above the 95th percentile of the per-draw simulated eigenvalues (Glorfeld
    1995 recommends the 95th percentile over the mean). 100 draws by default (`--pa-iter`). If
    psych does not return the per-draw eigenvalues the module falls back to the mean criterion
    and says so in the eigenvalue table footnote. The factor-based variant of parallel analysis is
    not used; the component-based variant (Horn's original) is more stable. A result of zero
    retained components is reported as zero and downstream steps use one component.
12. **The number of components for PCA, EFA and the common-axis comparison defaults to what
    parallel analysis retained** (`--n-factors` overrides). PCA loadings are given unrotated and,
    from two components, after varimax; each column is oriented so that its loadings sum to a
    positive value because the sign of a component is arbitrary.
13. **Domains** (used for the network colours and for the within/between contrast in the Results)
    are defined by the largest absolute varimax-rotated loading of each item. This is a
    description of how the variables group, not a classification with a stated error rate.
14. **Partial correlations are -cov2cor of the inverse correlation matrix** (equal to
    `psych::partial.r`, asserted). P values use t with n - p degrees of freedom, adjusted by Holm
    over all pairs. An edge is drawn when the Holm-adjusted P is below `--alpha` and the absolute
    partial correlation is at least `--network-min` (default 0.10): with a large n every partial
    correlation is significant and the figure would be a hairball, so the second filter is the
    practical lever and the caption states both. `igraph` and `corpcor` are installed on both
    platforms but not used: the circle layout is plain ggplot2 and the inverse is base R.
    Under a survey design, or when n - p is below 3, no P values are computed and edges are chosen
    on the absolute partial correlation alone (the caption says so).
15. **EFA** is `psych::fa` on the correlation matrix, default maximum likelihood with oblimin
    (`--fa-method`, `--rotation`). When parallel analysis retains more factors than the item
    count can identify (a k-factor model needs positive degrees of freedom), the EFA is fitted
    with the largest identifiable number and CS-17 says so.
16. **KMO and Bartlett** use `psych::KMO` and `psych::cortest.bartlett` on the same matrix (the
    smoothed one when CS-07 fires). Bartlett's n is the effective sample size.

## The common-axis test

17. **Models compared:** a one-factor model and a k-factor model with k = max(2, number of
    components retained, or `--n-factors`), both fitted by `psych::fa` with `--fa-method`
    (maximum likelihood by default). Rotation is "none": RMSEA, TLI, CFI and BIC do not depend on
    the rotation, and this keeps the comparison independent of GPArotation. Under maximum
    likelihood the table also gives the likelihood-ratio chi-square of the one-factor model against
    the k-factor model; under minres the indices are psych's approximations and the table says so.
    A model with no degrees of freedom (too few items) is not fitted; the verdict is then
    `not_assessed` and CS-17 says why.
18. **Verdict rule** (stated in the Methods and in SKILL.md):
    - `multiple_domains` - parallel analysis retained at least two components AND the k-factor BIC
      is lower than the one-factor BIC by more than 10 (Raftery 1995: a BIC difference above 10 is
      "very strong" evidence);
    - `single_axis` - parallel analysis retained one component AND the BIC difference does not
      favour the k-factor model by more than 10 AND the one-factor RMSEA is at most 0.08 (Browne
      and Cudeck 1993: 0.08 is the upper end of reasonable fit);
    - `ambiguous` - everything else; the Results say the data do not decide.
    The rule needs two independent signals for "several domains" because over-factoring is easy
    with a large n, and a fit threshold plus a parallel-analysis result for "one axis" because a
    one-factor model can win on BIC for lack of power. It is a reporting rule, not a theorem; both
    sets of numbers are always shown.
19. **The conclusion is three parts: direction, strength, caveat.** Direction states how many
    pairs and which share of the first-component loadings are positive (or, for domains, the
    within-domain pairs); strength gives the variance share, the parallel-analysis result, the fit
    indices and, for domains, the within versus between contrast; the caveat states that the
    structure is a description of this sample and not evidence of a shared cause. Every number is
    read from the fitted results.
20. **An over-factored comparison model can reach a boundary solution** (a communality of 1). This
    is common when the extra factor is noise and is in itself a sign that the extra factor is not
    supported. CS-10 reports it in its message but does not trigger for the comparison model; it
    triggers for the reported EFA solution and for the one-factor model.

## Data handling

21. **Listwise deletion by default** (the spec); CS-04 warns above 10% loss. Under `--missing
    pairwise` the correlation matrix uses all available pairs, the sample size passed to Fisher
    intervals is the pairwise N, and the sample size passed to Bartlett, parallel analysis and the
    factor routines is the smallest pairwise N (conservative). A pairwise matrix can fail to be
    positive definite; CS-07 then records that `psych::cor.smooth` was applied.
22. **Survey designs:** the design is built once on the full data with `build_design()` and the
    items are reached through `safe_domain()` (rows complete on every item). The covariance matrix
    is `survey::svyvar` on that domain; the correlation matrix is its `cov2cor`. With unit weights
    the result equals the unweighted covariance (asserted) and with unequal weights it equals
    `stats::cov.wt` (asserted). Intervals and P values use the Kish effective sample size
    (sum(w)^2 / sum(w^2)); they ignore stratification and clustering and are labelled approximate.
    Weighted ranks have no design-based covariance, so `--method spearman` is refused; pairwise
    deletion is refused because each pair would need its own domain.
23. **Ordinal items** (five or fewer distinct values) are analysed as continuous with a CS-08
    warning. A polychoric route would change the estimator, which this module does not do without
    being asked; it is listed under known limitations.
24. **Effect table:** `effect_type` is "other" (the vocabulary has no reliability type) and
    `contrast` names the quantity (`reliability_coefficient`, `component_eigenvalue`,
    `factor_eigenvalue`). Only coefficients with an interval enter it: alpha (raw, standardised) and
    omega (total, hierarchical); split-half, lambda 6 and the mean inter-item correlation stay in
    `reliability.csv` because an estimate with a missing interval is flagged as degenerate by the
    MCP wrapper. Eigenvalue and factor sum-of-squares rows have no interval by nature and are
    labelled as descriptive quantities with their parallel-analysis reference value in the notes. `n_unweighted` is the analysed N (smallest pair N under
    pairwise deletion).

## Fixtures (simulated inside the smoke test)

A ten-item one-factor scale with equal loadings sqrt(0.85 / (10 - 9 * 0.85)), so that alpha is
0.85 by construction (n = 300; the smoke test asserts 0.85 +/- 0.05); a two-domain panel of 5 + 5
variables with within-domain r = 0.6 and between-domain r = 0.1 (population eigenvalues 3.9, 2.9
and then 0.4; parallel analysis must return 2); a Likert (1 to 7) fixture with two reverse-keyed
items; a panel with 5% of the cells missing at random; a six-variable matrix with KMO about 0.26;
a survey-weighted copy of the scale; a redundant-items fixture with a near-duplicate; and a small
ordinal fixture with a noise item.
