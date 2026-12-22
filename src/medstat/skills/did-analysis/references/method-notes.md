# Method notes: the statistical rulings behind the defaults

Where the WP-N5 spec settled a question it is cited as such. Everything else below is a ruling made
while building the module, with the reason, so that a reviewer or a later maintainer can disagree
with a specific line instead of with the module.

## The estimator and the treatment indicator

The two-way fixed-effects (TWFE) regression is `y_it = a_i + l_t + b * D_it + e_it`, with
`D_it = 1` when unit i is ever treated and period t is at or after its treatment period (the
treatment is absorbing by construction; a `--post` that switches back is refused). Periods are
ranked, so a relative period is a difference in rank and calendar gaps (2000, 2005, 2010) behave
like consecutive periods. A `--treatment-time` of 0 is read as "never treated" only when 0 is not an
observed period.

## Rulings beyond the spec

1. **The unit is the cluster level by default, and rows below it are allowed.** The spec says "unit
   period panel"; hospital-period panels with patient rows are the common medical case. The
   regression uses every row, treatment is constant within a unit-period, and the standard errors
   are clustered by unit. `--cluster` may name a coarser variable (units must nest in it).
2. **Standard errors and degrees of freedom.** `sandwich::vcovCL(type = "HC1")` with its default
   `cadjust = TRUE`, that is `G/(G-1) * (n-1)/(n-k)` with k counting every fixed-effect dummy. This is
   Stata's `regress ..., cluster()` and is slightly conservative against the nested-fixed-effects
   convention (`xtreg, fe`, `reghdfe`) that does not count absorbed effects in k. Linear models use
   the t distribution on G-1 degrees of freedom (Cameron and Miller 2015); GLMs use the normal
   distribution. The smoke test checks the engine against an independent `lm` + `vcovCL` fit.
3. **The wild cluster bootstrap.** Linear models: restricted wild cluster bootstrap-t with
   Rademacher weights (Cameron, Gelbach and Miller 2008), null imposed, B = 999 by default, the same
   HC1 studentisation as the Wald statistic (the observed t reproduces the regression t to 1e-8, a
   smoke-test assertion). It runs on the fixed-effects-partialled problem (Frisch-Waugh-Lovell),
   which is exact for one coefficient. GLM fits (quasi-Poisson, logistic secondary): the cluster
   score bootstrap of Kline and Santos 2012 with Rademacher weights; the studentising denominator is
   identical in every draw, so this is the cluster sign-flip test of the restricted score. P is
   (1 + #{|t*| >= |t|}) / (B + 1) (Davison and Hinkley 1997). It runs automatically below 20
   clusters (`--wild-bootstrap auto`); the spec's "simple Rademacher" is kept. With fewer than about
   12 clusters Rademacher gives at most 2^G distinct draws, so P is coarse; Webb's six-point weights
   are the usual remedy and are not implemented. The RNG state is restored after the draws.
4. **Binary outcomes.** Primary: linear probability model (effect type `prop_diff`), because it
   estimates the difference-in-differences of probabilities with unit effects and no incidental
   parameters (Angrist and Pischke 2009). Secondary: quasi-binomial logit with the EVER-treated
   group indicator and period effects, treatment indicator odds ratio (a ratio of odds ratios;
   effect type `OR`). Unit fixed effects are deliberately absent from the logit: with many units and
   a few periods they bias the coefficients and drop units whose outcome never changes. The
   logistic interaction coefficient is a multiplicative interaction on the odds scale, and the
   parallel-trends assumption it needs is on the log-odds scale, not on the probability scale
   (Ai and Norton 2003; Athey and Imbens 2006). The two answers can differ legitimately.
5. **Count outcomes.** Quasi-Poisson with log link, unit and period fixed effects and an optional
   `log(exposure)` offset; the estimate is `exp(beta)`, a ratio of rate ratios, and Poisson
   quasi-maximum likelihood with fixed effects is consistent for the conditional mean without a
   Poisson distribution (Wooldridge 2023). Units whose count is zero in every period carry no
   information on the fixed-effects likelihood and are dropped, with the number recorded in the table
   note. The effect-table `n_events` is left empty for counts (the sum of counts exceeds the row count
   the schema checks against).
6. **Event-study end points.** For TWFE the leads beyond `--max-lead` and the lags beyond
   `--max-lag` are pooled into end-point bins (labelled `<= -k`, `>= k`); a binned coefficient is an
   average over the pooled periods and is contaminated if effects vary within the bin (Schmidheiny
   and Siegloch 2023). The Callaway-Sant'Anna event study has no pooling: event times outside the
   window are dropped (`min_e`, `max_e`). The default is every available relative period, which in a
   staggered design leaves the extreme event times resting on a single cohort.
7. **Pre-trend test.** A joint Wald test of all lead coefficients except the reference: F with
   (q, G-1) degrees of freedom for linear models, chi-square for GLMs, declined when q exceeds G-1
   (the cluster covariance has rank at most G-1). For Callaway-Sant'Anna the test uses the
   influence-function covariance of the dynamic leads at event times of -2 and earlier (chi-square);
   under clustering beyond the unit it is not available (multiplier-bootstrap standard errors). A
   P above alpha is never worded as "parallel trends hold" (Roth 2022).
8. **Callaway-Sant'Anna settings.** `att_gt` with `base_period = "universal"` (so the pre-period
   estimates are relative to period -1, like the TWFE event study), `est_method = "reg"` with no
   covariates (the outcome-regression estimator is the difference in means), never-treated units as
   the comparison group or, when there are none, not-yet-treated units, analytic influence-function
   standard errors (`bstrap = FALSE`, so results do not depend on the seed) with pointwise normal
   intervals (`cband = FALSE`). Under a cluster coarser than the unit it switches to the multiplier
   bootstrap with `--boot-reps` draws, seeded. Primary row: the dynamic aggregation (equal-weight
   average over post-treatment event times); secondary row: the simple aggregation (group-size
   weighted). Unit-period cell means (weighted) are used when several rows share a cell; a unit's
   weight for the `did` fit is the mean of its cell weights.
9. **Placebo definitions.** `--placebo-time T`: keep only periods before ANY unit is treated, give the
   ever-treated units a fake treatment from T on, rerun the primary specification; T must leave at
   least one earlier period and lie before the first treatment. This works for staggered designs too
   (all ever-treated units are "treated" at T). `--placebo-outcome`: the same model and treatment
   timing on a different outcome column.
10. **Weights.** Analytic weights in `lm`/`glm`; the cluster-robust meat uses weighted scores
    (`sandwich` convention). No finite-population or design correction (Solon, Haider and Wooldridge
    2015 on what weighting estimates).
11. **Quasi families.** `quasipoisson` and `quasibinomial` give the same point estimates as the
    Poisson and binomial families and avoid non-integer-weight warnings; `sandwich::vcovCL` supplies
    the variance in either case (checked identical to the Poisson fit).
12. **Typed refusals.** A missing `did` on a staggered design is refused with `MS_MISSING_PACKAGE`
    (naming DD-03) and only the QC record on disk; a count outcome under staggering has no
    heterogeneity-robust route here and is refused as `MS_QC_BLOCKED`. `MEDSTAT_DID_SIMULATE_MISSING`
    (comma-separated package list) forces the typed paths on a platform where the package is installed.

## Sources

Angrist JD, Pischke JS. Mostly Harmless Econometrics. Princeton University Press 2009. Athey S,
Imbens GW. Identification and inference in nonlinear difference-in-differences models. Econometrica
2006;74:431. Ai C, Norton EC. Interaction terms in logit and probit models. Econ Lett 2003;80:123.
Bertrand M, Duflo E, Mullainathan S. QJE 2004;119:249. Callaway B, Sant'Anna PHC. J Econometrics
2021;225:200. Cameron AC, Gelbach JB, Miller DL. Rev Econ Stat 2008;90:414. Cameron AC, Miller DL.
J Hum Resour 2015;50:317. Conley TG, Taber CR. Rev Econ Stat 2011;93:113. Davison AC, Hinkley DV.
Bootstrap Methods and their Application. Cambridge 1997. de Chaisemartin C, D'Haultfoeuille X. AER
2020;110:2964. Goodman-Bacon A. J Econometrics 2021;225:254. Kahn-Lang A, Lang K. J Bus Econ Stat
2020;38:613. Kline P, Santos A. J Econometric Methods 2012;1:23. Roth J. AER Insights 2022;4:305.
Roth J, Sant'Anna PHC, Bilinski A, Poe J. J Econometrics 2023;235:2218. Schmidheiny K, Siegloch S.
J Appl Econometrics 2023;38:695. Solon G, Haider SJ, Wooldridge JM. J Hum Resour 2015;50:301. Sun L,
Abraham S. J Econometrics 2021;225:175. Wooldridge JM. Econometrics J 2023;26:C31.
