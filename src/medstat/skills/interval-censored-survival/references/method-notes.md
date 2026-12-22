# Method notes: statistical rulings made in interval-censored-survival

Each ruling states what was decided, why, and the source. Items marked SPEC were fixed by WP-N7; the rest are
rulings made here because the spec left them open.

## 1. Observation model and coding

- An event time lies in the half-open interval (L, R] (event detected at the visit at R, not at the visit at L). R =
  Inf (empty in the CSV) is right-censored, L = 0 is left-censored, L = R is an exactly observed time. This is the
  convention of icenReg. survival::survfit treats intervals as closed; the cross-check (IC-06) therefore moves each
  open left end up by a negligible epsilon so the two likelihoods are identical.
- A missing L is NOT read as left censoring. A missing value is far more often missing data than a deliberate code;
  left censoring is coded L = 0. Rows with a missing L are excluded and counted (IC-10).
- Binary 0/1 and character exposures are treated as categorical with the first level (numeric-aware) as reference;
  hazard ratios are for the later levels against it. Continuous exposures enter linearly.

## 2. Why step curves with shaded Turnbull intervals (SPEC)

The NPMLE is unique only up to the placement of probability inside each innermost (Turnbull) interval: any
distribution of that mass inside the interval gives the same likelihood. A smooth line, or a polyline through the
interval end points, therefore asserts a shape the data do not contain. The figure draws the curve as flat outside the
intervals and shades each interval with its probability drop. Survival at a fixed time is point-identified when the
time is not strictly inside a Turnbull interval; otherwise the table gives the lower and upper bound (rule IC-08) and
the estimate in the main column follows the survfit convention of placing the mass at the interval midpoint. The
default evaluation times are the quartiles of the finite right end points snapped to the nearest Turnbull right end
point, which is a visit time and is point-identified.

## 3. Own Turnbull EM, cross-checked against survival::survfit (SPEC says survfit)

survival::survfit fits the interval-censored NPMLE but does not expose the Turnbull intervals needed for the shaded
figure and the identified bounds. The module computes the innermost intervals and the EM (self-consistency)
iteration itself (identical observations collapsed to counts; convergence 1e-10 on the largest probability change) and
uses survfit as the second engine: every positive-mass cumulative probability must be found in both within 1e-3. The
own EM also reproduced icenReg::ic_np masses to 1e-10 during development. survfit reports no step for the tail
interval (T_last, Inf), so the tail is excluded from the comparison.

## 4. Confidence intervals for survival at fixed times

Pointwise percentile bootstrap intervals (resampling participants within each group, `--n-boot`) on the survfit-
convention estimate. The nonparametric bootstrap is not guaranteed consistent for the Turnbull estimator (Groeneboom
and Wellner 1992; cube-root convergence for current-status data), so the footnote calls the intervals descriptive.
survfit's own variance output was rejected: on the development fixture it gave intervals that ran to 1.0 and were
not credible.

## 5. Group comparison and the fallback chain (SPEC, with one substitution)

SPEC chain: interval::ictest, then the Sun 1996 score test via icenReg, then a permutation test on the NPMLE. icenReg
2.0.16 exports no score or log-rank test (its exports are ic_np, ic_par, ic_sp, ic_bayes, ic_sample and diagnostics),
so the middle link is implemented in the module: the score of the proportional hazards model for each observation,
evaluated at the pooled Turnbull estimate (the null),

  U_i = [Lambda(R_i) S(R_i) - Lambda(L_i) S(L_i)] / [S(L_i) - S(R_i)],  Lambda = -log S,

which reduces to the log-rank (martingale residual) score for exact and right-censored data (the scores sum to zero;
tested). The statistic is T = sum_g n_g (mean_g - mean)^2, referred to its permutation distribution (Fay and Shih
1998), and reported scaled by the variance of U as a chi-square-like number for orientation only; the P value is the
permutation P, (1 + number of permuted statistics at least as large) / (B + 1). The permutation reference assumes
identical inspection processes in all groups. The last link (integrated squared difference between group NPMLEs,
permuted) is reached only if the score cannot be computed. interval::ictest is called with scores = "logrank1" and any
failure falls through with a typed note. It is not installed on either test platform, so that link is exercised only by
its fall-through.

## 6. Parametric models and the Weibull hazard ratio (SPEC)

survival::survreg with Surv(L, R, type = "interval2") (a left-censored time passes L as NA, a right-censored one R as
NA). Weibull: log T = x'b + sigma * eps, so the hazard is proportional with log HR = -b / sigma; the delta-method
variance uses (b, log sigma) from the survreg covariance (Log(scale) row): Var = V_bb / sigma^2 + (b / sigma)^2
V_ss - 2 (b / sigma^2) V_bs. Lognormal and loglogistic are AFT only; the table reports exp(b) as a time ratio and says
that above 1 means longer survival. AIC is compared within a model tier; the Weibull model is flagged by IC-07 only
when it is more than 2 units worse than the best family.

## 7. Semi-parametric model

icenReg::ic_sp(model = "ph", bs_samples = B) with the bootstrap covariance (`--n-boot`, default 200, minimum 20; a
warning-level notice from icenReg for B below 100 is suppressed because the module's own minimum is stated). The
Wald interval is on the log hazard ratio. A seed is set before the fit. When icenReg is missing the module skips the
model with a typed note (auto) or refuses (`--engine sp`).

## 8. Midpoint imputation (SPEC)

Exact times stay; an interval becomes its midpoint; a left-censored time (0, R] becomes R / 2; a right-censored time is
the left end with event = 0. Cox with Efron ties. The comparison table puts the standard errors of the log hazard
ratio side by side. Its point is not that the midpoint SE is always smaller (with narrow intervals the two are
almost equal) but that it treats imputed times as observed; the footnote says that where the midpoint SE is smaller
the gain is an artefact.

## 9. Delayed entry (SPEC)

Counting-process Cox, Surv(entry, exit, event), Efron ties. Kaplan-Meier with entry by group; the number at risk at t
is the number with entry < t <= exit, evaluated on a regular grid of times (also drawn under the curves) so the early
rise as people enter is visible. The group test is the Cox score test (equal to the log-rank test with entry). The
entry-ignored Cox model is fitted as a sensitivity comparison and labelled as biased; its bias depends on how entry
relates to the exposure and may be small in a given data set.

## 10. Survey design (SPEC)

Refused with MS_NOT_IMPLEMENTED. No survey-weighted interval-censored likelihood with design-based variance is
available in the packages used here.

## Sources

Turnbull 1976 JRSS B 38:290. Sun J. The Statistical Analysis of Interval-censored Failure Time Data, Springer 2006.
Sun J 1996 Biometrics 52:25. Fay MP, Shih JH 1998 Biometrics 54:1093. Anderson-Bergman C 2017 J Stat Softw 81:12
(icenReg). Lindsey JC, Ryan LM 1998 Stat Med 17:219. Law CG, Brookmeyer R 1992 Stat Med 11:1569. Groeneboom P,
Wellner JA 1992, Information Bounds and Nonparametric Maximum Likelihood Estimation. Therneau TM, Grambsch PM 2000,
Modeling Survival Data: Extending the Cox Model. Klein JP, Moeschberger ML 2003, Survival Analysis 2e. Burnham KP,
Anderson DR 2002. Peduzzi P et al. 1995 J Clin Epidemiol 48:1503.
