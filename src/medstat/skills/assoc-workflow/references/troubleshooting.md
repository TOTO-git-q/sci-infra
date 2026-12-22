# Troubleshooting / evidence behind the hard rules

Every section below is either a real number from `research/phase2/P0-assoc-workflow.md`'s
re-run experiments, or a bug this engine's own build process actually hit (verified by running
it, not hypothesised).

## "Model 1 has more people than Model 3" silently biases the adjustment story

Worked example, `survival::pbc` (418 people, 161 deaths, Cox, exposure = log(bilirubin)),
P0-assoc-workflow.md sec 1.3:

```
N total = 418, deaths = 161
N complete on Model 3 = 278, deaths = 112 (33.5% dropped)

M1 crude | ALL rows  HR 2.689 (2.306-3.135)
M1 crude | CC rows   HR 2.914 (2.398-3.541)   <- +8.4%, same 0 covariates, only the SAMPLE changed
M3 full  | CC rows   HR 2.239 (1.729-2.899)   <- -23.2% from the true adjustment effect
```

If Model 1 is reported on all 418 and Model 3 on the 278 complete cases, the paper says "HR fell
from 2.69 to 2.24 (-16.7%)" - a number that is neither the sample-turnover effect (+8.4%) nor the
true adjustment effect (-23.2%), because the two partially cancel. This is why
`prep_analysis()` computes ONE complete-case set from Model 3's variable list and every tier
reuses it unchanged - there is no code path in this engine that can reproduce the defect above.

## Weighted vs. unweighted quartile cut-points are not a rounding difference

NHANES-style simulation (n=9000, weight correlated with exposure - the realistic case, since
NHANES over-samples by race/age and those correlate with most exposures), P0 sec 2.2:

```
unweighted cuts: 23.727 27.303 30.915
weighted   cuts: 22.876 26.223 29.681
1814/9000 (20.2%) of people land in a different quartile depending on which cut-points are used

Using UNWEIGHTED cuts, the weighted population share per quartile: 30.5% / 27.8% / 23.6% / 18.2%
Using WEIGHTED cuts,   the weighted population share per quartile: 25.0% / 25.0% / 25.0% / 25.0%
```

"Q1 represents the lowest quartile of the national population" is simply false with unweighted
cut-points whenever weight correlates with exposure - which in NHANES is close to always. This
engine calls `survey::svyquantile()` whenever a survey design is declared; `stats::quantile()`
only when it is not.

## `subset()` a survey design; never filter the data frame and rebuild it

Decisive experiment, P0 sec 1.2 (8-strata x 2-PSU design, missingness concentrated so 4 strata
end up with exactly one surviving PSU after restriction - the "worst case" that neither an
obviously-broken nor an obviously-fine restriction looks like):

```
survey.lonely.psu = "remove"/"certainty":
  subset(design, domain)                SE = 0.400214   (correct)
  filter data.frame, THEN svydesign()   SE = 0.175694   (56% too small)
```

Point estimates are IDENTICAL either way - only the standard error is wrong, silently, with no
error or warning. `_shared/scripts/survey_design.R`'s `safe_domain()` exists specifically so no
code in this suite ever does the filter-then-rebuild version; `assoc_core.R`'s `prep_subset()`
is a thin wrapper that keeps that guarantee for every domain this module needs (a subgroup level,
a trimmed range, ...).

## P for trend tests monotonicity, not shape

Simulated U-shaped association (log-hazard quadratic in x, n=6000), P0 sec 2.1:

```
P for trend (median scores)      = 0.283   <- reads as "no trend"
3-df joint test on the same Q1-Q4 = 4.96e-220   <- overwhelmingly non-null
```

And a plateauing association (all of the effect between Q1 and Q2, flat afterward):

```
P for trend = 3.29e-42   <- reads as "highly significant linear dose-response"
Q2 1.68 (1.54-1.83); Q3 1.82 (1.67-1.98); Q4 1.80 (1.65-1.96)   <- Q3/Q4 add nothing over Q2
```

Neither "P for trend is null" nor "P for trend is significant" licenses a shape claim on its own.
`assoc_report.R` always attaches one of two caveat sentences (see `reporting-templates.md`) and
never writes "linear dose-response" from a trend test alone - route to `rcs-analysis` if shape is
the actual question.

## Interaction: always the joint test, never the smallest individual coefficient P

Four-level subgroup, P0 sec 3.1:

```
individual coefficients:  x:rR2 P=0.0437, x:rR3 P=0.8693, x:rR4 P=0.0016
"pick the smallest" reading: P = 0.0016
correct 3-df joint test:     Wald P=0.0003 / LRT P=0.0007
```

The joint test is MORE significant here, not less - "pick the smallest individual P" is not a
conservative shortcut, it is an arbitrary one that can go either direction. `assoc_core.R`'s
`interaction_joint_test()` always uses `regTermTest(fit, ~exposure:subgroup, ...)` (survey) or a
nested-model `anova()` (plain), never a single coefficient.

## Survey Wald tests: F/t reference with design df, never Chisq

Small design df (8/15/30 strata), P0 sec 3.1:

| design df | Wald (F/t) | anova Chisq reference |
|---:|---:|---:|
| 8 | 0.1738 | 0.1129 |
| 15 | 0.1442 | 0.1183 |
| 30 | 0.0688 | 0.0580 |

The Chisq reference is systematically 25-35% smaller (anti-conservative) at realistic NHANES
design df. `assoc_core.R` always passes `df = survey::degf(design)` explicitly to
`regTermTest(method = "Wald")` and never calls `anova(..., test = "Chisq")` on a weighted model.

## Coefficient-level CI/P also use design df, not the survey package's own default

The design-df-not-Chisq rule above is P0 sec 3.1's rule for the exposure x subgroup **interaction**
test. `term_rows_from_fit()` (`assoc_core.R`) applies the SAME `degf(design)` t/F reference to
every OTHER Wald CI/P this module reports too: the Model 1-3 continuous term, every quantile-group
contrast, the P-for-trend term, and every subgroup-specific forest estimate. That is a real,
non-default choice worth being explicit about (added to the Methods draft 2026-08-14,
audit-findings.md M5, after an adversarial audit found the choice was being made silently).

`survey::svyglm()` itself sets `fit$df.residual <- degf(design) + 1 - length(coef(fit))` (verified
by reading `getAnywhere("svyglm.survey.design")`'s source in survey 4.5), and `summary.svyglm()`'s
own default (verified via `getAnywhere("summary.svyglm")`) reads `df.resid <- object$df.residual`
unless a caller explicitly overrides it - i.e. the PACKAGE's own default for an individual
coefficient is the SMALLER, model-specific `df.residual` (design df minus the number of parameters
that particular model estimated), not the raw `degf(design)` this module uses everywhere. On a
worked example (9-parameter logistic Model 3, design df 15, so `df.residual` = 15 + 1 - 9 = 7):

| | this engine (`degf(design)`) | `summary(svyglm(...))`'s own default (`df.residual`) |
|---|---:|---:|
| 95% CI | 1.0221007 - 1.1225872 | 1.016871 - 1.128360 |
| P | 0.006950 | 0.016722 (2.4x larger) |

Neither choice is wrong - `degf(design)` is the Stata/SUDAAN design-df convention and P0 sec 3.1
point 2 recommends it - but it is the LESS conservative of the two (the larger df gives narrower
intervals and smaller P than the package's `df.residual`, as the table above shows: 0.0070 vs
0.0167). A number that a co-author
or reviewer cannot reproduce by running `summary(svyglm(...))`/`confint()` on the stated model, with
no declaration of which reference distribution was used, is a real defect (P0 sec 3.1 point 2: "skill
必须在 Methods 声明用的是哪一个"). `svycoxph` fits have no `df.residual`/`summary.svycoxph` default at
all - `confint()` on one falls through to `confint.default()` (a plain normal/z reference, no df) -
so for the Cox path this module's `degf(design)` t-reference is the ONLY one of the two that even
declares a df basis (and, unlike the `svyglm` case, it is more conservative than the z reference it
replaces).

## Multiple imputation under a complex design: the correct order, and four wrong ones

**Correct**: build the survey design INSIDE each of the M imputed data sets, fit inside each,
then `mitools::MIcombine()` (Rubin's rules) across the M fits. This engine does **not**
implement this (the `cc_vs_mi` sensitivity token's MI arm is an honest `NA` placeholder) - the
recipe, for anyone extending this module:

```r
il  <- mitools::imputationList(list_of_m_imputed_dataframes)
dil <- survey::svydesign(ids=~psu, strata=~strata, weights=~w, nest=TRUE, data=il)
res <- with(dil, svyglm(y ~ x + covars, family = quasibinomial()))
mc  <- mitools::MIcombine(res)
```

Four wrong orderings, all of which run without error and look plausible (P0 sec 4, 30% MAR
missingness, M=10, true beta=0.129577, SE=0.009960):

| Wrong approach | beta | SE | What's actually wrong |
|---|---:|---:|---|
| Average the M data sets into one, build one design | 0.1461 (+12.8%) | 0.0096 | df collapses to complete-case level; SE does not reflect imputation uncertainty at all. |
| Stack the M data sets, one design | 0.1295 (looks right!) | **0.0082 (-18.2%)** | The most dangerous failure: the point estimate is fine, the SE is silently 18% too narrow because M pseudo-replicates are treated as independent observations. |
| Fit unweighted per imputation, then `MIcombine()` | 0.1359 (+4.9%) | 0.0097 | Drops the design entirely; `df` reports an implausible 355.3. |
| Complete-case only, presented as if it were the primary (not a documented sensitivity contrast) | 0.1268 | 0.0091 | Numerically close by chance in this example (FMI=23% says otherwise in general); the real problem is presenting it as the only analysis, not the number itself. |

## E-value: `rare=` changes the answer by ~75%, not a rounding amount

Same OR = 2.48 (1.18-5.20), P0 sec 4:

```r
evalues.OR(est=2.48, lo=1.18, hi=5.20, rare=FALSE)   # E-value 2.53
evalues.OR(est=2.48, lo=1.18, hi=5.20, rare=TRUE)    # E-value 4.40
```

`assoc_core.R`'s `sensitivity_menu()` raises `MS_INVALID_PARAMETER` if `evalue` is requested on a
logistic or Cox outcome without an explicit `--outcome-rare true|false` - there is no default
(a Cox HR goes through `EValue::evalues.HR(rare=)`; the same rare/common choice moves a Cox E-value too).

## Too few strata for the covariate count makes the sandwich variance singular

Found while building this module's own smoke test, not in the P0 report. A synthetic complex
survey design with only 8 strata (16 PSUs, `nest=TRUE`) fitting Model 3 (age + sex + region[2
dummies] + smoke[2 dummies] = 6 covariate parameters) plus a 4-level quartile-group factor (3
more parameters) - 9 parameters total against a design with only ~8 degrees of freedom
(`degf(design)` is roughly PSUs minus strata) - threw, from inside `svycoxph.survey.design`
itself, not from any code in this module:

```
Error in solve.default(g$var, coef(g)) :
  system is computationally singular: reciprocal condition number = 6.10e-20
```

Rebuilding the identical model with the same data but 20 strata (`degf` ~20) instead of 8 fit
without error, same covariates, same N. The robust/sandwich cluster variance estimator needs
design degrees of freedom to comfortably exceed the parameter count - a real, structural
constraint on complex-survey models with a rich covariate set and few strata, not a bug to code
around. If a real analysis hits this, the fix is fewer covariates/quantile groups, or accepting
that the design genuinely cannot support that many parameters - not silently swallowing the
error. `assoc-workflow/tests/run_smoke_test.R`'s own synthetic data uses 20 strata specifically
to stay clear of this edge for its own Model 3 (age/sex/region/smoke + 4 quartile groups).

## Bugs this engine's own build actually hit (not hypothetical)

- **Direction word reused across two different estimates.** An early draft of `results_en()`
  computed `fmt_direction_word()` once from the continuous Model 3 estimate and reused that same
  word for the separate Q4-vs-Q1 quartile contrast. In one real test run the continuous estimate
  was HR 1.01 ("higher") while Q4 was HR 0.97 ("lower") - the draft read "participants in Q4 had
  higher hazard ratio of 0.97," which is self-contradictory (0.97 < 1 is *lower*). Fixed by
  computing the direction word separately, per estimate, every time - never cache/reuse one
  estimate's direction word for a different number.
- **`survey::weights()` is not exported from the `survey` namespace** even though `weights()` on
  a `survey.design` object works fine once the `survey` package is attached (it is a `stats`
  generic with an S3 method `survey` registers). Call `stats::weights(design, "sampling")`, not
  `survey::weights(...)` - the latter fails with "not an exported object from 'namespace:survey'"
  even though the method exists and works.
- **`.R` source files must be pure ASCII, including string literals, not just comments** -
  `_shared/docs/CONVENTIONS.md` rule 2 is explicit that this covers the whole file, and it means
  a Chinese-language draft function cannot contain literal Chinese characters in its source. The
  fix used throughout `assoc_report.R`'s `.ZH` list: convert each Chinese string to a `\uXXXX`
  escape sequence with `utf8ToInt()` once, verify the round-trip (`source()` the file, print the
  string, confirm the Chinese renders), and paste the escaped ASCII form into the file. Writing
  `\uXXXX` sequences through a tool that treats its input as JSON-escaped text (rather than a
  literal bash heredoc or direct file write) can silently convert the intended `这` (six
  ASCII bytes: backslash, u, 8, f, d, 9) into the actual pre-decoded Unicode character - always
  verify the resulting file's byte count matches character count (`readBin()` + count bytes
  `>127`) before trusting an escaped-Unicode block is really ASCII on disk.
- **`Rscript -e '...'` with backslash-heavy inline code can segfault** on this Windows
  environment's Git Bash + Rscript combination for reasons not fully diagnosed; writing the same
  code to a `.R` file first and running `Rscript path/to/file.R` was reliable every time. Prefer
  a script file over `-e` for anything beyond a one-liner.

## Why the "845-skill library" search found nothing for this module

A keyword search of the third-party `clinical-skills` library (`P for trend`, `model 1 model 2
model 3`, `complex survey`, `E-value`, `multiple imputation`, `sensitivity analysis NHANES`) came
back with **zero** hits for any of this module's five core actions. `forest plot` alone returns 8
hits, all meta-analysis skills (each forest-plot row is an independent published study) - a
different statistical object from this module's forest plot (each row is a subset of one cohort).
Do not reach for a meta-analysis skill to build a subgroup-effect-modification forest plot.
