---
name: quantile-regression
description: >
  Estimate the effect of an exposure on the MEDIAN or on the TAILS of a skewed continuous outcome
  instead of on its mean: conditional quantile regression (quantreg::rq) at one quantile level or a
  grid (0.1, 0.25, 0.5, 0.75, 0.9), Model 1/2/3 covariate progression, bootstrap confidence intervals
  (xy-pairs bootstrap by default, the cluster bootstrap when a cluster id or a survey PSU is given,
  nid sandwich or rank inversion on request), a survey-weighted estimator with a PSU-cluster bootstrap
  that is declared as NOT a full design-based variance, the quantile process plot (coefficient
  against tau with the OLS mean difference as a reference line and band), a test of equality of the
  exposure coefficient across tau with the warning that "a single median effect understates it",
  predicted conditional quantiles at exposure levels, a quantile-crossing check, and drafted Methods
  and Results with every number read from the fit. Use this whenever the outcome is skewed and the
  reader wants a median or a percentile, not a mean: length of stay, hospital days, costs and
  charges, biomarker or laboratory levels, waiting times, birth weight tails. Trigger words: quantile
  regression, median regression, conditional quantile, quantile process plot, effect on the median,
  effect on the 90th percentile, tail effect, skewed outcome, skewed continuous outcome, length of
  stay, hospital days, cost, charges, expenditure, biomarker level, distributional effect,
  heterogeneous treatment effect across the distribution, quantreg, rq, 分位数回归, 中位数回归,
  条件分位数, 分位数过程图, 住院天数, 住院日, 费用, 偏态结局, 偏态分布, 中位数差异, 尾部效应,
  分布异质性. Also reach for it the moment someone is about to log-transform a skewed outcome only to
  back-transform a mean, or to report a mean difference for a variable whose distribution is plainly
  asymmetric. NOT for the MEAN effect on a roughly symmetric outcome (use assoc-workflow with --model
  linear), NOT for a yes/no outcome (assoc-workflow --model logistic), NOT for a time-to-event outcome
  (assoc-workflow --model cox, survival-nonph or competing-risks), NOT for a count or rate
  (assoc-workflow --model poisson), NOT for a graded or categorical scale (ordinal-regression), NOT for
  the shape of a continuous exposure's dose-response (rcs-analysis), and NOT for repeated measures
  on the same person (longitudinal-change).
license: MIT
---

# A skewed outcome has no single "effect": ask the median, then ask the tails.

A mean difference is the right summary only when the outcome is roughly symmetric. A length of
stay, a cost or a biomarker concentration is typically right-skewed, a few extreme values drive
the mean, and a treatment can shorten the typical stay without touching the longest ones, or the
reverse. Quantile regression models a chosen quantile of the outcome conditional on the covariates,
so the coefficient reads as "the difference in the median (or the 90th percentile) between exposed
and unexposed at the same covariate values". Fitted at a grid of quantile levels it also shows
whether one number is a fair summary. This module fits the models, draws the quantile process plot
beside the OLS mean, tests whether the exposure coefficient is the same across the distribution, and
refuses to pretend a thin tail or a pile of zeros can be estimated.

Method basis: Koenker and Bassett 1978 (Econometrica 46:33) for the estimator; Koenker, Quantile
Regression (2005) for computation and inference; Koenker and Bassett 1982 (Econometrica 50:43) for the
equality of slopes across quantiles; Hagemann 2017 (J Am Stat Assoc 112:446) for the cluster-robust
bootstrap; Machado and Santos Silva 2005 (J Am Stat Assoc 100:1226) for discrete and zero-heavy
outcomes; Chernozhukov, Fernandez-Val and Galichon 2010 (Econometrica 78:1093) for quantile crossing.
Every statistical ruling this module makes beyond those sources is written down in
`references/method-notes.md`.

## The things to internalise

1. **A coefficient is a difference in a conditional quantile, in the outcome's own units.** For a
   continuous exposure it is the change in the tau-th quantile per 1-unit increase; for a categorical
   one it is the difference against the reference level. It is NOT the difference between the medians
   of the two groups' raw distributions, and NOT an effect on any individual person: it compares
   quantiles of conditional distributions.
2. **One tau is one slice; the grid is the answer.** `--tau 0.5` gives the effect on the median.
   `--tau-grid` (bare = 0.1, 0.25, 0.5, 0.75, 0.9) adds the process plot, the equality test and the
   crossing check. When the equality test rejects, QR-02 fires with the warning "a single median effect
   understates it" (or "misrepresents it" when the median is where the effect is largest), and the
   drafted Results report the range across tau instead of the median alone.
3. **The OLS mean is drawn next to the quantile curve on purpose.** If the quantile coefficients sit on
   the OLS line, the outcome is a location shift and the mean already tells the story; if they fan
   out, the mean hides it. The OLS reference uses robust (HC1) or cluster-robust (CR1) SEs, or the
   design-based `survey::svyglm` fit under a survey design.
4. **The equality test is a bootstrap Wald test with common random numbers, not `anova.rq` alone.**
   `anova.rq` cannot cluster or weight and its default error model is iid; the module tests equality
   from the bootstrap covariance of the adjacent-tau contrasts (same resampling draws at every tau),
   which respects weights, clusters and categorical exposures. For an unweighted, unclustered run
   the Koenker-Bassett `anova.rq` test, per exposure coefficient and jointly over all slopes, is
   reported beside it as a cross-check.
5. **A thin tail is refused, not estimated.** QR-01 blocks any tau with fewer than 30 / min(tau,
   1 - tau) analysed participants (n = 60 for the median, 300 for tau = 0.1 or 0.9). `--force`
   overrides it and the override is recorded.
6. **Ties break quantiles.** If more than 20% of the outcome equals one value (zeros are the usual
   case: no stay, no cost) QR-03 fires and points at a two-part model. QR-04 refuses an outcome with
   fewer than 10 distinct values.
   **A degenerate vertex solution is refused.** On an integer-valued outcome with few distinct values,
   `quantreg::rq` can return a linear-programming vertex: the exposure coefficient is ~1e-15 at every
   tau while the bootstrap SE is positive, and the covariate coefficients are exact integers, so the
   result would read as P ~ 1. QR-12 refuses it (after the fit, before any table); jitter the outcome
   (`dither`), use a count or ordinal model, or use `assoc-workflow`.
7. **The survey route is a weighted estimator, not a design-based one.** The sampling weight enters
   `rq(weights = )`, the PSU is the bootstrap cluster, and the drafted Methods says: weighted
   estimator with cluster-bootstrap standard error, not a full design-based variance (strata and
   finite-population corrections are not used). A design without a PSU, or strata alone, is refused
   (`MS_SURVEY_INCOMPLETE`).
8. **Separate fits can cross.** Fitting each tau on its own can give a 75th percentile below the
   median for some covariate profile. QR-08 counts the analysed rows where that happens.

## Workflow

### Step 1 - Declare the outcome and the question

| What you want | Flags |
|---|---|
| The effect on the median | `--outcome los --exposure treatment` (default `--tau 0.5`) |
| The effect across the distribution | add `--tau-grid` |
| A specific percentile | `--tau 0.9`, or `--tau-grid 0.05,0.5,0.95` |
| Clustered data (patients within hospitals) | `--cluster hospital` |
| A survey sample | `--weights w --svy-psu psu` (and `--svy-strata strata` when stratified) |

### Step 2 - Declare the covariate tiers

`--model1`, `--model2`, `--model3` are comma-separated covariate lists, nested, with the exposure
always included; the highest tier given is the **primary model** that drives the process plot, the
equality test and the predictions. Every tier is fitted to the same complete-case participants.
`--categorical a,b` forces an unordered factor; `--predictor-ref 'dose=low'` sets a reference level.

### Step 3 - Supply `--labels`

Every table cell, figure label and drafted sentence uses your labels; a variable without one is
listed by QR-06 and falls back to a tidied column name.

### Step 4 - Run it

```bash
Rscript scripts/run_qreg.R \
  --data stays.csv --outcome los --exposure treatment \
  --model2 age,sex --model3 age,sex,severity --tau-grid \
  --labels "los=Length of stay (days);treatment=Treatment;age=Age (years);sex=Sex;severity=Severity score" \
  --outdir qreg-output --prefix los
```

**Via MCP (when the `medstat` server is connected):** call `medstat_run(module="quantile-regression",
args={"data": "stays.csv", "outcome": "los", "exposure": "treatment", "model2": "age,sex", "model3":
"age,sex,severity", "tau-grid": true, "labels": "los=Length of stay (days);treatment=Treatment;age=Age
(years);sex=Sex;severity=Severity score", "outdir": "qreg-output", "prefix": "los"})` with the same
flags as keys (drop the leading `--`; `true` for bare switches such as `tau-grid` or `force`). The
manifest lists artifacts, triggered QC rules, engine warnings and the effect table; `medstat_read(path)`
opens any file. The Rscript command above remains valid without MCP. `Rscript scripts/run_qreg.R
--help` lists every option.

A survey run and a cluster run:

```bash
Rscript scripts/run_qreg.R --data survey.csv --outcome cost --exposure treatment --model3 age,sex \
  --weights w --svy-strata strat --svy-psu psu --tau-grid --labels labels.csv --outdir svy-output

Rscript scripts/run_qreg.R --data multicentre.csv --outcome los --exposure treatment --model3 age,sex \
  --cluster hospital --tau-grid 0.25,0.5,0.75 --labels labels.csv --outdir cluster-output
```

### Step 5 - Read `qc/<prefix>_qc.md` before the draft

QR-01 through QR-12 all report, pass or fail, each with its source. Read QR-02 (does the median tell
the whole story?), QR-03 (ties) and QR-07 (what the standard errors are) first.

## Flags

| Flag | Use it when |
|---|---|
| `--data`, `--outcome`, `--exposure`, `--outdir` | always |
| `--tau a[,b,...]` | quantile level(s) strictly between 0 and 1; default `0.5` |
| `--tau-grid [a,b,...]` | adds a grid; bare flag = `0.1,0.25,0.5,0.75,0.9`; enables process plot, equality test, crossing check |
| `--model1/--model2/--model3 a,b` | covariate tiers; nested, highest given is primary |
| `--categorical a,b`, `--predictor-ref 'v=level;...'` | numeric codes that are categories; reference levels |
| `--se boot\|nid\|rank` | default `boot`; `nid` and `rank` only for an unweighted, unclustered analysis |
| `--n-boot N` | bootstrap replicates (default 500; fewer than 200 raises QR-07) |
| `--cluster NAME` | cluster id; cluster bootstrap (Hagemann 2017); cannot be combined with the survey flags |
| `--weights W --svy-psu P [--svy-strata S]` | survey weights AND a PSU (`MS_SURVEY_INCOMPLETE` otherwise); `--nest true\|false` |
| `--predict-at a,b,c` | continuous exposure: values for the predicted quantiles (default: 25th and 75th percentile) |
| `--digits N` | decimals for differences (default: chosen from the outcome's spread) |
| `--labels PATH\|'a=A;b=B'` | reader-facing labels |
| `--prefix`, `--alpha`, `--seed`, `--spec FILE` | file prefix, two-sided alpha, seed, replayable YAML |
| `--force` | proceed despite QR-01, QR-04 or QR-12; recorded in the QC report |

## What gets produced

| File | Contents |
|---|---|
| `tables/<prefix>_coef_primary.{csv,md}` | primary tier: every predictor, one block of columns per tau (difference, CI, P) plus the OLS mean |
| `tables/<prefix>_exposure_by_model.{csv,md}` | the exposure coefficient for every tier at every tau and by OLS |
| `tables/<prefix>_equality_test.{csv,md}` | grid only: bootstrap Wald test of equal coefficients across tau (exposure, all covariates), plus anova.rq cross-checks where valid |
| `tables/<prefix>_predicted_quantiles.{csv,md}` | predicted conditional quantiles at the exposure values, every tau, with intervals |
| `tables/<prefix>_outcome_summary.{csv,md}` | n, mean, SD, range and the empirical quantiles at the fitted taus |
| `tables/<prefix>_effect_table.csv` | every coefficient in the suite's shared tidy schema: quantile rows `effect_type = beta`, `level = "tau=0.5"`, the factor level of a categorical term in `stratum`; OLS rows `mean_diff` under `<tier>_ols` |
| `figures/<prefix>_process.png` | grid only: coefficient against tau with its band and the OLS mean difference as a dashed line with its own band |
| `draft/<prefix>_{methods,results}.md` | English drafts with every number read from the fitted results |
| `qc/<prefix>_qc.{csv,md}` `_diagnostics.csv` | QR-01..QR-12 with severity, action and source; equality test, crossing count, solver notes |
| `provenance/<prefix>_{results.json,resolved_spec.yml,session_info.txt}` | key results, a replayable spec (`--spec`), package versions |

## QC rules

| Rule | Severity | One-line source |
|---|---|---|
| QR-01 Every tau has n >= 30 / min(tau, 1 - tau) | blocking (`--force`) | WP-N9 spec; Chernozhukov 2005 |
| QR-02 The exposure coefficient does not differ across tau | warning | Koenker and Bassett 1982; WP-N9 spec |
| QR-03 No single outcome value holds more than 20% | warning | WP-N9 spec; Machado and Santos Silva 2005 |
| QR-04 The outcome has at least 10 distinct values | blocking (`--force`) | Koenker 2005 ch. 2 |
| QR-05 Complete-case exclusions disclosed with counts | warning | suite convention |
| QR-06 Labels cover every reader-facing variable | warning | suite convention |
| QR-07 Inference scope: SE method, bootstrap size, cluster count, survey caveat | warning | Hagemann 2017; Lumley and Scott 2017 |
| QR-08 Fitted quantile curves do not cross | warning | Chernozhukov et al. 2010 |
| QR-09 Covariate tiers nested and declared | refusal (`MS_INVALID_PARAMETER`) | assoc-workflow convention |
| QR-10 No solver warning other than routine non-uniqueness | warning | Koenker 2005 ch. 6 |
| QR-11 Survey / cluster declaration complete | refusal (`MS_SURVEY_INCOMPLETE`) | WP-N9 spec; Hagemann 2017 |
| QR-12 No degenerate LP-vertex solution (exposure ~0 at every tau, or all-integer coefficients on a coarse integer outcome) | blocking (`--force`; post-fit, `MS_QC_BLOCKED`) | Koenker 2005 ch. 2, 6; Machado and Santos Silva 2005 |

Full trigger conditions and required actions: `references/qc-rules.md`.

## Hard rules

- Never report a median effect as if it described the whole distribution when QR-02 has fired.
- Never estimate a quantile level the sample cannot support: QR-01 refuses it, and `--force` is
  recorded and must be disclosed.
- Never describe the survey route as a design-based analysis; the drafted Methods says what it is.
- Never read a quantile coefficient as an effect on an individual or as the difference between the
  groups' raw medians.
- Never print a raw column name on a reader-facing surface.
- A missing package is a typed `MS_MISSING_PACKAGE`: `quantreg` (or `survey` on the survey route, or
  `ggplot2`) missing refuses the run with no scientific artifact.

## When this is the wrong tool

- **A roughly symmetric outcome and a question about the mean.** `assoc-workflow --model linear`.
- **A yes/no outcome, or a time to an event.** `assoc-workflow` (`logistic`, `cox`), `survival-nonph`,
  `competing-risks`.
- **A count or a rate.** `assoc-workflow --model poisson`.
- **A graded scale (mRS, NYHA) or unordered categories.** `ordinal-regression`.
- **A lot of structural zeros** (more than 20% at one value). A two-part model first; QR-03 says so.
- **The shape of a continuous exposure's dose-response.** `rcs-analysis` (spline terms are not
  offered here).
- **Repeated measures on the same person.** `longitudinal-change`.

## Reference files

| Situation | File |
|---|---|
| A QR-* guardrail triggered and you want the trigger, severity and action | `references/qc-rules.md` |
| You want to know why a default is what it is (equality test, bootstrap, survey scope, OLS reference, effect-table layout) | `references/method-notes.md` |

## Known limitations

- **Linear terms only.** A covariate enters linearly or as a factor; no splines, no interactions.
- **Each tau is fitted separately,** so curves can cross (QR-08 counts it); no rearrangement is applied.
- **The survey route is not design-based** (QR-07): strata and finite-population corrections are not
  used, and under few PSUs the cluster bootstrap is unreliable (QR-07 warns below 30 clusters).
- **`--se nid` and `--se rank` cannot cluster or weight.** Under `rank`, the P value is the Wald P
  implied by the interval half-width, and predicted-quantile intervals use the nid covariance.
- **Not a count-data quantile model.** Machado and Santos Silva jittering is not offered (QR-12 only detects the degenerate result and asks you to jitter outside the module); QR-03 refuses
  to pretend a tied outcome is continuous.
- **Missing data are handled by complete-case analysis,** with the exclusion stated. Use the
  `missing-data` module to build imputations first if that is not acceptable.
