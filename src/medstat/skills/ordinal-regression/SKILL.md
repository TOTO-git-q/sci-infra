---
name: ordinal-regression
description: >
  Model an outcome with three or more categories without throwing the categories away: the
  proportional odds (cumulative logit) model for an ORDERED outcome with a common odds ratio per
  predictor, Model 1/2/3 progression, the proportional-odds assumption checked rather than assumed
  (likelihood-ratio tests of nominal effects, plus the Brant test when the brant package is
  installed), the partial proportional odds model reported ALONGSIDE the common odds ratio for any
  covariate that violates it, the multinomial (baseline-category) logit for an UNORDERED outcome with
  relative risk ratios, a survey-weighted proportional odds model with design degrees of freedom, and
  predicted category probabilities with intervals and a stacked-bar figure. Use this whenever the
  outcome is a graded or categorical scale rather than a yes/no event: modified Rankin scale (mRS)
  shift analysis, Glasgow Outcome Scale, NYHA class, disease severity grades, Likert-type outcomes,
  discharge destination, disease subtype. Trigger words: ordinal logistic regression, ordinal
  regression, proportional odds, proportional odds model, cumulative logit, cumulative link model,
  clm, polr, partial proportional odds, generalized ordered logit, Brant test, parallel lines
  assumption, test of parallel regression, multinomial logistic regression, multinomial logit,
  baseline-category logit, relative risk ratio RRR, mRS shift analysis, shift analysis, modified
  Rankin scale, Glasgow Outcome Scale, NYHA class, ordinal outcome, ordered categorical outcome, Likert
  outcome, nominal outcome, 有序logistic, 有序多分类logistic回归, 比例优势模型, 累积logit, 偏比例优势,
  平行线检验, Brant 检验, 多分类logistic, 无序多分类, 多项logit, 相对风险比, mRS 位移分析, 改良Rankin量表,
  等级资料回归, 有序结局, marginal standardisation, standardized predicted probabilities, 边际标准化预测概率,
  trend test factor versus score, 趋势检验, subgroup interaction, 亚组交互检验, E-value, E值. Also reach for it the moment someone is about to dichotomise an ordinal scale
  (mRS 0-2 versus 3-6, "good versus poor") or to run several separate binary logistic regressions on
  the cut-points of one scale - the proportional odds model uses the whole scale and tests whether one
  odds ratio is a fair summary. NOT for a yes/no outcome (use assoc-workflow with --model logistic),
  NOT for a time-to-event outcome (use assoc-workflow with --model cox, or competing-risks), NOT for a
  count or rate (assoc-workflow --model poisson), NOT for agreement between two raters on an ordinal
  scale (use agreement), and NOT for a continuous exposure's dose-response shape (use rcs-analysis).
license: MIT
---

# An outcome with categories needs a model that keeps them, and a test that says whether one odds ratio is enough.

Most graded scales are analysed in one of two lossy ways: cut at a threshold and treated as a binary
outcome, or run through several separate logistic regressions that nobody pools. The proportional
odds model does the sensible thing in between. It estimates one odds ratio per predictor across all
cut-points of the scale, which is more efficient than any single dichotomisation, and it comes with a
testable assumption - that the odds ratio really is the same at every cut-point. This module fits
the model, tests the assumption instead of asserting it, and when the assumption fails for a
covariate it reports what the covariate does at each threshold next to the common odds ratio.

Method basis: McCullagh 1980 (J R Stat Soc B 42:109) for the cumulative logit model; Peterson and
Harrell 1990 (Appl Stat 39:205) for partial proportional odds; Brant 1990 (Biometrics 46:1171) for
the assumption test; Agresti, Categorical Data Analysis 3e (2013) ch. 8 for the baseline-category
logit; Lumley, Complex Surveys (2010) for the design-based proportional odds fit; Bath et al. 2007
(Stroke 38:1911) and Altman and Royston 2006 (BMJ 332:1080) for the cost of dichotomising. Every
statistical ruling this module makes beyond those sources is written down in
`references/method-notes.md`.

## The things to internalise

1. **The order of the categories is a scientific declaration, not a data property.** `--outcome-levels
   0,1,2,3,4,5,6` is required for an ordinal outcome and the run is refused without it
   (`MS_INVALID_PARAMETER`, rule OR-04). Alphabetical order would put "10" before "2" and "Severe"
   before "Mild"; the engine will not guess.
2. **The common odds ratio is an assumption until the test says otherwise.** The drafted Methods
   states that the proportional odds assumption was assessed with likelihood-ratio tests of nominal
   effects for each covariate. When a covariate fails (P below `--alpha`), rule OR-03 fires and the
   Results report the partial proportional odds model for that covariate alongside the common odds
   ratio. The module never silently keeps the proportional odds model when the test fails and never
   silently swaps it either - both are reported and you say which one answers the question.
3. **A two-category outcome is not this module's problem.** With only two observed categories the
   run is refused (OR-01) and points at `assoc-workflow --model logistic`; `--force` overrides that,
   and the override is recorded in the QC report.
4. **Direction is written on every run.** Throughout, an odds ratio above 1 means higher odds of a
   HIGHER category of the outcome. On the mRS that is worse function, so a protective treatment has
   an odds ratio below 1. The drafted sentences say which way the interval points and never write a
   direction word an interval containing 1 does not support.
5. **Multinomial effects are relative risk ratios, not odds ratios against everything else.** Each
   coefficient compares one outcome category with the reference category. The drafted Methods says so
   in words (rule OR-08), because reading an RRR as "the odds of this category versus all the others"
   is the commonest misreading of the output.
6. **Predicted probabilities are conditional by default, and the figure says how.** They are computed
   at the Model 3 covariate means (continuous) and reference levels (categorical), not marginally
   standardised, and the table footnote and the Methods say so (OR-10). `--pred-standardize marginal`
   gives the absolute-scale answer papers usually need: every analysed participant's exposure is set
   to each level in turn, the model's category probabilities are predicted at the participant's own
   covariates, and the predictions are averaged (weighted under a survey design). The two are
   different estimands; the module never mixes them in one table.
7. **A survey design changes which diagnostics are valid.** Under `--weights/--svy-strata/--svy-psu`
   the odds ratios come from `survey::svyolr` with design degrees of freedom, but the likelihood-ratio
   test of nominal effects is not design-based; it is shown as a screening result and any
   threshold-specific odds ratios come from design-based cut-specific logistic models (OR-09).
   Multinomial under a survey design is refused (`MS_NOT_IMPLEMENTED`) rather than quietly run
   unweighted.

## Workflow

### Step 1 - Declare the outcome

| What you have | Flags |
|---|---|
| An ordered scale | `--outcome mrs --outcome-levels 0,1,2,3,4,5,6` (lowest first) |
| Unordered categories | `--outcome dest --outcome-type nominal` (optional `--outcome-levels`, `--reference-level Home`) |

For a nominal outcome the reference category is `--reference-level` if you give one, otherwise the
first of `--outcome-levels`, otherwise the most frequent category. The rule used is printed in the
Methods.

### Step 2 - Declare the exposure and the covariate tiers

`--exposure` is one variable (continuous, binary or categorical). `--model1`, `--model2` and
`--model3` are comma-separated covariate lists in the assoc-workflow tradition: Model 1 is the
unadjusted (or minimally adjusted) model, each later tier must contain every covariate of the earlier
one, and the highest tier you give is the **primary model** that drives the proportional odds
checks, the forest plot and the predicted probabilities. Every tier is fitted to the same
complete-case participants, and the number excluded is stated. A numeric covariate is a linear term;
`--categorical a,b` forces an unordered factor, and `--predictor-ref 'sex=F;dose=low'` sets reference
levels (default: first level, numeric-aware).

### Step 3 - Supply `--labels`

Every table cell, figure label and drafted sentence uses your labels. A column without a label falls
back to a tidied column name and is listed by OR-07; no raw identifier with underscores reaches a
reader.

### Step 4 - Run it

```bash
Rscript scripts/run_ordinal.R \
  --data trial.csv --outcome mrs --outcome-levels 0,1,2,3,4,5,6 \
  --exposure treatment --model2 age,sex --model3 age,sex,nihss \
  --labels "mrs=Modified Rankin Scale at 90 days;treatment=Treatment;age=Age (years);sex=Sex;nihss=Baseline NIHSS" \
  --outdir ordinal-output --prefix mrs
```

**Via MCP (when the `medstat` server is connected):** call `medstat_run(module="ordinal-regression",
args={"data": "trial.csv", "outcome": "mrs", "outcome-levels": "0,1,2,3,4,5,6", "exposure":
"treatment", "model2": "age,sex", "model3": "age,sex,nihss", "labels": "mrs=Modified Rankin Scale at
90 days;treatment=Treatment;age=Age (years);sex=Sex;nihss=Baseline NIHSS", "outdir":
"ordinal-output", "prefix": "mrs"})` with the same flags as keys (drop the leading `--`; `true` for
bare switches such as `force`). The manifest lists artifacts, triggered QC rules, engine warnings and
the effect table; `medstat_read(path)` opens any file. The Rscript command above remains valid
without MCP. `Rscript scripts/run_ordinal.R --help` lists every option.

A multinomial run and a survey-weighted run:

```bash
Rscript scripts/run_ordinal.R --data discharge.csv --outcome dest --outcome-type nominal \
  --reference-level Home --exposure treatment --model3 age,sex --labels labels.csv --outdir nom-output

Rscript scripts/run_ordinal.R --data survey.csv --outcome mrs --outcome-levels 0,1,2,3,4,5,6 \
  --exposure treatment --model3 age,sex,nihss --weights w --svy-strata strat --svy-psu psu \
  --labels labels.csv --outdir svy-output
```

Absolute-scale probabilities, trend test, subgroups and E-values on a multinomial outcome (every
option is independent; none changes the default output):

```bash
Rscript scripts/run_ordinal.R --data cohort.csv --outcome dispo --outcome-type nominal \
  --reference-level home --exposure mobility_level --categorical mobility_level \
  --model2 age,sex --model3 age,sex,charlson,sofa \
  --pred-standardize marginal --pred-ci bootstrap --n-boot 200 \
  --trend-test --subgroups age_group,sex,unit --sensitivity evalue --outcome-rare false \
  --labels labels.csv --outdir dispo-output
```

### Step 5 - Read `qc/<prefix>_qc.md` before the draft

OR-01 through OR-11 all report, pass or fail, each with its source; OR-12 to OR-15 appear only on a run that asked for the matching option. Read OR-03 first on any ordinal run.

## Flags

| Flag | Use it when |
|---|---|
| `--data`, `--outcome`, `--exposure`, `--outdir` | always |
| `--outcome-type ordinal\|nominal` | default `ordinal`; `nominal` selects the multinomial logit |
| `--outcome-levels a,b,c` | required for ordinal, in order, lowest first; optional for nominal |
| `--reference-level L` | nominal only |
| `--model1/--model2/--model3 a,b` | covariate tiers; nested, highest given is primary |
| `--categorical a,b`, `--predictor-ref 'v=level;...'` | numeric codes that are categories; reference levels |
| `--weights W --svy-strata S --svy-psu P` | all three or none (`MS_SURVEY_INCOMPLETE` otherwise); ordinal route only; `--nest true\|false` |
| `--pred-ci delta\|bootstrap` | interval for predicted probabilities; `bootstrap` = 500 parametric draws seeded by `--seed` (conditional) |
| `--pred-standardize conditional\|marginal` | default `conditional` (output unchanged). `marginal` = set every analysed row's exposure to each level, predict, average (survey: weighted). Interval: delta method on the logit scale, or with `--pred-ci bootstrap` a seeded percentile interval from `--n-boot N` (default 200, minimum 20) nonparametric resamples, the model refitted in each. Fewer than 90% converged refits: the interval is refused, point estimates kept (OR-12). Bootstrap under a survey design: `MS_NOT_IMPLEMENTED` |
| `--trend-test` | categorical exposure with 3+ levels: factor versus integer score in the same rows; LRT for departure from log-linear trend (df (K-2) x (J-1) nominal, K-2 ordinal) and the per-level score ratio, every tier. Needs `--categorical` for a numeric code. Refused under a survey design |
| `--exposure-order a,b,c` | levels lowest first, for the integer score; required when the levels are not numbers (numeric levels are ordered numerically) |
| `--subgroups a,b,c` | categorical columns (a continuous column is refused): exposure-by-subgroup LRT per variable, Benjamini-Hochberg across variables, within-stratum ratios, forest plot. The exposure enters as one term (continuous, two-level, or the integer score). Refused under a survey design |
| `--sensitivity evalue`, `--outcome-rare true\|false` | E-values for the primary-model exposure contrasts (and the per-level score row) and the CI limit nearer the null; default `false` = square-root conversion of the ratio (common outcome), `true` = ratio used as a risk ratio |
| `--digits N` | decimals for odds ratios in tables and prose (default 2) |
| `--labels PATH\|'a=A;b=B'` | reader-facing labels |
| `--prefix`, `--alpha`, `--seed`, `--spec FILE` | file prefix, two-sided alpha (also the PO-test threshold), seed, replayable YAML |
| `--force` | proceed despite OR-01; recorded in the QC report |

## What gets produced

| File | Contents |
|---|---|
| `tables/<prefix>_or_main.{csv,md}` | Model 1/2/3 side by side, exposure first, every covariate's ratio, CI and P in the highest tier; for a nominal outcome one block per non-reference category |
| `tables/<prefix>_po_test.{csv,md}` | ordinal only: likelihood-ratio test of a nominal effect per covariate (df = K-2), Brant omnibus and per-covariate rows when brant is installed |
| `tables/<prefix>_ppo.{csv,md}` | only when OR-03 fires: threshold-specific odds ratios for the flagged covariates (`ordinal::clm` nominal effects, or design-based cut-specific logistic models under a survey design) |
| `tables/<prefix>_predicted_probs.{csv,md}` | predicted probability of every category at each exposure value, with intervals |
| `tables/<prefix>_outcome_distribution.{csv,md}` | counts and percentages per category among the analysed participants |
| `tables/<prefix>_effect_table.csv` | every released ratio in the suite's shared tidy schema (`effect_type` OR; multinomial rows are `other` with `contrast = multinomial_RRR`) |
| `tables/<prefix>_trend_test.{csv,md}` | only with `--trend-test`: per tier and outcome category the per-level score ratio, departure LRT (chi-square, df, P), overall and trend LRTs |
| `tables/<prefix>_subgroup_{interaction,strata}.{csv,md}` | only with `--subgroups`: LRT chi-square, df, P and BH-adjusted P per subgroup variable; within-stratum ratios with stratum N and outcome counts |
| `tables/<prefix>_evalues.{csv,md}` | only with `--sensitivity evalue`: ratio, CI, E-value (point) and E-value (CI limit) per contrast |
| `figures/<prefix>_forest.png` | forest plot of the primary model, on the shared renderer |
| `figures/<prefix>_subgroup_forest.png` | only with `--subgroups`: within-stratum ratios, one series per outcome category, P for interaction on each header row |
| `figures/<prefix>_predicted_probs.png` | stacked bars of predicted category probabilities per exposure value |
| `draft/<prefix>_{methods,results}.md` | English drafts with every number read from the fitted results |
| `qc/<prefix>_qc.{csv,md}` `_diagnostics.csv` | OR-01..OR-11 with severity, action and source; engine, agreement, flagged covariates, Brant availability |
| `provenance/<prefix>_{results.json,resolved_spec.yml,session_info.txt}` | key results, a replayable spec (`--spec`), package versions |

## QC rules

| Rule | Severity | One-line source |
|---|---|---|
| OR-01 Outcome has at least three observed categories | blocking (`--force`) | WP-N1 spec; Bath 2007; Altman and Royston 2006 |
| OR-02 Every category holds at least 10 observations | warning | WP-N1 spec; Agresti 3e ch. 8 |
| OR-03 Proportional odds holds for every covariate | warning | Peterson and Harrell 1990; Brant 1990 |
| OR-04 Outcome order declared | refusal (`MS_INVALID_PARAMETER`) | McCullagh 1980; WP-N1 spec |
| OR-05 Two estimation engines agree (1e-4 on the log odds) | warning | WP-N1 spec |
| OR-06 Complete-case exclusions disclosed with counts | warning | suite convention |
| OR-07 Labels cover every reader-facing variable | warning | suite convention |
| OR-08 Multinomial effects are RRR, not ORs against all other categories | info | Agresti 3e sec. 8.1 |
| OR-09 Survey route: scope of the design-based diagnostics | warning | Lumley 2010; svyolr documentation |
| OR-10 Predicted probabilities are conditional on fixed covariate values | info | WP-N1 spec |
| OR-11 Covariate tiers nested and declared | refusal (`MS_INVALID_PARAMETER`) | assoc-workflow convention |
| OR-12 Marginal bootstrap: at least 90% of resamples converged (only with `--pred-standardize marginal --pred-ci bootstrap`) | warning; the interval is refused, point estimates kept | WP-M1 spec; Efron and Tibshirani 1993; Muller and MacLehose 2014 |
| OR-13 Trend test: log-linear form adequate, else level contrasts primary (only with `--trend-test`) | warning when the departure LRT rejects | Agresti 3e ch. 8 |
| OR-14 Subgroups: every stratum estimable, exploratory scope (only with `--subgroups`) | warning when a stratum or interaction model could not be estimated cleanly | Benjamini and Hochberg 1995; Sun et al. 2014 |
| OR-15 E-values: scale conversion and scope (only with `--sensitivity evalue`) | info | VanderWeele and Ding 2017 |

Full trigger conditions and required actions: `references/qc-rules.md`.

## Hard rules

- Never infer the order of an ordinal outcome. No `--outcome-levels`, no run.
- Never collapse categories automatically. OR-02 suggests it; you decide, on substantive grounds.
- Never keep the proportional odds model silently when its test fails, and never replace it silently.
- Never run an ordinal or multinomial model on a two-category outcome without `--force`.
- Never read a multinomial coefficient as an odds ratio against all other categories.
- Never run a multinomial model under a survey design without saying the design was ignored; the
  module refuses instead.
- Never print a raw column name on a reader-facing surface.
- A missing package is a typed `MS_MISSING_PACKAGE`: `nnet` missing refuses the multinomial route
  with no scientific artifact; `ordinal` missing falls back to `MASS::polr` and says so; `brant`
  missing skips the Brant test with a typed note and runs everything else.

## When this is the wrong tool

- **Two categories.** Use `assoc-workflow` with `--model logistic`.
- **Time to an event, or competing events.** `assoc-workflow --model cox` or `competing-risks`.
- **A count or rate outcome.** `assoc-workflow --model poisson`.
- **Agreement between raters on an ordinal scale.** `agreement` (weighted kappa, ICC).
- **Repeated ordinal measures on the same person** (mixed or GEE ordinal models). Not covered here;
  `longitudinal-change` handles continuous repeated outcomes only.
- **A continuous outcome that was binned for convenience.** Model the continuous variable.
- **The shape of a continuous exposure's dose-response.** `rcs-analysis`.

## Reference files

| Situation | File |
|---|---|
| An OR-* guardrail triggered and you want the trigger, severity and action | `references/qc-rules.md` |
| You want to know why a default is what it is (reference level, predicted-probability contrast, tolerance, interval method, survey diagnostics) | `references/method-notes.md` |

## Known limitations

- **Logit link only.** Probit, complementary log-log and other cumulative links are not offered.
- **No random effects.** Clustered or repeated ordinal outcomes need a mixed-model package this module does not call.
- **Multinomial under a survey design is not implemented.** It is refused by name.
- **Adjacent-category and continuation-ratio models are not offered.** Proportional odds, partial
  proportional odds and the baseline-category logit are the three families.
- **The partial proportional odds model relaxes the covariates the likelihood-ratio test flags and
  keeps the rest proportional.** It is not a fully generalised ordered logit, and the predicted
  probabilities always come from the primary proportional odds model; a flagged exposure is therefore
  summarised with an average effect there and a threshold-specific table beside it.
- **Survey PO diagnostics are screening-only** (OR-09). `--trend-test` and `--subgroups` are refused under a
  survey design (their likelihood-ratio tests are not design-valid); a bootstrap interval for marginal
  probabilities is refused there too (the delta interval is available).
- **Interaction terms: only the one exposure-by-subgroup term of `--subgroups`.** It tests the exposure as a
  single term (continuous, two-level, or the integer score), so a categorical exposure with 3+ levels is
  tested for a log-linear modification, not level by level. No other interactions and no spline terms:
  a covariate enters linearly or as a factor.
- **E-values are heuristic for these models.** The square-root conversion is the binary-outcome result;
  applied to a multinomial relative risk ratio it treats the contrast as that of two categories, and applied
  to a proportional odds ratio it is a heuristic extension (OR-15). E-values are given for the primary tier's
  exposure contrasts only, never for covariates.
- **Missing data are handled by complete-case analysis,** with the exclusion stated. Use the
  `missing-data` module to build imputations first if that is not acceptable.
