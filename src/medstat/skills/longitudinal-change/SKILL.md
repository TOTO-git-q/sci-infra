---
name: longitudinal-change
description: >
  Run the standard group-by-time longitudinal workup: estimated marginal means (EMM) plotted
  and tabulated over time (never raw observed means), a between-group difference table at
  every timepoint with 95% CI and P, a group-by-time interaction test computed from the same
  model and the same degrees-of-freedom method as the difference table, and an
  LC-01/LC-03..LC-13 QC guardrail report that catches the reviewer complaints (naive
  baseline-unadjusted trial analyses, geepack's non-monotone-missingness segfault, emmeans'
  silent asymptotic-df fallback past n=3000, the by=time adjust= no-op, isSingular()'s blind
  spot) before a reviewer does. Covers trial MMRM (mixed model for repeated measures), cohort
  LMM (linear mixed model, factor or continuous time), GEE (generalized estimating equations,
  population-averaged), survey-weighted longitudinal cohorts, and a subject-specific GLMM
  (generalized linear mixed model, lme4::glmer) for binary and count outcomes. Use this whenever the same
  people were measured more than once over calendar time or visit number and the question is
  "did the two (or more) groups change differently" - a clinical trial's repeated efficacy
  endpoint, a cohort's repeated biomarker/outcome measurement, a pre/post/follow-up design with
  more than 2 timepoints. Trigger words: MMRM, mixed model for repeated measures, linear mixed
  model, LMM, 线性混合效应模型, 重复测量混合效应模型, repeated measures, 纵向数据分析, 纵向分析,
  组别与时间交互, group by time interaction, group x time, treatment by visit interaction,
  estimated marginal means, EMM, LSM, least squares means, 估计边际均值, random intercept,
  random slope, 随机截距, 随机斜率, Kenward-Roger, Satterthwaite, GEE, 广义估计方程, working
  correlation, 工作相关矩阵, unstructured covariance, 无结构协方差, growth curve, trajectory
  analysis, 轨迹分析, panel data, 面板数据, HRS CHARLS ELSA 追踪调查, GLMM, glmer, generalized
  linear mixed model, 广义线性混合模型, subject-specific odds ratio, conditional odds ratio,
  个体特异性效应, 条件OR, 二分类纵向, 计数纵向, random intercept logistic, 混合效应logistic.
  Also reach for this before
  running a paired/repeated-measures ANOVA on data with any dropout (that requires complete
  cases and silently introduces selection bias), before hand-coding a "change from baseline"
  t-test at each visit with no correction for using the same subjects' baseline repeatedly, and
  before reporting a bare group x time interaction P-value with no per-timepoint table behind it.
  NOT for a single cross-section's exposure-outcome relationship (use assoc-workflow), NOT for a
  population-level secular trend where each cycle samples DIFFERENT people (use trend-analysis -
  this module requires the same --subject id to repeat across timepoints and hard-errors
  MS_NOT_LONGITUDINAL otherwise), and NOT for competing time-to-event outcomes (use
  competing-risks or a standard survival module).
license: MIT
---

# EMM trajectory + per-timepoint differences + interaction test - one engine, five fitting routes

A "did group A change differently from group B over time" question sounds like "fit one mixed
model." What actually has to come out the other end, matched and self-consistent, is: a plotted
trajectory of **estimated marginal means** (never raw observed means, which are biased by
informative dropout), a table of the between-group difference **at every timepoint** with a
real CI and P, and a **group-by-time interaction test** that used the same model object and the
same degrees-of-freedom approximation as the difference table - not a different one from
`anova()` versus `emmeans()`. Building these by hand is how a paper ends up with a random-
intercept model whose per-timepoint standard errors are quietly wrong at the visit that matters
most (see "The one thing to internalise" below), a `geepack` call that silently miscomputes -
or crashes the R process outright - on ordinary intermittent missing data, and a `contrast()`
call whose `adjust="bonferroni"` did nothing at all. Every one of those is a real, previously
measured defect (see `references/troubleshooting.md`); this skill's engine exists specifically
so none of them is possible to produce by accident.

Method basis: `research/phase2/P2-longitudinal-change.md` (this module's own spec: 12
methodology papers with verified PMIDs/DOIs, 10 applied papers split across the trial-MMRM and
cohort-LMM subtypes, and 13 re-run R experiments on real and simulated data) plus the shared
`_shared/` layer's `effect_table.R` (the tidy result schema), `report_engine.R` (the prose
primitives), and `survey_design.R` (complex-survey design discipline for the weighted branch).

## The one thing to internalise

**A random-intercept model forces the same standard error onto every timepoint, whether the
data support it or not.** When subjects' individual rates of change genuinely differ, this is
usually fine for the *global* interaction test (a 1000-repetition simulation in the source
report held that test at the nominal 5% Type I error rate across every level of heterogeneity
tested) - but the SAME model's Type I error rate at the **last timepoint alone** reached 11.5%
(2.3x nominal) at moderate heterogeneity and 15.0% (3x) at higher heterogeneity, while the FIRST
timepoint was simultaneously over-conservative. **A clean global interaction test is therefore
not evidence the random-intercept structure was adequate for the per-timepoint table** - and the
per-timepoint table, not the global test, is what papers actually report as the primary result,
usually at the LAST timepoint. This is why the engine checks random-effects degeneracy with
three criteria (`isSingular()` alone misses a fit with a random-effects correlation of
-0.99995), why a forced fallback to random-intercept-only ALSO triggers an unstructured-
covariance sensitivity fit reported alongside the primary result, and why `--design` has no
default: it decides 9 other defaults (baseline handling, random-effects structure, df method,
covariance structure, ...) in one step, because a trial and a cohort do not share a single one
of them.

## Workflow

### Step 1 - Decide `--design` before looking at the results

`--design trial | cohort` is required, has no default, and one wrong guess silently wrongs half
the run (see `references/engine-selection.md` for the full 9-row comparison table). The short
version:

| | `trial` | `cohort` |
|---|---|---|
| default engine | `mmrm` | `lmer` |
| time variable | factor (never continuous) | factor or continuous, by the question |
| default random effects | none (UN residual covariance instead) | random intercept (factor time) or intercept+slope (continuous time, K>2) |
| baseline | **required choice**: `ancova` (default-recommended) or `none` | default `none`; `ancova` only if explicitly justified |
| default df method | Kenward-Roger | Satterthwaite |

For a binary or count outcome there are two answers to two different questions. `--engine gee`
(or a weighted cohort, `--engine svyglm`) gives a **population-averaged (marginal)** odds/rate
ratio: "how much does the risk in the whole population differ between groups". `--engine glmm`
gives a **subject-specific (conditional)** odds/rate ratio from a generalised linear mixed model:
"how much does the odds differ for the same kind of person (the same random effect) in one group
versus the other". For a non-linear link the two are not interchangeable - the conditional ratio
lies further from 1 than the marginal one on the same data (a synthetic worked example in the
source report showed a 2.3x gap), and the drafted Methods always names which one was fitted.

`--outcome-type binary|count` with `--engine mmrm`/`lmer`, or with no `--engine` at all, is refused
(`MS_NOT_IMPLEMENTED`) rather than silently fitting a linear model to a 0/1 or count outcome or
silently choosing one of the two interpretations for you: pick `--engine gee`, `svyglm` or `glmm`.

### Step 2 - Run the engine

```bash
# Trial MMRM
Rscript scripts/run_longitudinal.R \
  --data trial.csv --design trial \
  --outcome madrs --subject usubjid --time avisit --group trt --group-ref Placebo \
  --time-levels "Week 4,Week 8,Week 12,Week 16" \
  --baseline base --baseline-handling ancova \
  --covariance us --df-method Kenward-Roger \
  --multiplicity bonferroni --outdir out/

# Cohort LMM, continuous time (a growth-curve / trajectory-slope question)
Rscript scripts/run_longitudinal.R \
  --data cohort.csv --design cohort \
  --outcome bmi --subject id --time wave --group exposed \
  --time-type continuous --outdir out/

# GEE, binary outcome, population-averaged OR
Rscript scripts/run_longitudinal.R \
  --data panel.csv --design cohort \
  --outcome hypertension --subject id --time wave --group treated \
  --outcome-type binary --engine gee --gee-corstr exchangeable --outdir out/
```

```bash
# GLMM, binary outcome, subject-specific (conditional) OR; random intercept per subject
Rscript scripts/run_longitudinal.R \
  --data panel.csv --design cohort \
  --outcome hypertension --subject id --time wave --group treated \
  --outcome-type binary --engine glmm --outdir out/

# GLMM, count outcome with a person-time offset and a random time slope (needs >= 3 timepoints)
Rscript scripts/run_longitudinal.R \
  --data panel.csv --design cohort \
  --outcome n_events --subject id --time wave --group treated \
  --outcome-type count --engine glmm --random slope --offset person_years --outdir out/
```

**Via MCP (when the `medstat` server is connected):** call `medstat_run(module="longitudinal-change", args={"data": "trial.csv", "design": "trial", "outcome": "madrs", "subject": "usubjid", "time": "avisit", "group": "trt", "group-ref": "Placebo", "time-levels": "Week 4,Week 8,Week 12,Week 16", "baseline": "base", "baseline-handling": "ancova", "covariance": "us", "df-method": "Kenward-Roger", "multiplicity": "bonferroni", "outdir": "out/"})` with the same flags as keys (drop the leading `--`; `true` for bare switches). The returned manifest lists artifacts, triggered QC rules, `engine_warnings` and the effect table; use `medstat_read(path)` for any file. The Rscript command above remains valid without MCP.

`Rscript scripts/run_longitudinal.R --help` lists every option. The ones that matter most beyond
the required `--data`/`--outcome`/`--subject`/`--time`/`--group`/`--design`:

| Option | Use it when |
|---|---|
| `--baseline NAME --baseline-handling ancova\|none` | trial: required, no default. cohort: optional, default `none` (Twisk 2018: RCT baseline rules do not transfer to observational cohorts) |
| `--time-type factor\|continuous` | cohort only; `factor` answers "how much difference at each visit," `continuous` answers "how much faster did one group change" (`--random-effects` auto-adapts) |
| `--random-effects auto\|intercept\|intercept_slope` | cohort only; `auto` follows the fallback chain in `references/engine-selection.md` sec B, never picks a random slope with K<=2 |
| `--covariance us\|toeph\|csh\|ar1h\|toep\|ad\|adh\|cs\|ar1` | trial only; a starting point, only steps down the chain on an actual non-convergence, never pre-emptively (mmrm's UN converges far more often than SAS-era folklore suggests) |
| `--engine mmrm\|lmer\|gee\|svyglm\|glmm` | overrides the design's default; `--weights`/`--svy-strata`/`--svy-psu` FORCE `svyglm` regardless of what you pass here (`--engine glmm` with a survey design is refused, `MS_NOT_IMPLEMENTED`: there is no design-weighted GLMM) |
| `--outcome-type continuous\|binary\|count` | binary/count get OR/IRR via `--engine gee`/`svyglm` (population-averaged) or `--engine glmm` (subject-specific / conditional); the scope is stated in Methods; `--engine mmrm`/`lmer`, or no `--engine`, refuses a non-continuous outcome (`MS_NOT_IMPLEMENTED`) |
| `--random intercept\|slope` `--nagq N` `--family poisson\|nbinom2` `--offset NAME` | `--engine glmm` only. `--random slope` adds a random time slope with an unstructured intercept-slope correlation (needs K >= 3; falls to LC-12 if the data cannot support it). `--nagq N` (default 1 = Laplace) uses adaptive Gauss-Hermite quadrature with N nodes: more accurate for a binary outcome with few events per subject or a large random-intercept variance, slower, and only available for a random-intercept model. `--family nbinom2` (count) fits a negative-binomial GLMM through `glmmTMB` (typed `MS_MISSING_PACKAGE` refusal if it is not installed). `--offset NAME` (count): a column of positive exposure (person-time); the engine uses `log()` of it, and EMM rates are per one unit of exposure |
| `--gee-corstr exchangeable\|ar1\|unstructured\|independence` `--gee-small-cluster-correction auto\|CR2\|none` | GEE only; `unstructured` is REJECTED (not silently degraded) on non-monotone missing data - see `references/troubleshooting.md` E1 |
| `--multiplicity none\|bonferroni\|holm\|sidak` | corrects across ALL timepoints jointly, the only form that is not a silent emmeans no-op |
| `--covars a,b,c` `--group-ref LEVEL` | additional adjustment covariates (constant per subject); reference level for `--group` |
| `--force` | proceed past a blocked draft after reading `qc/*_warnings.md` |
| `--alpha A` | significance level; changes the CI width AND every "95% CI" label to match |
| `--time-levels a,b,c` | required whenever `--time` is not numeric/Date/an ordered factor (e.g. an ADaM-style AVISIT column) -- gives the chronological order explicitly; refused (`MS_TIME_ORDER_UNSPECIFIED`) otherwise rather than silently sorted alphabetically |
| `--outcome-label`/`--group-label`/`--time-label`/`--baseline-label TEXT` | reader-facing text for Methods/Results/the figure; each defaults to the matching column name |

Read `out/qc/<prefix>_warnings.md` first if the run says a rule triggered, then
`out/draft/<prefix>_draft.md`. Do not retype numbers into prose from the console; if an estimate
changes, re-run.

### Step 3 - Read the QC report before the draft

`qc/<prefix>_warnings.md` runs rules LC-01, LC-03..LC-10, plus LC-11..LC-13 on a `--engine glmm`
run (`references/qc-rules.md` has the full table; LC-01, a naive baseline-unadjusted trial
analysis, and LC-11, a GLMM that did not converge, block the draft by default). A blocked draft is not a bug; fix the underlying issue or re-run with
`--force` once you have deliberately decided to proceed anyway (the override is recorded in
`provenance/`).

### Step 4 - Read the interaction test AND the per-timepoint table, not one instead of the other

Three conventions coexist in the applied literature for whether a per-timepoint result is
reportable when the omnibus interaction is not significant (trial: yes, if it was the
pre-specified primary endpoint; classic ANOVA gatekeeping: no; "both matter, interaction is the
primary result" for an explicit rate-of-change question). This engine computes both, states the
disagreement explicitly when it occurs (rule LC-05), and does not decide for you - state which
convention this analysis follows in your own Methods.

### Step 5 - If a P value landed in [0.01, 0.10], read the sensitivity table

`tables/*_engine_sensitivity.md` is produced automatically (rule LC-04) whenever a per-timepoint
P falls in that band - the source report's own worked example shows engine/covariance/df-method
choice alone can move a result across the 0.05 line in that range - or whenever a forced
random-effects fallback happened (rule LC-03), in which case it always includes an
unstructured-covariance comparison fit.

## What gets produced

| File | Contents |
|---|---|
| `figures/<prefix>_emm_trajectory.{png,pdf}` | estimated marginal means by group over time, +/- SE |
| `figures/<prefix>_emm_vs_observed.png` | (conditional) EMM vs raw observed means, only when they differ by >0.25 SD - the self-evidence for why EMM was used |
| `tables/<prefix>_emm_by_timepoint.{csv,md}` | EMM (SE, 95% CI) per group per timepoint |
| `tables/<prefix>_differences_by_timepoint.{csv,md}` | between-group difference/OR/IRR per timepoint, raw AND multiplicity-adjusted P side by side |
| `tables/<prefix>_interaction_test.{csv,md}` | group, time, and group-by-time omnibus tests (same model, same df method as the differences table) |
| `tables/<prefix>_engine_sensitivity.{csv,md}` | (conditional, rule LC-04/LC-03) an alternate engine/structure re-fit of the same analysis set |
| `tables/<prefix>_covariance_selection.{csv,md}` | (conditional) the covariance-structure fallback chain, only if it triggered |
| `tables/<prefix>_slopes_by_group.{csv,md}` | (conditional, `--time-type continuous`) per-group linear time slopes and their difference |
| `tables/<prefix>_gee_small_cluster_robust.{csv,md}` | (conditional, `--engine gee` + <40 clusters) coefficient-level CR2 correction - informational, see `references/troubleshooting.md`'s "known gap" |
| `draft/<prefix>_draft.md` | Methods / Results / figure legend; withheld with an explanation if QC blocked it; `references/reporting-templates.md` has the exact wording basis, including the verbatim MMRM recipe quotes, for every sentence in it |
| `qc/<prefix>_warnings.{md,csv}` | LC-01, LC-03..LC-10 (LC-11..LC-13 on a `--engine glmm` run), grouped by severity |
| `qc/<prefix>_convergence.md` | every fit's convergence code, the 3-criteria singularity judgement, and the raw `lme4` warning text (for glmm: optimizer code, convergence and singularity verdicts, random-effect SDs, Pearson chi-square/df) |
| `provenance/<prefix>_spec_used.yaml`, `provenance/session_info.txt` | a replayable spec (`--spec provenance/<prefix>_spec_used.yaml`) and the actual engine/covariance/df-method/df-values used |
| `<prefix>_results.json` | machine-readable key numbers |

Deliverables are **English only** (a house rule for this module, not a limitation of `--lang`
elsewhere in the suite) - `--lang` exists for CLI parity and accepts nothing but `en`.
## Known limitations

- **First-class change-from-baseline EMM table or figure** is not yet implemented. Trial outputs
  report model-based values on the outcome scale and between-group differences; adding an optional
  change renderer requires an explicit estimand and baseline-handling footnote. This was routinely
  reported by four exemplar papers (PMIDs 33771903, 35981086, 39812968, 40532663).
- **Outcome-oriented consolidation of interaction and contrast results** is not yet implemented.
  The module retains separate EMM, contrast, and interaction tables because publication layouts
  vary; an optional consolidated renderer is a future presentation feature (PMIDs 35981086,
  39812968).
- **Clinical reference annotations such as an MCID line** are not generated by default. They need
  a user-supplied, prespecified clinical threshold and annotation contract rather than an inferred
  value (PMID 40532663).
## Hard rules


Each corresponds to a real, previously measured defect (see `references/troubleshooting.md`).

- Never read a `--engine glmm` odds/rate ratio as a population-averaged effect, or compare it with a
  `--engine gee` ratio as if they were one quantity: the conditional ratio is expected to be
  further from 1. The EMM probabilities/rates of a glmm run are for a subject whose random effects
  are zero, not population averages (stated in the table footnote, the legend and Methods).
- Never plot or tabulate raw observed means as if they were the model's estimate - always
  estimated marginal means. A worked example showed a 0.56-unit gap between the two, growing
  with dropout severity.
- Never fit an RCT's baseline-unadjusted "naive repeated measures" model (baseline in the
  outcome vector with a treatment main effect) as the primary analysis - it can flip the SIGN
  of the treatment effect under baseline imbalance. Blocked by QC rule LC-01 unless `--force`.
- Never apply the RCT baseline-adjustment default to an observational cohort - Twisk 2018:
  differences at the first measurement in a cohort mostly reflect real differences, not bias
  to be adjusted away.
- Never call `geepack::geeglm(corstr="unstructured", waves=)` when any subject's missingness
  pattern is not a simple dropout (not a prefix of `1..K`) - it is a known R-process segfault,
  not a catchable error. This engine checks and refuses before ever making that call.
- Never use `LRT` or `t-as-z` for a fixed-effect P value - only Kenward-Roger or Satterthwaite.
- Never let the omnibus interaction test and the per-timepoint table use different
  degrees-of-freedom approximations - always `emmeans::joint_tests()` + `emmeans::contrast()`
  on the same model, never `anova()` mixed with `emmeans()`.
- Never rely on `contrast(..., by=<time>, adjust=...)` for multiplicity correction - it is a
  documented silent no-op in `emmeans`. Always `summary(ct, by=NULL, adjust=...)`.
- Never judge a mixed model's fit quality by `lme4::isSingular()` alone - it misses a fit with
  a random-effects correlation of -0.99995. Always the 3-criteria union.
- Never change a covariance structure post hoc by AIC and keep reporting the nominal P value -
  the fallback chain only steps down on an actual non-convergence, never on AIC alone.
- Never treat a <40-cluster GEE's uncorrected sandwich P value as trustworthy without reading
  `qc/*_warnings.md` rule LC-07 first (up to 3.6x anti-conservative in the source report).
- Never use `lmer`'s/`mmrm`'s `weights=` as a stand-in for sampling weights - that argument is a
  precision weight, a different concept; a declared survey design always routes to `svyglm`.
- Never rebuild a survey design on already-filtered rows. The `svyglm` engine builds the design once on
  every input row and reaches the analysis rows (outcome and time present, covariate-complete subjects)
  by `subset()`; a PSU lost entirely to missingness keeps its place in the variance estimate
  (`_shared/docs/survey_design.md` sec 1). Lonely-PSU handling follows the shared library's `adjust`
  default and is restored after the fit. Rows outside the analysis set that carry no weight/stratum/PSU
  value cannot enter a design and are the only rows removed before it is built.

## When this is the wrong tool

- **A single cross-section's exposure-outcome relationship** (one measurement per person) - use
  `assoc-workflow`.
- **A population-level secular trend where each wave samples DIFFERENT people** (NHANES-style
  repeated cross-sections) - use `trend-analysis`. This module checks that `--subject` ids
  repeat across timepoints and hard-errors `MS_NOT_LONGITUDINAL` if they do not.
- **The shape of a continuous exposure's dose-response curve within one cross-section** - use
  `rcs-analysis`; this module's "continuous" axis is calendar time/visit, not an exposure.
- **A competing-risks or general time-to-event outcome** - use `competing-risks` or a survival
  module; this module fits mixed/GEE models on a repeated continuous/binary/count outcome, not
  a hazard.
- **Progressive Model 1/2/3 covariate-adjustment tiers sharing one complete-case set** - not yet
  implemented in this module (see `references/troubleshooting.md`'s "known gap"); `--covars`
  fits one adjustment set per run.
- **Constrained longitudinal data analysis (cLDA) for baseline handling** specifically - not
  automated (`MS_NOT_IMPLEMENTED`); use `--baseline-handling ancova`, its numerically close and
  more efficient sibling.

## Reference files

Read these when the situation calls for them rather than up front.

| Situation | File |
|---|---|
| Choosing an engine, a random-effects structure, a df method, or a baseline-handling rule | `references/engine-selection.md` |
| A QC rule triggered and you want the full rationale, or you're deciding whether to `--force` | `references/qc-rules.md` |
| The exact Methods/Results wording basis, including the verbatim MMRM recipe quotes | `references/reporting-templates.md` |
| Something broke, a number looks wrong, or you hit a documented engine landmine | `references/troubleshooting.md` |
| Deferred presentation/output features flagged by the exemplar-paper audit (optional change-from-baseline display, consolidated publication table, clinical-reference annotation) | `references/open-issues.md` |
