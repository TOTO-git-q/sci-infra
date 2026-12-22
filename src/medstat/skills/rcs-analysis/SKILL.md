---
name: rcs-analysis
description: >
  Fit, plot, and write up restricted cubic spline (RCS) dose-response analyses to the standard
  of a conventional epidemiology or clinical paper. Use this whenever a continuous exposure meets
  a health outcome and the question is about the SHAPE of the association - non-linear
  relationship, dose-response curve, J-shaped / U-shaped / L-shaped / threshold / saturation
  effect, inflection point or turning point, "P for non-linearity", 限制性立方样条, 剂量反应曲线,
  拐点, 阈值效应分析, 两段式回归. Also use it whenever someone is about to categorize a continuous
  variable into quartiles or dichotomize it at a cut-off, since RCS is the better primary analysis
  and the reviewer will ask. Produces the curve figure, the threshold-effect table, knot
  sensitivity analyses, and Methods / Results / figure-legend drafts with the numbers already
  filled in. Covers Cox, logistic, linear and Poisson outcomes, including
  NHANES-style complex survey designs. A second engine (`--engine gam`: penalised thin-plate
  regression spline fitted with mgcv, REML smoothing, effective degrees of freedom; 惩罚样条,
  广义可加模型, GAM, 有效自由度) answers the same shape question without a fixed knot set and
  cross-checks the RCS curve.
license: MIT
---

# Restricted cubic splines, done the way papers expect

Regression models assume a straight line for every continuous covariate. When that assumption is
wrong, the two usual escapes both fail: keeping the linear term hides the shape, and cutting the
variable into quartiles invents a step function nobody believes and throws away power. Restricted
cubic splines relax linearity while staying interpretable, which is why they have become the
default in dose-response epidemiology.

The hard part is not fitting. It is that **a spline model's coefficients mean nothing on their
own**, so the analysis is only finished when it has become a figure, a small number of contrasts,
and prose that says what the curve shows without overclaiming. This skill covers that whole arc.

Method basis: Discacciati A, Palazzolo MG, Park JG, Melloni GEM, Murphy SA, Bellavia A.
*Estimating and presenting non-linear associations with restricted cubic splines.*
Int J Epidemiol 2025;54(4):dyaf088, plus Harrell's *Regression Modeling Strategies* and the
applied reporting conventions distilled in `references/reporting-templates.md`.

## The one thing to internalise

For an RCS with `k` knots the exposure is replaced by `k-1` basis variables, and **the first one
is the exposure itself**. Everything else follows:

| Quantity | What it is | df |
|---|---|---|
| P-overall | joint test of all `k-1` spline terms: *is there any association?* | `k-1` |
| P-non-linearity | joint test of terms 2…`k-1`: *does it depart from a straight line?* | `k-2` |

Because term 1 is the raw exposure, the linear model is nested inside the spline model, which is
what makes the likelihood ratio test legitimate.

**Never report or exponentiate an individual spline coefficient.** In the source paper's worked
example the first spline coefficient had P = 0.827 while the overall association was P < 0.0001
and the OR reached 3.11. Reading the coefficient table gives the opposite of the truth. The
estimate is the curve.

## Workflow

### Step 1 - Decide the specification before looking at the outcome

Fix these three things first and say in the write-up that they were pre-specified. Choosing them
after seeing which gives the prettiest curve is the most common way an RCS analysis becomes
unpublishable.

**Number of knots.** Default to 4. Use 3 when events are scarce, 5 only when n is large and the
shape is expected to be complex. More than 5 buys wiggliness and overfitting, not insight. Knots
sit at Harrell's percentiles, which the engine hardcodes so the Methods section can state them:

| k | percentiles |
|---|---|
| 3 | 10, 50, 90 |
| 4 | 5, 35, 65, 95 |
| 5 | 5, 27.5, 50, 72.5, 95 |
| 6 | 5, 23, 41, 59, 77, 95 |
| 7 | 2.5, 18.33, 34.17, 50, 65.83, 81.67, 97.5 |

**Reference value.** Default is the median. A guideline threshold or clinical normal value is
better when one exists, because it makes the curve answer a question a clinician already has.
Changing the reference only shifts the whole log-ratio curve vertically - the shape, the nadir and
any threshold are unaffected - so it must never be chosen to manufacture significance. At the
reference the ratio is 1.00 and **the confidence band has zero width by construction**; that pinch
in the middle of the figure is an artefact of the parameterisation, not precision, and the legend
should say so.

**Degrees of freedom budget.** `k-1` parameters go to the exposure. Check that the model as a whole
keeps roughly 15 events (or observations, for continuous outcomes) per parameter. The engine
computes this and warns; if it is short, drop to 3 knots rather than pressing on.

If the exposure is strongly right-skewed (a biomarker, most commonly), log-transform it before
splining and label the axis back on the original scale. Transformation fixes the *scale* problem;
splines fix the *shape* problem. They compose.

### Step 2 - Run the engine

One command does the fitting, testing, curve construction, threshold analysis, sensitivity
analysis, figures, tables and draft text:

```bash
Rscript scripts/run_rcs.R --data cohort.csv --exposure bmi --outcome death --time futime --model cox --covars age,sex,smoking --outdir out/
```

**Via MCP (when the `medstat` server is connected):** call `medstat_run(module="rcs-analysis", args={"data": "cohort.csv", "exposure": "bmi", "outcome": "death", "time": "futime", "model": "cox", "covars": "age,sex,smoking", "outdir": "out/"})` with the same flags as keys (drop the leading `--`; `true` for bare switches). The returned manifest lists artifacts, triggered QC rules, `engine_warnings` and the effect table; use `medstat_read(path)` for any file. The Rscript command above remains valid without MCP.

`Rscript scripts/run_rcs.R --help` lists every option. The ones that matter most:

| Option | Use it when |
|---|---|
| `--model cox\|logistic\|linear\|poisson` | always; `cox` also needs `--time` |
| `--knots K` / `--knot-values a,b,c` | overriding the default 4 knots |
| `--ref VALUE` `--ref-basis TEXT` | a guideline cut-off is a better referent than the median |
| `--exposure-label TEXT` `--outcome-label TEXT` `--covar-labels a,b,c` | always, before a draft leaves this skill (see below) |
| `--weights W --svy-strata S --svy-psu P` | NHANES and other complex survey data |
| `--risk-times 5,10` | Cox absolute-risk curves at chosen horizons |
| `--contrast-at a,b,c` | reporting effect sizes at clinically meaningful exposure values |
| `--threshold auto\|yes\|no` | `auto` (default) runs it only when non-linearity is significant |
| `--boot 1000` | bootstrap CI for the inflection point instead of the segmented-based one |
| `--prose-verbosity terse\|full` | `terse` (default) matches the applied literature; `full` repeats the inflection-point CI and the zero-width-CI note inline in Methods/Results instead of once each |
| `--layout overlay\|stacked` | `overlay` is the NHANES house style, `stacked` separates the histogram |
| `--show-hist TRUE\|FALSE` | `FALSE` draws the curve and its confidence band only, with no exposure-distribution histogram and no secondary axis (and no histogram sentence in the legend); default `TRUE` is unchanged. Use it where a figure leaves the machine and no mark may stand for a small group |
| `--knot-style tick\|line\|none` | `line` reproduces the source paper; `tick` is less cluttered |
| `--family quasipoisson` | overdispersed counts; the engine warns when dispersion exceeds 1.5 |
| `--lang en\|cn\|both` | language of the drafted prose; English only unless asked |
| `--force` | a blocking QC rule fired and you have decided to proceed anyway (see Step 6) |

**Always pass `--exposure-label`/`--outcome-label`/`--covar-labels`.** Without them the engine falls
back to the raw column name (`bmi`, not "BMI"; `status`, not "all-cause mortality") and prints a
console WARNING every time it does. A raw column name in Methods/Results/a figure legend is not a
word a submitted manuscript uses - it is the single most common defect this skill's own consensus
audit found in its first-built version. `_results.json` records both the raw name (`exposure`) and
the display name (`exposure_label`) side by side so a reviewer can audit which is which.

Read `out/<prefix>_draft.md` first. It holds the Methods, Results and figure legend with every
number substituted from the fitted model.

Do not retype numbers from the console into prose. If an estimate changes, re-run.

### Step 3 - Read the curve honestly

The engine classifies the shape from the fitted values and records its evidence in
`_results.json` (`shape`, `shape_evidence`). Check that classification against the picture and
against the threshold slopes before repeating it - the label is a claim.

- **P-non-linearity >= 0.05** does not mean the association is linear. It means no statistical
  evidence of departure from linearity was found, which with modest power is a weak statement.
  Write it that way, and **keep the spline model and the figure**. Do not silently swap in a
  linear model because a P value crossed a threshold; that is data-dependent model selection and
  it invalidates the intervals that follow.
- **P-non-linearity < 0.05** licenses talking about shape, nothing more. It does not establish
  that a threshold exists and it does not locate one.
- Shape words must agree with the two-piecewise slopes. U-shaped means one negative and one
  positive slope. L-shaped/saturation means one significant and one that flattens to null. If the
  word and the slopes disagree, the word is wrong.
- Very large samples make trivial curvature significant; small ones hide real curvature. Weigh the
  test, the AIC comparison, the picture and the biology together, exactly as the source paper asks.

### Step 4 - Threshold analysis, with the caveats attached

The `RCS -> inflection point -> two-piecewise model -> likelihood ratio test -> threshold table`
sequence is close to mandatory in NHANES-style papers, and the engine produces it. It also carries
a real statistical problem worth being honest about: **the cut-point is estimated from the same
data**, so the naive likelihood ratio test is anti-conservative. The engine therefore also reports
the Davies test, which accounts for the unidentified cut-point under the null, and a confidence
interval for the inflection point (from `segmented`, or bootstrap with `--boot`).

Rules that keep this defensible:

- Always **compute and keep** the inflection point's confidence interval - it lands in
  `_results.json` and `_threshold_table.csv` regardless of any other setting, and a wide interval
  is itself the finding. Whether it is *repeated inline* in the drafted Methods/Results prose is a
  separate, purely presentational choice: `--prose-verbosity terse` (the default) matches what
  practically every published paper actually does - state the CI once, in the table, not
  again in the sentence that names the inflection point - while `--prose-verbosity full` restores
  the inline repetition for anyone who wants it. Never mistake "not repeated in the sentence" for
  "not computed"; check `_threshold_table.csv` if in doubt.
- Round the cut-point to the precision the measurement actually has. `9.104` for a crude index is
  false precision.
- If the LRT or Davies test is not significant, the cut-point is **exploratory and
  hypothesis-generating**. It does not go in the abstract and it is not a clinical cut-off.
- The spline nadir and the two-piecewise break-point are different estimands and usually differ.
  Say so rather than letting a reader think the paper contradicts itself.

### Step 5 - Sensitivity and the reviewer's checklist

The knot-count sensitivity analysis runs by default (3, 4, 5 knots; curves overlaid, AIC tabulated)
because a shape that only appears at one knot count is not a finding. Put it in the supplement and
reference it in Methods.

Before calling the analysis done, walk `references/reviewer-checklist.md`. It maps the fourteen
questions reviewers actually ask to the sentence that pre-empts each one.

### Step 6 - Read the QC guardrail report

Every run writes `out/<prefix>_qc.md` (and `_qc.csv`) with twenty rules, RC-01 to RC-20, each
mined from a recorded finding in this module's own audits and route validations. They catch the
states that produced real defects here: knots that drifted off the percentiles the Methods
sentence quotes, a reference value outside the plotted range, an inflection-point CI that
excludes its own point estimate, a shape word that contradicts the two-piecewise slopes,
`--weights` without strata and PSUs, Poisson overdispersion, a flat likelihood profile, missing
display labels, stale artefacts left in the output directory.

Six of them **block**: on a trigger, the Methods/Results/legend prose is withheld from
`_draft.md` while every figure, table, CSV and the JSON are still produced. `--force` proceeds
anyway and records the override in `_results.json`.

Per-rule provenance, the blocking-set reasoning, the measurement behind RC-01's tolerance, and
the list of things deliberately left out: `references/qc-rules.md`.

## Second engine: penalised thin-plate spline (`--engine gam`)

`--engine rcs` (the default) is the restricted-cubic-spline engine described above and is unchanged.
`--engine gam` fits the exposure as a **penalised thin-plate regression spline**,
`mgcv::gam(... + s(exposure, bs = "tp", k = K), method = "REML")`, so the amount of curvature is
decided by the data (smoothing parameter by REML) instead of by a pre-specified knot count. Use it
when a fixed knot set is unwanted, when a reviewer asks for a smoother-independent check of the
shape, or as the cross-check that this engine runs automatically against the RCS fit.

```bash
Rscript scripts/run_rcs.R --engine gam --data cohort.csv --exposure bmi --outcome death --time futime --model cox --covars age,sex --exposure-label BMI --outcome-label "all-cause mortality" --covar-labels Age,Sex --outdir out/
```

**Via MCP:** `medstat_run(module="rcs-analysis", args={"engine": "gam", "data": "cohort.csv", "exposure": "bmi", "outcome": "death", "time": "futime", "model": "cox", "covars": "age,sex", "exposure-label": "BMI", "outcome-label": "all-cause mortality", "covar-labels": "Age,Sex", "outdir": "out/"})`.

| Option (gam) | Meaning |
|---|---|
| `--engine rcs\|gam` | `gam` switches the whole run; every other flag keeps its meaning unless listed below |
| `--gam-k K` | basis dimension of the smooth (default 10); mgcv needs at least K distinct exposure values |
| `--offset NAME` | Poisson only: column holding log(person-time), entered as `offset()` |
| `--sensitivity 5,10,20` | under gam these are **basis dimensions** (default 5,10,20; the primary k is always added); `--no-sensitivity` skips them |
| `--knots K` / `--knot-values a,b,c` | under gam these configure only the RCS **comparator** used by the cross-engine check |
| `--threshold no` | skip the turning-point interval (default `auto`: computed when P-non-linearity < alpha and the curve has an interior extremum) |

What the engine does differently, and why (rulings and sources: `references/method-notes.md`,
"Penalised engine"):

- **Same reference, same plotted range, same curve layout.** The curve is a contrast against the
  reference value the rcs engine would use (median unless `--ref`), band exactly zero-width there, and
  `classify_shape()` from the rcs engine labels the shape. Nothing about shape is re-derived.
- **P-overall** is mgcv's approximate Wald-type test that the smooth is zero. **P-non-linearity** is
  the nested comparison `anova(gam_linear, gam_smooth)` (chi-square for binomial/Poisson/Cox, F for
  Gaussian) with the reference degrees of freedom **floored at 1**: unfloored, the test rejected a true
  straight line in 62-69% of simulated runs because the EDF difference is below 1 most of the time.
  With the floor the measured type I error was 1-4% and power 97-100% on a mild curve. EDF is reported in
  Methods, Results, the smooth-term table and `_results.json`; an EDF near 1 means a straight line.
- **Cox** uses `mgcv::cox.ph()` with the event indicator passed as `weights` (mgcv's documented
  usage, `?cox.ph`) and **Peto's correction for ties**, whereas the rcs engine's `coxph` uses Efron; the
  event column must be coded 0/1.
- **Turning point** (U / inverted-U shapes only): the extremum of the fitted curve with a 95% interval from
  1000 posterior draws of the smooth coefficients. It describes the fitted curve; it is not a threshold
  test, and there is no two-piecewise/Davies table under gam.
- **Basis-dimension sensitivity** (k = 5, 10, 20): refit, overlay, `mgcv::k.check()` k-index (the number
  `gam.check()` prints, without its diagnostic plots). Verdict "robust" means the curves agree with the
  primary within the wider pointwise CI at every plotted point.
- **Cross-engine check, always run:** the RCS curve (default 4 knots) and the gam curve are compared, against
  the same reference, at the 10th/25th/50th/75th/90th percentiles of the exposure. They agree at a point
  when the difference of the two link-scale estimates is at most the wider of the two 95% CI half-widths.
  Fewer than **4 of 5** agreeing points triggers **RC-21** (warning, never blocking) and the drafted Results
  say that the conclusion about shape depends on the smoother. When the reference equals a probe value that
  probe agrees trivially (both curves are 0 there); the JSON/CSV mark it `at_reference`.
- **QC rule set under gam:** RC-03, 04, 05, 14, 15, 17, 18, 19 (the ones that still describe this fit) plus
  RC-21; `_qc.md` is titled accordingly. Knot, threshold, knot-sensitivity, survey and LRT rules do not apply.
- **Refusals (typed, before any file is written):** survey flags `--weights/--svy-strata/--svy-psu`
  (`MS_NOT_IMPLEMENTED`: a weighted `gam` is not design-based; use `--engine rcs`, which has the
  `svyglm`/`svycoxph` route), `--robust`, `--family`, `--lang cn|both` (`MS_NOT_IMPLEMENTED`), a missing
  mgcv (`MS_MISSING_PACKAGE`), `--gam-k` < 4, `--offset` on a non-Poisson model, an event/outcome column that
  is not 0/1 for logistic/Cox (`MS_INVALID_PARAMETER`).
- **Not produced under gam:** the absolute-risk figure, the two-piecewise threshold table, the log-likelihood
  profile, Chinese drafts.
- **Files written** (same names and prefix as the rcs engine, `engine: "gam"` in `_results.json`):
  `_curve.png/.pdf`, `_curve_data.csv`, `_point_contrasts.csv`, `_effect_table.csv` (`gam_*` analysis ids),
  `_smooth_table.csv`, `_turning_point.csv` (when applicable), `_basis_sensitivity.csv/.png`,
  `_cross_engine.csv`, `_qc.md/.csv`, `_results.json`, `_draft.md`, `_model_summary.txt`.

The Methods draft says "penalised thin-plate regression spline ... smoothing parameter estimated by REML ...
effective degrees of freedom", states the nested test and the df floor, the posterior-draw interval, the
basis-dimension verdict and the cross-check, all built from the fitted numbers.

## Complex survey data (NHANES and similar)

Pass `--weights`, `--svy-strata`, `--svy-psu` and the spline curve is estimated from the same
weighted design as everything else. This matters more than it sounds: a very common defect is
weighting the main regression but not the spline, so the figure and the tables come from different
models. Under weighting the likelihood ratio test is unavailable and the engine falls back to the
Wald test for non-linearity, states that in the drafted Methods, and does not pretend otherwise.

Under a design the engine also refuses several things rather than faking them: the likelihood ratio
test and the Davies test are not defined, AIC is meaningless for a pseudo-likelihood fit, and
`segmented`'s break-point interval ignores the weights. Each comes back as null rather than a
plausible-looking number, and the threshold analysis falls back to a design-based Wald test on the
change in slope. Use `--boot` if you need an interval for the inflection point under weighting.

Note the asymmetry: with few events the Wald test can overstate significance substantially
(a validation run found Wald chi-square 60.1 against LR 42.4 on the same model). Prefer the LRT
whenever the design allows it, which the engine does automatically.

If the console instead prints `LRT P = NA ; Davies P = NA ; inflection point ... (CI not
estimable)`, this is the same expected behaviour above, not a new failure - see
`references/troubleshooting.md` §4.6 ("加权后 `p_nonlinear_lrt` 变 NA") for why the LRT/Davies
tests go `NA` under any `--weights` design, and §4.7 ("拐点 CI 极宽") for when the inflection
point's CI comes back `not estimable` rather than wide. Both entries are written in Chinese; each
now carries an English summary at its top for a reader who does not read Chinese.

## What gets produced

| File | Contents |
|---|---|
| `*_draft.md` | Methods / Results / figure legend, numbers filled in |
| `*_curve.png` / `.pdf` | the main exposure-response figure |
| `*_curve_data.csv` | the plotted estimates, for re-plotting in another tool |
| `*_point_contrasts.csv` | effect sizes at chosen percentiles plus the IQR contrast |
| `*_threshold_table.csv` | the standard threshold-effect table |
| `*_knot_sensitivity.csv` / `.png` | AIC by knot count and the overlaid curves |
| `*_loglik_profile.csv` | fit at each candidate cut-point; a flat profile means the inflection point is not identified, however tight its CI looks |
| `*_absolute.png` / `_absolute_data.csv` | predicted probability or absolute risk |
| `*_qc.md` / `_qc.csv` | the RC-01..RC-20 guardrail report; `_results.json` carries a `qc` summary block |
| `*_results.json` | every estimate, machine-readable, for downstream text |
| `*_model_summary.txt`, `session_info.txt` | provenance |
| `qc/model_diagnostics.json` / `.csv` | one record per fitted model (`rcs_spline`, and `rcs_linear`, the linear-only comparator behind the non-linearity LRT): converged, rank, parameters, full rank, finite coefficients and standard errors, captured fit warnings, and for logistic fits `complete_or_quasi_separation` from the signed-design feasibility LP (`lpSolve`; null with a stated reason when it cannot be decided, e.g. survey-weighted or Cox fits). RC-22 appears in the QC report only when one of these flags a problem. |

Relative and absolute effects are meant to be shown **as a pair**. The ratio curve answers "compared
with the referent"; the absolute-risk curve answers "what happens to a person". Reviewers
increasingly ask for the second.

Two caveats on the absolute-risk curve. It is **conditional**, evaluated at the mean of numeric
covariates and the modal level of categorical ones, which is a profile that may describe nobody;
say so, or compute a population-standardised curve instead. And under a complex survey design it
is not produced at all, because `survey` has no `survfit` method for `svycoxph` and an unweighted
risk curve beside a weighted hazard curve would describe two different populations.

## When this is the wrong tool

- **Categorical or few-valued exposures** - nothing to spline.
- **The exposure is a confounder, not the exposure of interest** - splining covariates to control
  confounding better is reasonable, but then there is no curve to present; just say the covariate
  was modelled flexibly.
- **Penalised smoothing is wanted** (`mgcv::gam` thin-plate splines) - use `--engine gam` (section
  above). P-splines and other bases are not offered. RCS stays the default because its output is a
  fixed, reportable df and it is the only engine with a complex-survey route.
- **Interaction between a continuous exposure and a modifier is the target** - see the
  `interactionRCS` package; stratified curves from a single model with a common referent are the
  presentational pattern, described in `references/reporting-templates.md`.
- **Dose-response meta-analysis across studies** - `dosresmeta`, related but a separate workflow.

## Reference files

Read these when the situation calls for them rather than up front.

| Situation | File |
|---|---|
| Need the exact Methods / Results / legend / table wording, EN + CN | `references/reporting-templates.md` |
| Deciding knots, referent, tests; the maths behind the curve | `references/method-notes.md` |
| Building or restyling the figure by hand | `references/figure-grammar.md` |
| Anticipating or answering reviewer criticism | `references/reviewer-checklist.md` |
| A QC rule triggered, or you want to know what each one is based on | `references/qc-rules.md` |
| Something broke, or a result looks wrong | `references/troubleshooting.md` |
| Working in Stata or SAS instead of R | `references/other-software.md` |
| Faceting many outcomes x many strata (not just 2) into one screened figure | `references/multi-stratum-screening.md` |

## Hard rules

These exist because each one corresponds to a real, repeated defect in the published literature.

- Never present or exponentiate individual spline coefficients as effect estimates.
- Never state a knot count that disagrees with the list of percentiles (a real published paper says
  "five knots (at the 5th, 35th, 65th and 95th percentiles)"). The engine derives both from one
  source so they cannot diverge.
- Never write "decreased by X%" next to a ratio above 1. Direction comes from the estimate.
- Never write `P = 0.000`; use `P < 0.001`.
- Never conclude "the association was linear" from P-non-linearity >= 0.05.
- Never put a data-derived inflection point in the abstract when the threshold test is null.
- Never let the figure and the tables come from differently-specified models (weighting, covariates,
  or complete-case set).
- Always state the truncation range of the x-axis; tails beyond the outer knots are linear
  extrapolation by construction and are not interpretable.
- Always list the adjustment covariates in the figure legend, not "adjusted for confounders".

## Known limitations

What this module is deliberately NOT for is stated in the routing description in the frontmatter above (the scope-boundary sentences). Known gaps, deferred items, and the disposition of every audited defect are tracked in this module's audit records (`tests/audit-*.md`) and the suite consensus-gap reports (`acceptance/reports/rcs-analysis-consensus-gap.md` and `-v2.md`, incl. the 2026-08-14 retrofit resolution) -- consult those before extending scope rather than assuming an absent feature is an oversight.

