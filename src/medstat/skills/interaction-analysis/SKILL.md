---
name: interaction-analysis
description: >
  Produce Knol & VanderWeele (2012)'s two-scale interaction report for two binary exposures
  and one outcome: a Knol two-by-two/two-by-four table (N with/without outcome per cell, a
  single global reference category, within-strata effects both ways), additive-scale measures
  with confidence intervals (RERI, AP, SI via the delta method by default, MOVER as an
  explicit sensitivity check), the multiplicative-scale ratio-of-ratios test, an
  auto-recode-to-lowest-risk-reference step (Knol et al. 2011) with an SI computability gate,
  an automatic OR-vs-RR sensitivity analysis when the outcome is not rare, and a QC guardrail
  report (IA-01..IA-13) that catches the reviewer complaints (scale-conflation, joint-category
  claims mistaken for interaction, the difference-in-significance fallacy, an over-generalised
  AP sentence, a sparse/separated Knol cell) before a reviewer does. Use this whenever someone has TWO exposures (not one)
  meeting one binary/survival outcome and wants to know whether they interact - biologically
  ("synergy"), statistically, or on which scale - not just whether one exposure's effect
  differs by subgroup. Trigger words: RERI, relative excess risk due to interaction, attributable
  proportion AP, synergy index SI, additive interaction, multiplicative interaction, Knol table,
  effect modification vs interaction, biological interaction, synergism, 相加交互作用,
  相乘交互作用, 交互作用分析, 协同作用, 拮抗作用, 归因比例, 协同指数, RERI计算, 交互作用检验,
  两因素交互. Also reach for this whenever a draft claims "synergistic effect" or "joint effect"
  from only a multiplicative interaction term or from comparing two subgroup point estimates -
  that is exactly the reviewer-facing gap this module exists to close (see AW-13 in
  assoc-workflow, which routes here explicitly). NOT for "does exposure X's effect on Y differ
  by subgroup Z" with a layered reference category per subgroup (that is assoc-workflow's
  subgroup forest plot - a DIFFERENT statistical object with a different reference-category
  rule, see "When this is the wrong tool" below) and NOT for a multi-category (>2 level)
  exposure (Knol's Appendix pairwise extension is not implemented in this engine version).
license: MIT
---

# RERI, AP, SI, and the ratio-of-ratios - both interaction scales, one Knol table

A drug and a disease, two risk factors, an exposure and a genotype - "do these two things
interact" sounds like one question. Knol & VanderWeele (2012) showed most published answers to
it are actually incomplete: about 89% of studies that address interaction report only the
multiplicative-scale test (an OR/HR/RR ratio-of-ratios, or a product-term P value) and never the
additive scale, even though the two scales routinely disagree - a non-significant multiplicative
interaction is fully compatible with a large, significant additive one, and vice versa. This
module produces both scales together, off one fitted model, with the exact template table
Knol & VanderWeele's paper itself specifies (Table 1/Table 3), so neither scale is ever silently
missing.

Method basis: `research/phase2/P1-interaction-analysis.md` (this module's own spec - built from
Knol & VanderWeele's paper text extracted verbatim, ten real NHANES-style papers with verified
PMIDs (three of which have machine-detectable arithmetic errors this module's own
`validate_effect_table()` catches for free), and re-run R experiments against `interactionR` and
`epiR` that found six/two real defects in each - see `references/troubleshooting.md` for why
this module calls neither package). Built on the shared `_shared/` layer's `survey_design.R`
(complex-survey design discipline), `effect_table.R` (the tidy result schema), and
`report_engine.R` (the prose primitives) - the same shared layer `assoc-workflow` and
`rcs-analysis` use.

## The one thing to internalise

**RERI, AP, and SI are computed from EXACTLY THREE coefficients of ONE model** - the two
main-effect terms and their product term (`outcome ~ a*b + covariates`) - never from a second
model, a four-level dummy refit, or a third-party package's own reconstruction of the model.
`interactionR::interactionR()` matches an exposure name against the model's coefficient names
with an unanchored, case-insensitive `grep()` - a covariate named `alcohol_freq` next to an
exposure named `alc` makes it silently pick the wrong coefficient, with no error and no warning
(reproduced during this module's build: same model, correct RERI 3.75, wrong-coefficient RERI
0.52). This engine never calls that function. Both exposures are checked and re-coded to clean
numeric 0/1 up front (`check_binary01()`), so R's own `model.matrix()` always names the three
terms exactly `a`, `b`, `a:b` - every coefficient this module reads is pulled by **exact** name
match, which makes the whole class of "matched the wrong variable" bug structurally impossible,
not just less likely.

## Workflow

### Step 1 - Decide interaction vs effect modification before running anything

Knol & VanderWeele's own distinction (`--mode`):

- **`--mode interaction`** (default) - you would consider intervening on *either* exposure.
  Both exposures' confounder sets must be controlled for and listed (`--covars` and
  `--covars-b`, the confounders of exposure B's own relation with the outcome; every model is
  fitted on the union of the two lists, and that union is what the Methods reports and QC rule
  IA-04 audits) - **`--covars-b` is required** in this mode; missing it is
  a hard `MS_MISSING_FIELD` error, not a silent downgrade to effect modification.
- **`--mode em`** - you are looking for the subgroup (of the second variable) where the first
  exposure's effect is strongest, and do not intend to intervene on the second variable. Only
  the primary exposure's confounder set is required.

Getting this wrong does not change any number - it changes which write-up (and which of Knol's
Table 1 vs Table 3 layouts) is correct for the question actually being asked.

### Step 2 - Run the engine

```bash
Rscript scripts/run_interaction.R \
  --data nhanes.csv --exposure-a trouble_sleep --exposure-b depression \
  --outcome hypertension --model logistic \
  --covars age,sex,race,bmi,smoke,alcohol,dm,stroke \
  --covars-b age,sex,race,pir \
  --weights WTMEC8YR --svy-strata SDMVSTRA --svy-psu SDMVPSU \
  --outdir out/
```

**Via MCP (when the `medstat` server is connected):** call `medstat_run(module="interaction-analysis", args={"data": "nhanes.csv", "exposure-a": "trouble_sleep", "exposure-b": "depression", "outcome": "hypertension", "model": "logistic", "covars": "age,sex,race,bmi,smoke,alcohol,dm,stroke", "covars-b": "age,sex,race,pir", "weights": "WTMEC8YR", "svy-strata": "SDMVSTRA", "svy-psu": "SDMVPSU", "outdir": "out/"})` with the same flags as keys (drop the leading `--`; `true` for bare switches). The returned manifest lists artifacts, triggered QC rules, `engine_warnings` and the effect table; use `medstat_read(path)` for any file. The Rscript command above remains valid without MCP.

`Rscript scripts/run_interaction.R --help` lists every option. The ones that matter most beyond
`--data`/`--exposure-a`/`--exposure-b`/`--outcome`/`--model` (`--time` too, for `cox`):

| Option | Use it when |
|---|---|
| `--covars a,b,c` | always; this is the ONE model's full adjustment set (both exposures share it) |
| `--covars-b a,b,c` | `--mode interaction` (required); the confounders of exposure B's own relation with the outcome (Knol step 4). Need not be a subset of `--covars`: the model is fitted on the union of `--covars` and `--covars-b`, and the complete-case set includes both |
| `--scale auto\|or\|rr` | The primary OR/HR analysis is retained; `rr` requests an additional Poisson RR sensitivity analysis (unavailable for Cox), and Methods distinguishes the two. `auto` (default) adds an RR-scale (Poisson) sensitivity table automatically once weighted prevalence exceeds 20% - the field convention (OR) can materially exaggerate RERI once the outcome is common (P1 sec 5.2's reproduced 15x bias at 60% prevalence) |
| `--alpha A` | Confidence level is `1 - A` (default 95%); Knol table and Results CI labels follow this level, including fractional percentages. The separately reported AP bootstrap sensitivity retains its documented fixed 90% level. |
| `--ci-method delta\|mover\|both\|boot` | `delta` (default, Hosmer & Lemeshow 1992) is what Knol & VanderWeele's own spreadsheet tool uses; `mover` (Zou 2008) is a documented sensitivity CI for RERI only (AP/SI keep their delta CI - there is no published MOVER formula for either); `boot` computes a bootstrap CI for AP ONLY, forced to 90% and flagged unstable - never for RERI or SI, whose bootstrap distributions are pathological (reproduced: an upper bound past 5 million on a real canonical dataset) |
| `--recode auto\|never` | `auto` (default) re-codes the exposures so the lowest-fitted-risk cell becomes the reference whenever it is not already (Knol et al. 2011) - required for RERI/AP to be interpretable at all; `never` keeps the original coding and is flagged (IA-02, draft-withholding) unless you have a specific reason to keep it |
| `--sampling incidence_density` | a case-control study with incidence-density sampling - the one design Knol & VanderWeele exempt from the OR-vs-RR warning, because the OR is already interpretable as a rate ratio |
| `--report-p true` | additive-scale P values are NOT reported by default (Knol's own template table only shows CIs); when you do want one, it is always the correct **two-sided** value - never the one-sided P that `interactionR` computes silently by default |
| `--labels 'a=Label a;b=Label b'` | give raw column names a reader-facing display name in Methods/Results/the Knol table - same CLI convention as `assoc-workflow`/`baseline-table`'s `--labels` |
| `--force` | proceed past a blocked draft after reading `qc/*_warnings.md` |
| `--scan-draft PATH` | scan a manuscript draft YOU wrote for IA-08..IA-11's four language patterns (synergy claims, joint-effect-as-interaction, the difference-in-significance fallacy, the AP over-generalisation); without it those four rules report "not applicable" - this engine's own generated Methods/Results text can never trigger them, since it never writes the flagged phrasings |

### Step 3 - Read the QC report before the draft

`qc/<prefix>_warnings.md` runs IA-01 through IA-13 (`references/qc-rules.md` has the full
table). IA-01 (additive scale failed to compute at all), IA-02 (reference category is
not the lowest-risk cell and `--recode never` was given), and IA-13 (a Knol-table cell is too
sparse, or the fit is too close to separation, to trust) withhold the draft by default - every
other rule is reported, never silently dropped. A blocked draft means a real, previously
documented failure mode was detected; fix it, or re-run with `--force` once that is a deliberate
decision (recorded in `provenance/`).

### Step 4 - Read the Knol table and both scales together

`tables/<prefix>_knol_table.md` is the exact structure Knol & VanderWeele's paper specifies: a
single reference cell (top-left, `1.0 [Reference]`), the two main-effect cells, the joint-effect
cell, a right-hand "within strata of" column (and, in `--mode interaction`, a bottom "within
strata of" row), and three footnote lines - additive measures, multiplicative measure, and the
adjustment-set list. **N with/without outcome in that table are raw, unweighted counts; the
effect estimates next to them are model-adjusted and cannot be recomputed from those counts** -
Knol & VanderWeele's own worked example shows the crude odds ratio computed from the same counts
can even have the opposite sign from the adjusted estimate. Never treat the two as
cross-checkable against each other.

### Step 5 - Read AP as what it actually says, not as "% of all cases"

AP's denominator is disease among participants exposed to **both** A and B - not all cases in
the sample. "AP = 0.30 means 30% of all hypertension cases were caused by the interaction" is a
real, published misreading (two NHANES papers say almost exactly this); this module's drafted
AP sentence is fixed to the correct wording and IA-11 flags the wrong shape if you edit it back
in by hand.

## What gets produced

| File | Contents |
|---|---|
| `tables/<prefix>_knol_cells.csv` | the 4-cell body (N with/without outcome, OR/HR vs the single reference, CI, P) |
| `tables/<prefix>_knol_strata.csv` | the 4 within-strata contrasts (A within B=0/1; B within A=0/1 in `--mode interaction`) |
| `tables/<prefix>_knol_table.md` | the human-readable Knol table with its three mandated footnote lines |
| `tables/<prefix>_cell_risks.csv` | weighted per-cell prevalence + SE (survey mode only) |
| `tables/<prefix>_interaction_measures.csv` | multiplicative/RERI/AP/SI, one row each (two for RERI when `--ci-method both`), in `_shared/effect_table.R`'s tidy schema |
| `tables/<prefix>_scale_sensitivity.csv` | OR-scale vs RR-scale side by side (only when `--scale rr`, or `--scale auto` and weighted prevalence > 20%) |
| `draft/<prefix>_methods.md` | Interaction model / reference-category and recoding / additive-scale measures and CIs / multiplicative-scale test / software |
| `draft/<prefix>_results.md` | four-cell effects / within-strata effects / additive scale / multiplicative scale (+ Chinese summary with `--lang cn/both`); withheld with an explanation if QC blocked it |
| `qc/<prefix>_warnings.{md,csv}` | IA-01..IA-13, grouped by severity, blocking rules called out |
| `provenance/<prefix>_spec_used.yaml`, `provenance/<prefix>_session_info.txt` | an audit trail (not yet a fully replayable `--spec`, see `references/troubleshooting.md`) |
| `<prefix>_results.json` | machine-readable key numbers |

## Hard rules

Each of these corresponds to a real, previously measured defect - either in a published paper
(PMID cited) or in the two R packages this module deliberately does not call
(`references/troubleshooting.md` has the numbers behind every one).

- Never report only one scale. Knol & VanderWeele's step 3 requires both; this engine always
  attempts both, and IA-01 (draft-withholding) fires if the additive scale genuinely could not
  be computed.
- Never report RERI/AP without first checking the doubly-unexposed cell is the lowest-risk cell.
  If it is not, either recode (the default) or explain explicitly why not - never report the raw
  numbers and let a reader assume the reference was chosen correctly.
- Never report a numeric SI when its computability condition fails (`OR11 < 1`, or
  `(OR10-1)+(OR01-1) <= 0`). Two established R packages (`interactionR`, `epiR`) both fail this
  differently and dangerously: one returns `NaN` with a swallowed warning, the other returns a
  positive-looking number computed from a negative-over-negative ratio, with a warning that is
  easy to miss in batch output. This engine returns `NA` with an explanatory note - never a
  number.
- Never read `interactionR`'s or `epiR`'s reported P values for RERI/AP/SI as two-sided - both
  are one-sided by construction in at least one of those two packages, and this engine never
  calls either; when this engine reports a P at all (`--report-p true`), it is computed directly
  and is always two-sided.
- Never feed a `svyglm`/`svycoxph` object to `interactionR` or `epiR` - one silently uses the
  wrong reference distribution for the confidence interval, the other refuses outright. This
  engine's own delta-method/MOVER math is computed directly off the model's own (already
  design-robust) covariance matrix with the correct design degrees of freedom, matching
  `survey::svycontrast()` to the reported decimal during this module's build.
- Never use a non-parametric percentile bootstrap as the default (or offered-at-all) CI for
  RERI or SI - both have pathological bootstrap tails on ordinary data (reproduced: a RERI
  upper bound past 5 million, an SI lower bound that is negative, i.e. outside SI's own domain).
- Never let this module's Knol table and `assoc-workflow`'s subgroup forest plot be read as the
  same kind of object, or their numbers cross-referenced against each other - they use different
  reference-category rules by construction (a single global reference here; a per-stratum
  reference there) and answer different questions ("do A and B exceed additivity together" vs
  "where is A's effect strongest").
- Never report a point estimate from a Knol-table cell that is empty, has fewer than 10 total
  participants, has a non-finite confidence-interval bound, or whose ratio exceeds 1e3 (or its
  reciprocal) without flagging it - IA-13 (draft-withholding) catches this. A converged
  `glm()`/`coxph()` fit does NOT rule out this failure mode: a single near-empty cell can print
  an OR in the millions with an infinite CI bound, which then propagates straight into an
  astronomical RERI/AP with no other warning anywhere.
- Never print the same RERI with two different confidence intervals across output products.
  `--ci-method mover` replaces the reported RERI CI everywhere at once (the Knol table footnote,
  `draft/results.md`, `results.json`, and `tables/*_interaction_measures.csv`) - never delta's CI
  in some products and MOVER's in others.

## When this is the wrong tool

- **"Does exposure A's effect differ by subgroup Z" with a per-stratum reference category** -
  that is `assoc-workflow`'s subgroup forest plot (its own `AW-13` rule explicitly routes here
  for the additive scale; this module does not draw a subgroup forest).
- **A multi-category (more than two levels) exposure** - Knol's paper describes a pairwise
  extension in its Appendix that neither this engine nor `interactionR`/`epiR` implements; see
  `references/troubleshooting.md` for the manual pairwise-contrast workaround.
- **The question is about the SHAPE of a dose-response curve** for a single continuous exposure
  (J/U/L-shaped, threshold, saturation) - use `rcs-analysis`.
- **A linear (mean-difference) outcome** - Knol & VanderWeele's RERI/AP/SI framework is defined
  on a ratio scale (OR/HR/RR); `--model` only accepts `logistic`/`cox`.

## Reference files

Read these when the situation calls for them rather than up front.

| Situation | File |
|---|---|
| Need the exact Methods/Results/Knol-table wording, verbatim | `references/reporting-templates.md` |
| A QC rule triggered and you want the full rationale, or you're deciding severity | `references/qc-rules.md` |
| Something broke, a number looks wrong, or you want the evidence behind a hard rule (including why this module never calls `interactionR`/`epiR`, and the `--spec` route's real limitation) | `references/troubleshooting.md` |
| The Knol & VanderWeele method itself - the four steps, the two template tables, the official CI methods, the multi-category extension this engine does not implement | `references/method-notes.md` |

## Known limitations

What this module is deliberately NOT for is stated in the routing description in the frontmatter
above and in "When this is the wrong tool" (a multi-category exposure - Knol's Appendix pairwise
extension is not implemented; a linear/mean-difference outcome, since RERI/AP/SI are defined on a
ratio scale). The `provenance/` audit trail is not yet a fully replayable `--spec`
(`references/troubleshooting.md` explains the gap). Known gaps, deferred items, and the
disposition of every audited defect are tracked in this module's audit records
(`tests/audit-findings.md` + item-by-item `tests/audit-resolution.md`) and the suite acceptance
record (`acceptance/reports/interaction-analysis-acceptance.md`) -- consult those before
extending scope rather than assuming an absent feature is an oversight.
