---
name: cpm-pipeline
description: >
  Run the full TRIPOD+AI-scoped workup for a clinical prediction model (diagnostic or
  prognostic): a priori sample size (Riley et al. via pmsampsize), variable selection with an
  automatic suppression-variable scan that catches the one scenario univariable P<0.05 screening
  is documented to fail on, one shared model fit driving every downstream artefact, discrimination
  (Harrell's C, plus Uno's C for a Cox model), calibration (intercept computed the way that avoids
  a real, silent, 83%-different-answer engine bug, slope, and a moderate calibration curve),
  decision curve analysis with a pre-specified threshold range, bootstrap internal validation at
  B=1000 with the selection step re-run inside the loop, a nomogram built at a discretization fine
  enough to actually be numerically faithful, and a TRIPOD+AI self-check plus a CPM-01, CPM-03..
  CPM-13 QC guardrail report. Use this whenever someone wants a clinical/diagnostic/prognostic prediction
  model paper's standard four-piece results package -- nomogram, calibration curve, DCA curve,
  C-index table -- built from ONE model, not three separately-fit ones. Trigger words: clinical
  prediction model, nomogram, 列线图, 预测模型, decision curve analysis, DCA, 决策曲线, C-index,
  C统计量, calibration curve, 校准曲线, calibration slope, 校准斜率, TRIPOD, TRIPOD+AI, internal
  validation, bootstrap优化度校正, Riley sample size, pmsampsize, 样本量估算, risk prediction model,
  风险预测模型, diagnostic model, prognostic model, external validation cohort, 外部验证, and
  (separate `--compare-nested` route) incremental discrimination, delta AUC, nested model
  comparison, DeLong test for added predictors, 增量判别, AUC增量, 嵌套模型比较. Also
  reach for this before hand-building a nomogram from `rms::nomogram()` with its own defaults (nint
  =10, no bootstrap correction, no sample-size justification), before running a bare
  `rms::val.prob()` and calling its `Intercept` calibration-in-the-large, before treating a 7:3
  train/test split as sufficient internal validation, and before fitting three separate models for
  the nomogram/calibration-curve/DCA figures of the same paper. NOT for a single continuous
  exposure's dose-response shape (use rcs-analysis), NOT for Model 1/2/3 exposure-outcome
  association tables (use assoc-workflow), and NOT for competing-risks endpoints (use
  competing-risks) -- though its Cox engine can sit downstream of either.
license: MIT
---

# One model, four artefacts, one shared fit

A clinical prediction model paper is not "fit a regression and draw a nomogram." What a journal
(and TRIPOD+AI, PMID 38626948) actually expects is a coordinated set of artefacts, ALL traceable
to exactly one fitted model: a sample-size justification, the full model equation, a nomogram (an
optional presentation, not a compliance item -- TRIPOD+AI's own checklist never says the word
"nomogram"), a calibration plot with a numeric slope and intercept, a decision curve with a
pre-specified threshold range, and bootstrap-corrected discrimination and calibration, not the
apparent (training-set) numbers. Building these by hand from three separate scripts is exactly how
a paper ends up with the nomogram, calibration curve, and DCA figure coming from three different
complete-case sets and three different model specifications, with nothing to catch it
(`research/phase2/P2-cpm-pipeline.md` sec 11.2 -- this is the single most common real-world defect
this module was built to make structurally impossible).

Method basis: `research/phase2/P2-cpm-pipeline.md` (this module's own spec: TRIPOD 2015/TRIPOD+AI
read against PMC full text, 12 methodology papers, 8 real application papers with verified PMIDs,
and 12+ groups of hand-run experiments on `survival::rotterdam`/`survival::gbsg`, the standard
development/external-validation pair in this literature) plus the shared `_shared/` layer's
`effect_table.R` (the tidy result schema the performance/coefficient tables use) and
`report_engine.R` (the prose primitives).

## The one thing to internalise

**Discrimination and calibration reported without bootstrap correction are not "the model's
performance" -- they are an optimistic estimate of it.** A model's own apparent C-index and
apparent calibration slope (1.00, always, by construction -- that is what fitting a model *means*)
tell you almost nothing about how the model will do on new patients. This module always runs a
bootstrap internal-validation loop (default B=1000, hard floor 200 -- `rms::validate()`'s own
default of B=40 leaves the third decimal of the corrected C-index as pure Monte Carlo noise, P2
sec 6.2) and reports apparent, optimism, and corrected numbers side by side, never the apparent
number alone (`CPM-04`). When the selection method is not `prespecified`, the selection step itself
is re-run inside every bootstrap resample -- skipping that step is a documented way to
systematically understate the optimism (P2 sec 4.2: the measured optimism roughly doubled once
selection was moved inside the loop).

## Workflow

### Step 1 -- Decide task, predictors, and the sample-size justification before fitting anything

- **`--task diagnostic` (binary, no time) or `--task prognostic` (Cox, time-to-event)**. No
  default -- state it (`MS_MISSING_TASK` if omitted).
- **`--predictors a,b,c`**, pre-specified. Default `--selection prespecified` uses them as given;
  see Step 2 for the three data-driven alternatives.
- **`--sample-size-source TEXT`** is required, always -- where the assumed C-statistic (diagnostic)
  or Cox-Snell R-squared (prognostic) came from. If you don't pass `--sample-size-cstatistic`/
  `--sample-size-csrsquared` explicitly, this engine estimates one from a full-candidate-predictor
  fit on your own data rather than refusing to compute a number -- but that estimate is circular
  (the same data justifies its own sample size) and is labelled as such in `tables/sample_size.md`;
  a real justification comes from a prior study, and `--sample-size-source` is where that citation
  goes.
- **`--dca-thresholds lo,hi`** is required, always -- the clinically relevant threshold-probability
  range, stated before you have seen the curve (Vickers 2019, PMID 31592444: reading an "optimal"
  range off the curve afterwards reverses the actual relationship between a threshold and how a
  model is being evaluated -- a real, named error in a real published paper this report's own
  survey found, P2 sec 2.3).

### Step 2 -- Pick a variable-selection strategy, or trust the automatic suppression scan

Every run computes `CPM-03`, a suppression-variable scan (marginal vs. conditional coefficient for
every candidate predictor), regardless of which `--selection` method is used. This exists because
the field's most common workflow -- univariable P<0.05 screening into a multivariable model -- is
usually FINE (this module's own re-run experiment found it beat LASSO's `lambda.min` on external
C-index and external calibration slope in a sparse-signal setting, P2 sec 4.2) but catastrophically
wrong when two correlated predictors have opposite-signed effects (a suppressed/confounded pair):
external C dropped to 0.616 against a true model C of 0.719 in that scenario (P2 sec 4.3). The scan
makes that failure mode machine-checkable and refuses `--selection univariable` outright when it
fires, unless `--force-selection` is given (recorded in `provenance/`).

| `--selection` | Default knob | Why this default, not the field's more common one |
|---|---|---|
| `prespecified` (default) | -- | No selection-related justification needed in the write-up |
| `univariable` | `--alpha-select 0.20`, not 0.05 | 0.20 recovered most of the accuracy lost at 0.05 in the suppression scenario, at a small noise-variable cost in the benign one (P2 sec 4.3/4.4) |
| `lasso` | `--lasso-lambda lambda.1se`, not `lambda.min` | `lambda.min` absorbed 2.3-4.5x more pure-noise variables and had *worse* external C than univariable screening in this module's own re-run (P2 sec 4.2) |
| `backward` | AIC via `rms::fastbw()`, re-run inside every bootstrap resample via `rms::validate(bw=TRUE)` | Heinze 2018 (PMID 29292533): "we prefer BE over FS" among significance-based methods |

### Step 3 -- Run the engine

```bash
Rscript scripts/run_cpm.R \
  --data rotterdam.csv --task prognostic \
  --time rfstime --time-unit Year --outcome rfs --outcome-label "Recurrence-free survival" --horizon 1,3,5 \
  --predictors age,meno,grade_c,nodes,pgr,er \
  --labels 'age=Age at diagnosis, years;meno=Menopausal status;grade_c=Tumour grade;nodes=Positive nodes;pgr=Progesterone receptor;er=Estrogen receptor' \
  --sample-size-source "Wang 2021, PMID xxxxxxx" \
  --dca-thresholds 0.05,0.50 \
  --selection prespecified --boot-B 1000 \
  --presentation nomogram,equation --nomogram-nint 50 \
  --external-data gbsg.csv \
  --outdir out/
```

**Via MCP (when the `medstat` server is connected):** call `medstat_run(module="cpm-pipeline", args={"data": "rotterdam.csv", "task": "prognostic", "time": "rfstime", "time-unit": "Year", "outcome": "rfs", "outcome-label": "Recurrence-free survival", "horizon": "1,3,5", "predictors": "age,meno,grade_c,nodes,pgr,er", "labels": "age=Age at diagnosis, years;meno=Menopausal status;grade_c=Tumour grade;nodes=Positive nodes;pgr=Progesterone receptor;er=Estrogen receptor", "sample-size-source": "Wang 2021, PMID xxxxxxx", "dca-thresholds": "0.05,0.50", "selection": "prespecified", "boot-B": "1000", "presentation": "nomogram,equation", "nomogram-nint": "50", "external-data": "gbsg.csv", "outdir": "out/"})` with the same flags as keys (drop the leading `--`; `true` for bare switches). The returned manifest lists artifacts, triggered QC rules, `engine_warnings` and the effect table; use `medstat_read(path)` for any file. The Rscript command above remains valid without MCP.

Use `--outcome-label` for the clinical outcome name in the draft and figure legends. A matching outcome entry in `--labels` is also honoured; if neither is supplied, reader-facing prose uses the generic phrase "the outcome" rather than leaking the raw outcome column name. `--labels` remains optional for predictor display names.

Or from a shared `spec.yaml`'s `cpm:` block (hand-parsed by `run_cpm.R` itself via the `yaml`
package -- `_shared/scripts/spec.R` does not yet recognise a `cpm:` block or `outcome.horizon`; see
`references/troubleshooting.md`):

```bash
Rscript scripts/run_cpm.R --spec spec.yaml
```

`Rscript scripts/run_cpm.R --help` lists every option.

### Step 4 -- Read the QC report and the TRIPOD self-check before the draft

`qc/<prefix>_qc.md` runs `CPM-01`, `CPM-03`..`CPM-13` (there is no `CPM-02`; `references/qc-rules.md` has the full rationale for
each). Per this project's "convention is the default, rigor is an opt-in switch" rule, the default
blocking set is empty (TRIPOD is a disclosure standard, not a prohibition on publishing an
under-powered model) -- pass `--strict` to promote `CPM-01` (actual N below the Riley/pmsampsize
lower bound) to blocking. `qc/<prefix>_tripod_checklist.md` maps every produced artefact to a
TRIPOD+AI main item number.

### Step 5 -- Never read a single number off any of the four artefacts in isolation

- **The nomogram is not the model.** `tables/<prefix>_model_coefficients.md` is the full,
  reproducible equation; the nomogram is one optional presentation of it (TRIPOD+AI's checklist
  text never says "nomogram" once -- P2 sec 1.2). `CPM-10` reports the nomogram's own read-off
  fidelity (simulating a clinician summing points by hand) at `--nomogram-nint 50`, never `rms`'s
  own default of 10 (which left a 3.5-percentage-point maximum error on a spline term, P2 sec 8.2).
- **The calibration-in-the-large number is computed by this engine's own offset-regression, never
  read from any single diagnostic function's own `Intercept` field.** `rms::val.prob()`'s
  `Intercept` and the offset-regression CITL differed by 83% on the same validation data in this
  module's own re-run, with neither engine warning (P2 sec 5.3).
- **The DCA table never reports the Treat-None row** (its per-100-patient scaling produces large,
  uninterpretable negative numbers, P2 sec 7.1) -- it is still drawn in the figure as a reference
  line, per Vickers 2019's requirement that both reference strategies be shown.

## Nested-model incremental discrimination (`--compare-nested`, binary outcome)

A separate route, not part of the ten-step pipeline above: **does adding term(s) to a base
logistic model change the AUC, when both models are fitted on exactly the same rows?** It does
not need `--task`, `--predictors`, `--sample-size-source` or `--dca-thresholds`, and it never runs
the nomogram / calibration / DCA / bootstrap steps. The existing routes are unchanged.

```bash
Rscript scripts/run_cpm.R --compare-nested \
  --data frame.csv --outcome d30 --factor-vars era \
  --base-sets 'a=age,charlson;b=age,gender,era,charlson,sofa_total' \
  --added-covars func3 --subset-var icd10 --subset-levels 1 \
  --outdir out/ --prefix nested
```

**Via MCP:** `medstat_run(module="cpm-pipeline", args={"compare-nested": true, "data": "frame.csv", "outcome": "d30", "factor-vars": "era", "base-sets": "a=age,charlson;b=age,gender,era,charlson,sofa_total", "added-covars": "func3", "subset-var": "icd10", "subset-levels": "1", "outdir": "out/", "prefix": "nested"})`.

| Flag | Meaning |
|---|---|
| `--compare-nested` | switch that selects this route |
| `--data`, `--outcome` | CSV/RDS; outcome numeric 0/1 |
| `--base-covars a,b` | one base set (named `base`); or |
| `--base-sets 'n1=a,b;n2=a,e'` | several named base sets (give exactly one of the two) |
| `--added-covars c,d` | term(s) added to every base set (must not overlap a base set, must add an estimable parameter) |
| `--subset-var V --subset-levels l1,l2` | repeat every comparison in each level of V (the full cohort is always included) |
| `--factor-vars a,b` | columns to treat as categorical. **Integer-coded columns are not auto-detected** (a 1/2/3 era column is otherwise a linear term) |
| `--labels`, `--labels-file`, `--outcome-label`, `--outdir`, `--prefix` (default `cpm_nested`), `--alpha`, `--seed`, `--force`, `--spec` | as for the other routes |

Per comparison it reports n, events, AUC of each model with DeLong CI, the delta AUC with a CI from
the DeLong covariance (`var0 + var1 - 2 cov`), the paired DeLong P, and the nested likelihood-ratio
test (chi-square, df, P). Rows are the complete cases of that comparison's base set + added terms
(+ the subset); both models are fitted on that one data frame and row identity is asserted
(`MS_NESTED_ROW_MISMATCH`, `CPM-14`). Outputs: `tables/<prefix>_discrimination.{csv,md}`,
`tables/<prefix>_effect_table.csv` (4 rows per comparison), `tables/<prefix>_roc_coords.csv`,
`figures/<prefix>_roc.{png,pdf}` (one panel per comparison, both curves), `qc/<prefix>_qc.{md,csv}`,
`draft/<prefix>_draft.md`, `provenance/<prefix>_spec_used.yaml` (replayable with `--spec`),
`<prefix>_results.json`.

Things to internalise for this route:

- **All AUCs are apparent** (no optimism correction) and no NRI/IDI is computed; the draft says so.
- **The LRT is the test of the added terms.** The paired DeLong P is shown but is descriptive for
  nested models fitted on the same data (Demler 2012, PMID 22415937; `CPM-20`).
- **"Improved discrimination" is rationed.** The draft uses it only when delta AUC >= 0.02 AND its CI
  excludes 0 (`CPM-16` blocks the draft otherwise). A CI that excludes 0 with delta < 0.01 is written as
  "statistically detectable but clinically negligible" and raises `CPM-15`. The 0.02 line is a
  pre-specified convention, not a validated minimum clinically important difference
  (`references/method-notes.md`).
- QC family `CPM-14..CPM-20` (`references/qc-rules.md`): same rows (blocking), detectable-but-negligible,
  wording gate (blocking), events per parameter, non-convergence (blocking), fitted 0/1 probabilities,
  disclosure. `--force` produces the draft despite a blocking rule (recorded in provenance).
- **Different added terms per base set** (e.g. `+ function` vs `+ HFRS`) need separate invocations: one
  `--added-covars` applies to every base set.

## What gets produced

| File | Contents |
|---|---|
| `tables/<prefix>_sample_size.{csv,md}` | pmsampsize's criteria table, actual N vs. the Riley lower bound |
| `tables/<prefix>_model_coefficients.{csv,md}` | the full model equation (OR/HR, 95% CI, P) -- never just the nomogram |
| `tables/<prefix>_performance.{csv,md}` | apparent/bootstrap-corrected discrimination (+ Uno's C for Cox), calibration slope/intercept, external-cohort numbers when `--external-data` is given |
| `tables/<prefix>_dca_summary.{csv,md}` | net benefit at the pre-specified threshold range (Treat-None row omitted from the table, kept in the figure) |
| `qc/<prefix>_selection_detail.{csv,md}` | variable-selection diagnostic (raw candidate identifiers and internal coefficients; not a main reader table) |
| `figures/<prefix>_nomogram.{png,pdf}` | conditional on `--presentation` including `nomogram` |
| `figures/<prefix>_calibration.{png,pdf}` | loess calibration curve; skipped (intercept/slope reported without it) below Van Calster's 200-events/200-non-events floor (`CPM-07`) |
| `figures/<prefix>_dca.{png,pdf}` | model, Treat-All, and Treat-None curves |
| `qc/<prefix>_qc.{md,csv}` | `CPM-01`, `CPM-03`..`CPM-13`, severities, blocking rules explained |
| `qc/<prefix>_tripod_checklist.{md,csv}` | TRIPOD+AI main-item coverage map |
| `qc/<prefix>_predictor_diagnostics.{md,csv}` | the suppression-variable scan (`CPM-03`) |
| `qc/<prefix>_nomogram_fidelity.md` | per-subject read-off error distribution + axis monotonicity |
| `draft/<prefix>_draft.md` | Methods / Results / figure legends; withheld with an explanation if a blocking QC rule triggered; `references/reporting-templates.md` has the exact wording basis for every sentence in it |
| `provenance/<prefix>_spec_used.yaml`, `provenance/session_info.txt`, `provenance/<prefix>_model_details.md` | a replayable spec, R/package versions, model hash, and validation engine |
| `<prefix>_results.json` | machine-readable key numbers |

## Hard rules

- Never report apparent discrimination/calibration as "the model's performance" -- always pair it
  with the bootstrap-corrected number (`CPM-04`).
- Never use `rms::validate()`'s default `B=40`, or any `--boot-B` below 200.
- Never treat a 7:3 split as the sole internal validation -- it is a sensitivity add-on only
  (`--split-sample`), never the primary analysis (Steyerberg 2001, PMID 11470385).
- Never read calibration-in-the-large off `rms::val.prob()`'s own `Intercept` field.
- Never use `rms::nomogram()`'s default `nint=10` for a model with a non-linear (e.g. spline) term.
- Never read a DCA "optimal threshold range" off the curve -- it must be pre-specified
  (`--dca-thresholds`, `CPM-08`).
- Never let the nomogram, calibration curve, and DCA come from different fits or different
  complete-case sets -- one fit (`model_spec_hash`), always.
- Never use `--selection univariable` when the suppression scan (`CPM-03`) fires, without an
  explicit, recorded `--force-selection`.
- Never default LASSO to `lambda.min`, or backward selection's optimism estimate to a
  selection-outside-the-bootstrap-loop number.

## Limitations (read before treating a number as more precise than it is)

- **LASSO selection refits unpenalized.** `--selection lasso` uses `glmnet` only to choose which
  predictors survive; the reported coefficients come from an ordinary (unpenalized) `rms::lrm`/
  `rms::cph` refit on the selected set, not from the shrunken glmnet coefficients themselves -- this
  is the standard "select with LASSO, refit for interpretable/uncorrected-for-shrinkage effect
  sizes" pattern, but it means the printed HR/OR is not directly the LASSO-penalized estimate.
- **No clinical-impact curve or time-dependent-AUC figure.** Harrell's/Uno's C already cover
  discrimination numerically; a standalone ROC or time-dependent-AUC figure and a clinical-impact
  curve are P2 sec 12's OPTIONAL fourth artefacts and are not produced by this engine. Add them by
  hand from `timeROC`/`dcurves` if a reviewer specifically asks for the figure (also noted in
  `--help`).
- **No patient-characteristics/baseline table.** The pipeline does not infer clinically appropriate descriptive summaries or subgroup definitions from arbitrary predictors. This is routinely reported in the five exemplar papers (PMIDs 36440044, 36312496, 36207777, 37251922, 38656075), but needs explicit cohort and variable-type metadata and is therefore outside this focused model-fit workflow.
- **No setting/eligibility or participant-flow artifact.** A fitted dataset alone does not establish source population, recruitment, exclusions before analysis, or derivation/validation flow. These are routinely reported by the five exemplar papers (PMIDs 36440044, 36312496, 36207777, 37251922, 38656075); provide them from the study protocol or cohort metadata outside this module.
- **`effect_type` vocabulary: mostly current, one gap.** `_shared/scripts/effect_table.R`'s
  `EFFECT_TYPE_VOCAB` was extended to include `c_index`, `cal_slope`, `cal_intercept`, `brier`,
  `risk`, and `prevalence` (this module's discrimination/calibration/utility rows), so those no
  longer fall outside the documented vocabulary -- an earlier version of this note claimed
  `add_effect_rows(..., validate = TRUE)` emits an R warning for them on every run; it does not (a
  vocabulary mismatch is only ever a soft `warnings` entry in `validate_effect_table()`'s return
  value, which `add_effect_rows()` does not surface via `warning()` at all -- only a genuine
  `errors` entry does that). The one value this module DOES use that is still outside
  `EFFECT_TYPE_VOCAB` is `oe_ratio` (the prognostic observed/expected event ratio row,
  `citl_row_effect_type` in `run_cpm.R`) -- harmless for the same reason (soft warning only, never
  surfaced), but noted here so a future `_shared` change adding it to the vocab is not mistaken for
  fixing a live bug.
- **A multi-level factor collapses to one "representative" coefficient in the suppression scan.**
  `cpm_core.R`'s marginal-vs-conditional comparison (`CPM-03`) picks the dummy with the largest
  `|beta|` as a factor's representative coefficient -- a documented heuristic for a machine-checkable
  scan, not a claim that a whole factor reduces to one number; the full per-dummy equation is always
  in `tables/model_coefficients.md`.
- **No automatic variable typing.** An integer-coded categorical column read from CSV (e.g. a 1/2/3
  tumour-grade column not already wrapped in `factor()`) is silently modelled as continuous, with no
  warning -- `_shared/scripts/var_typing.R` is not sourced by this module. Wrap categorical columns
  in `factor()` (or an equivalent explicit type) in your own data-prep step before calling this
  engine; do not rely on it to notice for you.
- **English only.** Unlike `assoc-workflow`, this module has no `--lang cn/both` -- every table,
  Methods/Results draft, and figure legend is English-only by design.
- **Display precision is not held to one decimal count per quantity across every artefact.** The
  same underlying number (e.g. a corrected C-index) may print at a different number of decimal
  places in prose vs. a table vs. a CSV column; treat all as the same estimate, and if a manuscript
  needs one fixed decimal count throughout, standardise it by hand at the write-up stage.
  Not something this module currently guarantees for you (numbers ARE self-consistent -- they just
  are not uniformly rounded).
- **A bootstrap resample that fails to converge is silently dropped from `rms::validate()`'s own
  loop, not counted anywhere in `qc/` or `provenance/`.** `rms::cph`/`rms::lrm` may print a
  `Loglik converged before variable N; coefficient may be infinite` warning to the console for some
  resamples (typically a handful out of B); this module does not currently intercept, count, or
  report how many resamples this happened to.
- **`--spec` round-trips the flags this module's own reader/writer pair both know about** (see
  `references/troubleshooting.md`'s `--spec` entry for the list) **but not everything**: predictor-
  specific `--sample-size-rate`/`--sample-size-timepoint`/`--sample-size-meanfup`/
  `--sample-size-prevalence`/`--sample-size-cstatistic`/`--sample-size-csrsquared` are re-derived
  from `--data` on replay rather than round-tripped verbatim (deterministic given the same data and
  `--seed`, so this is usually harmless), and `--force`/`--force-selection`'s general override is
  recorded in `provenance/` for audit but deliberately NOT auto-replayed by `--spec` (a blocking QC
  finding should be re-reviewed on replay, not silently bypassed a second time) -- `--force-selection`
  specifically IS replayed, because without it a univariable run that needed it to complete the first
  time would simply fail again on replay.

## Open issues

- Add an opt-in baseline-characteristics artifact only with explicit variable-type, cohort, and grouping metadata; do not infer a publication Table 1 from model columns alone (exemplar PMIDs 36440044, 36312496, 36207777, 37251922, 38656075).
- Add a participant-flow/eligibility artifact only when the caller supplies source-population and pre-analysis exclusion metadata (exemplar PMIDs 36440044, 36312496, 36207777, 37251922, 38656075).

## When this is the wrong tool

- **A single continuous exposure's dose-response shape** (J/U/L-shaped, threshold, saturation),
  with no intent to build a multi-predictor prediction model -- use `rcs-analysis`.
- **Model 1/2/3 progressive-adjustment association tables** for one exposure and one outcome -- use
  `assoc-workflow`.
- **Competing-risks endpoints** (death from cause A precluding death from cause B) -- use
  `competing-risks`; its cause-specific/Fine-Gray engine can sit upstream of this module's
  presentation layer once you have a single risk score.
- **The question is "does this model beat that one," for two NON-nested models or externally
  validated models** -- head-to-head comparison of arbitrary models (DeLong on two given score
  columns: `diagnostic-accuracy`; `riskRegression::Score()` pairwise contrasts) is not this module's
  scope. The `--compare-nested` route covers only the nested case "base logistic model vs base plus
  added terms", apparent performance only.

## Reference files

| Situation | File |
|---|---|
| Need the exact Methods/Results wording for each artefact, verbatim | `references/reporting-templates.md` |
| A CPM rule triggered and you want the full rationale, or you're deciding severity/blocking | `references/qc-rules.md` |
| Something broke, a number looks wrong, or you want the evidence behind a hard rule | `references/troubleshooting.md` |
| `--compare-nested`: why 0.02, why the LRT is primary, what apparent AUC does and does not mean, sources | `references/method-notes.md` |
