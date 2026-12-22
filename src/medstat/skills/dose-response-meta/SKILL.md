---
name: dose-response-meta
description: >
  Pool a dose-response relationship across multiple published studies from an aggregate
  extraction table (one row per study per dose group - never individual-participant data):
  Greenland-Longnecker two-stage trend estimation with the correct within-study covariance
  reconstruction, Crippa's one-stage random-effects alternative when a two-stage fit would
  otherwise exclude studies with too few dose groups, a restricted cubic spline pooled
  dose-response curve with a Wald non-linearity test, a mandatory reference-dose sensitivity
  table (the reference dose reshuffles every confidence interval on the curve even though it
  never changes the curve's shape), a knot-count sensitivity grid (nk=3/4/5), publication-bias
  testing under both Egger model= variants once k>=10 studies contribute, and a DR-01..DR-12 QC
  guardrail report that catches the field's known reviewer complaints. Use this whenever someone
  is combining multiple studies' reported RR/OR/HR (or RCT arm mean differences) across exposure
  categories into one pooled dose-response curve or a per-unit trend estimate - this is
  meta-analysis of PUBLISHED SUMMARY DATA, not a single cohort's own exposure-outcome model.
  Trigger words: dose-response meta-analysis, 剂量反应meta分析, 剂量-效应meta分析, 量效关系meta分析,
  Greenland-Longnecker, GL法, generalized least squares trend, GLST, two-stage/one-stage
  dose-response, 两阶段/一阶段剂量反应, dosresmeta, restricted cubic spline meta-analysis,
  限制性立方样条meta分析, RR per unit increment, P for nonlinearity meta-analysis, 非线性检验meta,
  pooled dose-response curve, 合并剂量反应曲线, highest vs lowest category meta-analysis,
  reference dose meta-analysis, 参照剂量. Also reach for this before manually averaging or
  eyeballing several papers' reported RRs at different exposure levels into a summary curve, and
  before running Egger's test on a study's highest-vs-lowest contrast without also fitting the
  actual dose-response shape. NOT for the shape of a dose-response curve within ONE cohort's own
  individual-level data (use rcs-analysis - this module never sees individual participants,
  only published study-level summary rows), NOT for a conventional single-effect-size
  meta-analysis with no dose axis (a plain forest/funnel-plot workflow), and NOT for combining
  Model 1/2/3 tiers from one dataset (assoc-workflow).
license: MIT
---

# Pooling a dose-response curve across published studies

A pile of papers each reporting "RR per exposure category" is not yet a dose-response
meta-analysis. What a journal expects is a pooled curve (or a per-unit trend) built from the
*correlated* set of category contrasts each study reports - Q2-vs-Q1, Q3-vs-Q1, Q4-vs-Q1 share a
referent group and are therefore not independent observations, and treating them as independent
measurably distorts the pooled estimate (documented on real data in
`references/qc-guardrails.md`'s DR-01 section: ~40% on one worked dataset). Building this by hand
- averaging reported RRs, or fitting a regression through study-reported points without
reconstructing the within-study covariance - is exactly the shortcut this module exists to
replace.

Method basis: `research/phase2/P2-dose-response-meta.md` (this module's own spec, built from
11 methodology papers + 10 applied papers with PMID-verified citations, and 12 R experiments
against `dosresmeta`'s own bundled real meta-analysis datasets). Engine: `dosresmeta` 2.2.0
(depends on `mixmeta`, **not** the older `mvmeta` many tutorials still reference - see
`scripts/install_dependencies.R`). Shares `skills/rcs-analysis/scripts/rcs_core.R`'s knot
placement (`rcs_knots()`/`rcs_basis()`/`HARRELL_PCT`) and the `_shared/` layer's
`effect_table.R`/`forest.R`/`report_engine.R`/`render_md.R`.

## The one thing to internalise

**The input is an aggregate extraction table, not a dataset of participants.** Every row is one
study's one dose group - `study_id`, `dose`, `cases`/`n`/`type` (or `y`/`sd`/`n` for a continuous
outcome), `rr`/`ci_low`/`ci_high`. The engine derives `logrr`/`se` itself (never accept a
hand-filled `se` - natural-vs-common log and 1.96-vs-1.959964 are the two most common silent
extraction errors) and requires **exactly one referent row per study**. See
`references/extraction-table-schema.md` for the full column contract, the `type`-dependent
meaning of `cases`/`n`, and the open-ended-category dose-assignment convention.

## Workflow

### Step 1 - Build the extraction table, decide the reference dose

`--ref-dose` has **no default** - `MS_MISSING_REF_DOSE` if omitted. This is not a formatting
choice: on real data, moving the reference dose leaves the curve's *shape* untouched but
completely reshuffles every point's confidence-interval width (it collapses to a point CI at the
reference dose and widens away from it). State the convention in the write-up: zero-exposure
referent (nutritional epidemiology's usual default), the median referent dose across studies, or
a clinical/guideline threshold.

### Step 2 - Run the engine

```bash
Rscript scripts/run_drmeta.R \
  --extraction extraction_table.csv \
  --outcome-type binary --ref-dose 0 --dose-unit "cups/day" --per-unit 1 \
  --shape both --knots 3 --proc auto --covariance gl \
  --subgroups area \
  --outdir out/
```

**Via MCP (when the `medstat` server is connected):** call `medstat_run(module="dose-response-meta", args={"extraction": "extraction_table.csv", "outcome-type": "binary", "ref-dose": "0", "dose-unit": "cups/day", "per-unit": "1", "shape": "both", "knots": "3", "proc": "auto", "covariance": "gl", "subgroups": "area", "outdir": "out/"})` with the same flags as keys (drop the leading `--`; `true` for bare switches). The returned manifest lists artifacts, triggered QC rules, `engine_warnings` and the effect table; use `medstat_read(path)` for any file. The Rscript command above remains valid without MCP.

Or via `spec.yaml` (a **module-local** yaml reader for a top-level `drmeta:` block - see
`scripts/run_drmeta.R`'s own header comment for why this does not yet go through
`_shared/scripts/spec.R`'s `validate_spec()`, which does not model an aggregate-extraction-table
input shape):

```bash
Rscript scripts/run_drmeta.R --spec spec.yaml
```

`Rscript scripts/run_drmeta.R --help` lists every option. The ones that matter most beyond
`--extraction`/`--outcome-type`/`--ref-dose`/`--outdir`:

| Option | Use it when |
|---|---|
| `--outcome-type binary\|continuous` | required, no default; binary = RR/OR/HR (`covariance="gl"/"h"/"indep"`), continuous = RCT arm mean differences (`covariance="md"/"smd"`, Crippa & Orsini 2016) |
| `--shape linear\|nonlinear\|both` | default `both` - always report the per-unit trend AND the non-linearity P, even when neither is significant (a zero-effect result gets reported just as fully as a strong one - see `references/reporting-templates.md`) |
| `--knots N` / `--knot-values '0,2,6.5'` | default `nk=3` (not `rcs-analysis`'s 4 - meta dose groups per study are far sparser than individual data) |
| `--proc auto\|2stage\|1stage` | default `auto`: two-stage unless a study cannot support it (too few dose groups for the spline's degrees of freedom), then one-stage - **no study is ever silently excluded** |
| `--covariance gl\|h\|indep` (binary) | default `gl`; requesting `indep` always triggers a parallel `gl` fit and a live decay-percentage report (DR-01) |
| `--subgroups a,b` | subgroup meta-regression (`mod=`) + stratified display fits, one full analysis (Table 8) per variable listed - a variable not found as a column is warned about and recorded (not silently dropped) in `provenance/session_info.txt` |
| `--allow-nonconvergence` | keep an unconverged fit as primary instead of the automatic knot-backoff + DR-12 block |
| `--open-lowest-multiplier` / `--open-highest-multiplier` | open-ended exposure category dose assignment (defaults 0.5 / 1.2) |
| `--force` | proceed past a DR-12 (non-convergence) block; recorded in `provenance/` |
| `--labels 'exposure=Coffee;outcome=All-cause mortality;area=Region;areaJapan=Japan vs Europe'` / `--labels-file PATH` | reader-facing labels for the exposure, outcome, subgroup variables and subgroup coefficients/levels. `--labels-file` has `variable,label` columns. Missing exposure/outcome labels safely render as “the exposure”/“the outcome”; raw schema names remain in CSV only. |
| `--exposure-label TEXT` / `--outcome-label TEXT` | direct overrides for the semantic `exposure`/`outcome` labels; useful when only those two display names are needed. |

### Step 3 - Read the QC report before the draft

`qc/<prefix>_qc.md` runs DR-01 through DR-12 (`references/qc-guardrails.md` has the full table
and the machine-verified numbers behind each one). Only DR-12 (unresolved non-convergence, even
after the automatic knot backoff) withholds the draft by default. A blocked draft means the
report's own DR-12 landmine was hit for real - fix it (fewer knots, a different `proc`) or accept
it explicitly with `--allow-nonconvergence`/`--force`.

### Step 4 - Read the knot-sensitivity table before quoting a single P-nonlinearity

P-nonlinearity can move across **13 orders of magnitude** between nk=3 and nk=6 on the same real
data, sometimes crossing the 0.05 line. `qc/*_knot_sensitivity.csv` always reports nk=3/4/5 x
both feasible `proc` settings (BLOCKED cells explained, never silently dropped); when the
significance call is unstable across that grid the draft's Results section says so explicitly
(DR-07) rather than quoting whichever nk happened to be the default.

### Step 5 - Read the reference-dose sensitivity table before quoting a single "at dose X, RR=Y"

Point estimates are a pure rescaling across reference doses (the ratio between any two curves is
constant); confidence-interval width is not - it collapses to zero at the reference point and
widens away from it. The same doubly-reported dose can be "significant" under one reference-dose
convention and "not significant" under another. `qc/*_ref_dose_sensitivity.csv` shows this
directly.

## What gets produced

| File | Contents |
|---|---|
| `figures/*_dose_response_curve.{png,pdf}` | pooled curve + 95% CI band, anchored at the reference dose, dose distribution rug |
| `figures/*_study_trends_forest.{png,pdf}` | per-study linear trends + pooled diamond |
| `figures/*_funnel_trend.{png,pdf}` | funnel plot of study-level linear trends (never the pooled non-linear curve - DR-10) |
| `figures/*_knot_sensitivity_curves.{png,pdf}` | nk=3/4/5 curves overlaid |
| `figures/*_vpc_by_dose.png` (conditional) | one-stage-primary only: variance partition coefficient across the exposure range |
| `figures/*_gof_residuals.png` (conditional) | two-stage-primary only: decorrelated residuals vs the decorrelated (Cholesky-transformed) exposure scale Discacciati 2017's diagnostic is defined on - **not** the raw dose scale, labelled accordingly |
| `tables/*_study_characteristics.{csv,md}` | per-study design (`type`)/dose-range/referent/N/cases/adjustment summary |
| `tables/*_pooled_trend.{csv,md}` | linear trend + non-linearity Wald test, side by side, 3-decimal effect precision |
| `tables/*_predicted_rr.{csv,md}` | predicted estimate at selected doses, including the nadir/extremum + flat interval |
| `qc/*_knot_sensitivity.{csv,md}` | technical nk x proc grid: knots/AIC/P-overall/P-nonlinear/nadir/BLOCKED reasons; not part of the manuscript table set |
| `qc/*_goodness_of_fit.{csv,md}` (conditional) | technical two-stage-primary diagnostic: deviance D/df/P + R2/R2adj (Discacciati et al., PMID 26679736) |
| `qc/*_ref_dose_sensitivity.{csv,md}` | >=3 candidate reference doses, same curve, reshuffled CIs |
| `qc/*_dose_assignment_sensitivity.{csv,md}` (conditional) | open-ended category multiplier sensitivity (needs `dose_label`) |
| `qc/*_leave_one_out.{csv,md}` | linear trend re-fit with each study excluded in turn |
| `supplementary/*_subgroup_metareg_<var>.{csv,md}` (conditional, one set per `--subgroups` variable) | `mod=` meta-regression result + stratified display fits |
| `supplementary/*_highest_vs_lowest.{csv,md}` (binary only) | traditional contrast + back-transformed RR (95% CI) per study + mandatory dose-heterogeneity footnote |
| `draft/*_draft.md` | Methods / Results / Limitations / figure legend, English only (project convention) |
| `qc/*_qc.{md,csv}` | DR-01..DR-12, grouped by severity |
| `qc/*_extraction_checks.md` | `dose_label` -> assigned-dose mapping + the GL pseudo-count reconstruction check (binary, `covariance="gl"/"h"` only) |
| `qc/*_convergence.md` | per-fitted-model iteration count, captured warnings, random-effects correlation-matrix landmine flag (\|corr\| > 0.95) |
| `provenance/session_info.txt`, `provenance/spec_used.yaml` | package versions, proc/knots/covariance/ref-dose/subgroups actually used, backoff record, publication-bias-model-differs-from-primary flag |
| `*_results.json` | machine-readable key numbers, including `gof` when a two-stage spline was fitted |

## Hard rules

Each corresponds to a real, machine-verified defect - see `references/qc-guardrails.md` for the
numbers behind every one.

- Never let `cases`/`n`/`type` be missing while silently downgrading to `covariance="indep"` -
  `dosresmeta` itself hard-errors, and this module does not catch-and-downgrade that error.
- Never pass `--ref-dose` straight to `predict(xref=)` without first merging it into the
  prediction grid - `xref=` matches by exact equality, not interpolation.
- Never center on a study's lowest dose instead of its actual referent row - they differ in real
  data, and the difference is silent (`center=TRUE`/`intercept=FALSE` are hardcoded, never CLI
  options, precisely so this cannot be gotten wrong).
- Never report a nadir/extremum dose without its "within 1% of the extremum" flat interval - the
  bare point moves with prediction-grid resolution even though the RR at it barely does.
- Never quote a single knot count's P-nonlinearity as if non-linearity were settled - always the
  nk=3/4/5 grid, with an explicit instability flag when the <0.05 call is not stable.
- Never use a likelihood-ratio test for non-linearity (REML makes comparing models with different
  fixed effects invalid) - always the Wald test on the spline's non-linear term(s), and always
  read its P value from `waldtest(...)$chitest[["P"]]`, never `w[[3]]` (silently `$b`, not `$P`).
- Never report I2 from a one-stage model (it does not exist - `$qstat` is `NULL`), and never
  borrow a different (e.g. two-stage linear) model's I2 to stand in for it. Never read I2 from
  `summary()$i2stat` (the field does not exist either) - always `(Q-df)/Q` from `$qstat`.
- Never run Egger's test below k=10 study-level trends, and never report only one of its two
  `model=` variants when they disagree.
- Never draw a funnel plot or run Egger's test on the pooled non-linear curve - both operate on
  the study-level *linear* trend, which has an actual funnel-plot representation.
- Never silently drop a DR-12 (non-convergence) finding to produce a draft - withhold it, or
  require an explicit, recorded `--allow-nonconvergence`/`--force`.

## When this is the wrong tool

- **The dose-response shape within ONE cohort's own individual-level data** (not published
  study-level summaries) - use `rcs-analysis`; this module never sees a participant row, only
  aggregate per-study-per-dose-group rows.
- **A conventional single-effect-size meta-analysis with no dose/exposure-level axis at all** -
  a plain forest/funnel-plot workflow (the 845-skill library's other `meta-*` skills cover that
  pipeline end to end - see `references/qc-guardrails.md`'s note on where this module sits
  relative to it).
- **Model 1/2/3 progressive adjustment on one dataset** - `assoc-workflow`, a different object
  entirely even though both draw a "trend" table.
- **Additive-scale interaction between two exposures** - `interaction-analysis` (RERI/AP/S), not
  this module's dose axis.

## Reference files

| Situation | File |
|---|---|
| Building or checking an extraction table - column names, `type` semantics, referent-row rules, dose assignment | `references/extraction-table-schema.md` |
| A DR-xx rule triggered and you want the full rationale, or you are deciding severity | `references/qc-guardrails.md` |
| Need the exact Methods/Results/figure-legend wording, verbatim | `references/reporting-templates.md` |

## Known deviation from the module's own spec (documented, not silent)

`research/phase2/P2-dose-response-meta.md` sec 13.5 specifies `preset="multi-method"` for the
study-trends forest figure. That preset **builds** successfully but throws inside
`forestploter`'s renderer when saved (`'list' object cannot be coerced to type 'double'` -
verified directly: the identical effect table saves fine under `preset="subgroup"`, every time,
and fails under `preset="multi-method"`, every time). This module uses `preset="subgroup"`
instead; flagged as a candidate `_shared/forest.R`/`forestploter` interaction bug for the
orchestrator, not fixed here (`skills/_shared` is read-only to this module).
## Known limitations

- This aggregate-data analysis starts from a supplied extraction table. It does not create a PRISMA-style search/selection record or flow diagram; applied reviews routinely report those components (PMIDs 36247447, 35524691, 39050432, 40490026).
- The included-study table can only display fields supplied in the extraction table. Country/cohort, follow-up, exposure ascertainment, source citation, risk-of-bias assessment, and other study-quality fields require explicit input columns and are not inferred (PMIDs 36247447, 35524691, 39050432, 40490026).
