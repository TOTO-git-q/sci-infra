---
name: its-analysis
description: >
  Evaluate a single, known, exogenous intervention against ONE summary time series (a policy
  taking effect on a pre-specified date, a system going live) with interrupted time series (ITS)
  segmented regression, Bernal 2017's tutorial method: level = as.integer(time > tp), slope =
  pmax(0, time - tp - lag), reporting pre-intervention trend, immediate level change, slope
  change, and a contrast-based total counterfactual difference at each requested horizon - never
  from eyeballing two confidence intervals. Fits one primary model (Newey-West HAC by default) and
  reports Prais-Winsten and AR(1)-GLS-REML alongside as sensitivity analyses (Gaussian outcomes
  only), the offset-safe counterfactual figure Turner 2021 found only 17% of published ITS figures
  actually draw, and an IT-01..IT-20 QC guardrail report. Use this whenever the interruption DATE
  is known in advance from the intervention's own implementation history (not discovered by
  looking at the outcome series), and the data is one time series per intervention (a single
  hospital/region/system), not multiple individuals measured over time and not multiple published
  studies. Trigger words: interrupted time series, ITS, 中断时间序列, 分段回归, segmented
  regression, Bernal segmented regression, level change slope change, immediate level change,
  policy evaluation time series, before-after time series with trend, quasi-experimental time
  series, counterfactual trend, 反事实趋势, wash-in period washout, placebo interruption date,
  Newey-West HAC interrupted time series, Prais-Winsten AR(1) segmented regression. Also reach for
  this before running a plain before/after t-test on a time series that has its own pre-existing
  trend, before reporting only "the level changed" without also reporting the slope change and a
  horizon-based counterfactual difference, and before eyeballing whether two confidence intervals
  overlap to claim two estimation methods "agree". NOT for a data-driven break-point search (use
  trend-analysis - if the interruption date was chosen by looking at the outcome series, this is
  joinpoint, not ITS), NOT for multiple published studies (dose-response-meta), and NOT for
  multiple individuals/subjects measured repeatedly (longitudinal-change).
license: MIT
---

# Interrupted time series (Bernal 2017 segmented regression)

A before/after comparison on a time series with its own pre-existing trend is not yet an ITS
analysis. What Bernal, Cummins & Gasparrini's tutorial (PMID 27283160) requires is a segmented
regression that separates three effects that a bare mean-shift test conflates: the trend that was
already there, the immediate jump at the intervention, and the change in trend afterward - plus,
per the applied literature's own three-part convention (PMID 38409524), the total counterfactual
difference the design was actually built to answer. Building this by hand as "compare the average
before to the average after" throws away the pre-existing trend and both over- and under-states
the intervention's effect depending on which direction that trend was already moving.

Method basis: `research/phase2/P2-its-analysis.md` (this module's own spec, built from 19
methodology papers + 2 applied papers with PMID-verified citations, and 8 R experiments -
`its-probe0.R` through `its-exp6.R` - against constructed AR(1)/overdispersed test series). Uses
`sandwich`/`lmtest` (HAC + diagnostics), `nlme` (GLS-AR1), `prais` (Prais-Winsten), `tsModel`
(Gasparrini's own `harmonic()`), `MASS`/`AER` (negative-binomial, dispersion test) - see
`scripts/install_dependencies.R`. Shares the `_shared/` layer's `effect_table.R`/`render_md.R`/
`report_engine.R`; does NOT use `forest.R` (a single time series has no subgroups to forest-plot)
or `survey_design.R` (the input is one aggregate series, not individual-level survey data).

## The one thing to internalise

**If the interruption date came from looking at the outcome series, this is not an ITS analysis -
it is joinpoint regression, and belongs in `trend-analysis` instead.** An ITS design requires the
date to be known BEFORE the data is examined (a policy's legislated effective date, a system's
go-live date). `--intervention-rationale` records why the date was chosen; omitting it triggers
IT-19, a standing reminder of this exact failure mode - the QC report never blocks on it (a
missing rationale is not proof of the mistake), but it is the single most consequential judgment
call in the whole design and gets flagged every run.

## Workflow

### Step 1 - One summary series, one known intervention date

The input is a single time series (`time_var`, `outcome`, optionally a `denominator` for a
rate outcome and a `season_var`) - one row per time point, not one row per participant. Decide
`--intervention-time` from the intervention's own implementation history, not from the data.

### Step 2 - Run the engine

```bash
Rscript scripts/run_its.R \
  --data series.csv --time-var period --outcome admissions \
  --intervention-time 2005-01 --outcome-type count --denominator stdpop \
  --season-var month --season-period 12 --seasonality harmonic --harmonics 2 \
  --se-method hac --horizons 12,24 \
  --outcome-label "acute coronary events" --outcome-unit "per 100 000 person-years" \
  --time-unit month --intervention-label "the public smoking ban" \
  --denominator-label "the age-standardised population" --denominator-unit "person-years" \
  --unit-word hospital --intervention-rationale "legislated effective date" \
  --outdir out/
```

**Via MCP (when the `medstat` server is connected):** call `medstat_run(module="its-analysis", args={"data": "series.csv", "time-var": "period", "outcome": "admissions", "intervention-time": "2005-01", "outcome-type": "count", "denominator": "stdpop", "season-var": "month", "season-period": "12", "seasonality": "harmonic", "harmonics": "2", "se-method": "hac", "horizons": "12,24", "outcome-label": "acute coronary events", "outcome-unit": "per 100 000 person-years", "time-unit": "month", "intervention-label": "the public smoking ban", "denominator-label": "the age-standardised population", "denominator-unit": "person-years", "unit-word": "hospital", "intervention-rationale": "legislated effective date", "outdir": "out/"})` with the same flags as keys (drop the leading `--`; `true` for bare switches). The returned manifest lists artifacts, triggered QC rules, `engine_warnings` and the effect table; use `medstat_read(path)` for any file. The Rscript command above remains valid without MCP.

**Read the resolved boundary the engine prints, every run.** `--intervention-at-period`
defaults to `first-post` (P2 sec 1.1 landmine A): the LABELLED `--intervention-time` itself
is coded as the LAST pre-intervention observation, and the modelled effect begins the
FOLLOWING period. In the example above that means January 2005 (the ban's own effective
month) is itself pre-intervention, and the effect is modelled from February 2005 onward --
this is a deliberate, documented choice, not a bug, but it surprises people who expected the
effective date to be the first AFFECTED observation. If that is what you want (the Bernal
2017 Sicily convention: the effective month itself is the first post-intervention point),
pass `--intervention-at-period same-period` instead. Every run prints
`[info] intervention resolved: ...` naming both boundary periods so this never has to be
inferred from the output tables.

Or via `spec.yaml` (a **module-local** yaml reader for a top-level `its:` block - see
`scripts/run_its.R`'s own header comment for why this does not go through
`_shared/scripts/spec.R`, which models "one individual-level dataset + one exposure/outcome +
Model 1/2/3", not a single aggregate time series):

```bash
Rscript scripts/run_its.R --spec spec.yaml
```

`Rscript scripts/run_its.R --help` lists every option. The ones that matter most beyond
`--data`/`--time-var`/`--outcome`/`--intervention-time`/`--outcome-type`/`--outdir`:

| Option | Use it when |
|---|---|
| `--outcome-type continuous\|count\|rate` | required, no default; `rate` needs `--denominator` (falls back to plain counts + IT-13 high warning if omitted) |
| `--impact-model level+slope\|level\|slope` | default `level+slope` (Hudson 2019's most-reported combination); the engine never drops a term post hoc because it wasn't significant |
| `--se-method hac\|ols\|prais\|gls` | default `hac` - the ONLY route valid on both outcome branches (Prais-Winsten/GLS are Gaussian-only); all four are always computed and compared in Table 4 regardless of which is primary |
| `--hac-lag N\|period` | default the `floor(4*(n/100)^(2/9))` rule; NEVER an automatic bandwidth function (one gave lag=0 on the report's own test series - a "robust" SE that silently applied no correction at all) |
| `--seasonality harmonic\|dummies\|none` | default: auto-selected from series length (harmonic if >= 2 complete cycles) |
| `--washout N` / `--lags '0,1,2,3'` / `--placebo-dates auto` | the lag and placebo menus always span a real grid regardless of these flags (lags defaults to `0,1,2,3`; placebo defaults to ~3 auto-placed dates); the WASHOUT menu is `0` plus whatever `--washout N` you pass, so with no `--washout` flag it is a single row (washout=0, identical to the primary analysis) -- pass `--washout N` explicitly to get a real washout sensitivity comparison. In all three, the flag only sets which value is the a priori PRIMARY analysis |
| `--allow-qc-override` | proceed past a high-severity IT-xx block to produce the draft anyway (recorded in `provenance/`) |

### Step 3 - Read the QC report before the draft

`qc/<prefix>_qc.md` runs IT-01 through IT-20 (`references/qc-guardrails.md` has the full table).
Only high-severity findings withhold `draft/*_draft.md` (never the tables/figures/QC report
itself) unless `--allow-qc-override` is passed.

### Step 4 - Read Table 4 (autocorrelation/SE comparison) before quoting a single P value

The point estimate for the level change genuinely differs across OLS/HAC, Prais-Winsten, and
GLS-AR(1)-REML (the report's own worked example: -9.25 / -9.95 / -10.25 on the same data) - HAC is
the default specifically because it is the only route that does NOT re-estimate the coefficients,
so every figure/table/draft sentence stays anchored to one set of point estimates (MUST-07) even
though four SE routes are reported side by side.

### Step 5 - Read the lag/washout/placebo sensitivity tables before trusting the primary P value

Lag and placebo always span a real grid; washout is `0` plus whatever `--washout N` was passed
(a single row, same as the primary analysis, unless you passed `--washout`). The primary
analysis is always the a priori choice (default lag=0, washout=0); the engine never promotes
whichever sensitivity setting happened to cross alpha (NEVER-08) - IT-18 flags it explicitly
instead.

## What gets produced

| File | Contents |
|---|---|
| `figures/*_counterfactual.{png,pdf}` | The headline figure: unjoined observed points, two solid segment trend lines, a dashed counterfactual line + CI band in the post-period only, a labelled intervention line, washout shading (conditional) - every element from Turner 2021's (PMID 32657532) own Core recommendation list |
| `figures/*_residual_diagnostics.png` | Residuals vs time / ACF / PACF, three panels |
| `figures/*_lag_sensitivity.png` (conditional) | Level-change point-range across the lag grid |
| `tables/*_series_summary.{csv,md}` | Reader-facing descriptive pre/post outcome summary (including denominator total when supplied), plus series span and data-quality checks |
| `tables/*_segmented_estimates.{csv,md}` | Pre-trend / level change / slope change / total difference at each horizon |
| `tables/*_counterfactual_horizons.{csv,md}` | Reader-facing predicted/counterfactual effects by horizon; CSV retains the full machine-readable analysis schema |
| `tables/*_autocorrelation.{csv,md}` | DW/BG/ACF/rho diagnostics + the 4-route (OLS/HAC/Prais-Winsten/GLS) level & slope comparison |
| `tables/*_seasonality_sensitivity.{csv,md}` | none / harmonic k=1 / harmonic k=2 / dummies, always all four |
| `tables/*_impact_model_sensitivity.{csv,md}`, `*_lag_sensitivity.{csv,md}`, `*_washout_sensitivity.{csv,md}` | Reader-facing sensitivity tables; CSVs retain machine-readable fields for downstream reuse (MUST-15) |
| `tables/*_placebo.{csv,md}` | Placebo interruption dates (pre-intervention period only) + mandatory interpretation footnote |
| `tables/*_fitted_series.csv` | Figure 1's own source data (MUST-13: identical to the numbers in every other table/draft/JSON) |
| `draft/*_draft.md` | Methods / Results / Limitations / figure legend, English only; optional data source, setting, and outcome-definition inputs are rendered in Methods |
| `qc/*_qc.{md,csv}`, `qc/*_fit_log.txt` | IT-01..IT-20 + captured Prais-Winsten iteration trace |
| `provenance/session_info.txt`, `provenance/spec_used.yaml` | Package versions, resolved `tp`, `se_method`, `hac_lag` + its source, seed, override record |
| `*_results.json` | The single machine-readable source of truth every other artefact's numbers are drawn from |

## Hard rules

Each corresponds to a real, machine-verified defect in the module's own spec or its own testing
(`references/qc-guardrails.md` has the full table).

- Never build `time` from a raw date/period number - always the engine's own `seq_len(n)`.
- Never let a term drop out of the model post hoc because it wasn't significant (Lopez Bernal
  2018, PMID 29885427: that is exactly the multiple-model-testing failure mode this design exists
  to avoid).
- Never mix fitted values/coefficients across SE routes - one primary model feeds every table,
  figure, and prose number (MUST-07); the other three SE routes are reported for comparison only.
- Never use an automatic HAC bandwidth function - the `4(n/100)^(2/9)` rule, or an explicit
  `--hac-lag`, always.
- Never call HAC "more conservative" - on this module's own test series it gave a SMALLER SE than
  OLS.
- Never compute the counterfactual from `model.matrix()` without adding the offset back by hand -
  `delete.response(terms(fit))` silently drops the `offset()` column.
- Never read `tsModel::harmonic()`'s columns by position - always used inline in the model formula.
- **Found in this module's own testing (not in the spec's landmine list): `tsModel::harmonic()`
  silently returns the WRONG SHAPE for a single-row prediction frame** (`apply(M, 2, sin)` drops
  to a plain vector when `nrow(M)==1`, so a 1-row newdata for a single horizon prediction gets
  padded to 2 rows before `model.matrix()` and only row 1 is kept - see `its_core.R`'s
  `.its_safe_model_matrix()`).
- Never promote whichever lag/washout/placebo sensitivity setting gives the smallest P value to
  the primary analysis.
- Never treat "the placebo date wasn't significant" as validating the true date - the report's own
  test series shows a placebo date placed AFTER the true one gives a LARGER apparent effect.
- Never use `deviance/df` as the quasi-Poisson scale, and never use `AIC()` to choose between
  quasi-Poisson and any other family (`AIC(quasipoisson)` is `NA`).
- Never scale standard errors down for under-dispersion (dispersion < 0.8) - that is a
  directional bias toward significance.
- Never let `nlme::corAR1()` run without `form = ~ time` - it silently ignores a data gap.
- Never print `P = 0.000` or `P = <0.001` - always the suite's `fmt_p()`.
- Never leave `Rplots.pdf` behind - every grid measurement is wrapped in the `pdf(NULL)` guard.

## When this is the wrong tool

- **The interruption date was found by looking at the outcome series** (a break-point search, not
  a pre-specified date) - use `trend-analysis` (joinpoint regression) instead.
- **Multiple published studies, each contributing its own effect estimate** - `dose-response-meta`
  (or a plain meta-analysis workflow), not this module.
- **Multiple individuals/subjects measured repeatedly over time** (a trial's repeated endpoint, a
  cohort's repeated biomarker) - `longitudinal-change`, a fundamentally different data shape (many
  short series, not one long one).
- **A controlled/multi-site ITS with a comparison series** - out of scope for v1 (see "Known
  limitations" below); the single-series design is what this module implements.

## Known limitations (disclosed, not silent)

- **Single-site design only.** Controlled ITS (a comparison series), difference-in-differences,
  and multi-center pooled ITS are all real, published extensions (PMID 29982445, 30904926,
  32606988) that this module does not implement. `--control-series` is a plausible v2, not v1.
- **The counterfactual/fitted confidence bands share the contrast intervals' reference distribution.**
  On the Gaussian branch the band half-width is `qt(1 - alpha/2, n - p) * se`, the same `t` the
  level/slope contrasts use; on the count/rate branch (Poisson / quasi-Poisson / NB) both stay on the
  normal `z`, because the dispersion-scaled or sandwich covariance there is an asymptotic Wald matrix.
- **Prais-Winsten/GLS-AR(1) are computed only on the Gaussian (continuous) branch.** The spec's own
  sec 3.4 states these are Gaussian-only methods; on the count/rate branch, Table 4's
  Prais-Winsten/GLS rows report `NA` with an explicit "not applicable" note rather than being
  force-fit to a non-Gaussian response (which the spec never actually claims is statistically
  valid). Only HAC is reported as a genuine cross-branch comparison to OLS.
- **A raw column name is NEVER printed in reader-facing text, even where the spec's own MUST-19
  literal wording says to fall back to it.** When a `--*-label` flag is omitted, this module falls
  back to a generic phrase ("the outcome", "the intervention") instead of the literal CSV column
  name, while still triggering IT-20's warning. See `references/qc-guardrails.md`'s "deliberate
  deviation" note - this is a documented, deliberate divergence from the spec's literal text, made
  to satisfy the harder rule (no raw column name in prose, full stop) that the spec's own
  acceptance rubric and this module's build brief both state as non-negotiable.
- **Table 6 (impact-model x washout sensitivity) is a reduced grid**, not the full impact-model x
  lag x washout cross product the spec's table-8 deliverable list names - lag sensitivity is
  reported as its own separate table/figure instead (both are always computed; nothing is
  dropped, but the two are not cross-tabulated together to keep the grid computationally bounded).
- **ARIMA is deliberately not implemented** (Schaffer 2021, PMID 33752604, is cited as the
  pointer when IT-14 fires); segmented regression is the only engine this module runs.
- **`--rel-ci bootstrap` is accepted but the default (and only implemented) path is `delta`.** The
  delta method is exact on the log scale for the ratio (count/rate) branch and is Zhang 2009's
  (PMID 19010644) own stated finding of "similar results" to bootstrap; a bootstrap engine was not
  built for v1.
- **The Bernal 2017 Sicily dataset was not used for an end-to-end published-value regression
  test** (downloading it needs explicit user authorization the module author does not have,
  per the spec's own open_issue #5); the smoke test validates internal consistency (offset math,
  contrast-vs-refit equivalence, HAC formula match) against constructed data instead.

## Reference files

| Situation | File |
|---|---|
| An IT-xx rule fired and you want the full rationale, or you are deciding severity | `references/qc-guardrails.md` |
| Need the exact Methods/Results/figure-legend wording and its provenance | `references/reporting-templates.md` |
| Checking a citation used in generated prose | `references/citations.md` |
