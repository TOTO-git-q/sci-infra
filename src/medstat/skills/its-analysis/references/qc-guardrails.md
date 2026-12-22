# IT-01..IT-20 QC guardrail reference

Every rule below is transcribed from `research/phase2/P2-its-analysis.md` sec 10.4, the module's
own spec. Severities: `error` aborts with an `MS_*` code before any output is written; `high`
does not block table/figure/QC output but withholds `draft/*_draft.md` unless
`--allow-qc-override` is passed; `low`/`info` are always reported, never blocking.

| Code | Trigger | Severity | Rationale (P2 section) |
|---|---|---|---|
| IT-01 | Intervention time outside the observed series, or zero observations on one side | error (`MS_INVALID_INTERVENTION_TIME`) | sec 1.1 |
| IT-02 | A segment has < 3 points, or fitted residual df <= 0 | error (`MS_INSUFFICIENT_TIMEPOINTS`) | sec 7 -- on the module's own test series, `df.residual=0` and `SE=NaN` with **zero** warning from `glm()` |
| IT-03 | Smaller segment has 3-7 points (high) / 8-11 points (low) | high / low | sec 7 -- Penfold & Zhang 2013 (PMID 24268083): "a minimum of 8 time periods before and 8 after" |
| IT-04 | Pre:post ratio > 3:1 or < 1:3 | low | sec 7 -- Zhang 2011 (PMID 21640554): unbalanced designs have lower power |
| IT-05 | Unequal spacing, gaps, or duplicate time values | high | sec 1.1 -- `time` is always re-derived as `seq_len(n)`; AR(1) structures always use `form = ~ time` |
| IT-06 | `--impact-model` not explicitly given | info | sec 1.2 -- Lopez Bernal 2018 (PMID 29885427) |
| IT-07 | DW outside [1.5, 2.5], OR any lag <= period |ACF| > 1.96/sqrt(n), OR Breusch-Godfrey P < 0.05 | high (`--se-method ols`) / info (hac/prais/gls) | sec 3.1 -- never DW alone (Turner 2021, PMID 34454418) |
| IT-08 | n < 24 | info | sec 3.1 -- DW has low power on short series |
| IT-09 | HAC lag came from the rule (not user-specified) | info | sec 3.2 -- an automatic bandwidth function is NEVER used (landmine C: `floor()` gave 0 on the module's own test series) |
| IT-10 | Two SE methods disagree on significance at alpha | high | sec 3.4 -- Turner 2021 (PMID 34174809): method choice changes 4-25% of significance calls |
| IT-11 | dispersion > 1.2 and `--family poisson` | high | sec 2.2 -- SE too small by sqrt(dispersion) |
| IT-12 | dispersion < 0.8 | low | sec 2.2 -- never scale SE downward (a directional bias toward significance) |
| IT-13 | count/rate outcome with no denominator | high | sec 2.2 -- estimates are for raw counts, not rates |
| IT-14 | Residual autocorrelation remains after seasonal adjustment | high | sec 3.5 -- points toward ARIMA (Schaffer 2021, PMID 33752604), never auto-switches engines |
| IT-15 | Seasonal dummy indicators consume > 25% of residual df | high | sec 4 -- Fourier terms buy comparable dispersion reduction far cheaper |
| IT-16 | Horizon exceeds the observed pre- or post-intervention span | high | sec 5.2 -- the counterfactual CI band widens 2x+ by 24 months out on the module's own test series |
| IT-17 | A placebo interruption date is itself statistically significant | high | sec 6.3 -- a significant placebo does NOT validate the true date; the true date should stand out from the placebo distribution |
| IT-18 | The lag/washout sensitivity grid crosses alpha or changes sign | high | sec 6.2 -- lag=2 vs lag=0 moved P from 0.60 to 0.056 on the module's own test series |
| IT-19 | No `--intervention-rationale` recorded | low | sec 0.2 -- a data-driven interruption date is joinpoint, not ITS; routes to `trend-analysis` |
| IT-20 | A `--*-label` flag was not supplied | high | MUST-19 -- a raw R column name in reader-facing text is a FAIL-grade defect |

## Deliberate deviation from the spec's own literal MUST-19 wording

The spec's MUST-19 says, literally: "`--outcome-label` missing -> fall back to the column name
and trigger IT-20." Falling back to the actual raw column name would put that raw name directly
into the Methods/Results/figure-legend text -- which the spec's OWN acceptance rubric (and the
project brief's non-negotiable #4) grades as an outright FAIL, independent of whether IT-20 also
fired. This module resolves the conflict by falling back to a GENERIC placeholder ("the outcome",
"the intervention", "the denominator") instead of the raw column name, while still triggering
IT-20 whenever the corresponding flag was not user-supplied. The raw column name itself is
recorded in `qc/*_qc.md`'s IT-20 message and in `provenance/spec_used.yaml` (diagnostic context,
not reader-facing prose), never in `draft/`, `figures/`, or the `.md` tables.

## Never-list -- machine-verified reasons

Every `NEVER-xx` rule in the spec (sec 10.3) is enforced structurally in `its_core.R`/`run_its.R`,
not by a runtime check that could be bypassed:

- **Automatic HAC bandwidth** (`bwNeweyWest`/`bwAndrews`) is never called; `hac_lag_default()` is
  the only path (`floor(4*(n/100)^(2/9))`), or an explicit `--hac-lag`.
- **`model.matrix()` for the counterfactual always adds the offset back by hand** (`its_core.R`'s
  `counterfactual_predict()`/`fitted_predict()`) -- `delete.response(terms(fit))` drops the
  `offset()` column entirely (verified: `smoke test` S-11, > 1 unit error uncorrected, < 1e-8
  corrected).
- **`tsModel::harmonic()` columns are never read by position** -- the formula always uses the
  function call inline (`y ~ ... + tsModel::harmonic(season, k, period)`); no code anywhere
  `cbind()`s a hand-guessed column order.
- **`nlme::corAR1()` always carries `form = ~ time`** (`fit_gls()`) -- a bare `corAR1()` silently
  ignores a data gap and gives a different phi/level estimate with zero warning.
- **`prais_winsten()`'s console noise is always `capture.output()`'d** (`fit_prais()`) and written
  to `qc/*_fit_log.txt`, never left to print to the CLI's own stdout.
- **A high-severity finding never silently degrades the draft** -- either the draft is withheld,
  or `--allow-qc-override` was passed and the override is recorded in `provenance/`.
