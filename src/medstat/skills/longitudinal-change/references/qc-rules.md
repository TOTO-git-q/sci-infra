# QC guardrail rules (LC-01, LC-03..LC-10; LC-11..LC-13 on a glmm run)

Source: `research/phase2/P2-longitudinal-change.md` secs 14.3/14.4 (LC-11..LC-13: the GLMM route,
WP-N6). **LC-01** (all engines) and **LC-11** (`--engine glmm` only) are the only rules that block the draft by default (mirroring assoc-workflow's precedent
of a small, named blocking set rather than "every high-severity rule
blocks"). `--force` overrides a blocked draft; the override is recorded in
`provenance/`.

Two rule numbers never appear as a `qc/*_warnings.md` row, by design:

- **LC-02** -- reserved; the source report's own numbering has a gap here.
- **LC-06** -- the `geepack` non-monotone-missingness + `corstr=unstructured`
  segfault guard. This is enforced as a hard `MS_INVALID_CORSTR` stop
  *inside* `longitudinal_core.R::fit_gee()`, before any model is fit -- a
  run that reaches the QC report never hit it, because it would not have
  survived to that point.

| id | severity | blocking | trigger |
|---|---|---|---|
| LC-01 | high | **yes** | `--design trial` and `--baseline-handling none` (the naive repeated-measures analysis). P2 sec 6.3: this can flip the SIGN of the treatment effect under baseline imbalance. |
| LC-03 | medium | no | a random slope was fit/requested with exactly K=3 timepoints (identifiable but low-information, P2 sec 4.2). |
| LC-03b | high | no | the FINAL random-effects model (after the full fallback chain) is still flagged degenerate by the 3-criteria union (P2 sec 7.7). |
| LC-04 | medium | no | any per-timepoint P value falls in [0.01, 0.10] -- the band where the source report's own worked example shows engine/covariance/df-method choice alone crosses the 0.05 line (P2 sec 7.2). Triggers an automatic alternate-engine re-fit. |
| LC-05 | medium | no | the omnibus group-by-time interaction is NOT significant but >=1 per-timepoint contrast IS -- P2 sec 2.3's real, unsettled cross-field disagreement about whether that is reportable. The engine reports both, states the disagreement, and does not decide for the user. |
| LC-07 | medium | no | `--engine gee` with <40 clusters. States explicitly that a coefficient-level CR2 small-sample correction is available for reference but NOT propagated into the primary per-timepoint table in this engine version (see `troubleshooting.md`'s "known gap" section) -- P2 sec 3.3/5.2 found the uncorrected sandwich estimator anti-conservative by up to 3.6x in this exact situation. |
| LC-08 | low | no | never triggers by itself (informational: states the declared df method and the actual df values read back from `emmeans`). A REAL mismatch raises `MS_DF_METHOD_MISMATCH` and stops the run before this report is even written. |
| LC-09 | low | no | never triggers; states whether `--multiplicity` was applied and confirms it went through `summary(contrast, by=NULL, adjust=...)`, the only form that is not a silent no-op (P2 sec 7.6). |
| LC-10 | low | no | a group-level outcome-variance ratio > 2, or a dropout-rate difference > 15 percentage points, under a single shared covariance matrix across groups (Gosho & Maruo 2018, PMID 29978944: a common UN under-covers here). Informational nudge toward a group-specific covariance fit by hand (this engine version has no `--covariance-by-group` flag to do it automatically). |
| LC-11 | high | **yes** (glmm only) | the GLMM did not converge cleanly: optimizer code != 0, an lme4 convergence message, or a captured convergence / identifiability / Hessian warning (glmmTMB: Hessian not positive definite). A "boundary (singular) fit" message is NOT non-convergence (that is LC-12). The run still writes its tables and QC report; only the draft is withheld unless `--force`. Typical causes: complete or quasi-complete separation in a group x visit cell, a cell with no events, too few subjects for the random-effects structure. |
| LC-12 | medium | no (glmm only) | singular random-effects estimate: `isSingular(tol = 1e-4)` or an intercept-slope correlation with abs(r) > 0.99 (`isSingular()` alone misses -0.99995, P2 sec 7.7). For `--random slope` the advice is `--random intercept`; for a random-intercept fit with variance ~ 0 the conditional and marginal effects coincide, and `--engine gee` or a plain GLM would agree. |
| LC-13 | medium | no (glmm only) | Poisson GLMM overdispersion: Pearson chi-square / residual df > 1.5 (conditional Pearson residuals, the GLMM-FAQ statistic; `df.residual()` of the glmer fit). Suggests the negative-binomial GLMM; if `glmmTMB` is installed the message offers `--engine glmm --family nbinom2`, otherwise it states the typed install note. Not applicable to binary outcomes (overdispersion is not identifiable) or to a negative-binomial fit. |

## Engine-level hard stops (not QC rows)

These never reach `qc/*_warnings.md` because the run stops before a model
is fit or before results can be assembled -- they are `stop()`s with an
`MS_*` code, not warnings:

- `MS_MISSING_DESIGN` -- `--design` absent or not `trial`/`cohort`.
- `MS_MISSING_BASELINE_HANDLING` -- `--design trial` without
  `--baseline-handling`.
- `MS_NOT_LONGITUDINAL` -- every `--subject` value appears at most once
  (this is a repeated cross-section, `trend-analysis`'s job).
- `MS_INVALID_CORSTR` -- (rule LC-06) `corstr=unstructured` + non-monotone
  missingness; would segfault `geepack::geeglm()`.
- `MS_INVALID_RANDOM_EFFECTS` -- a random slope requested with K <= 2
  timepoints.
- `MS_SURVEY_INCOMPLETE` -- `--weights`/`--svy-strata`/`--svy-psu` given
  partially.
- `MS_DF_METHOD_MISMATCH` -- a finite-sample df method was declared but
  `emmeans` returned Inf/NA df for every contrast (the n>3000
  `pbkrtest.limit`/`lmerTest.limit` ceiling silently switching to
  asymptotic inference, P2 sec 7.5) -- this module sets both limits to the
  run's own row count before any `emmeans` call specifically to prevent
  this, so seeing this error means something upstream of that safeguard
  changed.
- `MS_NOT_IMPLEMENTED` -- `--baseline-handling clda` (see
  `engine-selection.md` sec D); `--engine mmrm`/`lmer` (or no `--engine`) with a binary/count
  outcome; `--engine glmm` with survey flags; `--engine glmm` with `--time-type continuous`;
  `--offset` on any engine other than glmm.
- `MS_INVALID_PARAMETER` (glmm flags) -- `--random`/`--nagq`/`--family` on another engine; `--nagq`
  outside 1..25 or with a random slope or `nbinom2`; `--offset` on a binary outcome; a binary outcome
  not coded 0/1; a count outcome that is negative or non-integer; an offset that is missing or <= 0.
- `MS_MISSING_PACKAGE` -- `--family nbinom2` without `glmmTMB`; nothing is fitted and no scientific
  artifact is written.
- `MS_MODEL_FAILED` -- the glmer/glmmTMB call itself errored (not merely failed to converge).
