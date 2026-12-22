# Troubleshooting / land-mine log

Every entry below was hand-verified while building this module (`src/medstat`-adjacent scratchpad probes
`cpm-pipeline-probe1.R`..`cpm-pipeline-probe3.R`), or is transcribed from
`research/phase2/P2-cpm-pipeline.md`'s own re-run experiments (cited by section). Read this before
assuming a surprising number is a bug in this module rather than a documented engine quirk.

## `--spec` does not go through `_shared/scripts/spec.R`

`research/phase2/P2-cpm-pipeline.md` sec 13.6 open_issue #3 documents (and this module's own build
independently re-confirmed) that `_shared/scripts/spec.R`'s `read_spec()`/`validate_spec()`
rejects a `cpm:` block and `outcome.horizon`/`outcome.time_unit` with `MS_INVALID_SPEC: unknown key
'cpm'` / `unknown key 'outcome.horizon'`. Per the project's read-only rule on `skills/_shared`,
`run_cpm.R` does not patch that file. Instead, `--spec PATH` is hand-parsed directly with the
`yaml` package (`yaml::read_yaml()`) inside `run_cpm.R` itself, translating the fields this module
needs into the same flag-name space `parse_args()` produces -- see the `--spec` handling block near
the top of `run_cpm.R` for exactly which `spec.yaml` fields are read. If `_shared/scripts/spec.R`
is ever extended with a `cpm:` block, this hand-rolled reader can be deleted in favour of
`read_spec()`/`spec_to_args(spec, "cpm")`, matching `assoc-workflow`'s pattern -- but until then, a
spec file that also has `models:`/`subgroups:` blocks meant for `assoc-workflow` will simply have
those fields ignored by `run_cpm.R` (harmless), not rejected.

## `units()` must be set on the FINAL complete-case data, not before subsetting

Verified by hand (`cpm-pipeline-probe1.R`): `units(rot$rfstime) <- "Year"` set BEFORE
`rot[complete.cases(...), ]` is silently dropped by the subsetting operation -- `rms::cph()`/
`rms::calibrate()` then default to `"Day"` (rms's own hard-coded default unit) and print `Using Cox
survival estimates at 5 Days` on data that is actually in years, with no error or warning. Fixed by
setting `units()` on the data.frame AFTER `cpm_complete_case()`, immediately before
`cpm_fit()`/`cpm_apply_time_unit()` -- see `cpm_core.R`'s own comment at `cpm_apply_time_unit()`.
If you ever see a figure title or `qc/` note saying "Days" when your `--time-unit` was `Year`,
something upstream reordered this -- do not trust the numbers until it is fixed.

## `rms::val.prob()`'s `Intercept` is NOT calibration-in-the-large

P2 sec 5.3, independently re-verified: on the same validation data, `rms::val.prob()`'s `Intercept`
and a `glm(y ~ offset(lp), family=binomial)`-based calibration-in-the-large differed by 83% (-0.146
vs -0.080), while both engines' `Slope` agreed exactly. Neither function warns. This module
computes CITL only via the offset-regression form (`cpm_citl()` in `cpm_core.R`) and uses
`CalibrationCurves::val.prob.ci.2()` ONLY for its other numeric stats (diagnostic-task Brier,
Emax, Eavg, a cross-check C-index) -- never for its own `Calibration$Intercept`. Prognostic-task
Brier at the primary horizon uses `riskRegression::Score()` with IPCW; if that engine is unavailable,
the Brier row is withheld. On THIS module's own
apparent-data test that value happened to agree with the offset form (apparent calibration-in-the-
large is always ~0 by construction; the two definitions only diverge on out-of-sample data, which
is exactly where the original 83% gap was measured).

## `Hmisc::rcorr.cens()`'s sign convention

Verified by hand: `rcorr.cens(x, y)` wants `x` such that HIGHER values mean LONGER survival / LOWER
risk. A Cox linear predictor is the opposite (higher lp = higher hazard = shorter survival), so it
must be passed as `-lp`; a predicted risk PROBABILITY (from a logistic model, or `1 -
Survival(fit)(t, lp)` for Cox) already points the right way and must NOT be negated. Passing the
wrong sign for either case does not error -- it silently returns `1 - C` (i.e. a discrimination
statistic that looks like a valid but terrible model when the model is actually fine, or vice
versa). `cpm_harrell_c()` in `cpm_core.R` encodes both directions; if you call `Hmisc::rcorr.cens()`
directly for a one-off check, get the sign right first.

## `rms::nomogram()`'s `nint` default (10) is not fine enough for a model with a spline term

P2 sec 8.2: for a model with an `rcs()` term, `nint=10` (rms's own default) gave a maximum
per-subject read-off error of 3.5 percentage points on a 5-year risk scale; `nint=50` brought that
down to 0.0001. This module always passes `nint=50` (`--nomogram-nint`, never omit it) and computes
the actual per-subject fidelity on the full analytic sample (`cpm_nomogram_fidelity()`), reported
in `qc/*_nomogram_fidelity.md` and gated by `CPM-10`.

## `rms::validate()`'s default `B=40` leaves the corrected C-index's third decimal as noise

P2 sec 6.2: 20 independent re-runs of `validate()` at `B=40` on the same data/model had a range of
0.0121 in the corrected C-index (i.e. the same analysis, run twice, could print 0.682 one time and
0.694 the next). `B=1000` brings the standard deviation down to ~0.001. This module always passes
`B` explicitly (default 1000, hard floor 200 enforced in `cpm_bootstrap_validate()`) -- never rely
on a bare `rms::validate(fit)` call anywhere in this module's code.

## `glmnet`'s Cox-tie-handling default is about to change

`glmnet::cv.glmnet(..., family="cox")` on the current glmnet emits a message on every call: "the
default Cox tie-handling method will change from 'breslow' to 'efron' ... in glmnet 5.1." This
module's `cpm_lasso_select()` passes `cox.ties = "breslow"` explicitly to both silence the message
and pin the current behaviour so a future glmnet upgrade cannot silently change LASSO's selected
predictor set out from under this module. If you see the raw message anyway, `cox.ties` was
probably dropped from a call site during an edit -- put it back.

## `dcurves::dca()` for a survival outcome wants a PROBABILITY, not a linear predictor

Confirmed by hand: `dca(Surv(time, event) ~ lp, ...)` errors with "All covariates/risks must be
between 0 and 1." The marker column must already be a predicted risk (e.g. `1 -
Survival(fit)(horizon, lp)`), not the raw linear predictor. `cpm_dca()` always receives a
pre-converted risk column (`risk_score` built in `run_cpm.R` before calling `cpm_dca()`); if you
add a new call site, convert first.

## `datadist`/`options(datadist=...)` must be set before the FIRST `rms::Survival()`/`nomogram()` call, from inside a function

`rms`'s `datadist` mechanism is a global-option lookup-by-name, which works transparently at the
top level of a script (`dd <- datadist(x); options(datadist="dd")` puts `dd` in `globalenv()`
automatically) but silently fails to find the object when the same two lines run inside another
function's local environment. `cpm_set_datadist()` in `cpm_core.R` works around this by explicitly
`assign()`-ing to `.GlobalEnv`. `run_cpm.R` calls it once, right after the final model fit (step
4/10) -- BEFORE the calibration/DCA steps that also call `rms::Survival(fit)`, not just before the
nomogram step, because for `task=prognostic` those earlier steps need it too. If a future edit
moves the model-fit step around, keep `cpm_set_datadist()` immediately after it.

## Package availability (as verified on this build's R 4.6.0)

All of `rms`, `Hmisc`, `survival`, `glmnet`, `dcurves`, `pmsampsize`, `CalibrationCurves`,
`ResourceSelection`, `timeROC`, `digest`, `jsonlite`, `yaml` were already installed on the machine
this module was built and smoke-tested on -- no packages needed installing. `rmda`, `regplot`, and
`nomogramFormula` (all common in Chinese-language nomogram/DCA tutorials) are confirmed OFF CRAN
(P2 sec 0.2/7.2/9.1) and are never used by this module; `dcurves`/`rms::nomogram` are the only DCA/
nomogram engines this module depends on.

## `--dca-thresholds` must match the SCALE of the primary horizon's event rate

Caught by hand while inspecting this module's own output: run with `--horizon 1,3,5` and no
`--primary-horizon` (so it defaults to the FIRST value, 1 year) and `--dca-thresholds 0.05,0.50`
carried over unchanged from a 5-year run, the 1-year Treat-All net benefit at threshold 0.50 came
out at -0.82 -- not a bug: at a 1-year horizon the true event probability in this cohort is only
about 9%, so "treat everyone" at a 50% threshold is genuinely a very bad strategy (net benefit
= 2*prevalence - 1 at t=0.5), while the SAME thresholds against the 5-year outcome (prevalence
~45%) gave sensible numbers. `--dca-thresholds` is meant to be the clinically relevant range for
the SPECIFIC decision the model supports at its primary horizon -- when horizons with very
different baseline event rates are in play (e.g. 1-year vs. 5-year risk in the same run), either
pick `--primary-horizon` to match the thresholds you actually mean, or re-derive the threshold
range per horizon and run the module once per horizon of real clinical interest.

## If a bootstrap run seems slow

The custom optimism-bootstrap path (`selection` = `univariable` or `lasso`) re-runs the full
selection procedure (a univariable screen or a `cv.glmnet` cross-validation) inside every one of
`--boot-B` resamples -- this is intentional (P2 sec 4.2/6.3: skipping selection-in-the-loop
understates optimism) but is meaningfully slower than the `prespecified`/`backward` path, which
delegates to `rms::validate()`'s own compiled bootstrap loop. If `--boot-B 1000` with
`--selection lasso` is too slow for iterative development, drop to `--boot-B 200` (the hard floor)
for a quick check and raise it back to 1000 for the number that goes in the paper.
