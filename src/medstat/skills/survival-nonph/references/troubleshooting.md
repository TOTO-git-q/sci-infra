# Troubleshooting / evidence behind the hard rules

Every number below is from `research/phase2/P2-survival-nonph.md`'s own re-run experiments
(R 4.6.0, `survival`/`survRM2`/`eventglm`/`adjustedCurves`/`survey`/`nphRCT`), or a bug this
module's own build process actually hit while implementing the engine (verified by running it,
not hypothesised). Section numbers below are P2's.

## "Large samples make cox.zph always significant" is a myth about a DIFFERENT thing

P2's own 200-repeat Monte Carlo across 5 sample sizes (sec 1.3), two scenarios:

```
Scenario A: TRUE proportional hazards (HR = 0.70 throughout)
  n=200      rejection rate 0.075
  n=1,000    rejection rate 0.035
  n=5,000    rejection rate 0.050
  n=20,000   rejection rate 0.045
  n=100,000  rejection rate 0.055     <- stays ~5% even at n=100,000. The test IS calibrated.

Scenario B: a real but CLINICALLY NEGLIGIBLE drift (HR 0.70 -> 0.80)
  n=200      rejection rate 0.075
  n=1,000    rejection rate 0.085
  n=5,000    rejection rate 0.300
  n=20,000   rejection rate 0.790
  n=100,000  rejection rate 1.000     <- this is what people are actually remembering
```

Both scenarios have the SAME chisq/P behaviour as n grows; only the underlying magnitude
(scenario A's slope stays ~0.0003-0.005; scenario B's stays ~0.024-0.032, essentially flat) tells
you which one you are looking at. This is why `zph_classify()` never reads the P value alone -
`--zph-magnitude-threshold` (default 0.20, an engineering default, not a literature threshold)
gates severity on the end-to-end log-HR change, not on P.

## `cox.zph()` on a `svycoxph` object is silently useless

P2 sec 8.1, a constructed complex-survey dataset with a real, engineered violation (HR 1.00 for
t<60, HR 0.55 after):

```
coxph, no weights                                x chisq=25.88   GLOBAL chisq=28.88   P=2.4e-06
svycoxph, raw NHANES-scale weights               x chisq=0.0042  GLOBAL chisq=0.0055  P=1.00
svycoxph, weights rescaled to mean 1             x chisq=0.0043  GLOBAL chisq=0.0048  P=1.00
svycoxph, SRS design, all weights = 1            x chisq=0.0043  GLOBAL chisq=0.0048  P=1.00
```

This module's own smoke test (`tests/run_smoke_test.R` section 7) re-runs exactly this
regression on fresh synthetic data every time it is executed: `cox.zph(svycoxph(...))` must stay
near-null (GLOBAL P > 0.5) while `ph_wald_design()` (the design-based Wald alternative) correctly
flags P < 0.05 on the identical violation. If a future `survival`/`survey` release fixes this
combination, that assertion goes red - update `nonph_qc.R`'s NP-03 rule accordingly rather than
deleting the test.

Two tempting workarounds are ALSO broken, do not use them:

```
coxph(weights = raw sampling weight)             chisq inflated ~2350x (~= mean weight), P = 0
coxph(weights = raw sampling weight, robust=TRUE) identical to the line above (robust= no help)
coxph(weights = weight / mean(weight))           chisq 33.14, P=3e-07  <- usable as a SCREEN ONLY,
                                                                          still not design-based
```

`zph_screening_weighted()` implements exactly that last line and labels its output
"design-unweighted screening test" - never the formal judgment.

## Weighted RMST's SE trap: `survfit(weights=)` is 50x too small

P2 sec 8.3, tau=120 months on the same constructed dataset:

```
design-based SE (pseudo-observation + svyglm, degf=design df)     1.2291
survfit(weights = sampling weight)'s implied SE                   0.0243
ratio                                                              50.6x
```

Point estimates from the two routes agree almost exactly (84.09/86.05 vs the design-based route's
84.10/86.02) - only the SE is wrong, silently, with no warning. `forbid_survfit_weighted_se()` in
`scripts/nonph_core.R` exists purely so no code path in this module can accidentally surface that
number; `rmst_weighted()`/`milestone_weighted()` are the only sanctioned routes.

## Adjusted RMST via an unstratified Cox outcome model is biased +86% under real non-PH

P2 sec 4.4, the single most consequential finding in the report: a 120-repeat Monte Carlo, true
RMST(1)-RMST(0) at tau=6 known exactly from the data-generating mechanism (truth = 0.1388):

```
estimator                                          mean estimate   bias      bias/MC-SE
unadjusted (crude rmst2)                            -0.0925        -0.2313   -21.3
adjustedCurves direct + plain coxph (unstratified)   +0.2586        +0.1198   +12.7   <- the trap
adjustedCurves direct + coxph(strata(exposure)+...)   0.1276        -0.0113   -1.07   <- fixed
adjustedCurves iptw_km                                0.1240        -0.0148   -1.37
survRM2::rmst2(covariates=)                           0.1261        -0.0127   -1.16
```

The fix is one keyword: the outcome model behind a G-formula adjusted survival curve MUST be
`coxph(Surv(...) ~ strata(exposure) + covars)`, never a plain unstratified `coxph`.
`adjusted_curves_rmst()` in `scripts/nonph_core.R` builds this model itself - there is no
argument that lets a caller pass an unstratified one. A single repeat of the same DGP (P2's
`exp7`) gave direct+plain-Cox = +0.1731 vs truth 0.1388, looking like ordinary noise (within 1
SE) - the bias is only visible across repeats, which is why it went unnoticed in a one-off
analysis and is exactly the kind of defect a QC guardrail, not a single eyeballed run, has to
catch.

## `rmst2()` silently drops every group past the first two

P2 sec 4.5, a 3-level exposure (500/500/500) fed to `survRM2::rmst2(time, status, arm, tau=6)`:

```
result on all 3 levels           RMST diff -0.3790 (P=0.0061)
result restricted to levels 0/1  RMST diff -0.3790 (P=0.0061)   <- IDENTICAL to 4 decimals
```

The third group was silently ignored - no error, no warning, and a plausible-looking result
either way. `rmst_check_arm()` runs before every `rmst2()` call in this module and raises
`MS_INVALID_ARM` on anything other than exactly `{0,1}`; `rmst_multigroup()`
(`eventglm::rmeanglm()`) is the only sanctioned route for >=3 groups or a quantile-coded exposure.

## `adjustedCurves`: coarse time grids and the reference-minus-exposed default

P2 sec 4.6, `adjusted_rmst(to=6)` on the same fitted curves:

```
times = c(1,2,3,4,5,6)          (6 points)    diff = -0.15123
times = seq(0, 6, by = 0.02)   (301 points)  diff = -0.17368   <- 15% different, only a WARNING
```

```
adjusted_rmst(..., contrast="diff")                              -0.1730522   (default group order)
adjusted_rmst(..., contrast="diff", group_1="1", group_2="0")    +0.1730522   (explicit, opposite sign)
```

`adjusted_curves_rmst()` always builds a >=200-point grid itself, always passes `group_1`/
`group_2` explicitly, and cross-checks the returned diff's sign against an independently
trapezoidal-integrated RMST difference computed from the same fitted curves (`adjsurv$adj`) - a
real group_1/group_2 swap flips that manual integral's sign outright, raising
`MS_SIGN_MISMATCH`. A single point evaluated exactly at tau is NOT a valid self-check here: two
adjusted curves can legitimately cross inside `[0, tau]`, so the sign of the curve gap AT tau need
not match the sign of the AREA between the curves - this module's own smoke-testing hit that
false-positive before switching to the full-curve integral.

## Three engine-construction bugs found while building this module (all fixed, all worth knowing)

1. **`survSplit()`'s formula must use the unqualified `Surv(...)`, not `survival::Surv(...)`.**
   `survSplit()` recognizes its left-hand side by literal call text; the namespace-qualified form
   errors "left hand side not recognized" even though `coxph()`/`svycoxph()` accept either form
   fine. `piecewise_split()` builds its formula with plain `Surv(...)`.

2. **A `coxph()`/`svycoxph()` call built from a LOCAL VARIABLE holding the formula, when later
   re-fit by `update()` (as `adjustedCurves`'s bootstrap does, and as `cox.zph()` sometimes does
   internally) can fail with `"object 'formula_var' not found"` or, worse, silently resolve the
   stored `data` symbol to `base::data()` (a name collision) and fail with `"'data' must be a
   data.frame, environment, or list"`. Root cause: R's modeling functions store the UNEVALUATED
   call, and `update()`/`cox.zph()` re-evaluate it in `environment(fit$terms)` - wherever the
   formula was originally created - not in the frame that built the fit. Fix used throughout
   `scripts/nonph_core.R`: `eval(bquote(coxph(.(formula), data = .(data), ...)))`, which splices
   the actual formula/data OBJECTS into the call instead of leaving symbols to be re-resolved
   later. Both `zph_screening_weighted()` and `adjusted_curves_rmst()` hit this in this module's
   own testing before the fix.

3. **`forest_plot(..., preset = "multi-method")` with only ONE `panel` level crashes inside
   `forestploter`'s rendering** (`ggsave -> makeci_static -> unit(size, "char")`,
   `'list' object cannot be coerced to type 'double'`) - reproduced during this module's own
   testing, not present in `_shared`'s own multi-method smoke test (which only ever exercises
   >=3 panels). `preset = "subgroup"` (a flat one-series list) is the correct preset for a
   piecewise-HR-by-period figure, which has one series, not several panels being compared -
   reported to the orchestrator as an open_issue rather than patched in `_shared`, which this
   module does not own.

## `nphRCT::wlrt()`'s return value has no `p` column

`wlrt()` returns a one-row `data.frame(u, v_u, z, trt_group)` - `z` is the standardized weighted
log-rank statistic; there is no ready-made P value. `weighted_logrank_fh()` computes
`2 * pnorm(-abs(z))` itself. `nphRCT` 0.1.1 also has no `maxcombo()` export (only
`find_at_risk`/`find_scores`/`find_weights`/`sim_events_delay`/`wlrt`) - many tutorials reference
a `maxcombo()` that does not exist in this package version; this module does not implement
max-combo (see the skill's own "When this is the wrong tool" section).

## `--spec vs read_spec()`: why this module has its own spec reader

`--spec spec.yaml` is read by THIS module's own `read_nonph_spec()` (see `run_nonph.R`), not by
`_shared/scripts/spec.R`'s `read_spec()`/`validate_spec()`. Reason: `validate_spec()`'s
`known_top` whitelist does not include `"nonph"`, and `spec_to_args()` only implements
`module="rcs"/"assoc"` - feeding a `spec.yaml` with a `nonph:` block through `read_spec()`
hard-errors with `MS_INVALID_SPEC: unknown key 'nonph'.` This is a genuine `_shared` schema gap
(reported to the orchestrator; `_shared` is read-only for this module, so it cannot be patched
here). Until `spec.R` grows `nonph` support, `read_nonph_spec()` reads the same shared fields
(`data`/`exposure`/`outcome`/`models`/`survey`/`output`) AND the `nonph:` block itself directly
with `yaml::read_yaml()`, does its own light validation, and translates everything into the same
`opt` list shape `parse_args()` produces, so the rest of `run_nonph.R` does not care which path
supplied the options. If `--spec` fails with something other than a file-not-found or YAML-parse
error, the bug is almost always in `read_nonph_spec()`'s own field mapping (check the `nonph:`
block's key names against the list above), not in `_shared`.

## QC guardrail (NP-01..NP-10): what "triggered" actually measures

Every `ctx` field `run_nonph_qc()` reads (`arm_multi_group_guarded`, `sign_check_passed`,
`svy_ph_wald_run`, `weighted_se_contract_ok`, `svy_used_star_period`) is evidence read back from
what THIS run actually did - `nonph_guard_arm_calls()` (a call counter incremented inside
`rmst_check_arm()`), whether `adjusted_curves_rmst()`/`ph_wald_design()` actually returned an
object, the `se_contract_ok` attribute `rmst_weighted()`/`milestone_weighted()` attach, and the
interaction test's own recorded `method`. An earlier version of `run_nonph.R` set some of these
fields to a hardcoded literal, or to a copy of the exact expression `nonph_qc.R` already uses as
that rule's "is this rule even relevant" condition - producing a trigger condition of the literal
shape `X && !X`, which can never be `TRUE` regardless of what the engine did. If a QC rule you
expect to fire never does, first check `run_nonph.R`'s `qc_ctx <- list(...)` assembly for exactly
this pattern before assuming the rule itself is broken.

NP-05 (tau/rationale) and NP-06 (primary) are ALSO enforced earlier and harder, as
`MS_MISSING_TAU`/`MS_MISSING_PRIMARY` errors at CLI argument parsing - a normal CLI invocation can
never reach the QC stage with either missing, so NP-05/NP-06 will not be seen "triggered" in a
CLI-driven run's `qc/*_warnings.md`. They exist as defense-in-depth for a programmatic caller that
constructs `qc_ctx` directly and bypasses argument parsing (e.g. a future library entry point),
not as the only enforcement point - do not read a clean NP-05/NP-06 row as evidence the CLI-level
check was skipped.

## `rmst2()`'s tau upper bound is on OBSERVED time, not event time

The default/maximum usable tau is `min(max(time[arm==0]), max(time[arm==1]))` - both arms'
largest OBSERVED time (including censored observations), not their largest EVENT time. A
default-tau run near that bound sits on the sparse tail of the Kaplan-Meier curve, where the CI
widens sharply - `rmst_tau_upper_bound()` computes this exactly and `rmst_unweighted()` raises
`MS_INVALID_TAU` with both arms' max observed AND max event time in the error message when a
user-supplied tau exceeds it.
