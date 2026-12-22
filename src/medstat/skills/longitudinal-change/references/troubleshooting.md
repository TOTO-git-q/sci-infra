# Troubleshooting: engine landmines and known gaps

Every item below was a real, previously measured defect during this
module's own development (either in the source report's re-run experiments,
`research/phase2/P2-longitudinal-change.md` sec 7, or hit and fixed while
building `scripts/`). Read this before assuming a weird number is a bug in
your data.

## E1. `geepack::geeglm(corstr="unstructured", waves=)` can segfault the R process

**Never** hit directly by this module -- `fit_gee()` scans the missingness
pattern before fitting and refuses (`MS_INVALID_CORSTR`) rather than
calling `geeglm()` at all when the pattern is non-monotone. If you see this
error, it means the guard worked; do not try to route around it by calling
`geeglm()` yourself on the same data with `corstr="unstructured"`.

Root cause (P2 sec 7.3): if any subject's observed set of timepoint
indices is not a prefix of `1..K` (i.e. not simple dropout -- an
intermittent or left-truncated gap), `geepack` 1.3.13 crashes the R process
outright (exit 139 / 0xC0000005) when `waves=` is supplied together with
`corstr="unstructured"`. `corstr="ar1"` with the same pattern does not
crash but silently computes the wrong `alpha` if `waves=` is omitted --
this module always supplies `waves=` for `ar1`/`unstructured` and never
for `exchangeable`/`independence` (identical either way for those two).

## E2. `emmeans()`/`joint_tests()` on a model fit inside a helper function needs `data=` explicitly

Every engine function in `longitudinal_core.R` fits its model inside a
helper (`fit_trial_mmrm()`, `fit_cohort_lmm()`, `fit_gee()`, `fit_survey()`).
Without passing `data = prep$data` explicitly to every downstream
`emmeans::emmeans()`/`joint_tests()`/`emtrends()` call, `emmeans`'s
`recover_data()` tries to re-evaluate the model's own stored `data=`
argument expression in the environment where the model was fit -- which
fails with `"We are unable to reconstruct the data"` whenever that
environment is a function's own call frame rather than the top level. This
is a general R/emmeans interaction, not specific to any one argument name
(verified with a minimal repro: renaming the helper's parameter from
`data` to something else made no difference). `lc_emm_and_tests()` and every
place that calls `emmeans()` on a `gls` sensitivity fit both pass `data=`
for exactly this reason -- do not remove it "to simplify."

A related quirk: `emmeans()` on an `nlme::gls` object defaults to a
Satterthwaite-style df approximation that outright errors
(`"Can't estimate Satterthwaite parameters"`) on a `corSymm`/`varIdent`
structure. The UN-covariance sensitivity fit this module builds after a
random-effects fallback passes `mode = "df.error"` (plain residual df)
specifically to work around this -- acceptable there because it is a
sensitivity comparison, not the run's declared primary df method.

## E3. A binary/count outcome's EMM table must be requested on the RESPONSE scale, separately from the contrasts

`emmeans::emmeans()` on a `binomial`/`poisson`-family model defaults to the
LINK scale (log-odds/log-rate). This module's `lc_emm_and_tests()` builds
ONE reference grid on the link scale (needed so `contrast()` produces a
correct log-OR/log-IRR that gets exponentiated into an OR/IRR downstream),
then calls `summary(emm, type = "response")` SEPARATELY to get the table
of levels on the probability/rate scale. Building a second `emmeans()` call
with `type="response"` and taking contrasts from THAT object instead would
silently give a difference-of-probabilities, not an odds ratio -- a
different, non-collapsible quantity. This bug was caught in this module's
own smoke test: the EMM-vs-observed sanity figure showed a 1.96 SD gap
because the EMM values were still on the log-odds scale while the observed
means were proportions.

## E4. `emmeans::joint_tests()` names the interaction term by the BARE variable name

A model fit with `group * factor(visit)` in its formula produces a
`joint_tests()` row literally named `"group:visit"`, not
`"group:factor(visit)"` -- `emmeans` strips the `factor()`/other
transformation wrapper when labelling the term. `run_longitudinal.R`'s
interaction-P extraction matches term names by splitting on `:` and
checking membership (order- and wrapper-agnostic), not by reconstructing
the exact formula-syntax term string; do not "simplify" that back to a
`sprintf()` equality check -- an earlier version of this code did exactly
that and silently picked the WRONG interaction row (the row for a different
covariate's interaction with time) rather than erroring, because a
fallback path masked the mismatch.

## E5. YAML 1.1's bareword-boolean rule can eat a column literally named "y"/"n"

`--spec spec.yaml`'s `outcome.var: y` (unquoted) parses to the LOGICAL
`TRUE`, not the string `"y"` -- YAML 1.1 treats `y`/`Y`/`yes`/`n`/`N`/`no`/
`on`/`off`/`true`/`false` as booleans unless quoted. This module's
`.lc_read_spec()` (in `run_longitudinal.R`) checks every string-typed field
it reads and raises a clear `MS_YAML_PARSE_ERROR` naming the fix (quote the
value) rather than letting a stray `TRUE` propagate into `--outcome`/
`--subject`/etc. and fail many steps later as a confusing
`MS_MISSING_COLUMNS: TRUE`. Always quote single-letter/word column names in
a hand-written `spec.yaml` (`var: 'y'`, not `var: y`).

## E6. `--spec` is NOT read by `_shared/scripts/spec.R`

`_shared/scripts/spec.R`'s `validate_spec()`/`spec_to_args()` reject this
module's schema outright (an unknown top-level `longitudinal` key,
`outcome.type` restricted to `cox`/`logistic`/`linear`/`poisson`, and an
unknown `outcome.subject` key -- confirmed by feeding the module's own
worked spec through it, `P2-longitudinal-change.md` sec 14.6 open_issue
#2). Per this project's house rule, `_shared` is read-only from this
module and the mismatch is recorded as an open issue for the orchestrator,
not patched locally. `run_longitudinal.R` therefore ships its own
standalone `.lc_read_spec()` (a direct `yaml::read_yaml()` + a small,
explicit key map) rather than depending on the shared reader. A `--spec`
run is consequently validated only by this file's own `--xxx` checks after
translation, the same as a CLI-only run -- it is NOT independently
validated by the shared schema layer. If `_shared/scripts/spec.R` is ever
extended to understand this module (adding `"longitudinal"` to its
known-key whitelist, `outcome.subject`, and an `outcome.type: longitudinal`
value, mirroring the four-location patch `P2-longitudinal-change.md` sec
14.6 open_issue #2 already spells out for `rcs`/`assoc`), switch
`run_longitudinal.R` over to it and delete `.lc_read_spec()`.

## Known gap: GEE small-cluster (<40) correction is coefficient-level only

`clubSandwich::coef_test(fit, vcov="CR2", ...)` returns a small-sample
correction PER MODEL COEFFICIENT (e.g. the raw `group` main effect, a
`group:visit` interaction term), not per `emmeans::contrast()` row (the
group difference AT a specific timepoint). Under treatment coding those are
different quantities, and turning one into the other correctly needs a
linear-combination step this engine version does not implement. So:

- when `--engine gee` and cluster count < 40, this module DOES compute and
  report a coefficient-level CR2 table
  (`tables/*_gee_small_cluster_robust.csv`) for reference, and DOES flag it
  explicitly in `qc/*_warnings.md` (rule `LC-07`);
- it does **NOT** substitute the CR2-corrected SE/df/P into
  `tables/*_differences_by_timepoint.csv` -- that table's numbers for a
  <40-cluster GEE run still come from `geepack`'s own uncorrected sandwich
  estimator, which the source report found anti-conservative by up to 3.6x
  in exactly this situation (P2 sec 3.3/5.2).

This is a deliberate, documented scope limit (an honest gap beats a
number that looks corrected but was not verified to be), not an oversight
-- do not read a <40-cluster GEE run's per-timepoint P values at face
value without checking `qc/*_warnings.md` first.

## Known gap: `--baseline-handling clda` is not automated

See `engine-selection.md` sec D. Requesting it raises `MS_NOT_IMPLEMENTED`
with a pointer to `ancova` rather than silently substituting a different
model.

## Known gap: progressive Model 1/2/3 adjustment tiers are not implemented

Unlike `assoc-workflow`, this module fits ONE adjustment set per run
(`--covars`), not a Model 1/2/3 progression sharing one complete-case set.
`P2-longitudinal-change.md` sec 10 names this as an interface point worth
having; it was deliberately left out of this version to keep the engine's
correctness surface (which is already large: 4 engines x 2 time-types x 3
random-effects fallback states x binary/count/continuous) manageable. If
adding it, follow `assoc-workflow`'s own pattern exactly: one shared
complete-case set built from the FULLEST tier, `check_model_nesting()` for
Model 2 subset-of Model 3, and an assertion that N is identical across
tiers before writing anything.

## G1. `--engine glmm`: "did not converge" (LC-11), separation, and what a clean fit does NOT mean

The subject-specific GLMM route (`lme4::glmer`, `bobyqa`, `nAGQ = 1`) fails differently from the
Gaussian mixed model. Read `qc/<prefix>_convergence.md` (optimizer code, the captured lme4 messages,
random-effect SDs) before the draft.

- **Complete / quasi-complete separation** (a group x visit cell with no events, or a binary outcome
  that is perfectly predicted by group): the group coefficient diverges and glmer reports "unable to
  evaluate scaled gradient" / "Hessian is numerically singular". LC-11 blocks the draft; the ORs,
  CIs and P values in the tables of such a run are not interpretable (an interaction P of exactly
  1.000 and enormous SEs are the signature). Collapse sparse visits, drop covariates, or use a
  penalised model outside this engine (`brglm2`/Bayesian) -- do not `--force` it into a paper.
- **"Model is nearly unidentifiable: very large eigenvalue"**: lme4 asks to rescale variables. The
  engine fits factors only unless `--covars` are numeric; rescale numeric covariates (e.g. per 10
  years) before the run. This warning also trips LC-11 (conservatively).
- **`--nagq > 1` and a random slope** are mutually exclusive in lme4 (adaptive Gauss-Hermite needs a
  single scalar random effect); the engine refuses the combination (`MS_INVALID_PARAMETER`).
- **A singular fit (LC-12) is not a failure**, but a random slope whose variance is at the boundary
  is not estimable: refit with `--random intercept`.
- **Marginal vs conditional**: a clean, converged glmm fit does not make its OR comparable to a GEE OR.
  The conditional OR (random effects held equal) is expected to be further from 1 than the marginal
  OR on the same data; the engine deliberately runs no automatic GEE comparison for glmm (LC-04
  explains why).
- **Overdispersed counts (LC-13)**: a Poisson GLMM with Pearson chi-square / df > 1.5 understates the
  SEs; `--family nbinom2` (glmmTMB) is the supported fix.
