# Troubleshooting

Two kinds of entries: the five landmines `research/phase2/P1-competing-risks.md` found by testing
the R packages directly (sec 5.3/5.4/5.5/7.2/7.3), and additional defects this module's own build
found while turning that report into a running engine (not in P1, verified independently, kept here
because a future maintainer will hit the same wall). Every number below was produced by actually
running the code, not estimated.

## The five landmines from P1-competing-risks.md

### A. `prodlim::Hist()`'s default `cens.code="0"` breaks on a non-"0" censoring label

**Symptom**: `riskRegression::FGR()`/`CSC()` fit without error but give coefficients that are wrong
by several percent, with no warning. **Cause**: `Hist()`'s censoring level defaults to the literal
string `"0"`; the `survival::compete` vignette's own recommended recode names the censored level
`"censor"`, which `Hist()` then treats as a THIRD event type. **Fixed here**: `cr_status()` builds
`status_fac <- factor(status_num)`, which gets bare numeric-string levels `"0"`,`"1"`,...,`"k"` --
the censoring level's literal label is always `"0"`, so `Hist()`'s default is correct even with no
`cens.code=` passed. Every `Hist()` call in this module still passes `cens.code = "0"` explicitly
anyway (defense in depth). `tests/run_smoke_test.R` sec 5 asserts `levels(cr$status_fac)` never
becomes anything other than the bare code strings.

### B. `library(tidycmprsk)` masks `cmprsk::crr()`/`cmprsk::cuminc()`

**Symptom**: a bare `crr(...)` call after `library(tidycmprsk)` errors with `argument "x" is
missing, with no default` -- a message with no connection to the real cause (the wrong function
got called). **Fixed here**: every call in this module's scripts is fully qualified
(`tidycmprsk::crr()`, `tidycmprsk::cuminc()`); `cmprsk::crr()`/`cmprsk::cuminc()` are never called
directly by this module's engine (only used as a cross-engine numeric reference in
`tests/run_smoke_test.R`, also fully qualified there).

### C. Three engines, three different CIF confidence-interval transforms

`tidycmprsk::cuminc()`'s `tidy(times=)` defaults to a log-log transform; `survival::survfit()`'s
multi-state summary defaults to a plain `conf.type="log"`; a naive Wald interval can go negative at
low incidence. **Fixed here**: `cif_estimate()` always goes through `tidycmprsk::cuminc()`, so every
CIF CI in this module's output uses the same log-log transform; `tests/run_smoke_test.R` sec 5
cross-checks one CIF's reported CI against a hand-computed log-log interval to 4 decimal places.

### D. RCS knots computed on `finegray()`-expanded data are silently wrong

**Symptom**: the same nonlinear spline term's coefficient changes by up to ~24% (and P-nonlinearity
moves by a comparable amount) depending only on whether the knots were computed before or after
`finegray()`'s risk-set expansion, with no error or warning either way. **Cause**: expansion
duplicates rows non-uniformly (participants who survive longer or experience a competing event are
duplicated far more than early primary-event cases), so a naive `rcspline.eval()`/`rms::rcs()` call
on the expanded data effectively re-weights the exposure distribution before placing knots.
**Fixed here**: `run_cmprsk.R`'s `--rcs` path calls `rcs_basis()` exactly once, on the pre-expansion
complete-case data, and `cbind()`s the resulting columns in before any `finegray()` call -- there is
no code path in this module that could compute knots on expanded data.
`tests/run_smoke_test.R` sec 5 demonstrates the landmine's actual magnitude on `mgus2` (knots shift
by up to 0.5 on the `hgb` variable) specifically so a reader of the test output can see it is real,
not hypothetical.

### E. `riskRegression::FGR()`'s formula parser breaks on an inline spline call

**Symptom**: `FGR(Hist(...) ~ rcs(x, 4) + age + sex, ...)` fails with `unexpected end of input`,
a parser error pointing at a garbled reconstruction of the formula, unrelated to the real cause
(the parser splits on the comma inside `rcs(x, 4)`'s argument list). **Fixed here**: this module
never writes a bare-function-call term in any formula passed to `FGR()`/`CSC()` -- RCS bases are
always pre-built plain numeric columns (landmine D's fix already forces this), so the formulas this
module constructs never contain a parenthesised, comma-bearing call term.

## Additional defects found while building this module (not in P1-competing-risks.md)

### F. `riskRegression::CSC()` + `ate()` needs a BARE `Hist()`, not `prodlim::Hist()`

**Symptom**: `CSC(prodlim::Hist(time, status, cens.code="0") ~ ..., data=d, cause=1)` fits without
error, but the later `ate(csc_obj, ...)` call fails with `"The left side of the formula must contain
Hist() or Surv()"`. **Cause**: `ate()`'s internal `SurvResponseVar()` re-parses the fitted model's
stored formula by matching the literal text `"Hist("`/`"Surv("` at the start of the deparsed LHS; a
`"prodlim::"` namespace prefix does not match. **Fixed here**: `library(prodlim)` is loaded at
startup and every `CSC()`/`FGR()` call in `cr_core.R` uses a bare `Hist(...)` in the formula text.

### G. `riskRegression::ate()` refuses ANY Cox model fit with case weights

**Symptom**: `CSC(..., fitter_arguments = list("Cause 1" = list(weights = w), ...))` fits without
error, but `ate()` on the result fails during "Prepare influence function" with `"predictCox does
not know how to handle Cox models fitted with weights"`. This closes off a workaround that looked
promising for `research/phase2/P1-competing-risks.md`'s open_issue #4 (a survey-bootstrap over
`fitter_arguments`-supplied replicate weights): the rejection is unconditional, regardless of how
the weights arrive at the Cox fit. **Consequence, documented rather than worked around**: the
golden `CSC()+ate()` route for adjusted, CI-bearing standardised absolute risk is available ONLY for
an unweighted analysis. Under a complex survey design, `absolute_risk_ate()` falls back to a crude
(unadjusted) weighted Aalen-Johansen point estimate per treatment group, with `has_ci=FALSE` and
every CI field explicitly `NA` (rendered as "not estimable" in the draft, never a fabricated
number) -- the same "practical default, point estimate only, no fabricated CI" pattern
`P1-competing-risks.md` sec 6.4 already uses for the weighted CIF-curve problem.

### H. A `formula` built via a helper function inherits the HELPER's environment, not the caller's

**Symptom**: `coxph(form, data=fg, weights=fg$fgwt, ...)` fails with `object 'fg' not found`, even
though `fg` is a perfectly ordinary local variable in the calling function. **Cause**:
`stats::as.formula(text)` defaults to `env = parent.frame()` relative to `as.formula`'s OWN call
site; if a shared `.cr_formula(lhs, rhs)` helper builds every formula via `as.formula(sprintf(...))`
with no explicit `env=`, the resulting formula's environment is the HELPER's frame, not the frame of
whichever function called the helper -- and that frame has none of the caller's local variables
(`fg`, weight vectors, ...) bound in it. `coxph()`/`svycoxph()`'s non-standard evaluation of
`weights=`/`data=` needs the formula's environment to resolve to the actual fitting function's
frame. **Fixed here**: `cr_core.R`'s `.cr_formula(lhs, rhs_terms, env = parent.frame())` takes an
explicit `env` argument defaulting to `parent.frame()` -- evaluated at `.cr_formula()`'s own call
site, this correctly resolves to whichever function called it.

### I. `coxph(weights = fg$fgwt, ...)` fails even with the environment fixed

**Symptom**: even with (H) fixed, passing `weights = fg$fgwt` directly (a `$`-access expression, not
a bare symbol) still fails the same way. **Fixed here**: assign to a plain local variable first
(`w <- fg$fgwt; coxph(form, data=fg, weights=w, ...)`) -- the well-known general workaround for this
class of R non-standard-evaluation gotcha in `coxph()`/`glm()`-family functions.

### J. `finegray()`+`coxph(weights=, robust=TRUE)` needs an explicit `id=`

**Symptom**: `coxph(Surv(fgstart,fgstop,fgstatus) ~ ..., data=fg, weights=w, robust=TRUE)` (no
`id=`) errors `"one of cluster or id is needed"`. **Cause**: each original subject occupies multiple
rows in `finegray()`'s expanded data; the robust sandwich variance needs to know which rows belong
to the same subject. **Fixed here**: a synthetic `.cr_id <- seq_len(nrow(data))` column is added
before calling `finegray(..., id = .cr_id)`, and the same column is passed as `coxph(..., id =
.cr_id, ...)`. The weighted `finegray()+svycoxph()` route does NOT need this -- the survey design's
PSU clustering already absorbs same-subject correlation (verified: `degf()` is identical before and
after expansion, matching `P1-competing-risks.md` sec 6.3's own finding).

### K. "hi"/"lo" absolute-risk labelling by alphabetical level-name sort is a real mislabelling bug

**Symptom**: a `--treatment` column with literal string values `"high"`/`"low"` sorts as
`c("high","low")` (`"h" < "l"`); code that assumed `sort(levels)[2]` is "the elevated-risk group"
silently attaches that label to whichever level happens to sort second -- which is `"low"` here,
the OPPOSITE of the intended meaning. This produced a real, confusing draft sentence during this
module's own build ("...was 9.2% in low versus 9.9% in high...", both numbers individually correct
but the near-null-looking pair masked what was actually a large, clinically meaningful difference
once traced back). **Fixed here**: `run_cmprsk.R` assigns "hi"/"lo" by comparing the two groups'
ACTUAL fitted risk at the reporting horizon, never by sorting the level name strings.

### L. Adjusting for both a continuous exposure and its own discretisation collapses the contrast

**Symptom**: with `--exposure mspike --treatment hi` where `hi` is a median split of `mspike`,
including raw `mspike` in the SAME standardisation model as `hi` is severely collinear -- the
model attributes nearly all of the between-group variance to the continuous term, and the adjusted
"high" vs "low" absolute-risk contrast collapses toward null (13.4% vs 5.7% crude became 9.9% vs
9.2% "adjusted" on this module's own worked example, despite a csHR/sdHR near 2.5 for the same
contrast). This is a study-design footgun any competing-risks (or ordinary regression) analysis can
hit, not specific to this engine, but the default behaviour matters: **fixed here** by having
`--absrisk-adjust` default to the adjustment set the user typed with `--covariates`, BEFORE
`--exposure` is auto-added back in for the hazard-ratio models -- i.e. the absolute-risk contrast's
default adjustment set excludes the continuous exposure unless `--absrisk-adjust` explicitly asks
for it. If `--treatment` is genuinely unrelated to `--exposure` (e.g. sex, not a split of the
exposure itself), pass `--absrisk-adjust` explicitly to include exposure as a real confounder.

### M. Cause-of-death granularity check needs a SET comparison, not a COUNT comparison

**Symptom**: a synthetic test where one pooled cycle remaps code `2` to code `9` (same NUMBER of
distinct codes, different SET) was not flagged by an earlier version of `ucod_granularity_check()`
that only compared `length(codes)` across cycles. **Fixed here**: the check now flags any cycle
missing at least one code seen in another pooled cycle, which catches both a genuine count
reduction (the real NHANES 2015-2018 scenario) and a same-count code remapping.

## Defects found by this module's first acceptance round (2026-08-14 rebuild)

These entries came out of an adversarial acceptance review (see
`acceptance/reports/competing-risks-acceptance.md` and this module's own
`tests/audit-findings.md`/`tests/audit-resolution.md`) rather than package-level testing; every one
is a bug in this module's own glue code, not in `survival`/`cmprsk`/`riskRegression`/`survey`.

### N. A user covariate literally named `fgwt` (or `fgstart`/`fgstop`/`fgstatus`) silently corrupts the Fine-Gray fit

**Symptom**: `--covariates age,sex,fgwt` runs cleanly, produces no warning, and moves every
Fine-Gray (sdHR) coefficient by several percent while leaving every cause-specific (csHR)
coefficient bit-identical. **Cause**: `survival::finegray()`'s default `prefix="fg"` writes its own
weight/start/stop/status columns as `fgwt`/`fgstart`/`fgstop`/`fgstatus`; a user covariate sharing
one of those names gets silently overwritten by `finegray()`'s own column of the same name before
`coxph()`/`svycoxph()` ever sees it. **Fixed here**: every `finegray()` call in `cr_core.R` passes a
private `prefix = ".cr_fg_"` (`.CR_FG_PREFIX`), so a user's own `fgwt` column is never touched;
`.cr_check_finegray_collision()` additionally raises `MS_INVALID_PARAMETER` in the
(now essentially unreachable) case where a modelled covariate collides with THIS prefix's own
output columns.

### O. A declared complex survey design must reach the CIF, not just the hazard models

**Symptom**: `tables/*_cif_timepoints.csv`, `*_gray_tests.csv`, and `*_cif_risk_table.csv` were
byte-identical whether or not `--weights/--svy-strata/--svy-psu` were given, while the drafted
Methods claimed every estimate was weighted -- a self-contradictory run (the same quantity had two
different reported values: a weighted number in the draft's prose, an unweighted number in Table 2).
**Fixed here** (P1 sec 6.4's own "practical default" ruling): `cif_estimate()` dispatches on
`weights`; when given, the CIF POINT ESTIMATE is computed via `survfit(..., weights=)` per group
(matches the number `absolute_risk_ate()`'s own weighted-crude fallback already reported), and the
CI/Gray's test are left honestly `NA`/absent with a caption explaining why (no design-based variance
estimator for the weighted Aalen-Johansen estimator is implemented in `survey`). `cif_risk_table()`
(the "number still event-free" row under the curve) stays deliberately UNWEIGHTED even when the
curve above it is weighted -- that matches how every NHANES-style weighted KM/CIF figure in this
module's own exemplar set shows a raw participant count, not a non-integer pseudo-population size.

### P. `--rcs` must never report a spline basis column's coefficient as "the" exposure's hazard ratio

**Symptom**: `exposure_terms <- rcs_info$basis_cols[1]` fed the LINEAR spline basis column (i.e. the
exposure itself, `rcs_1`) through the same `cr_hr_rows()` path used for an ordinary continuous term,
producing a Table 1 row named `rcs_1` and a drafted sentence claiming a specific direction/magnitude
("...a 15% lower rate...") for what is actually just one of 3+ jointly-fitted spline coefficients --
the other basis columns were silently dropped with no joint test recovering them, and no P for
non-linearity was computed anywhere in the module (P1 MUST-12 unimplemented). **Fixed here**:
`cr_rcs_wald()`/`cr_rcs_wald_rows()` replace the single-coefficient row with two joint Wald tests
(Overall: H0 all basis coefficients are 0; Non-linearity: H0 every basis coefficient except the
linear one is 0), computed identically for both the cause-specific AND Fine-Gray fits (a plain Wald
chi-square from `vcov(fit)`, or an F test on chisq/df against the model's own design df when
weighted -- the same construction `survey::regTermTest(method="Wald")` uses internally, done
directly here so it also works on a `tidycmprsk::crr()` fit, which `regTermTest()` does not accept).
`cr_report.R`'s `rcs_paragraph()` reports both P values, labelled by family, and makes NO magnitude/
direction claim (there is no single HR for a spline term to attach one to).

### Q. The competing-event triage percentage's denominator was the wrong population

**Symptom**: `cr_triage()` computed `100 * n_compete / n_total` (share of the whole COHORT,
including censored participants) but every piece of prose (`SKILL.md`, the CR-06 message, P1 sec
1.1's own table header) describes it as "share of all OUTCOMES" (`n_compete / (n_event +
n_compete)`, censored participants excluded). The two denominators can put the SAME configuration in
different tiers: N=10000, 100 primary events, 400 competing events is 4.0% ("info") under n/N but
80% ("high") under the correct denominator -- the exact high-risk configuration Austin's >10%
threshold exists to catch. **Fixed here**: `cr_triage()` now divides by `n_outcomes = n_event +
n_compete`; `n_total` is still returned/reported for context but never used as the percentage's
denominator.

### R. The CIF figure's risk-table numbers were drawn on the WRONG group's row

**Symptom**: with 2 groups, `figures/*_cif_curves.png`'s risk table showed each group's numbers on
the OTHER group's row (a complete swap); with 3+ groups only the middle row happened to land right,
which is more dangerous because it looks correct. **Cause**: the axis labels used an ASCENDING row
index (`seq_along(grps)`) and the plotted numbers used a DESCENDING row index
(`length(grps) - i + 1`) -- two different orderings for what should have been the same row.
**Fixed here**: `cif_risk_table_plot_rows()` is the single function that decides a group's row for
BOTH the axis label and the plotted numbers, so the two can never point at different groups again;
`tests/run_smoke_test.R` asserts the recovered row mapping matches `tables/*_cif_risk_table.csv`.

### S. `riskRegression::ate()`'s A/B contrast direction follows FACTOR LEVEL order, not alphabetical sort

**Symptom**: with a `--treatment` column supplied as a `.rds` factor whose levels are NOT
alphabetical (`factor(hi, levels = c("low","high"))`, a legitimate `--data .rds` input), the drafted
absolute-risk-difference sentence's point estimate fell OUTSIDE its own 95% CI (e.g. "+7.6 points
(95% CI -11.0 to -4.2)"). **Cause**: `run_cmprsk.R` derived which group was "A" and which was "B" by
re-`sort()`-ing the level NAME STRINGS (always alphabetical), but `riskRegression::ate()`'s own
`diffRisk$A`/`diffRisk$B` follow the TREATMENT COLUMN'S OWN factor-level order -- these coincide for
a plain character column (R coerces it to an alphabetically-levelled factor) but diverge for an
explicit non-alphabetical factor, silently flipping the sign convention used to build the CI.
**Fixed here**: `run_cmprsk.R` reads `A`/`B` directly off `ate()`'s own `diffRisk` output (same
convention `cr_riskdiff_rows()` already used for the table, which is why the table was always
correct and only this draft-facing branch was wrong) instead of re-deriving it.

### T. No label mechanism at all -- raw column names and machine analysis ids in every reader-facing artefact

**Fixed here**: `--labels 'a=Label a;b=Label b'` / `--labels-file PATH` (same convention as
`assoc-workflow`/`baseline-table`'s own `--labels`), applied via `apply_var_labels()` to the
exposure name, the "Models were adjusted for" list, Table 1/2's Term/Group columns, and the CIF
figure's legend/risk-table row labels. Machine analysis ids (`cause_specific_event1`, ...) are
relabelled to human strings (`"Cause-specific: PCM"`, ...) ONLY in Table 3's `.md` display copy
(`_shared/scripts/render_md.R` hard-wires `Model = et$analysis_id` with no label hook, and
`_shared/` is read-only for this module) -- every `.csv` keeps the original machine id for reuse.
Unmapped names fall back to themselves; this never blocks a run.

### U. CR-02's draft-text scan could only ever see this engine's own fixed-template text

**Symptom**: `SKILL.md` describes CR-02 as scanning for risk-ratio misreadings and unqualified csHR
claims, which reads as covering a user's own manuscript prose -- but the CLI had no way to feed user
text in, so those two conditions were permanently unreachable (the engine's own templates never
contain a banned phrase by construction). **Fixed here**: `--scan-draft PATH` feeds a user-written
fragment through the same CR-02 scan alongside the engine's own generated text.

## Defects found by the 2026-09-02 blind-user audit

### O. A follow-up column literally named `time` crashed the Fine-Gray path

**Symptom**: `--time time` (with the follow-up column named `time` in the CSV) died at step
`[4/10] fitting cause-specific + Fine-Gray models for every event type` with

```
Error in get(time) : invalid first argument
Calls: fit_finegray_unweighted ... model.frame.default -> eval -> eval -> <Anonymous> -> get
```

an untyped error (no `MS_*` code) naming an internal function the user cannot read. `time` is the
single most natural name for a follow-up column, and nothing in these reference files mentioned it.
**Cause**: every survival formula in `cr_core.R` used to name the follow-up column indirectly, as
`Surv(get(time), ...)`. Inside `model.frame()` the symbol `time` is looked up in the DATA before the
function's own arguments, so `get()` received the numeric column instead of the column's name.
**Fixed here** (`.cr_sym()` in `cr_core.R`): the column name is interpolated into the formula text,
so the formula reads `Surv(time, ...)` and resolves against the data like any other column
reference. `time`, `status`, `event`, `start` and `stop` are all supported column names and need no
renaming; the byte-level legacy regression in `tests/run_smoke_test.R` sec 8.3 confirms the fix
changes nothing on any other data.

### P. Column names this engine really cannot accept -> `MS_RESERVED_COLUMN`

The engine writes its own working columns into the analytic frame while it runs. A user column of
the same name would be overwritten with no warning, so `run_cmprsk.R` refuses the run up front with
`MS_RESERVED_COLUMN` and lists the offending names. The reserved list is `.cr_status_num`,
`.cr_status_fac`, `.cr_id`, `.cr_w`, `.cr_ev_tmp`, `.fgsvyw`, `.cr_fg_start`, `.cr_fg_stop`,
`.cr_fg_status`, `.cr_fg_wt` -- all dot-prefixed, none of them a name anyone would choose by
accident. Rename the column and re-run.

### V. The survey design was rebuilt on complete-case rows (WP-F1.1)

**Symptom**: under a declared survey design the cause-specific and Fine-Gray fits called
`survey::svydesign()` again on `des_cc$variables` (the complete-case rows only). That is the
filter-then-`svydesign()` pattern `_shared/docs/survey_design.md` forbids: a stratum whose PSU was
emptied by missing covariates is left with one PSU, so survey's default `survey.lonely.psu = "fail"`
stopped the run, and under any other setting the SE differed from the domain's. **Fixed here**:
`fit_cause_specific(design = des_cc)` fits `svycoxph()` on the domain of the full design;
`fit_finegray_weighted()` runs `survival::finegray()` on the FULL rows (a row with no observed
follow-up time or status cannot be expanded and is carried as a one-line placeholder outside the
domain so its PSU stays on the books), builds the Fine-Gray design once with `build_design()` on
weight = sampling weight x `fgwt`, and `safe_domain()`s it to the complete-case rows. Both fits set
`survey.lonely.psu` from `attr(design, "ms_lonely_psu_default")` (`adjust`) and restore the option.

*Why the product weight is the right Fine-Gray weight.* `fgwt` is the time-varying IPCW weight
G(t)/G(T_i) that keeps a subject who failed from a competing cause in the subdistribution risk set
after that failure (Fine & Gray, JASA 1999; Geskus, Biometrics 2011); the sampling weight is the
design weight. Each expanded row therefore stands for (sampling weight x `fgwt`) units of the target
population, and `svycoxph()` with the original strata/PSU gives the design-based (linearised)
variance (Austin & Fine, Stat Med 2017, for the reporting convention). Two rulings recorded here:
(1) the censoring distribution inside `finegray()` is estimated on every row with an observed time
and status, not only the complete-case rows (identical when no model variable is missing); (2) it
is the UNWEIGHTED Kaplan-Meier of the censoring times (`finegray(weights=)` is not used) - unchanged
from before and a standing limitation for informative-sampling designs.

### W. Interval level printed vs computed (WP-F1.2)

**Symptom**: `--alpha 0.1` moved the hazard-ratio intervals to 90% while Table 1's header, the
drafted sentences and the CIF table footnote still said "95% CI", and the CIF and standardised
absolute-risk intervals (computed inside `tidycmprsk::cuminc()` / `riskRegression::ate()`) stayed at
95%. **Fixed here**: `cr_ci_label(alpha)` builds every printed level (`95%`, `90%`, `97.5%`); the
CIF is estimated with `conf.level = 1 - alpha`, the `ate()` intervals are re-derived at `1 - alpha`
with `confint()` when alpha differs from 0.05 (the 0.05 path is untouched), and effect-table rows
record `ci_level`. Point estimates never move with `--alpha`. The multistate runner has no `--alpha`
and prints 95% throughout.

### X. Multistate: reference profile and the F-3 difference band (WP-F1.3/F1.4)

The flexsurv covariate route predicts at one reference profile. The numeric means used to be taken
over the long-format rows, so a subject with several transition rows counted several times; they are
now taken over subjects (the first row of each id). Categorical covariates sit at their first level,
as before, so a fixture with only categorical covariates is numerically unchanged. The F-3 contrast
figure's shaded band is a normal approximation built from the two groups' standard errors
(`.ms_occ_from_matrix()` back-derives each as (hi - lo) / (2 x qnorm(0.975)) from the engine's own
95% simulation interval); the figure legend now says so. No table number is affected.

## Expected harmless console output (not an error)

Third-party packages this module depends on print their own console chatter, interleaved with
this module's own numbered progress lines. None of the following means the run failed or a
number is wrong - they are listed here because, to a first-time reader, they read exactly like an
error:

- `riskRegression`'s own progress block, e.g.:
  ```
  Estimation procedure
  Estimator: G-formula
  Processing
  Prepare influence function: outcome done ...
  ```
  printed by `ate()`/`CSC()` while computing standardised absolute risk. Harmless; it is
  `riskRegression` narrating its own internal steps, not this module.
- `Warning: Variables named status in data will be ignored.` - printed once per model fit that
  sees a `status` column in the working data.frame (`survival`/`riskRegression` reserve that name
  internally, independent of whatever role your own `status` column plays). Expect to see it
  repeated several times in one run, once per internal call that touches the data. It does not
  mean your event-status column was dropped from the analysis - check `tables/`/`qc/` output, not
  this warning, to confirm what was actually fit.

If a warning's text does not match one of the two patterns above, treat it as worth investigating,
not as expected noise.

### I. `CSC()` and an unused raw `status` / `time` / `entry` column (fixed with WP-I0)

**Symptom**: the adjusted absolute-risk step failed with `MS_MODEL_DID_NOT_CONVERGE ... object '<treatment>' not found` although the model was fine. **Cause**: `riskRegression::CSC()` removes response-like columns named `status`, `time` or `entry` from the data it is given and, when a column with one of those names is still present, its collision branch removes the FIRST data column by negative logical indexing - the treatment, when it happens to be column 1. **Fixed here**: `absolute_risk_ate()` hands CSC exactly the declared model columns (time, treatment, adjustment set, plus the derived status factor), checks that they are complete (the declared joint complete-case population), refuses predictor names that collide with CSC's internal names (`MS_INVALID_PARAMETER`) and converts a 0/1 numeric treatment to a two-level factor (same Cox design span) because `ate()` needs a categorical treatment. The formula, the participants and the CSC + ate() estimator are unchanged; the smoke test section 10 reproduces the failure with an unused `status` column and the treatment in column 1.
