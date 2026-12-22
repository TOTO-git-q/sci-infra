# TD-01 .. TD-20 -- what each guardrail checks, when it fires, and what to do

Source of record: `research/phase3/P3-time-dependent-exposure.md` section 5. This file is the
operator's copy: the trigger, the severity, the typed error, the exact message, and the action to
take. The engine emits every rule on every run, pass or fail, into `qc/<prefix>_qc.{csv,md}`.

Severity has three levels:

- **STOP** - a typed error. The whole run stops for a data-contract violation (TD-01 .. TD-06,
  TD-14 in its topology form, TD-19, TD-20); a single branch stops for a branch-scoped condition
  (TD-07, TD-12, TD-13, TD-16, TD-17, TD-18) while other independent branches continue.
- **WARN** - the number is released and the caveat is attached to it.
- **INFO** - recorded for the audit trail; no action implied.

Two rules are split across endpoints because they are evaluated per model: `TD-07`/`TD-08` cover the
primary endpoint and `TD-07d`/`TD-08d` the competing one. Three rules are split across bootstrap
branches: `TD-16` (cLOS), `TD-16b` (association PAF), `TD-16c` (causal PAF). Two are split by
branch: `TD-14`/`TD-14b` and `TD-18`/`TD-18b`.

---

## Data contract (TD-01 .. TD-06)

### TD-01 -- unique scalar index-stay identifier -- STOP `MS_INVALID_ID`

Fires on a missing, duplicated or list-column id, or on more than one unresolved stay per patient.
*"A unique scalar index-stay ID is required; {n_bad} records are missing, duplicated, or
unresolved."*

**Do:** deduplicate upstream, or declare `--index-stay-rule first_admission|last_admission` so the
reduction is recorded rather than guessed. The rejected-id counts are written to `qc/`; no
identifying values are.

### TD-02 -- finite, strictly ordered follow-up -- STOP `MS_INVALID_TIME_ORDER`

Fires on a nonfinite time, on `exit <= admission`, or on a constructed interval with
`stop <= start`. *"Follow-up times must be finite and strictly ordered after admission; {n_bad}
stays violate this rule."*

**Do:** fix the source times. A zero-length stay is not analysable; it is not a rounding problem to
be patched with an epsilon.

### TD-03 -- exposure onset inside follow-up -- STOP `MS_EXPOSURE_OUTSIDE_FOLLOWUP`

Fires when an onset precedes admission or follows exit. *"Exposure onset lies outside observed
follow-up for {n_bad} stays; correct the source times or declare a prevalent-exposure rule."*

**Do:** an onset before admission is usually prevalent exposure recorded on the wrong clock - fix
the extract or code it as a baseline indicator. An onset after exit is a data error.

### TD-04 -- day-0 exposure is prevalent -- WARN

Fires when an onset lands at time zero, or on the same calendar day as admission under date-only
precision. *"{n} exposures occur on day 0 and are classified as prevalent; no artificial time offset
was added."*

**Do:** nothing, unless the clinical definition differs. `--day0-policy` accepts `baseline`
(default), `exclude`, or `separate`. Under `baseline` the prevalent stays keep their place in the
cohort and enter both the time-dependent and the naive model on their own `prevalent_exposure`
baseline indicator, so they are never modelled as never exposed; the indicator is a nuisance term
and is not reported. Under `separate` the same indicator is fitted and its coefficient is also
released as a prespecified prevalent stratum row (`td_cs_<endpoint>_prevalent`) in the effect table.
Under `exclude` the prevalent stays leave the analysed cohort and no indicator is fitted. The
resolved right-hand side of every model is written to `provenance/<prefix>_model_hashes.csv`. No
policy ever accepts an epsilon shift, because an epsilon shift invents an ordering the timestamps do
not contain.

### TD-05 -- onset tied with the terminal event -- STOP `MS_EVENT_TIME_TIE`

*"Exposure onset and terminal event share the same timestamp for {n} stays; supply source ordering
or an explicit tie policy."*

**Do:** go back to the source. A same-day EHR date does not establish whether the infection preceded
the death. Only if the source really does establish it, pass `--tie-policy exposure_first` or
`terminal_first` **together with** `--tie-justification "<the source evidence>"`; without the
justification text the run still stops.

### TD-06 -- irreversible single onset -- STOP `MS_UNSUPPORTED_EXPOSURE_PATH`

Fires when the onset field holds more than one value, or when a declared `--exposure-end` column
shows the exposure ending before exit. *"This module requires one irreversible 0-to-1 exposure
onset; recurrent or reversible exposure was detected."*

**Do:** if the exposure genuinely switches off and on, this module is the wrong tool - a reversible
state needs its own path contract and a re-evaluation of Fine-Gray, matching and PAF. If you want
"first onset, thereafter always exposed", reduce to the first qualifying onset upstream and say so
in Methods.

---

## Estimability and model integrity (TD-07 .. TD-11)

### TD-07 / TD-07d -- risk-set overlap -- STOP (branch) `MS_NO_RISKSET_OVERLAP`

Fires when an endpoint has no target event in one of the two exposure risk states, an infinite
coefficient, or no risk-set overlap. *"The {endpoint} model is not estimable because exposed and
unexposed risk sets do not overlap at target events."*

**Do:** the refused endpoint contributes no row to any table; the other endpoint continues if it is
estimable. Widen the horizon, pool the exposure definition, or accept that the comparison is not
identified in this cohort. Do not fix it by moving events between exposure states.

### TD-08 / TD-08d -- sparse events -- WARN `MS_SPARSE_EVENTS`

Fires below 10 target events per fitted coefficient, or with fewer than 5 events in either exposure
state. *"The {endpoint} model has {events_per_df} events per coefficient; estimates may be
unstable."*

**Do:** report the wide interval as computed. Trimming the adjustment set is a defensible response;
hiding the interval is not.

### TD-09 -- naive/time-dependent alignment -- STOP `MS_MODEL_COHORT_MISMATCH`, else INFO

The signature contrast is only meaningful if the two models see identical patients, endpoint,
covariates, missingness set and adjustment status. *"The naive-versus-time-dependent contrast must
use identical patients, endpoint, covariates, and adjustment."*

**Do:** this is a structural guarantee of the engine (one frozen complete-case cohort feeds both),
so a trigger means an engine bug, not a data problem. When aligned, the rule records the matched
patient count as INFO.

### TD-10 -- proportional hazards -- WARN `MS_PH_VIOLATION`

Scaled Schoenfeld test below the declared alpha, globally or for a specific term. *"The
proportional-hazards diagnostic is flagged for {term} (P {formatted_p}); interpret the average HR
with caution."*

**Do:** read the wording carefully. This is about whether the exposure's **coefficient** is constant
over follow-up. It is a different question from whether the exposure's **value** changes over
follow-up, which is the whole point of this module and is never a violation. Full per-term results
are in `qc/<prefix>_ph_diagnostics.csv`. A flagged exposure term usually means the effect is
concentrated in a window after onset; consider reporting a landmark or interval-specific estimate
alongside the average HR.

### TD-11 -- time-dependent Fine-Gray -- STOP or WARN `MS_FINEGRAY_INTERNAL_TD`

*"Time-dependent Fine-Gray is limited to an irreversible exposure and is a subdistribution-hazard
sensitivity without a cumulative-incidence intervention interpretation."*

Refused outright for a non-irreversible path or when the terminal cause is unavailable; otherwise
the caveat is stamped on the output. `finegray()` must carry the covariate forward after the
competing event, which is only coherent for an "ever acquired by time t" history, and simulation
work (Poguntke 2018; Austin 2020) shows internal time-dependent subdistribution coefficients behave
counterintuitively.

**Do:** report it as a subdistribution-hazard association and nothing more. It never replaces the
cause-specific or Aalen-Johansen results, and it may not support a claim about risk or cumulative
incidence.

---

## Design sensitivities (TD-12, TD-13)

### TD-12 -- landmark support -- WARN, or STOP the branch `MS_LANDMARK_UNSUPPORTED`

A landmark is retained only with at least 10 eligible patients, at least 5 per exposure group, and
at least one target event in each group. *"Landmark {time} was omitted because its eligible risk set
does not support the requested comparison."* If none survives, the branch stops.

**Do:** supply clinically motivated landmarks with `--landmarks` instead of the automatic
onset-quartile grid. An automatically chosen primary landmark is always labelled `data-driven`; only
an explicit `--landmark-primary` is labelled `prespecified`.

### TD-13 -- risk-set matching -- STOP (branch) or WARN `MS_MATCHING_NO_OVERLAP`

*"Risk-set matching failed for {n_failed} exposure times or retained imbalance in {n_imbalanced}
covariates."*

Unmatched treated exposure times **refuse** the branch by default: dropping them silently changes
the target population. Post-match `|SMD| > 0.10` is a warning listing the affected fields by label,
not proof of failure by itself.

**Do:** loosen `--match-caliper`, reduce `--match-ratio`, or accept the restricted target population
with `--matching-partial-estimand` - which relabels it as restricted and prints the dropped count.

---

## Multi-state, length of stay and the bootstrap (TD-14 .. TD-16)

### TD-14 / TD-14b -- topology and terminal cause -- STOP `MS_INVALID_MULTISTATE_TOPOLOGY`, or branch `MS_TERMINAL_TYPE_MISSING`

An illegal transition, two terminal events on one stay, or a terminal code not declared in
`--event-labels` stops the run. A **valid exit whose cause is simply not recorded** is different: it
collapses the topology to admission -> complication -> exit, keeps the total-cLOS branch, and
refuses the death model, Fine-Gray, the cLOS components and the mortality PAF.

**Do:** for an undeclared code, extend `--event-labels`. For an unrecorded cause, accept total cLOS
only; do not manufacture a cause-specific split.

### TD-15 -- cLOS horizon tail support -- WARN `MS_LOS_TAIL_UNSUPPORTED`

Fires when the requested horizon exceeds observed support, fewer than 10 patients remain at risk
near it, or administrative censoring dominates the tail. *"The cLOS horizon {time} has sparse or
censored tail support; the estimate is reported with a support warning."*

**Do:** either shorten `--los-horizon` to a clinically meaningful, well-supported time (day 28 is
common) or keep the administrative maximum and report the at-risk counts, which the state-occupation
figure prints below the axis. Shortening the horizon administratively censors every stay still in
hospital at that time and discards any onset after it, in the point estimate and in every bootstrap
replicate, so the cLOS estimate and its interval both change; the state-occupation figure and the
absolute-probability table keep the full observed follow-up.

### TD-16 / TD-16b / TD-16c -- bootstrap stability -- STOP (branch) `MS_BOOTSTRAP_UNSTABLE`

Fires below 80% finite replicates, on a non-ordered interval, or on degenerate resamples. *"Only
{successful}/{requested} bootstrap replicates were valid; no confidence interval was released."*

**Do:** the point estimate is retained and the interval is withheld - that is the honest outcome, not
a failure to work around. Raise `--bootstrap`, or accept that the cohort is too small for a stable
interval. Replicates always resample whole patients; a patient drawn twice keeps two complete,
separately-identified histories.

---

## Attributable fraction (TD-17, TD-18)

### TD-17 -- causal PAF assumptions gate -- STOP (branch) `MS_PAF_CAUSAL_ASSUMPTIONS_MISSING`

*"Causal PAF requires a specified intervention and declarations for consistency, sequential
exchangeability, positivity, censoring, and model adequacy."*

All six fields plus a nonempty `--time-varying-confounders` list are required. The association route
continues unaffected.

**Do:** write the declarations. They are recorded verbatim in provenance and hashed into the causal
result, so the claim is auditable. If you cannot write them honestly, the association PAF is the
correct product and its wording ceiling is the correct wording.

### TD-17b -- declared time-varying confounders have a measured history -- STOP (branch) `MS_PAF_TIME_INVARIANT_CONFOUNDERS`

*"A declared time-varying confounder must have a measured within-patient history: {reason}."*

Fires when a variable named in `--time-varying-confounders` takes only one value per patient across
the update intervals, or when it is a duplicate of a declared baseline covariate. Both cases make the
censor-at-exposure denominator model fit the same information twice, leave the weights
near-degenerate, and produce a "causal" PAF that simply reproduces the association PAF. The
association route continues unaffected.

**Do:** supply the real history with `--tvc-data` (long format: id, a numeric `time` in the declared
unit, one column per confounder), or drop the variable from `--time-varying-confounders` and report
the association estimand, which is what a baseline-only adjustment set can support.

### TD-18 / TD-18b -- PAF identifiability -- STOP (branch) `MS_PAF_ZERO_DENOMINATOR` / `MS_PAF_POSITIVITY_VIOLATION`

*"PAF is not identified at {time}: {reason}."* Reasons: zero observed death risk at that time; a
weight effective sample size below 25% of the eligible patients; extreme or nonfinite weights;
structural nonpositivity in the denominator model.

**Do:** no substituted zero and no clipped value is ever returned. Weight truncation is a sensitivity
choice reported at three settings (untruncated, 1/99, 5/95); it is not a cure for structural
positivity failure. Move the time point inside the supported range, or accept that the fraction is
not identified there.

---

## Release gates (TD-19, TD-20)

### TD-19 -- reader-facing labels -- STOP `MS_MISSING_LABEL`

Two halves. **Coverage**: every exposure, covariate and time-varying-confounder column needs a
nonempty, non-duplicated label. **Leak**: after masking every label value, no raw column name may
survive in any Markdown, drafted sentence or plot-text surface. *"Reader-facing labels are missing
for: {variables}."*

Known limit: a column literally named `onset`, `exit`, `time`, `state` and a handful of other words
this module's own templates use as ordinary English is exempt from the leak half - the scan cannot
tell the column from the word. Coverage still applies. Rename such a column if you want the leak
half to protect it.

### TD-20 -- output verification -- STOP `MS_OUTPUT_INCONSISTENT` / `MS_FIGURE_RENDER_FAILED`

Fires when a rendered cell disagrees with the stored result, a model hash does not match across
artifacts, state-occupation probabilities do not sum to 1, a declared figure did not render to a
nonempty file, or an `Rplots.pdf` appears anywhere. *"Output verification failed for {artifact}:
{reason}."*

**Do:** treat a trigger as an engine defect. Partial publication artifacts are removed; `qc/` and
`provenance/` are retained so the failure can be diagnosed.
