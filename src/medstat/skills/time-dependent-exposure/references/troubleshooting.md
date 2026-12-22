# Troubleshooting -- the landmines, with the evidence behind each one

Everything below was either measured on real data during this module's build or is a documented
package behaviour verified in this environment (Windows R 4.6.0; survival 3.8.6, mstate 0.3.3,
etm 1.1.2, boot 1.3.32). Nothing here is a hypothetical.

---

## A. Statistical landmines

### A1. The immortal-time trap, quantified

The spec's 20-patient literal (`tde_immortal_trap()` in `tests/tde_testdata.R`): ten patients
acquire the exposure on day 5, ten never do. Fitting the same endpoint on the same twenty patients:

| Model | Death HR |
|---|---|
| Naive: eventual exposure as a baseline covariate | **0.620** (looks protective) |
| Counting process: exposure changes 0 -> 1 at day 5 | **3.156** (harmful) |

Both digits reproduce exactly under R 4.6.0 / survival 3.8.6 and are the reference behaviour the
smoke test asserts a direction reversal against (it asserts the direction, not the digits). The
naive model credits the exposed group with five days of survival they earned by *not dying before
day 5*. Nothing about the data changed; only the exposure clock did.

### A2. `etm::clos()` components do not sum to the total under censoring

`etm::clos()` attributes stay time only to paths that reach a terminal state inside the observed
horizon. With no censoring the parts add up - on `etm::los.data`, `e.phi = 1.975314` and
`e.phi2 + e.phi3 = 1.998813 + (-0.023499) = 1.975314` to the last digit. With administrative
censoring they do not: on this module's 400-patient synthetic ICU cohort with a day-30 horizon and
seven censored stays, total cLOS was 1.14 days while the discharge and death components were -0.02
and 0.28. That is not a bug and the engine never rescales them to agree; the drafted Results says so
explicitly, with the censored count.

Related: **a negative death component can coexist with a positive total.** On `los.data` the death
component is -0.023 days. Never clip it.

### A3. `etm`'s `$delta.na` has no dimnames

`tp$delta.na` is a `[from, to, time]` array with `dimnames` unset, so `tp$delta.na["0","2",]` errors
with *"no 'dimnames' attribute for array"*. Transitions must be indexed positionally against the
state-name vector passed to `etm()`. For `c("0","1","2","3")` the admission-to-discharge increment is
`[1, 3, ]` and admission-to-death is `[1, 4, ]`. This matters because the association PAF's
standardized no-exposure risk is built from those two increments.

### A4. Prevalent (day-0) exposure silently poisons the multi-state topology

A patient exposed at admission has no `0 -> 1` transition time to emit, so an unfiltered multi-state
builder enters them in state 0 and lets them exit from state 0 - i.e. counts them as *never
exposed*. That is precisely the misclassification the module exists to prevent. `tde_ms_long()`
drops prevalent stays from the incident-exposure multi-state, cLOS and PAF branches (spec sec 1.1),
and TD-04 reports the count.

### A5. Weight effective sample size is a patient-level quantity

Computing the causal PAF's ESS over person-interval rows gave 2157 on a 394-patient eligible cohort,
so the TD-18 positivity gate (`ESS < 25% of eligible N`) could never fire. The ESS is now computed
from each patient's final weight: 393.1 of 394 on the same run. If you extend the weight machinery,
keep that distinction.

### A6. A Cox HR is not an attributable fraction

There is no flag that will substitute a hazard ratio into a baseline-exposure PAF formula. An
internal time-dependent exposure needs time-indexed risks and an explicit competing-event structure
(von Cube 2019, 2023; Ferguson and O'Connell 2024). The association route contrasts the observed
Aalen-Johansen death probability with the death probability of the same fitted history with the
admission-to-exposure transition deleted.

### A7. Baseline propensity matching cannot substitute for risk-set matching

A propensity score estimated at admission for an exposure that happens on day 6 conditions on
information that does not exist yet, and it silently matches a day-6-exposed patient to a control
who was already discharged by day 4. `--matching` accepts only `riskset` or `off`. Controls are
drawn from patients still alive, admitted and unexposed *immediately before each onset*, may later
become exposed, and may re-enter later risk sets - which is why both subject and matched-set
identifiers are kept and inference is clustered on the subject.

### A8. Discharge alive is not noninformative censoring

A discharged patient cannot subsequently die in hospital. Censoring them treats them as if they
could, which inflates in-hospital mortality. The engine always fits the discharge transition
alongside death and always reports Aalen-Johansen state probabilities.

### A9. "Time-dependent covariate" is not "time-varying coefficient"

`survival` uses "time-dependent covariate" for a covariate whose *value* changes over follow-up -
this module's whole subject. TD-10's proportional-hazards diagnostic is about whether the
*coefficient* is constant. A flagged exposure term does not mean the counting-process construction
was wrong; it usually means the effect is concentrated in a window after onset. The QC action text
says this explicitly so the two are never conflated in a Methods paragraph.

---

## B. Engine and package landmines

### B1. `survival::event()` and `survival::tdc()` do not exist

`tmerge`'s `event()`, `tdc()`, `cumevent()` and `cumtdc()` are special functions evaluated inside
`tmerge` and are **not exported** from the survival namespace. Writing `survival::event(...)` fails
with *"'event' is not an exported object from 'namespace:survival'"*. They must be written
unqualified, with `survival` attached - which is why `run_tde.R` calls `library(survival)` rather
than relying on `::` alone.

### B2. `coxph(..., cluster = id)` on `finegray()` output

`survival::finegray()` returns a data frame whose id column keeps its original name, but
`coxph`'s `cluster =` argument resolves in a frame where that name is not visible, producing
*"variable lengths differ (found for '(cluster)')"*. Pass `cluster = fg$id` explicitly. Also: the id
column only survives the expansion if it appears on the right-hand side of the `finegray()` formula.

### B3. Rscript parses a file expression by expression

`Rscript file.R` does not parse the whole file first. A top-level `if (...) x` followed by a line
beginning with `else` is a syntax error at the point it is reached, halfway through a run. Every
top-level conditional in `run_tde.R` is braced for this reason.

### B4. `[[ ]]` on a named character vector errors on a missing key

`event_labels[["2"]]` throws *"subscript out of bounds"* rather than returning `NULL`, so the
`%||%` idiom never gets a chance. This bit twice: once on the collapsed two-state fixture (which
declares no code 2) and once in the TD-19 label scan. Guard with `if (key %in% names(x))`.

### B5. Regex character classes and `{}`

`gsub("([.\\|()\\[\\]{}^$*+?])", ...)` fails with *"Invalid contents of {}"* because the unescaped
`{}` inside the class is read as a repetition operator. Put `]` first so it reads literally and
escape the rest: `gsub("([][(){}.*+?^$|\\\\])", "\\\\\\1", v)`.

### B6. A base-R hash must stay in double precision

An FNV-style accumulator written with `as.integer()` overflows R's 32-bit integer and produces
*"NAs introduced by coercion to integer range"*. `.tde_hash()` keeps its arithmetic in doubles
modulo two primes below 2^31.

### B7. `forestploter` titles get clipped

A title passed to `forest()` is a floating annotation anchored outside the gtable's layout budget,
so a larger canvas does not rescue it; the glyph tops are cut at the canvas edge. This module does
not pass `title=` at all. Figure 1's caption lives in `draft/<prefix>_figure_legends.md`, which is
where a journal wants it.

### B8. A >50-fold automatic x-axis is a real defect, not a warning to ignore

A death HR near 5 and a discharge HR near 0.13 on one forest axis span more than 50-fold, and
`forest.R` prints `MS_NOTE` about it. Leaving the axis automatic squashes both rows into slivers.
The engine sets `xlim` explicitly, always including the null, and declares the truncation in the
figure footnote when a limit had to be clamped.

### B9. Zero-length arrows

`graphics::arrows()` drops a zero-length whisker with *"zero-length arrow is of indeterminate
angle"* and leaves the point unmarked. The PAF figure filters to intervals with nonzero length
before drawing.

---

## C. Why a branch refused

| Symptom | Cause | Fix |
|---|---|---|
| `MS_PACKAGE_MISSING: etm` | the suite's Linux container does not have `etm` installed | run natively, or install `etm` in the container; this is a recorded open issue and the engine refuses cleanly rather than degrading the estimand |
| `MS_EVENT_TIME_TIE` on a date-only extract | admission and onset share a calendar date, so the ordering is unknown | get timestamps; if the source genuinely establishes ordering, `--tie-policy` plus `--tie-justification` |
| `MS_NO_RISKSET_OVERLAP` for death but the run continued | no death occurred in one exposure state; the discharge endpoint was still estimable | expected behaviour - independent branches continue; see TD-07 |
| `MS_LANDMARK_UNSUPPORTED` | every candidate landmark had fewer than 10 eligible, fewer than 5 per group, or no event in a group | supply clinical landmarks with `--landmarks`, or accept that the cohort cannot support one |
| `MS_MATCHING_NO_OVERLAP` with `n_failed > 0` | some treated onsets had no eligible control inside the caliper | loosen `--match-caliper`, lower `--match-ratio`, or opt into `--matching-partial-estimand` |
| `MS_BOOTSTRAP_UNSTABLE` | fewer than 80% of replicates produced a finite estimate | raise `--bootstrap`, or accept a point estimate with no interval - the honest outcome |
| `MS_PAF_CAUSAL_ASSUMPTIONS_MISSING` while the association PAF ran | the six declarations or `--time-varying-confounders` were absent | write the declarations, or use the association estimand and its wording |
| `MS_TERMINAL_TYPE_MISSING` | `--event-labels` declared no code 2 | expected: total cLOS only; extend the labels if the cause really is recorded |
| `MS_MISSING_LABEL` naming a variable you did label | the label is present but a *different* protected column has none, or a raw name survived in prose | read the message - it lists `missing:` and `raw name survived in ...` separately |

---

## D. Things the module deliberately will not do

- Install `AF`, `graphPAF` or `rsmatch` to fill a gap. Their absence is a provenance note; swapping
  in a package with a different estimand would silently change what the number means.
- Emit `row_role = "estimand"`. `ROW_ROLE_VOCAB` in `_shared/scripts/effect_table.R` is a closed
  vocabulary that rejects it as a hard error and `_shared` is read-only here; the estimand travels
  in `contrast` and `notes` instead.
- Export row-level `td_long`. Interval-level data is re-identifiable; a de-identified debug export
  would need separate approval.
- Round a number in prose and then read it back into a table or a figure. Every rendered value comes
  from `provenance/<prefix>_results.json`, and TD-20 recomputes a sample of them before release.
