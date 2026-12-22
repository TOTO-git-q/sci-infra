# TT-01 .. TT-32 -- the target-trial QC contract

Source: `research/phase3/P3-target-trial.md` section 7. The registry in
`scripts/tte_qc.R` is the executable copy: `qc_id`, `severity`, `typed_condition`, `trigger`,
`evidence_artifact` and `fixture` all come from there, and the exact public English message comes
from `TT_MESSAGES` in `scripts/tte_core.R`, so the message printed by a thrown condition and the
message written into `qc/qc_results.csv` are the same string by construction.

Every run writes all 32 rows. `status` is one of:

| Status | Meaning |
|---|---|
| `PASS` | the rule was evaluated and not triggered; the message says what was checked and what the observed value was |
| `WARN` | triggered, non-blocking; stays visible in `qc/qc_summary.md`, `results.json` and the report limitations, and changes the positivity sentence in the drafted Results |
| `FAIL` | triggered, blocking; the run refuses a primary estimate |
| `NOT_APPLICABLE` | the rule was never reached, or does not apply to this run (no competing event, no hazard ratio requested, no initiation window) |

An unreached rule is `NOT_APPLICABLE`, never `PASS`. That distinction matters when a run stops
early: the ledger then records one failure and thirty-one honest "not evaluated" rows, rather than
a page of green ticks for checks that never ran.

## What a failure does to the artifacts

Spec sec 7: *"A failure prevents a primary estimate/report finalization but does not delete
diagnostic artifacts already written."* The engine implements that literally. On a typed failure it
withdraws the estimate-bearing artifacts -- `tables/effect_estimates.csv`,
`tables/standardized_risk_curve.csv`, `tables/sensitivity_estimates.csv`,
`tables/bootstrap_summary.csv`, everything under `report/`, `figures/cumulative_risk.*`,
`figures/sensitivity_forest.*`, `results.json`, `manifest.csv` -- and keeps the diagnostics:
`tables/cohort_flow.csv`, `tables/weight_summary.csv`, `tables/probability_summary.csv`,
`tables/balance_by_time.csv`, the three diagnostic figures, `provenance/`, and the QC ledger itself.
A rendered report must never survive next to a ledger saying the run failed.

There is no `--force`. Spec MUST 30 and the numbered rule list are explicit: no flag converts a hard
identification or information failure into a confirmatory estimate.

## The rules

### Protocol gate (TT-01 .. TT-04)

| QC | Typed condition | Fires when | Fireable fixture |
|---|---|---|---|
| TT-01 | `MS_MISSING_PROTOCOL` | `--protocol` absent, or the path is unreadable | omit `--protocol` |
| TT-02 | `MS_INVALID_PROTOCOL` | a `component_id` is missing, duplicated, blank or unknown; a required column is absent; any of specification/mapping/rationale/owner is blank | delete the `outcome` row |
| TT-03 | `MS_NONEXECUTABLE_STRATEGY` | the protocol's `strategies` specification uses a relative word (early, late, usual care, as needed, delayed, prompt, conventional, PRN) with no digit anywhere; or a configured strategy has no rule, an unknown `type`, or a rule outside the declarative operator set | write the strategies row as "Early treatment versus late treatment." |
| TT-04 | `MS_TIME_ZERO_MISMATCH` | the `time_zero=` tokens declared in the `eligibility`, `strategies`, `assignment` and `follow_up` mappings do not all agree | set `time_zero=-1` on eligibility and `time_zero=0` on assignment |

TT-04 is the immortal-time gate. It is deliberately coarse: the module cannot verify that the
analyst's *data* were extracted at the declared time zero, only that the protocol declares one time
zero for all four components. A documented look-back window before time zero is fine; a post-time-
zero variable entering baseline eligibility is not, and that is a data-construction discipline the
protocol row must state.

### Data contract (TT-05 .. TT-08)

| QC | Typed condition | Fires when | Fireable fixture |
|---|---|---|---|
| TT-05 | `MS_MISSING_LABEL` | a required role (`id`, `time_start`, `time_stop`, `eligible`, `treatment`, `outcome_event`) has no configured column, one column is assigned to two roles, or a declared column is absent from the data | delete `outcome_event:` from the configuration |
| TT-06 | `MS_INVALID_TIME_ORDER` | duplicate id/time_start records, overlapping intervals, `time_start >= time_stop`, nonfinite or missing times or identifiers, nonfinite covariates, or undeclared covariate missingness | duplicate one id-day row |
| TT-07 | `MS_INVALID_EVENT_ORDER` | a record follows a subject's first outcome/competing/censoring event, more than one outcome per subject, an outcome tied with a competing event at the same timestamp with no prespecified rule, or an outcome at or before time zero | append a copy of a death row with the next day's interval |
| TT-08 | `MS_INVALID_TREATMENT` | a treatment value is missing or outside the declared binary support | set one `ventilation_flag` to 2 |

Covariate missingness is a hard failure on purpose. Spec sec 4.2 permits `complete_case`,
`missing_indicator` for prespecified categorical uses, or pre-imputed input with provenance -- what
it forbids is the engine performing ad hoc outcome-aware imputation. Refusing and naming the column
is the honest behaviour.

### Routing (TT-09, TT-10)

| QC | Typed condition | Fires when | Fireable fixture |
|---|---|---|---|
| TT-09 | `MS_WRONG_MODULE_BASELINE` | one decision time and no within-subject treatment change, i.e. a baseline-only exposure | keep day 0 only, `route: auto` |
| TT-10 | `MS_TOO_FEW_DECISIONS` | `route: msm` is explicitly requested and fewer than two decision times exist | keep day 0 only, `route: msm` |

The spec names the same fixture ("retain day 0 only") for both rules, so the engine's ordering
ruling (RULING-4 in `tte_core.R`) separates them by the requested route: an explicit `route: msm`
gets TT-10, `route: auto` gets TT-09 and a message naming `skills/propensity-score`. Both stay
independently fireable with a one-line configuration difference.

### Positivity and weights (TT-11 .. TT-16)

| QC | Typed condition | Severity | Fires when | Fireable fixture |
|---|---|---|---|---|
| TT-11 | `MS_POSITIVITY_VIOLATION` | FAIL | only one treatment level is observed in some decision time's fitted risk set | the spec's own section-12 fixture: its treatment pattern is all-1 at day 2 |
| TT-12 | `MS_NEAR_POSITIVITY` | WARN | any realized numerator or denominator probability below 0.01 or above 0.99 | the CCW scenario, where artificial-censoring probabilities are structurally extreme |
| TT-13 | `MS_WEIGHT_FAILURE` | FAIL | a realized denominator probability below 0.001, a separated weight model, or a nonfinite / nonpositive cumulative weight | set `ventilation_flag <- vasopressor` so a covariate predicts treatment exactly |
| TT-14 | `MS_EXTREME_WEIGHTS` | WARN | maximum raw cumulative weight above 20, or more than 5% of weights truncated | the module's own 400-subject MSM fixture reaches a maximum raw weight of about 74 |
| TT-15 | `MS_LOW_EFFECTIVE_SAMPLE` | FAIL | Kish ESS of the TRUNCATED cumulative weights -- the weights the primary model actually fits -- below `max(20, 10% of unique subjects)`. The raw-weight ESS is reported alongside it in the ledger message and in `weight_summary.csv`, never conflated with it | `tt_make_low_ess()`: 24 subjects, 3 decision times, a strong severity-driven propensity; ESS about 13 against a floor of 20 |
| TT-16 | `MS_RESIDUAL_IMBALANCE` | WARN | any post-weighting absolute SMD above 0.10 | `weighting.denominator_exclude: [daily_severity]` -- a declared confounder deliberately kept out of the denominator |

**Separation detection.** A fitted probability that merely rounds to 1 in printed output is not
separation: a well-behaved logistic fit with a continuous predictor reaches 0.9995 routinely. The
test is a non-intercept coefficient above 15 in absolute value (an odds ratio above three million)
or a fitted probability at the double-precision boundary. An earlier, tighter rule
(`p < 1e-8 | p > 1 - 1e-8`) rejected perfectly usable fits on this module's own fixture.

**Why TT-16 needs `denominator_exclude` to be fireable.** Balance is diagnosed with the
current-period unstabilized weight `1 / P(A_t | history at t)` -- see
`references/troubleshooting.md` for why -- and those weights balance, by construction, whatever the
denominator model contains. On a correctly specified model the diagnostic therefore should not
fire. `weighting.denominator_exclude` names declared confounders that stay in the balance table but
are kept out of the denominator, which is exactly the spec's named fixture ("omit a strong
confounder from the denominator formula") and is also a legitimate feature for negative-control
covariates and for reproducing a published model that omitted one.

**What TT-16 is allowed to look at on the cloned routes (changed 2026-08-23).** On the
clone-censor-weight and sequential-trial routes the balance panel is restricted to **baseline
covariates at time zero**. Until 2026-08-23 it compared every declared covariate at every decision
time across the two ASSIGNED arms, and reported "the largest absolute standardized mean difference
after weighting was 5.004" -- a treatment-affected covariate at t = 3, by which time one arm is
all-treated and the other all-untreated by construction. That difference is the assigned design,
not residual confounding, the censoring weights were never built to remove it, and neither
clone-censor-weight exemplar paper reports a post-weighting between-arm SMD at all. Time zero,
before any deviation can have occurred, is the only point at which the two arms are comparable, and
baseline covariates are the only ones not yet affected by assignment. The scope and the comparison
are printed in `balance_by_time.csv:comparison`, in the TT-16 ledger message, in the drafted
Results, and in the Figure 3 legend, so the narrowing is disclosed rather than silent.

### Strategy semantics (TT-17 .. TT-19)

| QC | Typed condition | Fires when | Fireable fixture |
|---|---|---|---|
| TT-17 | `MS_MISSING_GRACE` | a strategy declares `type: initiation_window` without a numeric `grace_value` and a `grace_unit` | remove `grace_value` from the initiation-window strategy |
| TT-18 | `MS_FUTURE_INFORMATION` | a strategy rule references a token that looks like future information (`next_`, `lead(`, `future_`, `_next`, `_lead`, `t+1`, `tomorrow`, `subsequent_`, `post_treatment_`) or names the outcome / censoring / competing-event column | `rule: treat_if next_severity >= 4` |
| TT-19 | `MS_UNDEFINED_COMPETING_EVENT` | a competing event occurs in the data and neither the configuration's `competing_event_action` nor a `competing_event=` protocol token says how it enters the estimand | keep the discharge column, delete `competing_event_action` and the protocol token |

TT-18 is a syntactic guard, not a proof. It cannot know that a column named `severity` was actually
recorded after the treatment decision; that ordering is the data-construction discipline spec sec
4.2 puts on the analyst ("if the source system records a different order, configuration must
shift/lag columns explicitly"). What it can do is refuse the rules whose *names* say they look
forward, which is where this mistake is usually visible.

### Information and inference (TT-20 .. TT-23)

| QC | Typed condition | Severity | Fires when |
|---|---|---|---|
| TT-20 | `MS_INSUFFICIENT_EVENTS` | FAIL / WARN | fewer than 10 outcome events in total, or fewer than 3 in the smaller strategy block, is a FAIL; 10-19 in total is a WARN and the output is exploratory only |
| TT-21 | `MS_TOO_FEW_BOOTSTRAPS` | FAIL | fewer than 500 replicates requested. The *requested* number is checked, not the number executed, so the rule still fires under the private test mode that reduces execution to 20 |
| TT-22 | `MS_BOOTSTRAP_FAILURE` | FAIL | fewer than 95% of replicates completed. Every failure and its reason is written to `qc/bootstrap_failures.csv`, and no interval is computed from the surviving subset |
| TT-23 | `MS_NONPROPORTIONAL_HAZARDS` | WARN | the global `cox.zph` test rejects at 0.05, when a hazard ratio was requested at all; `NOT_APPLICABLE` otherwise |

### Output integrity (TT-24 .. TT-32)

| QC | Typed condition | Fires when | Fireable fixture |
|---|---|---|---|
| TT-24 | `MS_EFFECT_SCHEMA` | the effect table fails the shared `validate_effect_table()`, or estimate / interval / P value are not stored numerically | test hook `effect_schema` coerces `estimate` to formatted text |
| TT-25 | `MS_NUMBER_MISMATCH` | a headline value in the drafted prose or the rendered tables cannot be recomputed from the analysis bundle at the configured precision; also fires if a report template field was not supplied or resolved empty | test hook `number_mismatch` perturbs the rendered risk difference |
| TT-26 | `MS_UNSAFE_LABEL` | (a) a displayed variable -- the treatment, the outcome, or any declared covariate -- has no publication-safe English label, checked before anything is fitted; or (b) a raw source column name appears in the drafted prose, Tables 2-3, a figure legend, a rendered figure axis label, or `balance_by_time.csv:variable_label`. A column mapped to itself counts as unmapped | (a) delete the `publication_labels:` block; (b) test hook `unsafe_label` maps a confounder to its own name and prints it |
| TT-27 | `MS_FIGURE_RENDER` | a declared figure is missing, empty or truncated, or an `Rplots.pdf` leaked into the caller directory or the output tree | test hook `figure_render` truncates a PNG after rendering |
| TT-28 | `MS_OUTPUT_BOUNDARY` | an artifact resolves outside the explicit output directory, or `--outdir` itself contains a parent-directory traversal | test hook `escape` writes `../escape.csv` |
| TT-29 | `MS_INVALID_EVALUE` | an E-value is requested with no eligible positive ratio-scale estimate (for example a run whose only estimand is a risk difference) | `evalue: true` with no hazard ratio requested |
| TT-30 | `MS_MISSING_PACKAGE` | a requested route needs a package this environment does not have and no module-local route is validated | `treatment_type: multinomial` |
| TT-31 | `MS_INVALID_SEED` | `--seed` absent or not an integer | omit `--seed` |
| TT-32 | `MS_CLAIM_CEILING` | the drafted report, table shells or figure legends contain "randomized"/"randomised", "randomization", "the emulated trial", "the trial proved", "proves that", "proven to cause", "no confounding", "eliminates confounding", "removes unmeasured confounding", "establishes causation", or "randomly assigned" | test hook `claim` appends "The randomized trial proved the benefit." |

TT-26's scan deliberately skips Table 1. Table 1 *is* the protocol-to-data mapping; naming the
source columns there is its whole purpose and the auditable record TT-02 and TT-19 depend on. The
scan covers the drafted prose, Tables 2 and 3, every figure legend, the rendered figure axis-label
vectors, and the `variable_label` column of `balance_by_time.csv` -- the surfaces where a raw
column name is a defect rather than the point. The axis-label vector handed to the scan is the same
object handed to the renderer, so the check and the figure cannot diverge.

Two changes on 2026-08-23, both from the acceptance gate. First, the scan no longer exempts a
column that *has* a label: whether a label exists says nothing about whether the raw name was
displayed somewhere else, and TT-26's own public message asserts the stronger property. Second,
part (a) above is new. The old behaviour was to fall back to the raw column name for any variable
without a label, which put `daily_severity (t = 3)` on the Figure 3 y-axis while the ledger said
`TT-26 PASS -- no raw source column name reaches reader-facing output`. Spec MUST 3 makes labels
mandatory; the module now enforces that rather than guessing.

TT-32's pattern list must not flag the phrase "No random assignment", which is the deviation text
the spec's own Table 1 shell prescribes for the assignment row. That is why the list matches
"randomly assigned" and "randomization" but not the bare noun "random assignment". The list is also
negation-aware -- see `references/reporting-templates.md` -- so that the spec's own "was not a
randomized trial" survives while "the randomized trial" does not.

## The private test hooks

Six QC rules describe a defect the engine cannot produce on its own -- a corrupted rendered value,
a truncated figure, a path traversal. Spec sec 12.2 sanctions test hooks for exactly these
("alter rendered table copy in test hook"). They live behind the environment variable
`MEDSTAT_TT_TEST_HOOK` (`effect_schema`, `number_mismatch`, `unsafe_label`, `figure_render`,
`escape`, `claim`, `bootstrap_fail`) and are not reachable from the CLI. `MEDSTAT_TEST_MODE=1`
separately reduces the executed bootstrap to 20 replicates and records
`production_eligible=false`; it too is not reachable from the CLI and cannot produce final
inference.
