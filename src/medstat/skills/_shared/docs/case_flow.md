# Case flow

`scripts/run_record.R` records a report-only analysis path in
`tables/<prefix>_case_flow.csv` (or `tables/case_flow.csv` when the prefix is
empty). The stable seven columns are
`analysis_id,step,stage,reason,n,n_remaining,n_events`.

Every successful module run must record at least input and analysed rows.
The descriptive-distribution module is the deliberate privacy exception:
its existing release-only flow exposes only previously released denominators,
never input counts or their complements. An entirely withheld run may emit
only the header. This rule must not be weakened to satisfy a layout test.

## Recording counts

Use `ms_flow_input(n, analysis_id)`, `ms_flow_exclude(n_excluded, reason,
analysis_id)`, and `ms_flow_analysed(n, analysis_id, n_events)` for explicit
filtering stages. `ms_flow_filter(data, keep, reason, analysis_id)` returns the
filtered data and records exclusions; missing `keep` values are excluded.
`ms_flow_counts(input, analysed, analysis_id, unit=...)` is a compact observer
when the preparation routine already owns the exclusion logic.

Counts come from the actual supplied/prepared data and fitted denominators.
No helper fits, selects rows, imputes, resamples, consumes random numbers, or
changes a numerical result. A negative/fractional/nonfinite count or analysed
count greater than the supplied input is rejected with `MS_CASE_FLOW_INVALID`;
input is never increased to hide an inconsistency.

`ms_flow_effects(effects, n_input, unit)` records each distinct denominator in
an already computed effect table against the independently counted input
universe supplied by the module. Its combined exclusion reason means
complete-case, eligibility **or analysis membership** exclusions. It is not a
variable-wise missingness table, and subgroup membership is not mislabeled as
missing data. The reason also records the term/level/stratum scopes. Multiple
input-to-analysed paths with the same analysis ID are valid when that analysis
contains study-level, subgroup, or diagnostic-metric denominators.

This observer checks reported-denominator consistency and the input ceiling;
it is not an independent refit or proof that the engine's original N is
correct. Existing detailed preparation-stage flows remain authoritative.

## Observation units

The reason label states the unit. In particular:

- Participant-based modules use unweighted participants, not weighted totals.
- Assoc, ordinal, propensity, diagnostic and longitudinal output can contain
  multiple explicitly recorded subgroup/metric denominators per analysis ID.
- Longitudinal-change records unique subjects and person-time observations
  separately. Target-trial uses original subjects, never clones. Time-dependent
  exposure uses baseline stays, never expanded intervals.
- Recurrent-event and self-controlled models distinguish subjects/cases from
  their actual counting-process risk intervals or case/control rows.
- Meta-analysis records extraction-study counts separately from participant
  totals in supplied study aggregates; network-meta uses unique studies.
- Dose-response-meta preserves the source's reported denominator units. Its
  pre-existing mixed headcount/person-time total is explicitly labeled mixed,
  never presented as a participant count. Extraction-row flow is separate.
- Interrupted time series distinguishes timepoints from summed rate/offset
  denominators. Mendelian randomization counts instruments, not participants.
- Sample-size records one design scenario, not a planned recruitment N as if
  it were observed people. Survey audits record each imputation separately;
  five copies of two people never become ten people.

## Publication check and tests

PUB-U-001 prefers an exact analysis ID, then legacy glob patterns. It compares
available effect-table unweighted N against the explicitly recorded terminal
counts for that ID, and rejects any recorded analysed count above its own
input. It recognizes empty-prefix files. Missing reported N stays unavailable;
it is never converted to zero. A set of same-ID denominators is not a mapping
of every individual term to a unique cohort; the recorded scopes explain that
limitation. No new output columns are imposed on legacy files.

Run `Rscript skills/_shared/tests/test_case_flow_coverage.R` and
`python -m pytest mcp/test_case_flow_contract.py`. For real engine validation,
set `MEDSTAT_SMOKE_OUTPUTS` to the module-to-output-directory JSON map and run
`Rscript skills/_shared/tests/test_output_layout.R`. The declaration check is
not a substitute for those real runs or old numerical-file regression.

### Flow-only checks

A module without a canonical effect table (for example a design audit, Table 1,
class membership, or a sample-size scenario) still has its input-to-analysed
path checked by PUB-U-001. This is a flow-boundary check, not an assertion that
an effect denominator was compared. A release-only descriptive-distribution
flow intentionally withholds input/exclusions; absent a canonical denominator
it remains `not_checked`, rather than claiming knowledge of those hidden counts.

### Survival and modified SCCS subflows

Non-PH landmark, milestone-risk-set and descriptive KM group denominators
have exact analysis-ID paths in addition to the existing whole-input flow.
For modified SCCS, `SCCS::eventdepenobs` extends an observation endpoint that
equals the event time by one day before formatting its model intervals.
The observer applies that same documented representation step on a private
copy for the input-interval count; it does not change the original descriptive
intervals, fit, weights, event counts, or the participant flow. The reported
interval N must still fit inside this independently formatted universe.

The synthetic subflow regression is enabled with `MEDSTAT_FLOW_EDGE_SMOKES`,
a JSON list of `{module, outdir, before_dir}` entries; it checks PUB-U-001
and the byte identity of every pre-existing numerical CSV. It intentionally
does not compare run-clock diagnostics or a new case-flow file to old bytes.
