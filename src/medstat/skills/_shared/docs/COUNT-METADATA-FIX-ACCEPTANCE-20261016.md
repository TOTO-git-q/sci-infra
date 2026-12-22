# Supplement: participant and pair-count metadata repairs

Date: 2026-10-16. Local branch: `dot/metadata-count-fixes-20261016`.
Scope: the two count defects documented in BUILD-ACCEPTANCE-20261016.
No new estimator, M09 gate, executor change, GitHub upload or deployment.
This supplement is separate from the original byte-frozen build. It deliberately
changes count metadata and the explanatory text/flows derived from those counts;
it does not claim those entire files remain byte-identical.

## Follow-up: HCE component declaration repaired (04:24 UTC)

With the owner-authorized continuation, the formatted component CSV now has
an explicit `formatted_effects` role before the broad canonical-effects glob.
The actual canonical effect table still requires `effect_table.v1`; no
validator was changed. The complete count regression plus the 34-module
contract-schema test passes: **20 tests and 34 subtests**, no failures.
All previous failed-run evidence below remains historical. Only declaration,
tests and this receipt changed in this follow-up; R source and scientific
output bytes are unchanged. Container/production-runtime certification remains
separate. The former component declaration blocker is resolved locally.

## Changes

- Longitudinal continuous-time LMM: both group slopes and slope contrasts now
  report the number of distinct subjects in the actual joint fitted model.
  This is fit-level N, explicitly described as such, rather than visit count
  or the membership of a single subgroup. An unavailable fitted grouping is
  an explicit error. The fit, emtrends calls and inferential calculations are
  unchanged. The newly available N also produces the corresponding case flows.
- Hierarchical win statistics and DOOR: `n_events` is unavailable, not the
  number of all-versus-all comparisons. Pair comparisons remain available in
  the supplementary numeric `n_pairs` column, preserving counts above the
  integer range. Participant N and all estimates/intervals/P values are
  unchanged. Days-free estimates receive no pair-count column.

## Real verification

Tests used isolated cloud R 4.5.0, not production R 4.6.

- Unmodified HCE full smoke: **157 passed, 0 failed**, 460 seconds. Its test
  source SHA-256 before and after was
  `64c724e9a32361aec3f582a14581e89370350ee6dea89c260c2fe7af3a03718a`.
- Longitudinal full smoke already completed on these same repaired sources:
  **251 passed, 0 failed**. That successful full run was retained, not repeated.
- Eight same-input baseline/current positive pairs: four HCE routes (aggregate
  counts, participant win statistics, DOOR, days-free), ordinary continuous-time
  longitudinal, seed-103 defaults, missing entire-subject/individual-visit
  outcomes, and an identifiable random-slope model. All 16 CLI runs exited 0.
- One separate two-timepoint random-slope negative pair: both versions retained
  `MS_INVALID_RANDOM_EFFECTS`. It is an expected refusal, not a positive run.
- **64 CSV files compared**: 47 raw-byte identical; the other 17 differ only
  in the specifically tested count/note/flow fields or file-manifest hashes
  and byte sizes. All other persisted cells compare exactly, without numeric
  tolerance or rounding. All **82 numeric leaves** of HCE scientific machine
  results also compare exactly. New comparison tests deliberately mutate a
  synthetic estimate to ensure even a tiny numerical difference fails.
- Focused final suite: **17 passed, 1 failed**. All count-semantics and frozen
  science cases passed. The one failure is the independent strict whole-output
  inventory gate described below; it remains a failure, without xfail or waiver.
- The portable replay helper additionally completed both sides of the counts
  and missing-subject cases (four actual CLI runs, exit 0).

### Broader gates and environment limits

The representative M01 inventory/canonical gate (34 modules) and M07 defaults
artifact gate (four modules, seed 103) both pass: **2 tests, 38 subtests**. The
previous three count-related failures are resolved. Unaffected modules reuse
the existing accepted outputs; only repaired modules were replaced.

The complete Python suite reports **195 passed, 257 subtests passed, 12 skipped,
3 failed**. One failure is the additional HCE component-table declaration defect.
Two are container-route scheme executions in this cloud environment; both same
scheme tests then pass when explicitly run through isolated native R 4.5.0.
This is not container or production R 4.6 certification. The twelve skips are
Windows/production-R-specific checks. The initial diagnostic launcher also
omitted the public-help runtime variable; its log is retained, not used as the
final acceptance result. No test or validator was relaxed to conceal a failure.

### Why the first HCE housekeeping check failed

The original test asserts that the current working directory contains no
name starting with `out` or `.staging`. The initial launcher used a workspace
already containing `output/`, so the assertion failed despite all 156 other
checks passing. The repeat used a dedicated directory verified empty before
and after. All 157 assertions passed. The assertion and original test file
were not edited. Use an empty working directory for this smoke.

### Unresolved declaration defect found by expanded coverage

HCE's pre-existing `outputs.json` classifies `*_component_effects.csv` as a
canonical effect table. The participant win-statistics run actually writes
this as a reader-facing formatted table with columns `Level`, `Component`,
`Measure`, `Effect (95% CI)`, `P value`, `Test`. The strict schema correctly
rejects it. The declaration has identical baseline/current SHA-256:
`125ddea99d3f3991ded3a8fc218567a38cbfb845640df8426712e0a3c14a630d`.

This additional declaration defect is outside the two authorized count
repairs and is left unchanged. The test `test_expanded_whole_output_inventory`
retains the failure. Full release acceptance is therefore still blocked.
Aggregate-count HCE input also truthfully retains case-flow `not_checked`:
component-summary rows are not a participant eligibility ledger.

## Reproduction

Use separate pre-fix and repaired checkouts and the same R installation and
libraries. The frozen local pre-fix commit is
`3043aa6e0804ca2930d74043c8d0d710e9c3a64a`; this is a local provenance identifier,
not a claim that GitHub contains that commit. Use the pre-fix full-build source
when that commit is not available in your clone.

Capture the two original synthetic/public module smokes in empty working
directories. The following uses absolute paths and an R startup helper that
only records test argv and retains the test-generated temporary fixtures:

```sh
# Set SUITE, WORK and RSCRIPT to absolute paths for your isolated test setup.
for MODULE in hierarchical-endpoints longitudinal-change; do
  mkdir -p "$WORK/cwd-$MODULE" "$WORK/captured/$MODULE/captured"
  (cd "$WORK/cwd-$MODULE" &&
   env -u MEDSTAT_CAPTURE_PID \
     R_PROFILE_USER="$SUITE/skills/_shared/tests/helpers/capture_smoke_commands.R" \
     MEDSTAT_SMOKE_CAPTURE="$WORK/captured/$MODULE/captured" \
     "$RSCRIPT" "$SUITE/skills/$MODULE/tests/run_smoke_test.R")
done
python "$SUITE/skills/_shared/tests/replay_count_metadata.py" \
  --before-root "$BEFORE_SUITE" --after-root "$SUITE" --rscript "$RSCRIPT" \
  --captured-root "$WORK/captured" --outdir "$WORK/pairs"
PYTHONPATH="$SUITE/mcp" MEDSTAT_TEST_RSCRIPT="$RSCRIPT" \
  MEDSTAT_COUNT_REPLAYS="$WORK/pairs" \
  python -m pytest -q "$SUITE/mcp/test_count_metadata.py"
```

The final command intentionally reports the uncorrected component-table
classification failure. Do not remove that assertion to obtain a green suite.
Use fresh replay output directories: the helper does not delete existing runs.
`--prepare-only` prepares the manifest without executing R; repeated `--only`
selects named replay cases when recovering an interrupted run. Preserve
receipts and inspect them before restarting any case.

For M01/M07 regression, use the complete 34-module mapping and four-module
seed-103 mapping from the full build, replacing only the two repaired module
outputs and the longitudinal defaults output. All schemas, validators, other
modules and scientific fixtures remain unchanged. Production R 4.6,
Windows/container routes and Claude's local review remain separate gates.

Only source, synthetic/public-test helpers and this counts-only receipt belong
in the supplement. Captured outputs, input values, private regression caches
and local absolute paths do not belong in the published tree.
