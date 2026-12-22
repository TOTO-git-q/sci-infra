# P0/P1 build handoff and acceptance

Date: 2026-10-15 UTC. Plan: `topic-exchange/contracts/plans/BUILD-PLAN-for-dot-20261016.md`.
Scope: M-01 through M-08 and X-01 through X-06. P2 and execution-side E-01–E-13 are excluded.

## Release decision

Construction is implemented locally. **Full release acceptance is withheld.**
The real inventory gate exposes two pre-existing canonical effect-table defects;
this delivery does not change their scientific values or weaken the validator.
Later commits have not been uploaded, and no PR, merge or deployment is claimed.
The execution owner must review locally before any deployment.

The last verified GitHub development heads (2026-10-15 21:02 UTC) are:

- MedStat `dot/build-plan-p0-p1-20261016`: `7cfd7091331c72914b5a28121c183cc8d116d15b` (M-02).
- topic-exchange same branch: `9034ff1492f54ae7f313e1b6037b9845c04e6390` (X-02).

The additional local changes require upload authorization; PR creation remains
paused. Local Git history was materialized from connector snapshots: do not
push its artificial snapshot parents as if they were remote repository history.
A later publication must use the actual remote base tree and parent, preserve
unmaterialized repository files, and read back the branch head.

## Per-package result

| Package | Implemented surface | Verified result / remaining gate |
|---|---|---|
| M-01 | 34 `outputs.json`, typed Table 1/case-flow schemas, confined metadata classification in both MCP artifact surfaces | All 808 artifacts from 34 actual successful representative CLIs classified. Two canonical table defects below prevent a universal schema pass. Flat outputs remain in place; serialized objects are non-exportable. |
| M-02 | Declarative unique primary headline, explicit withholding, object/path migration | Synthetic boundaries pass. Ten external archived headline regressions and two additional boundaries pass; real values and source indexes stay outside this repo. No estimate selection by P-value. |
| M-03 | Flow recording for all modules, denominator units, exact-ID matching, flow-only checks | 34 real runs emit flows; 33 have checked boundaries with zero mismatches; descriptive-distribution remains deliberately release-only/not-checked. Additional modified-SCCS and grouped KM/non-PH subflow regressions pass without changing old numerical CSVs. Generic meta inputs with unavailable participant N remain a limitation. |
| M-04 | Finite figure types, conservative mark evidence, sidecar propagation, new binned calibration, opt-in CIF risk floor | All 132 actual image artifacts carry finite types. Unknown/unsafe counts never become export permission. Old CPM/CIF/RCS PNG and CSV bytes match; PDF objects match after excluding clock fields. |
| M-05 | Public flag surface, compatible true/false handling, help, local aliases and optional seed/labels/lang | 34 actual help commands and 34 R boundary checks pass. Native parser/spec semantics retained. Target-trial's rejected typo examples are not advertised as flags; dedicated positive/help and negative parser regression passes. |
| M-06 | Opt-in completed-imputation pooling for assoc/RCS/Table 1, full survey designs, Rubin + finite Barnard–Rubin df | Two-person/five-set exact component check passes. Three actual weighted CLIs and independent survey/mitools comparison pass; 20 old no-flag CSVs byte-identical. Unsupported analyses and unequal effect-analysis N are explicitly refused. |
| M-07 | Minimal defaults for interaction, competing risks, non-PH and longitudinal change | Schema/native flag checks and four seed-103 actual CLIs pass. Strict output gate repeats the existing longitudinal N defect; metadata is not universal release acceptance. Required estimand/engine choices are not guessed. |
| M-08 | Person-wave contract, five official-source documentation notes, MedStat panel input notes | Invented three-person/three-wave fixture passes cardinality, wave filter, ratio/difference semantics, missingness and weight preservation checks. The difference operator awaits E-11. Five real adapters are P2 and are not built or registered. |
| X-01 | Adapter, receipt, capability registry and cohort flow contracts | Seven schema tests pass; D30 only replaces the NHANES clause of D23. Real-file receipt remains required. |
| X-02 | Bounded NHANES DEMO/BMX adapter, 29-entry proposal, 17 behavioral fixtures | 25 adapter tests plus seven shared contract tests pass, including invented XPT/CSV equivalence. DXA and real-file registration are withheld pending executor receipt. |
| X-03 | Read-only schema/catalog/module preflight | 26 tests pass with external regression. All 250 accepted archives have zero findings; 30 version-aware historical repairs meet the reason-prefix coverage gate. Authoritative E-01 schema still needed for unsupported fallback routes. |
| X-04 | Archived candidate cohort report, all model tiers, suppression preservation | Eight tests pass; three external aggregate archives reproduce published report values. No population selection, source mutation or small-cell reconstruction. |
| X-05 | Decision status/enforcement annotations and message linter | Eight tests pass. All 31 decisions have metadata; historical message audit is diagnostic (77 pass, 395 with findings out of 472), never a rewrite of history. |
| X-06 | `null-na-v1` CSV contract and reader fixture | 71 R typing checks pass. No executor writer activation is claimed. |

Numbers in this table overlap where shared tests are reused; they must not be
summed into a fabricated total. The machine receipt contains aggregate outcomes
only, not real result values, participant rows, topic IDs or feedback indexes.

## Actual execution and strict gate

- Isolated native R 4.5.0; survey 4.5, mitools 2.4, gtsummary 2.6.1 and other
  installed versions are in the adjacent JSON receipt. No claim of a tested
  R 4.6/production Docker environment. The `medstat_reference` service was not
  available; M-06 documents official NCHS and package sources instead.
- All 34 **final-source representative CLI commands** exit 0, using invented
  or public smoke data. This is distinct from the whole original smoke suite.
- Original full module smokes were run against the frozen M-03 source. After
  repairing missing official dependencies, 30 of 34 pass. Four original test
  failures remain and also reproduce before P1: assoc/RCS LP checks expect a
  test that the existing 10,000-design-row cap declines; ITS sees upstream
  Prais iteration stdout; propensity's old incomplete display labels collide
  in cobalt. A complete-label public propensity CLI succeeds on old and new
  source. No estimator, cap, test assertion or default label was altered to
  manufacture a smoke pass.
- Combined strict MCP run: **178 passed, 254 subtests passed, 12 skipped,
  3 failed**. Two failures are the universal inventory's two invalid tables;
  M-07 independently repeats the longitudinal table failure. The later focused
  target-trial CLI negative test passes separately and is not included in 178.
- The 12 strict-run skips are Windows-only or unavailable native-R-4.6 gates.
  A Linux native test harness substitutes the isolated R path only in memory;
  production route configuration is not changed.
- Combined topic contract/adapter/tool suite with authorized external fixtures:
  **80 passed**. Real cached inputs and generated reports remain outside the
  publishable trees. All distributed test fixtures are synthetic.

### Existing defects that block complete acceptance

1. `longitudinal-change`: `*_slopes_by_group_effect_table.csv` emits missing
   `n_unweighted` for real slope effects. The new contract correctly rejects it.
   The global-F interaction table is separately classified as `model_test`,
   but slope effects are not reclassified to escape the validator.
2. `hierarchical-endpoints`: DOOR `tables/*_effects.csv` puts a count greater
   than `n_unweighted` in `n_events`, violating the existing validator. These
   output bytes are unchanged from the old source. Resolving event versus
   pair-comparison semantics requires an explicit scientific contract decision.
3. Generic meta-analysis inputs without participant totals already emit zero
   or missing participant N. A study-count path is valid; pretending that zero
   is an independently known participant universe is not. The broader archived
   flow diagnostic retains this limitation instead of fabricating a count.

No waiver/xfail or validator relaxation is supplied. Claude should resolve the
scientific contract and frozen-byte compatibility decision, then rerun the
strict inventory and M-07 gate. The two representative invalid tables remain
available in the local synthetic test evidence, not hidden or replaced.

## Frozen-output evidence

The final representative comparison covers all 34 modules. Most paired runs
use the frozen M-03 source (which added only flow observers) as their reference;
CPM/CIF/RCS, MI no-flag routes, correlation serial checks, descriptive,
propensity and target-trial also have independent pre-P1 baseline pairs.

The 34-module CSV inventory has 306 byte-identical comparisons, six differing
CSV files and two added files. Four differences are manifests/clock diagnostics;
the remaining two are the correlation RNG case below. Only additions are new
contract/flow/support/calibration artifacts. Existing
numerical CSVs are not normalized or rewritten for comparison. Provenance
hashes, source/output paths and run-clock fields naturally differ. Correlation
parallel analysis also varies on an unchanged repeated old run because of
forked RNG; isolated `mc.cores=1` gives exact old/new and old/old equality for
all 13 CSVs, without changing production configuration.

Target-trial's original smoke uses `MEDSTAT_TEST_MODE=1` (20 bootstrap repeats),
whereas the final production-mode representative completed its requested 1,000
repeats. Those two environments are not a numerical compatibility pair. A
separate pre-P1/current pair uses the identical original test-mode setting;
its comparison is recorded separately. No reduced-bootstrap run is presented
as production inference. One diagnostic launch overlapped a help-text file
edit and failed parsing; a fresh run after the edit is used, with the first
failure retained locally.

## Later local count-repair supplement

The two count defects have a separate, explicitly non-byte-frozen local
supplement: [count-metadata repair acceptance](COUNT-METADATA-FIX-ACCEPTANCE-20261016.md).
Its exact scientific-cell comparisons, full module smokes and newly exposed
HCE component-table declaration failure are recorded there. This does not
retroactively change the original run results or imply GitHub publication.

## Reproduction

From the MedStat checkout, use the desired supported R/Python environment:

```sh
Rscript skills/_shared/tests/test_output_layout.R
Rscript skills/_shared/tests/test_case_flow_coverage.R
Rscript skills/_shared/tests/test_cli_public_flags.R
Rscript skills/_shared/tests/test_existing_mi.R
Rscript skills/_shared/tests/test_var_typing.R
PYTHONPATH=mcp MEDSTAT_RSCRIPT=/path/to/Rscript MEDSTAT_TEST_RSCRIPT=/path/to/Rscript \
  python -m pytest -q mcp/test_output_contract.py mcp/test_headline.py \
  mcp/test_case_flow_contract.py mcp/test_figure_metadata.py \
  mcp/test_cli_conventions.py mcp/test_existing_mi.py mcp/test_module_defaults.py
```

Run each module's `tests/run_smoke_test.R` as well. For full real-artifact
validation, set `MEDSTAT_SMOKE_OUTPUTS` to JSON `{module:[absolute_output_dir]}`
covering all 34 modules. Set `MEDSTAT_DEFAULTS_SMOKES` to four-module JSON
`{module:absolute_output_dir}` with adjacent `receipt.json` carrying the actual
command and return code. `MEDSTAT_FLOW_EDGE_SMOKES` is the synthetic subflow
mapping described in `case_flow.md`. Missing mappings cause explicit skips;
they are not evidence of real execution. External headline regression uses
`MEDSTAT_HEADLINE_FIXTURES` as documented in `OUTPUT-CONTRACT.md`.

The complete retained local evidence includes command receipts, raw stdout,
source snapshots, runtime versions, inventory/schema/flow audits and byte
comparisons. Only sanitized count receipts belong in either delivery tree.

## Executor handoff

The topic-exchange handoff lists the exact contract consumption boundaries.
E-01–E-13 belong to Claude's execution environment: E-02/E-03 consume artifact
kind/headline, E-04 figure types, E-05 defaults, E-06/E-12 adapter receipt,
E-07 cohort flow, E-10 cohort report shape and E-11 panel difference/external
validation. No executor files were read or modified. No actual analysis package,
scientific result, feedback, queue or main branch was changed by this build.
