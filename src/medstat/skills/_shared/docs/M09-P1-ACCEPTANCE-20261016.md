# M09 P1 and formal-decision acceptance — 2026-10-16

Current final-boundary acceptance: [formal 0815Z supplement](M09-FINAL-BOUNDARIES-20261016.md). Historical results below are retained.

Later engineering repairs and their updated counts are recorded in the [display-only supplement](M09-DISPLAY-REPAIRS-20261016.md). The counts below remain this original snapshot.

**All 34 engines are connected; the first six content scenarios pass.** The
remaining 28-engine scientific regression and missing-label checks pass, while
legacy figures that fail content rules remain visibly blocked. This is not a
claim that all P1 reader artifacts or optional modes are submission-ready.

## Verified on isolated Linux R 4.5.0

- Python: **282 passed + 257 subtests**, 12 explicit platform/R4.6 skips, 0 failures.
- **83** content-specific fixtures include positive and negative cases for all
  16 FT rules, file tampering, source lineage, unknown fields, interval semantics,
  category references, raw labels, strict Decimal comparison and atomic rollback.
- All **14** shared R scripts pass. Genuine CI draw sites are distinguished from
  RMST area, ordinary SE bars, references and borders; extra rendering preserves RNG.
- First six: **18** standard, **12** scaled and **3** categorical real CLI runs.
  All labeled cases pass and all unlabeled cases are blocked. Old CSV comparisons:
  **28 / 5,989**, **15 / 3,578**, **6 / 2,248** (files / exact numeric cells).
- Remaining 28: **28 positive CLIs complete**, all **28** missing-label cases
  fail closed (the audit-only survey route has no reader artifacts).
  **176 original CSVs / 24,747 numeric cells** are exact;
  all original nonnumeric cells also match. No numeric tolerance is used.
- Independent PR4 quantile patch applies cleanly to M09: **21 checks**, **2 real
  CLIs**, all **6 main estimates** exact. This does not mean either PR is merged.
- Actual synthetic nomogram, DCA and KM previews were visually inspected in
  addition to the machine PDF geometry checks.

## Source binding and Decisions

The regression baseline is `a1f8a68c1826b992b1c53b338c8f9ead37816b1b`;
this incremental delivery is based on local `2eea94c1678c4a7ad2e082af8878aa5a450e9523`
(mapped to PR3 remote head `8a919a406adce04decf5addfadd86c7a284be934`).
The paired 28-engine batch ran against immutable v10 source; only KM/TDE display
adapters changed in v11, and those positive/negative cases were rerun. The full
Python suite also ran on v11. Every shared/gate/other-engine functional byte is
identical. The accompanying JSON records SHA-256 for every tested code/schema.
Documentation changes after the freeze do not alter tested source.

[Formal Decisions and caller contract](CONTENT-GATE-M09.md) incorporate Claude's
0625Z ruling: DCA is CI-exempt; nomogram/flow/distribution are declared families;
CPM rug calibration is retained as diagnostic-only and excluded from submission
figures. KM now displays its already-computed aggregate confidence limits; no
new scientific estimate, interval method or analysis is introduced. The one-shot
order keeps this on existing PR3 and the quantile fix on its independent small PR.

## Representative module results

`warning` is a real width warning, not a strict pass. `blocked` preserves the
listed existing figure failures; the scientific CLI/regression still completed.

| Module | Reader status | Old CSVs | Exact numeric cells | Unlabeled check |
|---|---|---:|---:|---|
| agreement | blocked | 5 | 115 | typed_label_refusal |
| causal-mediation | warning | 5 | 62 | content_block |
| competing-risks | blocked | 7 | 13081 | content_block |
| corr-structure | blocked | 13 | 1012 | content_block |
| did-analysis | blocked | 6 | 326 | content_block |
| dose-response-meta | blocked | 3 | 58 | content_block |
| dta-meta | warning | 7 | 533 | content_block |
| hierarchical-endpoints | warning | 3 | 19 | typed_label_refusal |
| interaction-analysis | pass | 5 | 91 | content_block |
| interval-censored-survival | blocked | 8 | 826 | content_block |
| its-analysis | blocked | 12 | 557 | content_block |
| latent-class | blocked | 5 | 91 | content_block |
| longitudinal-change | blocked | 6 | 191 | content_block |
| mendelian-randomization | blocked | 6 | 366 | content_block |
| meta-engine | blocked | 6 | 288 | content_block |
| missing-data | blocked | 6 | 434 | content_block |
| network-meta | blocked | 12 | 552 | content_block |
| ordinal-regression | warning | 6 | 216 | content_block |
| propensity-score | blocked | 4 | 119 | content_block |
| quantile-regression | warning | 7 | 691 | content_block |
| recurrent-events | blocked | 8 | 121 | typed_label_refusal |
| sample-size | warning | 3 | 39 | content_block |
| self-controlled | warning | 7 | 206 | typed_label_refusal |
| survey-design | not_applicable | 1 | 9 | audit_only |
| survival-nonph | warning | 6 | 3825 | content_block |
| target-trial | blocked | 11 | 436 | content_block |
| time-dependent-exposure | blocked | 7 | 474 | typed_label_refusal |
| trend-analysis | warning | 1 | 9 | content_block |

## Remaining blocked artifacts (counts only)

PDF and PNG are separate artifacts. No real result values, run identifiers or
external dataset indexes appear in this receipt. Table width warnings are not
included here. Existing plots remain in the complete inventory; only the formally
authorized CPM diagnostic rug is explicitly excluded from submission scope.

| Module | FT rules | Artifact count |
|---|---|---:|
| agreement | FT-F04, FT-F06 | 2 |
| competing-risks | FT-F04 | 2 |
| corr-structure | FT-F02, FT-F04, FT-F06 | 2 |
| corr-structure | FT-F04, FT-F06 | 4 |
| did-analysis | FT-F04 | 2 |
| dose-response-meta | FT-F04 | 2 |
| interval-censored-survival | FT-F04 | 2 |
| its-analysis | FT-F01, FT-F02, FT-F03, FT-F04, FT-F05, FT-F06, FT-F07 | 1 |
| latent-class | FT-F04 | 2 |
| longitudinal-change | FT-F04 | 2 |
| mendelian-randomization | FT-F04 | 2 |
| mendelian-randomization | FT-F04, FT-F06 | 2 |
| meta-engine | FT-F01, FT-F02, FT-F03, FT-F04, FT-F05, FT-F06, FT-F07 | 6 |
| missing-data | FT-F03, FT-F04, FT-F06 | 2 |
| network-meta | FT-F01, FT-F02, FT-F03, FT-F04, FT-F06 | 2 |
| network-meta | FT-F01, FT-F02, FT-F04, FT-F06 | 4 |
| network-meta | FT-F01, FT-F02, FT-F04 | 2 |
| network-meta | FT-F01, FT-F02, FT-F03, FT-F04, FT-F05, FT-F06, FT-F07 | 1 |
| propensity-score | FT-F04 | 2 |
| recurrent-events | FT-F04, FT-F06 | 2 |
| recurrent-events | FT-F03, FT-F04 | 2 |
| target-trial | FT-F04 | 2 |
| target-trial | FT-F02, FT-F04, FT-F06 | 2 |
| time-dependent-exposure | FT-F04 | 2 |

Further scientific CI calculation or new figure families requires a separate
explicit decision; the gate cannot invent it. Existing diagnostics such as
balance plots, heatmaps, network graphs and convergence panels need a formal
family/scope decision to become eligible. Native plots without complete evidence
and actual overlap defects stay blocked. Optional P1 scaled-axis modes without
a verified restoration adapter are blocked rather than displaying ambiguous units.

## Reproduction and limits

Use the portable [six-module and 28-engine replay commands](CONTENT-GATE-M09.md).
Only synthetic generators and external-directory readers are shipped; no private
cross-repository fixture is copied. The existing corr-structure parallel-analysis
route is tested serially on both sources to control its pre-existing stochastic
schedule. All code and original numerical results remain unchanged by that
runtime-only test setting.

The 12 Windows/R4.6 skips remain explicit. No Docker, deployment or merge is
certified. New NHANES/NHATS/CHARLS bindings are pending formal metadata manifests
and mapping checks, without fetching patient rows or inventing variable maps.
