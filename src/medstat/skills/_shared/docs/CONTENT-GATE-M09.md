# M09: reader-content gate (34 registered engines)

This implements the **2026-10-16 M09 table/figure addendum**, not the older,
deferred P2 item with the same number. It changes reader presentation and
publication checks, not model fitting, scientific estimands, or canonical results.

## Scope and current acceptance

Current authority and acceptance: [final 0815Z boundary supplement](M09-FINAL-BOUNDARIES-20261016.md), with the [1104Z NI/TOST decision-interval supplement](M09-DECISION-INTERVAL-20261016.md). Together these supersede the unresolved family/CI decisions in historical supplements below.

All **34 registered analysis engines** now route through the shared content gate:
the first six adapters plus the remaining 28-engine P1 batch. This is the actual
registry denominator; it is not a claim that every optional scientific mode or
legacy image has achieved submission approval. All 16 FT rules share
`mcp/content_gate.py`; the registry is `_shared/publication/content_rules_v1.json`.

The first six labeled synthetic scenarios pass under the formal 2026-10-16
boundary decision. The original first-six receipt is retained as historical
evidence; the [P1/formal-decision supplement](M09-P1-ACCEPTANCE-20261016.md)
supersedes its pending-boundary status and records final source-bound tests.

P1 reader tables have finite, module-aware column adapters, exact cell lineage,
actual fitted-level inventories and reference rows. Unknown headers or scientific
modes are blocked, never silently humanized. The representative audit also
preserves explicit blocks for unsupported legacy diagram families, missing drawn
confidence intervals, unaudited native plots and genuine layout defects.
The [display-only repair supplement](M09-DISPLAY-REPAIRS-20261016.md) records eight-engine geometry/CI reuse fixes and the updated retained-block inventory.
**CLI success is not publication approval.** Non-unit-scaled P1 figures without
an audited original-unit transformation remain blocked; the shared gate does
not guess which plotted axis is a scaled variable.

## Decisions (formal 2026-10-16 clarification)

Decision source: [Claude's M09 boundary ruling](https://github.com/TOTO-git-q/topic-exchange/blob/main/coordination/msgs/20261016-0625Z-claude-m09-boundaries-and-quantile-fix.md).

- DCA curves are formal submission figures and do not require confidence bands.
- FT-F04 intervals apply to the explicit effect-estimate family list, including
  forests, spline/dose-response curves, survival/incidence and binned calibration.
  Conditional/grouped effect estimates remain interval-required. Unknown family
  applicability is blocked. A producer cannot waive an interval with a flag.
- `nomogram`, `flow_diagram` and `distribution` are added to the M04 vocabulary.
  Distribution figures default to supplementary scope, while all other applicable
  content and privacy checks still run. No journal-specific format is added.
- Legacy CPM calibration with individual prediction rugs is **diagnostic-only**,
  retained in the inventory and explicitly excluded from `submission_figures`.
  Submission calibration uses the existing aggregate binned plot with its CI.
- The actual rendered CI primitives are checked. RMST area-between-curves,
  ordinary standard-error bars, reference lines, plot borders and a CI from a
  different panel cannot serve as confidence evidence. Only reviewed bound-field
  pairs or explicitly annotated existing CI draw sites are captured; no new
  intervals, fits or scientific estimates are generated.
- Existing network forest/rankogram declarations reflect their actual geometry;
  a network diagram or heatmap is never renamed to a forest to obtain approval.
- The independent auxiliary quantile-ties fix remains a separate PR based on
  main. Applying its patch to this M09 source is regression-tested; this does
  not assert that either PR has been merged.

## Caller metadata

Supply both `--labels` and `--var-meta`, using one consistent vocabulary. Existing
inline `--labels 'age=Age;marker=Exposure marker;event=Outcome event'` is accepted;
diagnostic accuracy also retains its existing key/label CSV format. `--var-meta`
accepts a JSON object or a path to a JSON file, with exactly these three fields:

```json
{
  "age": {"label": "Age", "unit": "years", "scale": 1},
  "marker": {"label": "Exposure marker", "unit": "mg/L", "scale": 5},
  "event": {"label": "Outcome event", "unit": "", "scale": 1}
}
```

`scale` is the number of original units represented by one analysis-input unit.
If the analysis column is original concentration divided by five, `scale: 5`
restores concentration summaries, cut-points and relevant axes to original units.
An OR/HR/RR is **never divided by the scale**: the unchanged fitted estimate is
labelled "per 5 mg/L" instead. Dimensionless probabilities and standardized
differences are not rescaled. Invalid, nonfinite, zero or negative scales and
conflicting labels fail before rendering. Empty metadata cannot establish a pass.

The caller supplies labels for every relevant variable, including adjustment,
grouping and outcome variables. Unit metadata comes from the catalogue; MedStat
does not guess physical units or use raw snake-case keys as reader labels.

## Runtime

Install the existing `mcp/requirements.txt` in the chosen Python environment. M09
adds the pinned PyMuPDF dependency for measurement of rendered vector-PDF text.
R uses `MEDSTAT_PUBLICATION_PYTHON` when set, otherwise `python3` on PATH. On Windows
or a dedicated MCP virtual environment, set this to that environment's Python
executable. No runtime download or dependency installation is performed by R.
Missing Python raises `MS_CONTENT_GATE_UNAVAILABLE`; unavailable PDF inspection
blocks the relevant figure instead of assuming visual approval.

## Outputs and validation

- Canonical CSV/JSON results retain their values and machine vocabulary.
- Reader Markdown has an exact paired `*.display.csv`, with a source-cell map
  binding every formatted value to a SHA-256-checked aggregate source file.
- Fitted factor levels, including reference levels, are captured separately.
  A reference identity can be shown, but group N is never fabricated.
- R captures actual CI layer bounds / forest CI primitives, not raw observations.
- The gate reads actual PDF text geometry, vector drawings, PNG headers, labels,
  hashes, metadata and interval source bindings. It checks overflow and overlapping
  text; cosmetic producer assertions cannot substitute for these measurements.
- `qc/content_gate.json` gives each artifact its `publication_status`, `ft_rules`
  and detailed checks. Run-level `outputs.json` indexes every file, with the same
  statuses for reader Markdown and its paired display CSV; an orphan display CSV
  is blocked. Other machine/provenance artifacts are `not_applicable` to FT rules.
- `publication/results_outline.md` contains table summaries and separate figure
  captions. Figure numbers and prose captions are removed from compliant images.
- `medstat_validate_publication` recomputes the same gate from current files.
  Persisted pass reports are not trusted. FT blocks participate in normal
  publication decisions. The content report and run inventory participate in
  the existing atomic manifest/registry transaction and rollback.
- FT-T08 is a width warning; the other 15 rules block when violated. A warning is
  not the same as `pass` in the strict six-module acceptance.

No journal layout, three-line DOCX work, numbering, supplement selection,
TIFF/EPS conversion, deployment or scientific interval estimation was added.
`render_docx.R` is unchanged; P-value display is checked against its R formatter.

## Portable synthetic replay

Run from the repository root, with isolated R/Python environments and a new output
directory each time. `BASELINE` may be a read-only checkout before M09.

```bash
export MEDSTAT_PUBLICATION_PYTHON=/path/to/python
Rscript skills/_shared/tests/test_content_gate.R
python -m pytest -q mcp/test_content_gate.py
python skills/_shared/tests/replay_content_gate.py \
  --rscript /path/to/Rscript --python /path/to/python \
  --outdir /new/synthetic-acceptance --baseline-source "$BASELINE"
python skills/_shared/tests/replay_content_gate.py \
  --rscript /path/to/Rscript --python /path/to/python \
  --outdir /new/scaled-acceptance --baseline-source "$BASELINE" \
  --scenario scaled --modules baseline-table,assoc-workflow,rcs-analysis,descriptive-distribution
python skills/_shared/tests/replay_content_gate.py \
  --rscript /path/to/Rscript --python /path/to/python \
  --outdir /new/category-acceptance --baseline-source "$BASELINE" \
  --scenario categorical --modules cpm-pipeline
```

For the R/Python thin-format parity test, set `MEDSTAT_FORMATTER_GOLD` to a new
JSON path while running `test_content_gate.R`, and retain that variable when
running pytest. Run all existing `_shared/tests/test_*.R` for regression. For
scheme end-to-end tests choose the installed native/container engine explicitly;
Windows/R4.6-only tests must not be reported as passed by a Linux/R4.5 run.

The replay generates invented data, runs real R CLIs with and without metadata,
and optionally compares every pre-existing numeric CSV cell against the same
inputs/seed on the frozen source. It reports family/CI blocks explicitly. The six-module replay requires every
labeled reader artifact to pass; the separate P1 audit records gate results
without turning blocked legacy figures into a false acceptance.
Only code, synthetic generators and counts-only receipts belong in this PR.

## Remaining-engine paired audit

`skills/_shared/tests/replay_m09_p1.py` reads externally supplied run directories.
It ships no cross-repository fixtures. Each directory is `<module>/receipt.json`
plus `<module>/artifacts`. Use the same synthetic/public inputs, seeds and native
runtime on the old and candidate source; never compare runs with mixed source.

```bash
python skills/_shared/tests/replay_m09_p1.py \
  --baseline-root /old/runs --candidate-root /new/labeled-runs \
  --unlabeled-root /new/unlabeled-runs --report /audit/counts.json
```

The comparator checks every old table/machine CSV cell, including text and exact
Decimal numeric values. For the pre-existing stochastic parallel-analysis path
in corr-structure, run both sources with `options(mc.cores=1L)` in a test-only R
profile and supply that old artifact directory with `--serial-corr-baseline`.
This controls the test's RNG schedule and does not modify the estimator.

Missing labels must produce FT-T02/FT-F02 blocks or a precisely identified
existing required-label parser refusal. An unrelated crash is a failing test.
The audit-only survey route is `not_applicable` only when it has no reader
artifacts; adding a table or figure makes it subject to the gate.
