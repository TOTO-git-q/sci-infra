# Module output contract v1

Every one of the 34 engine modules owns `skills/<module>/outputs.json`.
It describes existing files; it does not relocate them or change an estimator,
default, figure, or numerical result. In particular, the legacy flat outputs
of baseline-table, rcs-analysis, trend-analysis and survey-design stay flat.

The declaration is an object with `schema_version`, `module`, and `artifacts`.
An object (rather than a bare rule array) leaves named space for the planned
headline rules and module defaults without inventing a second declaration file.
`module_output.v1.schema.json` validates it. Rules are ordered: the first
matching glob wins. Globs match the whole slash-normalized relative path
using Python `fnmatchcase`; `*` may cross a slash. Specific rules precede
directory and extension rules. No catch-all `*` rule is permitted by convention.

Each rule declares `glob`, `kind`, `role`, and nullable `schema`:

- kind: `table`, `figure`, `qc`, `draft`, `provenance`, `machine`, `object`, `other`
- role: machine-readable purpose, e.g. `effect_table`, `table1`, `case_flow`,
  `conditions`, `results`, `draft`, `spec_used`, `session_info`, `curve_data`
- schema: `effect_table.v1`, `baseline_table.v1`, `case_flow.v1`, or null

The metadata loader returns `metadata_source`, `matched_glob`, and `exportable`
as audit evidence. Unknown files use the historical path fallback, explicitly
labelled `metadata_source: path_fallback`; acceptance checks reject undeclared
smoke outputs and `kind: other`.

## Consumption and compatibility

The MCP `artifacts` / `all_artifacts` grouped views retain the historic group
names `tables` and `figures`. Each file record now also has the singular `kind`,
`role`, `schema`, and metadata evidence. `publication/artifact_index.json` and
the manifest's `outputs` records carry the same fields. The existing manifest
`artifact_index` remains the relative path to that index, so consumers must
load the referenced JSON and iterate its `artifacts` array. The immutable
engine-file hash anchor continues to refer to the actual engine files.

`machine/` is machine output; `report/` is draft; `supplementary/` is table.
`objects/` and serialized R objects (`.rds`, `.rda`, `.RData`) are `object`,
with `exportable: false`. They can contain individual-level fitted objects
and must never be selected for exchange export merely because they sit in
`provenance/` or have a hash. Inventorying is not exporting.

## Table schemas

`effect_table.v1` is the existing `EFFECT_TABLE_SCHEMA`, authoritatively
validated by `scripts/validate_effect_table_cli.R`. This change does not
rename or expand its columns.

`baseline_table.v1.schema.json` describes a typed JSON row obtained from the
baseline-table tidy CSV. Its 18 historical fixed fields are required.
`p_trend` and `trend_test` are an optional pair: the current runner only emits
them when a trend analysis was requested. Requiring them unconditionally would
reject valid legacy commands. `grp_<level>` fields and `overall` remain display
cells. CSV `NA` / empty numeric values become null; logical values become
booleans. Display strings are preserved.

`case_flow.v1.schema.json` uses the actual run_record.R stages `input`,
`exclusion`, `analysed` and columns `analysis_id,step,stage,reason,n,n_remaining,
n_events`. Counts are non-negative integers or null. The descriptive-
distribution release-only flow retains its existing suppression boundary;
this contract never reconstructs a withheld input or event count.

## Verification

Run `python -m pytest mcp/test_output_contract.py` from the repository root.
Set `MEDSTAT_SMOKE_OUTPUTS` to a JSON mapping of module names to arrays of
their real smoke output directories and `MEDSTAT_TEST_RSCRIPT` to the tested
Rscript executable to validate every real file and canonical effect CSV.
Run `Rscript skills/_shared/tests/test_output_layout.R` for the R-side layout
and canonical-column check. Existing smoke tests remain the regression gate;
classification alone is not evidence that an engine ran successfully.

## Primary result metadata (M-02)

New publication manifests use `results_outline: {path, headline,
headline_withheld}`. `path` still points to the unchanged Markdown outline;
`results_outline_path` is a migration alias. The manifest schema continues to
accept legacy v1 string paths when reading old manifests. Readers must use the
object's `path` for new manifests. Compact MCP envelopes may omit publication
metadata under their existing size budget; the on-disk manifest is authoritative.

`headline.v1.schema.json` defines the 15-field primary-estimate object. Every
module declares ordered `headline_rule.selectors` (or an explicit
not-applicable reason) in `outputs.json`. Selection reads declared effect-table
artifacts only, never fits a model, ranks P values, or rewrites an R result.
Assoc prefers the continuous model3 row (`level=null`), then a unique estimable
non-reference categorical contrast. RCS selects the IQR row and copies the
engine's shape label verbatim. CPM prefers a declared delta-AUC row, then
bootstrap-corrected discrimination; diagnostic accuracy selects sensitivity.
Other modules require a unique effect in their declared primary output. Multiple
primary estimands are explicitly withheld until the caller supplies an analysis
choice; an arbitrary first row is not an analysis decision.

`headline=null` always has a nonempty `headline_withheld`. Failed, timed-out,
degenerate, nonfinite, ambiguous, missing, and non-estimable results are distinct.
Missing CI levels stay null, rather than silently defaulting to 0.95. Existing
`<10` count markers remain strings. This metadata does not authorize export,
change suppression, or replace a topic-level interaction/pattern headline.

External regression testing used already-exported aggregate effect tables and
result summaries from topic-exchange. Ten distinct assoc/RCS topics reproduce
published estimate, CI, P, N, event count (when present), and RCS shape exactly.
Private source data and expected numeric values remain outside this repository;
no cross-repository fixture upload is required. Each external source is checked
against both its Git-blob SHA and SHA-256 before comparison.

Run `PYTHONPATH=mcp python -m pytest mcp/test_headline.py` for the synthetic suite.
Set `MEDSTAT_HEADLINE_FIXTURES` to an authorized external regression directory
whose case subdirectories contain `expected.json` (module, expected headline,
comparison="numeric", and sources with local/path/git_blob/sha256) and the
corresponding exported aggregate files. Ten numeric cases are required by that
gate. Supply `MEDSTAT_SMOKE_OUTPUTS` as in M-01 for all real module outputs.
The optional per-run R `results.json.headline` duplication is intentionally not
used: the single finalizer implementation preserves frozen R output bytes.

Figure declarations and plot-specific unweighted mark evidence are documented
in [FIGURE-METADATA.md](FIGURE-METADATA.md). They are propagated into both MCP
artifact surfaces without moving or rewriting any legacy output file.

The public CLI surface and compatibility exceptions are specified in
[CLI-CONVENTIONS.md](CLI-CONVENTIONS.md). Boolean false is passed explicitly by
MCP and cannot accidentally activate a historical presence-only switch.
