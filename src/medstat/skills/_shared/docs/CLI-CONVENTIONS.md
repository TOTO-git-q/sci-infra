# Public CLI conventions (M-05)

The common flag surface is `--data --outdir --prefix --seed --lang --labels
--labels-file --spec --force`. Help includes a one-flag-per-line index, with
an explicit value token, so MCP can discover the interface. Boolean flags use
`true|false`; historical bare switches still mean true. Explicit false must
not accidentally enable a presence-based switch. Nonboolean bare options do
not acquire a new meaning. Existing aliases, defaults, module-local parsers,
unknown/duplicate checks and spec readers are retained.

This is an interface convention, not a promise that every module performs
identical operations. The following boundaries are intentional and visible:

- `--data` aliases agreement/HCE `--input`, dose-response-meta `--extraction`,
  and MR `--instruments` (already harmonized SNP summaries). Supplying both an
  alias and its native name is an error. Sample-size uses design assumptions,
  not participant rows, and explicitly refuses `--data`.
- Existing structured spec readers remain module-owned. Newly added spec
  readers for baseline, RCS, trend, survey audit, MR and sample-size accept flat
  YAML mappings of scalar CLI flags, with explicit CLI values taking priority.
  Target-trial `--spec` aliases its existing `--config`; the independent
  `--protocol` remains required. Descriptive-distribution keeps its existing
  JSON-only spec transport. No shared argument/spec parser has been introduced.
- Sample-size's legacy numeric `--spec` means diagnostic specificity. A numeric
  value retains that exact meaning; a path selects the new flat YAML transport.
- New seed support never sets a seed when the flag is absent. Baseline's
  explicit seed controls its Monte Carlo Fisher seed; recurrent-events passes
  the explicit seed to its Ghosh-Lin bootstrap (old default 20260828 retained).
  Deterministic routes accept the seed without inventing random behavior.
- Missing language interfaces accept `--lang en` and explicitly refuse unsupported
  translations. Existing `en|cn|both` semantics are unchanged. No English output
  is falsely labelled as a Chinese translation.
- A module that already has label files/maps retains their native format.
  New aliases route to those readers. New generic maps use `key=Label;key=Label`
  or CSV `variable,label` / `key,label`; roles map to existing display-label
  flags, with explicit native labels taking precedence. Data columns and
  model formulas are never renamed. Descriptive-distribution labels affect
  figure legends only, leaving suppressed aggregate data unchanged.
- Diagnostic-accuracy and target-trial retain their existing fixed artifact
  filenames. Their optional prefix labels the shared run record; it does not
  rename numerical tables or break existing references.
- `--force false` is accepted everywhere. Modules with non-overridable safety
  or QC rules explicitly reject `--force true`; the common flag surface never
  grants a new QC bypass. Where a documented override already exists, only
  that existing scope is retained. In particular target-trial and descriptive-
  distribution cannot have their release guards bypassed.

## Verification

`MEDSTAT_RSCRIPT=/path/to/Rscript PYTHONPATH=mcp python -m pytest
mcp/test_cli_conventions.py` actually executes all 34 entrypoints with `--help`
and checks public flags and boolean discovery. Shared R
`tests/test_cli_public_flags.R` checks the 34 module boundaries, unchanged
empty options, false switches, explicit seed repeatability, display aliases,
numeric specificity compatibility and strict QC refusal. The existing
71-case descriptive-distribution test suite also passes. Full engine smoke
regressions and original-output comparisons are tracked independently; help
success is not reported as statistical smoke success.
