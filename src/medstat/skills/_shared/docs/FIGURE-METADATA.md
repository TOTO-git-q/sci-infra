# Figure metadata (M-04)

Every image artifact is classified by its owning `outputs.json`. The finite
vocabulary is defined in `schemas/module_output.v1.schema.json`; the original 13 D4
families have been extended by the formal M09 decisions with `nomogram`,
`flow_diagram`, `distribution`, `scatter`, `box`, `heatmap`, `network`,
`balance`, `funnel` and `composite`. Descriptive unsafe families such as `rug`,
`individual_trajectory` and `box_outliers` retain their restrictions. Unrecognized images are
`unsupported`, never guessed safe. A type is not permission to export.

`min_mark_n` is an unweighted count or null. Each declaration gives source-table
patterns, the unit and limitations. An overall model N is not silently used as
the smallest mark count. Module-produced `qc/<prefix>_figure_metadata.json`
can supply plot-specific support. Both the MCP artifact scan and publication
artifact index consume this sidecar through the confined ordinary-file walker.
Malformed, ambiguous, noninteger or unknown-type records fail closed. Null
means unknown; the executor must withhold rather than assume >=10. Study/SNP
plots explicitly use study/summary units, not a fabricated participant N.

- RCS/GAM default histograms remain unchanged and are truthfully classified
  `curve_with_histogram`. With `--show-hist false`, the actual curve engine and
  fitted analysis N are recorded; no rug is added.
- CPM retains its old calibration/loess/rug files. New
  `tables/<prefix>_calibration_binned.csv` and matching PNG/PDF use deterministic
  rank bins of at least 10 participants. Diagnostic intervals are exact
  binomial; prognostic observed risk uses censoring-aware Kaplan-Meier at the
  declared horizon, without extrapolating past observed follow-up. No model
  refitting or RNG draws are added.
- Competing-risks `--risk-floor 10` (or integer >=10) truncates displayed curves
  using actual unweighted pre-event risk sets and masks small risk-table cells.
  Default 0 is off. The fitted models, CIF tables and risk tables remain intact.
  The flag is refused for the separate multistate route rather than silently
  pretending to apply its counting rule. Plot support is recorded separately.

## Verification and limitations

Focused Python tests validate all 34 declarations, reject out-of-vocabulary
values, exercise invalid/ambiguous sidecars and assert both indexes agree.
R tests cover tied probabilities, <10 rows, RNG preservation, early censoring,
horizon support and exact grouped risk-set counts. Real synthetic CLI replays
of CPM, competing-risks and RCS succeeded on the unchanged baseline and this
implementation. All old PNG and CSV bytes were identical. Old PDFs differed
only in the PDF CreationDate/ModDate clock fields; the uncompressed PDF objects were identical after excluding those clock fields. Raw PDF clock equality is not claimed. No existing
image or numerical table is postprocessed or overwritten by metadata handling.
The final 34-module representative inventory contains 132 images, all with a
finite declared type. This does not make unknown mark counts exportable. See
BUILD-ACCEPTANCE-20261016.md for the separately failing canonical-table gates.

The [final M09 boundary receipt](M09-FINAL-BOUNDARIES-20261016.md) specifies CI applicability and explicit diagnostic/non-submission inventories. Formal family acceptance never overrides unknown per-mark support or individual-data restrictions.
