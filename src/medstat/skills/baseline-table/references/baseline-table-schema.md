# BASELINE_TABLE_SCHEMA: the tidy export, and why it differs from EFFECT_TABLE_SCHEMA

`<prefix>_table1_data.csv` is a wide, one-row-per-(variable, level) export, built directly from
`gtsummary`'s own `table_body` plus this module's SMD/test annotations. It deliberately does **not**
reuse `_shared/scripts/effect_table.R`'s `EFFECT_TABLE_SCHEMA` - see
`skills/_shared/docs/effect_table_schema.md`'s "relationship to P0-baseline-table.md section 8.4"
note for the full ruling: `EFFECT_TABLE_SCHEMA` is a **long** table (one row = one effect
estimate, e.g. one term in one model), while a Table 1 row is inherently **wide** (one row = one
variable, with one column per comparison group holding a pre-formatted descriptive string, not a
single numeric estimate). Forcing a Table 1 into the long schema would mean either fabricating a
fake "estimate" for a `n (%)` cell or losing the per-group breakdown; forcing the long schema's
consumers (`forest.R`, `format_effect_table_for_display()`) to accept the wide shape would break
the one contract those files exist to guarantee. The two schemas are kept separate on purpose.

## Fixed columns

| Column | Meaning |
|---|---|
| `variable` | analysis variable name |
| `level` | the specific level for a categorical/binary/ordinal row; `NA` for a variable's own summary row and for continuous variables |
| `row_type` | gtsummary's own `label` / `level` / `missing` tag - `label` is the variable's own row, `level` a category row, `missing` the Missing-data row |
| `p_value` | raw two-sided P value for this variable's `label` row; `NA` for `level`/`missing` rows and whenever testing was not run (`n_groups<2`, or `--rct`) |
| `smd` | standardized mean difference (see `references/method-notes.md` for the exact formula/backend); repeated on every row of a variable's block for convenience, `NA` when `--smd` was off or the variable is constant |
| `weighted` | `TRUE` for every row when the run used `--weights`, `FALSE` otherwise (this is a run-level fact, not a per-row one, but is included on the tidy export so a downstream consumer does not need to also read `session_info.txt` to know whether the numbers are weighted) |
| `overall` | present only when `--overall` was given: the Overall column's display string |
| `grp_<label>` | one column per comparison group, named after the actual group value (e.g. `grp_Male`, `grp_Placebo`) - dynamic, not fixed, because the group count and labels are data-dependent |

## Companion files, not folded into this one

- `<prefix>_test_log.csv` - the routing decision (type, descriptive stat, recommended test,
  gtsummary alias actually used, card-derived `test_name_actual`, R call signature,
  expected minimum cell count, notes) is a
  per-variable audit trail, not a per-row fact, so it is its own file rather than repeated across
  every `level`/`missing` row of `<prefix>_table1_data.csv`.
- `<prefix>_smd.csv` - the FULL `tableone::ExtractSmd()` matrix (pairwise values at 3+ groups, not
  just the average that `table1_data.csv$smd` carries).
- `<prefix>_missing.csv` - variable-level (not variable x group) missing counts/percentages,
  unweighted always and weighted additionally under a survey design; the per-GROUP missing counts
  are already visible as the `row_type=="missing"` rows inside `table1_data.csv` itself.

## `baseline_table_schema()`

`scripts/baseline_table.R::baseline_table_schema()` returns this table as an R `data.frame`
(column name + meaning) for programmatic introspection, mirroring
`effect_table.R::effect_table_schema()`'s pattern in `_shared`. If this document and that function
disagree, the R object is authoritative (same convention `_shared/docs/effect_table_schema.md`
states for its own schema).


## Additions of the two opt-in routes

**`--trend-test`.** `<prefix>_table1_data.csv` gains two columns after `notes` - `p_trend` (the P for trend,
on the variable's `label` row, `NA` elsewhere) and `trend_test` (the test in words). `<prefix>_test_log.csv`
gains `trend_kind` (binary / continuous / categorical), `trend_test`, `trend_stat` (chi-square, z or F),
`trend_p`, `trend_direction` (increasing / decreasing across the declared order), `trend_n`, `trend_scores`,
`trend_xcheck` / `trend_xcheck_ok` (the independent package re-computation, `NA` when none is installed),
`trend_failed` and `trend_note`. Runs without the flag have none of these columns, and
`baseline_table_schema()` is unchanged.

**Paired route.** There is no `table1_data.csv` (the table has no groups); every number is in
`<prefix>_test_log.csv`, one row per variable: `variable, label, var_type, summary_stat, test, test_name,
test_r_call, n_ids, n_pairs, n_dropped, pct_dropped, estimate, ci_low, ci_high, statistic, p_value,
normal_diff, skewness_diff, notes`. `estimate` is the mean difference, the Hodges-Lehmann median difference,
or the percentage-point risk difference (`ci_low`/`ci_high` its interval); `test` is one of `paired_t`,
`signed_rank`, `mcnemar`, `mcnemar_exact`, `mcnemar_none`, `bowker`. The QC report is
`<prefix>_qc.csv` / `<prefix>_qc.md` with the two rows BT-24 and BT-25.
