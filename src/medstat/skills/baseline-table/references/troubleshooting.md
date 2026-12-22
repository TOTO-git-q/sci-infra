# Troubleshooting

## "MS_MISSING_COLUMNS: analysis variable '...' is not a column of the input data"

Either a typo in `--vars`/`--factor-vars`/`--exact-vars`/`--strata`, or the CSV's column names got
mangled on read. `run_table1.R` reads CSVs with `check.names = TRUE` (base R default munging, e.g.
spaces become dots) - if a column name has punctuation/spaces in the source file, pass the
R-munged name (check with `names(read.csv(...))` first) or rename the column before running.

## "MS_INVALID_PARAMETER: --weights requires both --svy-strata and --svy-psu"

Intentional - `build_design()` (the shared survey engine) needs the full design specification to
compute a correct design degrees-of-freedom and variance; there is no partial/best-effort survey
mode. If the design truly has no PSU-level clustering (rare), pass a column of all-1s for
`--svy-psu` rather than omitting it, and note that choice in the Methods.

## The P column disappeared and I did not pass `--rct`

Check `n_groups`: with `--strata` given but only one non-missing level remaining after dropping
rows with missing strata (or no `--strata` given at all), there is nothing to compare and no P
value is computed - this is by design, not a bug. `<prefix>_table1.md`'s console output during the
run prints `n_groups = N` explicitly; check that first.

## A binary variable shows as two rows in the table, and the paper wants one

Add `--dichotomize`. It is off by default (see `SKILL.md` for why); when on, check
`<prefix>_test_log.csv`'s `notes` column for exactly which level was collapsed to - the rule is
"the last level in factor/sorted-value order" (e.g. `sex` with levels `f`,`m` displays `m`; a 0/1
column displays `1`). If the wrong level displays, relevel the column (`factor(x, levels=c(...))`)
before running rather than looking for a `--dichotomize-level` flag - none exists in this version.

## SMD for a 3+-group variable looks different from what a 2-group pairwise SMD would give

That is expected: with 3+ groups, `<prefix>_table1.md`'s SMD column and `table1_data.csv$smd` show
`tableone::ExtractSmd()`'s `average` column (mean of all pairwise SMDs), not any single pairwise
comparison. The full pairwise matrix is in `<prefix>_smd.csv` - check that file for the specific
group-pair value if the paper needs one, and see `references/method-notes.md` for why this module
does not attempt a generalized multivariate SMD instead.

## Under a survey design, a continuous variable's test is a Wald test I did not ask for

With 3+ groups, `gtsummary::tbl_svysummary()` has no built-in design-based ANOVA-equivalent
(confirmed against the live alias table - only `svy.kruskal.test` exists for 3+ groups). For a
variable this module's routing calls `normal` (so ANOVA rather than Kruskal-Wallis would be the
unweighted choice), the survey path falls back to a custom `survey::regTermTest(svyglm(...),
method="Wald")` test (`test_alias_used == "bt_svy_wald_test"` in the log) rather than silently
switching to Kruskal-Wallis (which would test a different null, on the ranks rather than the
means) or skipping the test. If Kruskal-Wallis really is the intended comparison for that variable,
either it should not have been routed to "normal" by `classify_variable()` (check its skewness) or
force it with `--factor-vars`-style typing is not applicable here - there is currently no
"force non-normal" override; edit the data's skewness situation is not realistic, so in practice
this means trusting the skewness-based routing or, if there is a specific methodological reason not
to, computing that one variable's test by hand and noting the deviation in Methods.

## The docx table looks fine but a cell shows `--` where I expected a number

`render_docx_table()`/`render_md_table()` (the shared, generic renderer - see
`skills/_shared/docs/render_conventions.md`) replace `NA` with `--` by convention, not blank. This
is correct for label rows of categorical variables (gtsummary gives the "label" row `NA` stats -
only the "level" sub-rows carry the actual counts) and for the SMD/P columns on `level`/`missing`
sub-rows (SMD/P belong to the variable as a whole, shown once on its `label` row). If a `--` shows
up somewhere a real number was expected, check `<prefix>_table1_data.csv` (the tidy export) for
that variable/row first - if the number is there but missing from the rendered table, the bug is in
`table1_to_display()`; if it is `NA` there too, the bug (or a genuine missing-data situation) is
upstream, in the gtsummary table build itself.

## Constant / near-constant columns

A column with zero or one distinct non-missing value (`classify_variable()`'s `"constant"` type)
is shown descriptively (its one value, n (%)) but excluded from both testing and SMD - there is no
between-group comparison possible on a variable with no variation, and forcing one through
`add_p()`/`tableone` either errors or produces a meaningless result. This is deliberate, not a
missed variable - check `<prefix>_test_log.csv`'s `var_type` column if a variable's P/SMD cell is
unexpectedly blank.

## Re-running after editing `--vars`/`--factor-vars`

Every artifact (`_table1.md`, `_table1_data.csv`, `_test_log.csv`, `_smd.csv`, `_missing.csv`,
`_methods_snippet.md`, `_footnote.md`) comes from the same `build_table1()` call within one run, so
they cannot drift out of sync with each other *within* a run. They CAN drift from a manuscript draft
if the draft was written from an earlier run's numbers - re-run and re-paste rather than hand-editing
one file (e.g. patching a P value in `_table1.md` without also updating `_methods_snippet.md`) if
anything about the data or CLI flags changes.


## Paired route and trend column

- **`MS_QC_BLOCKED: BT-24`** - a variable has fewer than 10 complete pre/post pairs. Read
  `<prefix>_qc.md` (written before the stop), check the `n pairs` you expected against missing values in
  either column or participants without one of the two time points, or re-run with `--force` if the small
  sample is understood and accepted.
- **`MS_INVALID_PARAMETER ... more than once`** - the long format needs exactly one row per participant per
  time point; collapse repeated measurements first.
- **`--strata-order must name every observed level`** - the order is matched to the levels as displayed
  (after `--level-labels`), every observed level exactly once. A level that itself contains a comma
  (`(0,19]`) cannot be written in the comma-separated list; recode that column in the data first.
- **A `NC` in the `P for trend` column** - the trend test errored for that variable; the reason is in
  `trend_note` of `<prefix>_test_log.csv` and BT-26 is triggered.
- **A very small P for trend printed as `<0.001` while `trend_p` in the test log is e.g. 1e-12** - that is
  the shared renderer's rule (never `P = 0.000`); the full-precision value is in the test log.
