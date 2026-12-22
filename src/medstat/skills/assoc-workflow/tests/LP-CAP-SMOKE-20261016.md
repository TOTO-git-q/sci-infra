# Association diagnostic smoke fixture correction

Requested by the 2026-10-16 0857Z executor receipt. This changes tests only.

- Section 19 uses a deterministic 3,000-row subset for positive LP separation checks.
- A separate 10,001-distinct-row synthetic design verifies the unchanged production cap of 10,000 and requires NA plus the explicit size-cap reason. No guessed healthy answer.
- Full native Linux R 4.5.0 smoke: **472 passed, 0 failed**, clean working-directory check passed. No estimator, scientific guard, Methods text or PR4 source changed.
- Test script SHA-256: `d1735189365b0b6e30143dbe61d482129af79fda191f257059b6b9792601b12d`.

Run in an empty working directory: `Rscript /path/to/skills/assoc-workflow/tests/run_smoke_test.R`. The original suite uses the public `survival::nafld1` example and invented covariates. No data rows or generated results are included in this change.
