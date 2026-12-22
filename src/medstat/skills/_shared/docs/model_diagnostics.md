# Persisted model diagnostics (`_shared/scripts/model_diagnostics.R`)

Added with WP-I2. Modules that fit regression models write one diagnostics record per fitted
model slot to `qc/model_diagnostics.json` and `qc/model_diagnostics.csv`, so a downstream reader
(a person, the MCP publication review, an automation) never has to refit a model to learn whether it
converged, was full rank, had finite standard errors, or was separated. Nothing here changes a fit,
an estimate or a default; the records are read off the fitted objects the module already produced.

Used by: `assoc-workflow` (slots `model1`, `model2`, `model3`) and `rcs-analysis` (slots
`rcs_spline` and `rcs_linear`, the linear-only comparator behind the non-linearity LRT).

## Record fields

| Field | Meaning |
|---|---|
| `analysis_id` | the slot name |
| `n` | analysed rows |
| `outcome_model_family` | e.g. `binomial (logit link)`, `cox (partial likelihood)` |
| `survey_weighted` | design-weighted fit |
| `converged` | glm `converged`; GLMM optimizer code and messages; GEE solver error; Cox: no non-convergence warning from `survival` (the fit object carries no flag) |
| `rank`, `parameters`, `full_rank` | `qr()` rank of the model matrix against its column count |
| `finite_coefficients`, `finite_standard_errors` | every coefficient / `sqrt(diag(vcov))` is finite (an aliased coefficient is `NA`, hence not finite) |
| `warnings` | distinct fit-time warnings, recorded by a calling handler that does **not** muffle them (capped at 20, each cut at 300 characters) |
| `complete_or_quasi_separation` | logistic only: the signed-design feasibility LP |
| `separation_reason` | why the previous field is `null` (survey design, not logistic, `lpSolve` missing, LP size cap, unverifiable solver status) |
| `all_covariate_patterns_have_events_and_nonevents`, `any_covariate_pattern_cell_below10` | only when **every** right-hand-side variable is categorical or binary (logical, factor, character, or numeric with at most two distinct values) |
| `covariate_pattern_reason` | why the two pattern fields are `null` |

`null` always carries a reason; it is never a guess.

## The separation LP

With `s_i = x_i (2 y_i - 1)` over the distinct rows of the model matrix, the data are completely or
quasi-completely separated exactly when some `beta` has `s_i' beta >= 0` for every row and
`sum_i s_i' beta >= 1`. `beta` is split into two non-negative parts so `lpSolve`'s default bounds
apply. A feasible solution that fails a numerical re-check, or any other solver status, yields
`null` with a reason. Distinct design rows above 500,000 are not attempted (`MD_LP_CAP`).
Sources: Albert A, Anderson JA. Biometrika 1984;71:1-10; Konis K. DPhil thesis, University of Oxford,
2007 (the linear-programming check); Heinze G, Schemper M. Stat Med 2002;21:2409-19.

## QC hook

`md_problems(records)` lists the problems worth a finding: non-convergence, rank deficiency,
non-finite coefficients or standard errors, detected separation. `assoc-workflow` turns them into
AW-51 and `rcs-analysis` into RC-22. Both rules are report-only (high severity, never blocking) and
are appended to the QC table only when they trigger, so a clean run's QC table is byte-identical to
the one produced before the diagnostics existed.

## Files

`qc/model_diagnostics.json` has `schema_version` (`medstat.model-diagnostics.v1`), `module`, the LP
method, the `lpSolve` version, the caps, and `records`. The CSV flattens the same records (warnings
joined with ` | `, missing values blank). The publication scanner ignores both files as QC rules
because they have no rule `id` / `message` columns.
