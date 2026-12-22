# Already-completed imputations: opt-in pooling (M-06)

`--imputation-var COLUMN` is available in assoc-workflow, rcs-analysis and
baseline-table. It activates a separate, bounded pooled-analysis path. Without
the flag the original parser, data reader, model pipeline and defaults remain
in place. This does not generate imputations, implement a DXA adapter, or approve
results for publication.

## Input and counting

Supply the completed datasets in one long CSV/RDS, with a set identifier such
as `_MULT_` taking values 1 through 5. The CSV reader preserves this exact name
and recognizes blank and `NA` missing values. Missing set identifiers, fewer
than two sets, numeric set zero, nonpositive/fractional set identifiers and
duplicate column names fail. An original/unimputed set zero must be excluded
explicitly by the producer. All completed sets must describe the same target
population and compatible coding/design; that identity is the adapter's
responsibility, not inferred from row order or the stacked N.

`ms_mi_sets(data, imputation_var, weights=..., svy_strata=..., svy_psu=...)`
returns a mitools `imputationList` plus per-set counts and, when weighted, the
full-sample `svyimputationList`. Sampling designs precede complete-case/domain
restriction. The set identifier is removed before model fitting. No row-level
intermediates are written to output artifacts.

N is a per-completed-set count, never five times the number of people. Regression
and spline routes reject unequal analysis Ns rather than report an invented
pooled denominator. Descriptive variable/domain Ns may differ: the numeric
companion then has an empty common N and the QC table retains every set's count.
Results JSON distinguishes per-set input N from analysed N; Table 1's top-level
N describes its input population, not every variable's denominator.

## Pooling and degrees of freedom

For each estimand, pool coefficient/contrast vectors Q and covariance matrices U:
Qbar = mean(Q), Ubar = mean(U), B = sample covariance(Q),
T = Ubar + (1 + 1/m) B. Ratios are exponentiated only after link-scale pooling.
P values, CIs, ratios and individual imputed values are never averaged.

The implementation reuses `ms_mi_combine` from `survey_design.R`, supplying a
positive finite complete-data df. Weighted models use design df; unweighted
models use N minus fitted parameter count; means use N minus one. If per-set df
differs, the minimum is used and recorded. `design_df` is the coefficient- or
contrast-specific Barnard-Rubin df returned by mitools, not m*N or its default
infinite complete-data df. Deterministic zero contrasts have a zero-width CI
and no P value. Coefficient order, finite values, covariance symmetry and
positive semidefiniteness are checked; pooling never silently drops a set.

## Supported CLI scope

- Assoc: linear/logistic/Poisson/Cox Model 1/2/3 coefficients; `--model1`,
  `--model2`, `--model3`, `--time`, survey flags and `--nest`. All tiers share the
  union-of-model-covariates complete-case cohort within each set. Continuous
  and factor exposure coefficients are supported. No automatic quantile,
  P-trend, subgroup, sensitivity, E-value or non-inferiority analysis is claimed.
- RCS: linear/logistic/Poisson/Cox, covariates, common knots/reference and a
  shared-support curve grid. Explicit `--knot-values` is preferred; otherwise
  knots from the first completed dataset are frozen for every fit. Curve
  contrasts are separately pooled, so their df can differ along the curve.
  No pooled overall/nonlinear P, shape, threshold, absolute-risk or
  knot-sensitivity result is fabricated. GAM is explicitly unsupported here.
- Table 1: pooled means and category proportions, optionally by `--strata`,
  with Rubin Wald CIs and a numeric variance-component companion. CIs for
  proportions are unbounded native-scale Wald CIs, not clipped or relabelled
  as exact intervals. Mean CI is not SD. Between-group P values, SMDs, medians,
  paired analyses and trend tests are withheld.

Unsupported explicitly supplied flags fail before analysis. Force cannot
override MI validation. An empty output directory is required to prevent old
single-set figures/tables being mistaken for pooled artifacts. The English
Methods draft states these limitations; results have `publication_status:
review_required`. This route is not a replacement for the module's full
single-dataset secondary-analysis/QC workflow.

Example (synthetic or properly approved analysis CSV):

```sh
Rscript skills/assoc-workflow/scripts/run_assoc.R \
  --data completed.csv --imputation-var _MULT_ --exposure x --outcome y \
  --model linear --model2 age --model3 age,sex \
  --weights w --svy-strata strata --svy-psu psu --seed 103 \
  --outdir new-mi-output --prefix study
```

Standard tables remain declared in `outputs.json`. Additions are
`tables/<prefix>_mi_pooling.csv` (numeric Qbar/Ubar/B/T/df),
`qc/<prefix>_mi_counts.csv`, Methods and session provenance. RCS exports only a
pooled curve with CI and no individual marks/histogram. A missing pooled
headline remains withheld rather than using a basis coefficient as an exposure
slope or inventing a shape.

## Verification and official references

- `skills/_shared/tests/test_existing_mi.R`: 2 people x 5 sets gives N=2,
  mean=3.5, within=.25, between=2.5, total=3.25; exact independent mitools df;
  zero-between/zero-variance and refusal boundaries.
- `mcp/test_existing_mi.py`: actual weighted CLI for all three modules,
  artifact/table schema validation, finite design df, no stacked N, independent
  direct `survey::svyglm` + `mitools::MIcombine` Model 3 comparison, truthful
  RCS metadata and explicit unsupported-option refusal.
- Cloud acceptance runtime: R 4.5.0, survey 4.5, mitools 2.4 in an isolated
  library. Installed signatures were inspected; this is not an R 4.6 runtime
  claim. The current official mitools 2.7 manual has the same relevant
  `MIcombine(results, variances, df.complete=Inf, ...)` interface.
- `survey::withReplicates(design, theta, ..., return.replicates=FALSE)` concerns
  replicate-weight variance estimation. It is not substituted for combining
  completed datasets. This route uses Taylor-design fits and mitools pooling.
- The requested `medstat_reference/reference_search` service is not present in
  this repository's available MCP tools; official documentation was consulted
  directly instead. No citation was invented from an unavailable service.

Official sources, accessed 2026-10-15:

1. [NCHS DXA technical documentation](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Dxa/dxa_techdoc.pdf),
   multiple-imputation analysis and combining rules.
2. [NCHS DXA FAQ](https://wwwn.cdc.gov/nchs/nhanes/dxa/dxafaq.aspx),
   all five completed datasets and correct handling of measured values.
3. [NCHS supplemental-data guidance](https://wwwn.cdc.gov/nchs/nhanes/dxa/DxaHighlyvariable.aspx),
   separate survey analyses followed by combination; not a single dataset of
   averaged imputed values.
4. [Official mitools manual](https://cran.r-project.org/web/packages/mitools/mitools.pdf),
   `MIcombine`, coefficient/covariance inputs and complete-data df.
5. [Official survey manual](https://r-forge.r-universe.dev/survey/doc/manual.html),
   imputation-list and replicate-weight interfaces.

Legacy no-flag regression receipt: actual assoc/baseline/RCS commands replayed
against the pre-M06 outputs; all 20 pre-existing numerical/case-flow CSVs were
byte-identical (7 + 5 + 8). Output timestamps and newly requested MI artifacts
are not compared as if they were old scientific results.
