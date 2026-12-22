---
name: descriptive-distribution
description: >
  Describe and contrast the DISTRIBUTION of one continuous recorded outcome under explicitly fixed
  rules, with small-cell suppression and no model fitting: a fixed-grid group comparison (means, mean
  difference, quantile differences on a prespecified probability grid, standardized mean difference),
  fixed-target direct standardization or joint-stratum standardization of a mean, a 0/1 proportion or
  a whole outcome distribution to an external or frozen target population, and fixed-weight weighted
  quantiles and CDF values. Quantiles invert the weighted empirical CDF with ties kept (not R type 7);
  standardization mixes cell distributions before inverting; an optional iid stratified bootstrap gives
  pointwise percentile intervals conditional on the fixed target weights. Every count below the minimum
  cell size (default 10, never lower) is withheld together with the estimates and intervals that depend
  on it; only aggregate tables and whitelisted quantile-grid and group-summary figures leave the module.
  Use this whenever the question is "how does the outcome distribution differ between prespecified
  groups, or what would it look like under this fixed reference population or weight vector" and a
  descriptive answer is wanted rather than a regression coefficient. Trigger words: distribution
  comparison, quantile difference, quantile grid, weighted quantile, weighted CDF, direct
  standardization, standardised mean, standard population, joint standardization, fixed target
  weights, SMD, 分布比较, 分位数差, 分位网格, 加权分位数, 直接标准化, 联合分层标准化, 标准人群, 固定权重.
  NOT for paired or repeated measurements, prediction improvement or discrimination (cpm-pipeline,
  diagnostic-accuracy), measurement agreement (agreement), causal mediation (causal-mediation),
  survival or person-time rates, a skewed outcome's median or tail EFFECT after covariate adjustment
  (quantile-regression), a baseline characteristics table (baseline-table), survey-design inference
  with strata and PSUs (survey-design), or any estimated or random target weights without their
  uncertainty model.
license: MIT
---


# descriptive-distribution 0.2.0

MedStat module 34. Ported from the reviewed B2 delivery (68 synthetic R tests, 4 example CLIs). It only describes: it fits no model and makes no causal or equivalence claim.

## Use when

- The outcome is a continuous recorded quantity and the question is an explicitly fixed group distribution contrast
- A prespecified external/frozen target population supplies joint categorical weights for a mean, binary proportion, or one-outcome distribution
- A fixed per-person weight column and fixed quantile/CDF grids define a descriptive weighted distribution
- Input contains exactly one independent person per row, with a stable internal identifier

## Do not use for

- Paired/repeated measurements, prediction improvement, discrimination/AUC, measurement agreement, causal mediation, survival or person-time rates
- Two-dimensional joint outcomes, exact full-support CDF areas, distributional modality or exact centered Wasserstein distances
- Survey-design inference, clustering/PSUs, random or estimated target weights without their uncertainty model
- Clinical thresholds, causal effects, individual health indexes, diagnosis or proof of population representativeness

## Module call

`module: descriptive-distribution`, `args: {"spec": {...}, "prefix": "study1"}`, or flat args with analysis/outcome and the remaining spec fields. Do not mix spec and flat options. The adapter provides data and an empty output directory and retains the confirmed internal row_key (spec.id default). Do not add an identifying covariate just to satisfy the interface.

CLI: `Rscript scripts/run_descdist.R --data <csv> --spec <json-file-or-inline-object> --outdir <new-empty-dir> --prefix <name>`; ready-to-edit specs in `references/examples/`, JSON Schema in `references/spec.schema.json`.

Use `--help` for the full parameter list. Legacy `--out` aliases `--outdir`; both cannot be supplied together. Flat flags accept hyphens or underscores, arrays/objects as JSON and explicit booleans. Files must be local.

## Parameters

| Name | Requirement/default | Meaning |
|---|---|---|
| spec_version | descdist.v1 | Frozen schema |
| analysis | required | distribution_comparison / direct_standardization / joint_standardization / weighted_quantiles |
| id | row_key | Complete unique person identifier column; internal only |
| outcome | required | One finite numeric outcome; 0/1 for proportion |
| group, group_levels | explicit if grouped | Prespecified, non-identifying group labels |
| reference_group | required for distribution_comparison | All differences are comparison minus reference |
| strata | standardization only | Categorical target-cell columns; joint mode needs at least two |
| standard_population | standardization only | Unique rows of strata levels plus nonnegative weight, total1 |
| weight | weighted_quantiles only | Fixed per-person weights |
| estimand | mean | mean or proportion; proportion only for direct_standardization |
| quantile_grid | 0.05…0.95 | Increasing fixed probabilities in(0,1) |
| cdf_grid | required for weighted; optional joint | Fixed numeric thresholds in native outcome units |
| inference.method | bootstrap for comparison/direct; none otherwise | none or iid_stratified_bootstrap; no weighted-mode bootstrap |
| inference.replicates | 2000 | 200–100000; not a precision guarantee |
| inference.seed | 20261010 | Fixed RNG seed |
| inference.confidence_level | 0.95 | Pointwise percentile intervals only |
| inference.min_success_fraction | 0.95 | Minimum finite bootstrap fraction |
| min_cell_n | 10 | May increase, never decrease |
| make_figures | true | Whitelisted aggregate figures only |
| unit | native units | Display label, no conversion |

All unspecified/duplicate top-level keys, invalid groups/weights and contradictory column roles are errors. The JSON schema is structural; the R validator additionally checks numerical, target-support and unit-grain requirements.

## Method/guard summary

Quantiles invert the weighted empiricalCDF, retaining ties; standardization mixes cellCDFs before inversion. Fixed positive-weight cells with missing/insufficient support invalidate the whole standardized group without renormalizing. SMD uses the square root of the mean of two unweighted sample variances. Binary rate means proportion, never incidence density.

Optional bootstrap resamples people independently within fixed group×stratum. Weights/support remain fixed, intervals are pointwise and conditional, no multiplicity correction. Constant resamples or insufficient finite results withholdCI. Input order does not determine seeded results; callerRNG is restored.

Counts below10 and dependent estimates/CI areNA. Require sufficient tails and no released adjacent rare positive increments on distribution grids. Standard binary outcomes protect both events and complements in each positive-weight cell. NoIDs, rows or bootstrap arrays leave the module. Cross-table/version disclosure review remains with the result exporter.

## Output/interpretation

Return declared aggregate tables, quantile-grid curves/groupedbars, manifest, guardrails, suppression report and withheld-figure report. No individual points, rugs or ECDF steps. All filenames use `<prefix>_*`. The shared conditions table contains sanitized codes only; the release-only case-flow table repeats already released group denominators and withholds raw input/exclusion/event totals. Use a fresh output directory for every frozen plan run. Reuse failures leave existing results unchanged and write separate guardrails. `<prefix>_guardrails.json` carries `findings` (code, severity, blocking, fixed-text message, group / reference group, affected statistics and grid values; never counts or values) and a `blocking` count: any status other than `completed` is explained by at least one finding, a failed run has exactly one blocking finding naming its controlled code, and a result with no releasable estimate carries `NO_RELEASABLE_ESTIMATES` (blocking). Publication rules: entry `PUB-M-DESCDIST-001` in `skills/_shared/publication/module_rules_v1.json`.

Say: “The selected records differed by … on the specified native scale under these fixed weights.”

Do not say: “This proves causality, equivalent full distributions, absence of risk, a valid diagnosis, a new biological mechanism, or that the source group is exchangeable.” A few quantile contrasts cannot establish full stochastic dominance or equality. A non-significantCI does not establish equivalence. Finite-record mode has no samplingCI unless a separate justified target is specified.

## Reference files

- `references/method-notes.md` - algorithms, bootstrap, suppression rules, output list
- `references/spec.schema.json` - structural schema of the spec (the R validator adds numeric, target-support and unit-grain checks)
- `references/examples/*.spec.json` - one runnable spec per analysis mode

## Tests

`Rscript tests/run_tests.R` (R >= 4.0, jsonlite; synthetic data only, no network). It exits non-zero on any failure and reports every failing check, not just the first.
