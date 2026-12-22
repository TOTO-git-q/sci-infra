---
name: deseq2-lrt
description: Test whether a set of design terms improves the fit of raw bulk RNA-seq counts with the DESeq2 likelihood ratio test, for multi-group and time-course designs.
modality: [bulk_rnaseq]
lane: R
empirical_hits: 18
---
## When to Use / Do Not Use
- Use: three or more groups tested jointly, or a time course, on raw integer counts (`--full` against `--reduced`).
- Use: an omnibus test with batch kept in both formulas (`--adjust`).
- Do not use: one two-level contrast with a signed log2 fold change (use `deseq2-wald`).
- Do not use: a ranked list for GSEA; the LRT statistic has no sign (use `deseq2-wald`).

## Canonical Pipeline Position
`deseq2-qc` --(count_matrix, sample_table)--> **deseq2-lrt** --(feature_table)--> report
Pipelines: `CP-006-bulk_rnaseq-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--full` | required | - | formula with the terms under test, e.g. `~ batch + time` |
| `--reduced` | required | - | nested formula without the tested terms |
| `--adjust` | none | - | terms that must stay in both formulas |
| `--min-count` | 10 | - | pre-filter count; the tested count is the denominator |
| `--min-samples` | 0 | - | must be explicit and positive |
| `--alpha` | 0.05 | padj 0.01 (4) | FDR level; state the value, do not copy the majority |
| `--report-coef` | none | - | one coefficient reported as log2fc; the test itself is omnibus |
| `--group-col` | none | - | colours figures only |

## Minimal Calling Example
```json
{"module": "deseq2-lrt", "engine": "container", "args": {"from-run": "<outdir of the deseq2-qc run>", "full": "~ batch + time", "reduced": "~ batch", "min-samples": 3}}
```

## Guardrails & Refusals
- `OS_INVALID_PARAMETER`: `--full` or `--reduced` is not a formula starting with `~`.
- `OS_INVALID_DESIGN`: an `--adjust` term is missing from a formula, or a design variable has missing values.
- `OS_MISSING_PARAMETER`: no explicit `--min-samples`, or `--group-col` cannot be inferred.
- `OS_QC_BLOCKER`: fewer than two biological replicates in a tested level.
- Trap: reading the LRT statistic as a direction; only a named coefficient carries a sign.

## Outputs & Figures
- `tables/feature_table.csv`: one row per tested feature (pvalue, padj, optional reported coefficient).
- `tables/deseq2_lrt_results_full.csv`: full results with the LRT statistic.
- `qc/qc_results.csv`: replicate and design rules.
- `results/deseq2_lrt_results.json`: counts, design and settings.
- Figures: top-feature heatmap, trajectory plot with `--time-col`.
