---
name: edger-qlf
description: Test one prespecified two-group contrast on raw bulk RNA-seq counts with edgeR quasi-likelihood F tests, optionally against a minimum fold change.
modality: [atac_chip, bulk_rnaseq, other]
lane: R
empirical_hits: 46
---
## When to Use / Do Not Use
- Use: raw integer counts with few replicates and one prespecified target-vs-reference contrast.
- Use: a minimum fold-change null hypothesis tested with glmTreat (`--treat-fc`).
- Do not use: three or more groups tested jointly or a time course (use `deseq2-lrt`).
- Do not use: normalized, TPM or batch-corrected values (use the original counts).

## Canonical Pipeline Position
`deseq2-qc` --(count_matrix, sample_table)--> **edger-qlf** --(feature_table)--> `clusterprofiler-ora`
Pipelines: `CP-006-bulk_rnaseq-core`, `CP-016-atac_chip-core`, `CP-041-other-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--reference` / `--target` | required | - | levels of `--condition`; fix before seeing results |
| `--covariates` | none | - | extra design factors, e.g. batch |
| `--alpha` | 0.05 | fdr 0.05 (14) | BH level of the reported calls |
| `--treat-fc` | 0 | - | linear fold change above 1 switches the test to glmTreat |
| `--min-count` | 10 | - | filterByExpr min.count |
| `--min-total-count` | 15 | - | filterByExpr min.total.count |
| `--large-n` | 10 | - | filterByExpr large.n |
| `--min-prop` | 0.7 | - | filterByExpr min.prop |
| `--legacy` | off | - | edgeR legacy QL method, for reproduction only |

## Minimal Calling Example
```json
{"module": "edger-qlf", "engine": "container", "args": {"from-run": "<outdir of the deseq2-qc run>", "reference": "control", "target": "treated"}}
```

## Guardrails & Refusals
- `OS_INVALID_PARAMETER`: `--reference` equals `--target`, or a level is not a value of `--condition`.
- `OS_INVALID_DESIGN`: a covariate has missing values or the design is not full rank.
- `OS_CONFLICTING_PARAMETERS`: `--condition` is also a covariate.
- `OS_DEGENERATE`: fewer than two genes pass filterByExpr.
- Trap: filtering by fold change after testing; use `--treat-fc` to test against a minimum effect.

## Outputs & Figures
- `tables/feature_table.csv`: one row per tested feature (log2fc, pvalue, padj).
- `tables/edger_qlf_results_full.csv`: full edgeR table with logCPM and F statistics.
- `tables/ql_dispersion.csv`: quasi-likelihood dispersion points.
- `qc/qc_results.csv`: replicate and filter rules.
- Figures: volcano, MD plot, quasi-likelihood dispersion, MDS, top-feature heatmap.
