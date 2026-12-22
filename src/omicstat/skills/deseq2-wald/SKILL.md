---
name: deseq2-wald
description: Test one prespecified two-level contrast on raw bulk RNA-seq counts with DESeq2 Wald tests and shrunken log2 fold changes.
modality: [bulk_rnaseq, other, microbiome, atac_chip]
lane: R
empirical_hits: 250
---
## When to Use / Do Not Use
- Use: raw integer gene x sample counts and one prespecified target-vs-reference contrast.
- Use: the same design with batch or sex as extra design columns (`--covariates`) or surrogate variables (`--sv-from-run`).
- Do not use: three or more groups tested jointly or a time course (use `deseq2-lrt`).
- Do not use: normalized, TPM or batch-corrected values (use the original counts).

## Canonical Pipeline Position
`deseq2-qc` --(count_matrix, sample_table)--> **deseq2-wald** --(feature_table / ranked_list)--> `clusterprofiler-ora` / `fgsea-prerank`
`sva-batch` --(sv_table via --sv-from-run, uncorrected counts stay the input)--> **deseq2-wald**
Pipelines: `CP-006-bulk_rnaseq-core`, `CP-016-atac_chip-core`, `CP-041-other-core`, `CP-060-microbiome-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--reference` / `--target` | required | - | levels of `--condition`; fix before seeing results |
| `--covariates` | none | - | extra design factors, e.g. batch |
| `--sv-from-run` | none | - | sva-batch run whose study variable equals `--condition` |
| `--alpha` | 0.05 | padj 0.05 (73) | FDR level of the reported calls |
| `--lfc-threshold` | 0 | abs log2FC 1 (21) | a fold-change criterion is a null hypothesis, not a filter |
| `--shrinkage` | apeglm | apeglm (3) | shrinks reported LFC; P values stay unshrunken |
| `--min-count` | 10 | - | pre-filter; the tested count is the denominator |
| `--min-samples` | 0 | - | give it explicitly with covariates or surrogate variables |

## Minimal Calling Example
```json
{"module": "deseq2-wald", "engine": "container", "args": {"from-run": "<outdir of the deseq2-qc run>", "reference": "control", "target": "treated"}}
```

## Guardrails & Refusals
- `OS_INVALID_PARAMETER`: `--target` or `--reference` is not a level of `--condition`.
- `OS_MISSING_PARAMETER`: covariates, surrogate variables or more than two levels without a positive `--min-samples`.
- `OS_BATCH_CORRECTED_INPUT`: the upstream matrix is batch-corrected; pass the uncorrected counts and `--sv-from-run`.
- `OS_CONFLICTING_PARAMETERS`: `--condition` also a covariate, or `--sv-from-run` estimated with another study variable.
- Trap: filtering results by fold change after testing; use `--lfc-threshold` instead.

## Outputs & Figures
- `tables/feature_table.csv`: one row per tested feature (log2fc, pvalue, padj, filtered_reason).
- `tables/deseq2_results_full.csv`: full DESeq2 results table with unshrunken statistics.
- `objects/ranked_list.csv`: Wald statistic ranking for `clusterprofiler-gsea` and `fgsea-prerank`.
- `qc/qc_results.csv`: rules DW-01..DW-12, including replicate counts and padj = NA reasons.
- Figures: volcano, MA, top-feature heatmap.
