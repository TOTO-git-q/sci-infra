---
name: deseq2-qc
description: Check raw bulk RNA-seq counts before testing with size factors, variance stabilized PCA, sample distances and replicate checks, and pass the counts on.
modality: [bulk_rnaseq, clinical_survival]
lane: R
empirical_hits: 33
---
## When to Use / Do Not Use
- Use: raw integer counts and a sample table, before any differential test or network analysis.
- Use: PCA and sample-distance checks of batch, outliers and group separation.
- Do not use: differential testing (use `deseq2-wald` or `deseq2-lrt`).
- Do not use: normalized, TPM or batch-corrected input (use the original counts).

## Canonical Pipeline Position
`(start)` --(counts and samples files)--> **deseq2-qc** --(count_matrix, sample_table / expression_matrix)--> `deseq2-wald` / `edger-qlf` / `limma-voom` / `deseq2-lrt` / `wgcna-network`
Pipelines: `CP-006-bulk_rnaseq-core`, `CP-031-clinical_survival-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--condition` | condition | - | group column for colours and the QA design |
| `--covariates` | none | - | extra design factors, e.g. batch |
| `--min-count` | 10 | 10 (1) | pre-filter count |
| `--min-samples` | 0 | 3 (2) | must be explicit with covariates or more than two levels |
| `--transform` | vst | vst (1) | QA transform only; testing uses raw counts |
| `--ntop` | 500 | - | most variable features used by the PCA |
| `--shape-col` | none | - | second column drawn as point shape, e.g. batch |

## Minimal Calling Example
```json
{"module": "deseq2-qc", "engine": "container", "args": {"counts": "/workspace/counts.csv", "samples": "/workspace/samples.csv"}}
```

## Guardrails & Refusals
- `OS_MISSING_COLUMN`: the sample table has no `--condition` column, or `--covariates` names an absent column.
- `OS_INVALID_DESIGN`: a covariate has missing values, or the design is not full rank.
- `OS_MISSING_PARAMETER`: a design with covariates or more than two levels without `--min-samples`.
- `OS_CONFLICTING_PARAMETERS`: the condition column is also a covariate.
- Trap: using the vst or rlog matrix as the input of a count-based test.

## Outputs & Figures
- `tables/sample_qc_descriptive.csv`: per-sample library size and detection summaries.
- `tables/sample_distances.csv`: pairwise sample distances.
- `tables/size_factors.csv`: DESeq2 size factors.
- `qc/qc_results.csv`: replicate, library and design rules.
- Figures: PCA, sample-distance heatmap.
