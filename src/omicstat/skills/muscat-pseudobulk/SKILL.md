---
name: muscat-pseudobulk
description: Test condition effects within each cell type on pseudobulk counts aggregated per biological sample with muscat.
modality: [scrnaseq]
lane: R
empirical_hits: 16
---
## When to Use / Do Not Use
- Use: condition differences within an annotated cell type, with several biological samples per condition.
- Use: donor-adjusted designs when repeated donors appear across conditions (`--donor-col`).
- Do not use: cluster marker discovery (use `seurat-markers`, `scanpy-markers` or `scran-markers`).
- Do not use: one sample per condition or cells as replicates; the module refuses these designs.

## Canonical Pipeline Position
`singler-annotate` --(SingleCellExperiment)--> **muscat-pseudobulk** --(differential table)--> (none)
Pipelines: `CP-001-scrnaseq-core/seurat`, `CP-001-scrnaseq-core/bioconductor`, `CP-001-scrnaseq-core/scverse`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--condition-col` | required | - | sample-level condition column |
| `--reference` / `--target` | required | - | levels of `--condition-col`; fix before seeing results |
| `--donor-col` | none | - | actual donor IDs; repeated labels never act as donors |
| `--display-fdr` | 0.05 | padj 0.05 (3) | display cutoff only; tests are unaffected |
| `sample-col` | required | - | biological sample column (the replicate unit) |
| `cluster-col` | required | - | shared flag: cell-type column |

## Minimal Calling Example
```json
{"module": "muscat-pseudobulk", "engine": "container", "args": {"condition-col": "condition", "reference": "control", "target": "treated", "sample-col": "sample_id"}}
```
Pass the upstream run as `from-run` plus `cluster-col`; these shared flags are not in the module's own flag declarations.

## Guardrails & Refusals
- `OS_PSEUDOREPLICATION`: one sample label spans several conditions or donors, or a cell type keeps fewer than two samples per condition.
- `OS_INVALID_DESIGN`: a donor-adjusted design lacks exact pseudobulk sample IDs or finite values.
- `OS_INVALID_RESULT`: the sample, condition or donor mapping is ambiguous.
- Trap: aggregating technical replicates as separate samples inflates the replicate count.

## Outputs & Figures
- `tables/differential.csv`: one row per cell type and gene with log fold change and adjusted P.
- `qc/qc_results.csv`: rule results including replicate counts per cell type.
- Figures: pseudobulk eligibility, proportion bar.
