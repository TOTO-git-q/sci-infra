---
name: batchelor-integrate
description: Correct batch effects in a clustered SingleCellExperiment with batchelor fastMNN and report descriptive batch mixing.
modality: [scrnaseq]
lane: R
empirical_hits: 24
---
## When to Use / Do Not Use
- Use: a clustered SingleCellExperiment from several technical batches in a Bioconductor lane.
- Use: a mixing diagnostic on the corrected space (`--mixing-k`) with optional biological labels (`--label-col`).
- Do not use: a Seurat object (use `seurat-integrate`) or an AnnData object (use `scvi-integrate`).
- Do not use: fewer than two batches, or corrected values as input to differential expression.

## Canonical Pipeline Position
`scran-cluster` --(SingleCellExperiment)--> **batchelor-integrate** --(SingleCellExperiment)--> `singler-annotate`
Pipelines: `CP-001-scrnaseq-core/bioconductor`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--batch-col` | required | - | technical batch column |
| `--n-hvg` | required | 3000 (2) | HVG number across batches; state it |
| `--n-pcs` | required | - | fastMNN rank |
| `--mnn-k` | required | - | MNN neighbors |
| `--umap-dims` / `--umap-neighbors` | required | - | corrected dimensions and neighbors for UMAP |
| `--mixing-k` | required | - | neighbors for the batch purity diagnostic |
| `--auto-merge` | FALSE | - | automatic merge order |
| `--cos-norm` | TRUE | - | cosine normalization before MNN |

## Minimal Calling Example
```json
{"module": "batchelor-integrate", "engine": "container", "args": {"from-run": "<outdir of the scran-cluster run>", "batch-col": "batch", "n-hvg": 3000, "n-pcs": 50, "mnn-k": 20, "umap-dims": 50, "umap-neighbors": 15, "mixing-k": 20}}
```

## Guardrails & Refusals
- `OS_INVALID_INPUT`: fewer than two batches in `--batch-col`.
- Trap: using a biological condition as the batch column; fastMNN then removes the effect of interest.
- Trap: differential expression on corrected values; only the reduction is corrected.

## Outputs & Figures
- `tables/batch_summary.csv`: cells per batch and mixing diagnostic.
- `tables/cells.csv`: corrected embedding and UMAP per cell.
- `tables/hvgs.csv` and `tables/variance.csv`: shared HVGs and variance model.
- `objects/fastmnn.rds` and `objects/sce.rds`: native result and SingleCellExperiment.
- Figures: before_batch, after_batch.
