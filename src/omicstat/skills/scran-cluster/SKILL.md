---
name: scran-cluster
description: Cluster a QC-complete SingleCellExperiment with scran pooled size factors, HVG selection, PCA, graph clustering and UMAP.
modality: [scrnaseq]
lane: R
empirical_hits: 9
---
## When to Use / Do Not Use
- Use: a QC-complete SingleCellExperiment from `scater-qc` that needs normalization, clusters and UMAP.
- Use: block-aware variance modelling when samples or batches exist (`--block-col`).
- Do not use: a Seurat front end (use `seurat-cluster`) or an AnnData front end (use `scanpy-cluster`).
- Do not use: batch correction itself (use `batchelor-integrate` after clustering).

## Canonical Pipeline Position
`scater-qc` --(SingleCellExperiment)--> **scran-cluster** --(SingleCellExperiment)--> `batchelor-integrate` / `singler-annotate` / `slingshot-trajectory`
Pipelines: `CP-001-scrnaseq-core/bioconductor`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--n-hvg` | required | - | number of biological HVGs; state it |
| `--n-pcs` | required | - | PCA rank; inspect the variance plot first |
| `--graph-k` | required | - | graph neighbors |
| `--cluster-method` | walktrap | - | bluster algorithm; leiden and louvain need a resolution |
| `--resolution` | none | - | required for leiden and louvain |
| `--umap-neighbors` | required | - | UMAP neighbors |
| `--umap-min-dist` | 0.01 | 0.2 (2) | consensus differs from default, state it |
| `--block-col` | none | - | blocking column for the variance model |

## Minimal Calling Example
```json
{"module": "scran-cluster", "engine": "container", "args": {"from-run": "<outdir of the scater-qc run>", "n-hvg": 2000, "n-pcs": 50, "graph-k": 10, "umap-neighbors": 15}}
```

## Guardrails & Refusals
- `OS_MISSING_PARAMETER`: leiden or louvain without a resolution.
- Trap: choosing `--graph-k` or resolution to hit an expected cluster count; clusters are descriptive.
- Trap: clustering data with unresolved batch structure; check `--batch-col` colouring on the UMAP.

## Outputs & Figures
- `tables/cells.csv`: cluster label and embedding per cell.
- `tables/hvgs.csv` and `tables/variance.csv`: selected HVGs and the variance model.
- `tables/pca_variance.csv`: variance explained per PC.
- `objects/sce.rds`: clustered SingleCellExperiment.
