---
name: scanpy-cluster
description: Normalize, select variable genes, run PCA, build the neighbor graph, cluster with Leiden and embed a QC-complete AnnData object in UMAP.
modality: [scrnaseq]
lane: py
empirical_hits: 97
---
## When to Use / Do Not Use
- Use: a QC-complete AnnData object from `scanpy-qc` that needs normalization, clusters and UMAP.
- Use: clustering on an existing representation in `obsm` (`--use-rep`), which skips PCA.
- Do not use: a Seurat front end (use `seurat-cluster`) or a SingleCellExperiment front end (use `scran-cluster`).
- Do not use: batch correction itself (use `scvi-integrate` after clustering).

## Canonical Pipeline Position
`scanpy-qc` --(AnnData)--> **scanpy-cluster** --(AnnData)--> `scvi-integrate` / `scanpy-annotate` / `scanpy-markers`
Pipelines: `CP-001-scrnaseq-core/scverse`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--n-hvg` | required | 5000 (2) | variable gene count; state it |
| `--n-pcs` | required | 50 (8) | PCs computed; must be below `--n-hvg`; 30 (7) is close |
| `--n-neighbors` | required | 10 (9) | graph neighbors; 15 (6) is close; state it |
| `--resolution` | required | 1 (8) | Leiden resolution; state it |
| `--min-dist` | 0.5 | 0.3 (3) | UMAP minimum distance; consensus is tied, state it |
| `--hvg-flavor` | seurat | - | variable gene method |
| `--scale` | off | - | scaling branch; the cited tutorial omits scaling |
| `--cluster-col` | cluster | - | name of the output cluster column |

## Minimal Calling Example
```json
{"module": "scanpy-cluster", "engine": "container", "args": {"n-hvg": 2000, "n-pcs": 30, "n-neighbors": 15, "resolution": 0.5}}
```
Also pass the shared flags from-run (or input), species, annotation, sample-col and counts-layer; they are not in this module's own flag declarations.

## Guardrails & Refusals
- `OS_INVALID_PARAMETER`: `--n-pcs` is not below `--n-hvg`, or counts exceed the data dimensions.
- `OS_INVALID_INPUT`: zero-library cells remain; remove them with `scanpy-qc`.
- `OS_RESOURCE_LIMIT`: centered PCA would exceed 100 million cell-by-HVG values.
- `OS_NUMERICAL_DEGENERACY`: too few variable genes for the requested PCA.
- Trap: tuning `--resolution` to reach an expected cluster count; clusters are descriptive partitions.

## Outputs & Figures
- `tables/cell_metadata.csv`: cluster label and embedding per cell.
- `tables/variable_genes.csv`, `tables/pca.csv`, `tables/pca_variance.csv`: HVG flags, PC scores and variance.
- `objects/adata.h5ad` and `objects/handoff.json`: clustered AnnData and its handoff record.
- Figures: umap_clusters, umap_samples.
