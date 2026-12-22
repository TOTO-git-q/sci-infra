---
name: seurat-cluster
description: Normalize, select variable genes, run PCA, build the neighbor graph, cluster and embed a QC-complete Seurat object in UMAP.
modality: [multiomics, scrnaseq]
lane: R
empirical_hits: 356
---
## When to Use / Do Not Use
- Use: a QC-complete Seurat object from `seurat-qc` that needs normalization, PCA, clusters and UMAP.
- Use: SCTransform instead of LogNormalize by setting `--normalization`.
- Do not use: an AnnData front end (use `scanpy-cluster`) or a SingleCellExperiment front end (use `scran-cluster`).
- Do not use: batch correction itself; run `seurat-integrate` after clustering when batches differ.

## Canonical Pipeline Position
`seurat-qc` --(Seurat)--> **seurat-cluster** --(Seurat)--> `seurat-integrate` / `singler-annotate` / `seurat-markers` / `seurat-modulescore` / `monocle3-trajectory`
Pipelines: `CP-001-scrnaseq-core/seurat`, `CP-051-multiomics-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--normalization` | required | - | LogNormalize or SCTransform; state the route |
| `--n-hvg` | required | 2000 (6) | number of variable features; state it |
| `--n-pcs` | required | 30 (56) | PCs computed; state it |
| `--dims` | required | 30 (4) | PCs used for graph and UMAP; at most `--n-pcs` |
| `--neighbors` / `--umap-neighbors` | required | - | graph and UMAP neighbor counts |
| `--resolution` | required | 0.5 (34) | cluster granularity; 0.8 (24) is also common, state it |
| `--algorithm` | 1 | louvain (34) | 1 Louvain, 2 refined, 3 SLM, 4 Leiden |
| `--hvg-batch-col` | none | - | batch-aware variable gene union before integration |

## Minimal Calling Example
```json
{"module": "seurat-cluster", "engine": "container", "args": {"from-run": "<outdir of the seurat-qc run>", "normalization": "LogNormalize", "n-hvg": 2000, "n-pcs": 30, "dims": 30, "neighbors": 20, "umap-neighbors": 30, "resolution": 0.5}}
```

## Guardrails & Refusals
- `OS_INVALID_PARAMETER`: PC, HVG, dimension or neighbor counts exceed the data.
- `OS_MISSING_COLUMN`: the `--hvg-batch-col` column is absent.
- `OS_MISSING_PARAMETER`: neither `--input` nor `--from-run` is given.
- Trap: tuning `--resolution` to reach an expected cluster count; clusters are descriptive partitions, not validated cell types.

## Outputs & Figures
- `tables/clusters.csv`: cluster label per cell.
- `tables/hvg.csv` and `tables/pca_stdev.csv`: variable features and PC standard deviations.
- `objects/seurat.rds` and `objects/handoff.json`: clustered Seurat object and its handoff record.
- `qc/qc_results.csv`: QC rule results.
- Figures: clusters, pca_elbow, umap_sample.
