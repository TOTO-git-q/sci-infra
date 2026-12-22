---
name: monocle3-trajectory
description: Learn a Monocle3 principal graph on existing UMAP coordinates, then compute rooted pseudotime and graph-associated genes.
modality: [multiomics, scrnaseq]
lane: R
empirical_hits: 37
---
## When to Use / Do Not Use
- Use: a clustered Seurat object with UMAP coordinates and a biologically justified root.
- Use: genes varying along the learned graph (graph test) after rooting.
- Do not use: a Bioconductor SingleCellExperiment lineage question (use `slingshot-trajectory`).
- Do not use: cells without an embedding or without a defensible root; run `seurat-cluster` first.

## Canonical Pipeline Position
`seurat-cluster` --(Seurat)--> **monocle3-trajectory** --(pseudotime table)--> (none)
Pipelines: `CP-001-scrnaseq-core/seurat`, `CP-051-multiomics-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--partition-col` | required | - | partition metadata copied from the upstream clustering |
| `--root-rationale` | required | - | written biological justification of the root |
| `--root-time-col` | none | - | metadata column with time bins; rooting route 1 |
| `--root-time-value` | none | - | earliest bin value in that column |
| `--graph-genes-file` | none | - | gene IDs to test along the graph; all genes otherwise |
| `cluster-col` | required | - | shared flag: cluster column |

## Minimal Calling Example
```json
{"module": "monocle3-trajectory", "engine": "container", "args": {"partition-col": "partition", "root-time-col": "time_bin", "root-time-value": "E13.0", "root-rationale": "<biological reason for this root>"}}
```
Pass the upstream run as `from-run` and the cluster column as `cluster-col`; these shared flags are not in the module's own flag declarations.

## Guardrails & Refusals
- `OS_MISSING_COLUMN`: the backend needs existing UMAP coordinates.
- `OS_MISSING_PARAMETER`: no root cells, root nodes or earliest time bin is given.
- `OS_INVALID_INPUT`: the requested earliest time bin holds no cells.
- Trap: the root decides the direction of every pseudotime value; state and justify it before running.

## Outputs & Figures
- `tables/pseudotime.csv`: pseudotime per cell.
- `tables/graph_test.csv`: genes associated with the graph, with statistics.
- `objects/native.rds`: native Monocle3 object.
- `qc/qc_results.csv`: QC rule results.
