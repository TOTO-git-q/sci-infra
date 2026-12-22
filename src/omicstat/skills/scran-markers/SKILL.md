---
name: scran-markers
description: Rank descriptive cluster marker genes in a SingleCellExperiment with scran scoreMarkers effect sizes or findMarkers tests.
modality: [scrnaseq]
lane: R
empirical_hits: 10
---
## When to Use / Do Not Use
- Use: marker effect summaries per cluster of a labelled SingleCellExperiment (`--route scoreMarkers`).
- Use: pairwise test results with `--route findMarkers` and a stated test type.
- Do not use: condition comparisons across samples (use `muscat-pseudobulk`).
- Do not use: a Seurat or AnnData front end (use `seurat-markers` or `scanpy-markers`).

## Canonical Pipeline Position
`singler-annotate` --(SingleCellExperiment)--> **scran-markers** --(SingleCellExperiment)--> (none)
Pipelines: `CP-001-scrnaseq-core/bioconductor`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--cluster-col` | required | - | cluster or label metadata column |
| `--rank-by` | required | - | native result column, e.g. mean.AUC for scoreMarkers |
| `--top-n` | required | - | genes per cluster in the display |
| `--route` | scoreMarkers | findmarkers (2), scoremarkers (2) | effect summaries or tests |
| `--test-type` | t | wilcox (2) | findMarkers only; consensus differs from default, state it |
| `--direction` | any | up (2) | findMarkers only; state it |
| `--pval-type` | any | some (2) | findMarkers only; state it |
| `--lfc` | 0 | - | native effect threshold |

## Minimal Calling Example
```json
{"module": "scran-markers", "engine": "container", "args": {"from-run": "<outdir of the singler-annotate run>", "cluster-col": "label", "rank-by": "mean.AUC", "top-n": 10}}
```

## Guardrails & Refusals
- `OS_PSEUDOREPLICATION`: the grouping column is sample-level; cells are not replicates.
- `OS_INVALID_INPUT`: fewer than two clusters.
- `OS_MISSING_COLUMN`: `--rank-by` is not a native result column.
- Trap: reading marker P values as condition evidence; they only rank genes between clusters.

## Outputs & Figures
- `tables/markers.csv`: native marker table per cluster.
- `tables/marker_plot_data.csv`: data behind the marker figure.
- `objects/markers.rds` and `objects/sce.rds`: native result and SingleCellExperiment.
- `qc/qc_results.csv`: QC rule results.
