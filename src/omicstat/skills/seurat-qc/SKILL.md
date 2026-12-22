---
name: seurat-qc
description: Filter raw single-cell counts into a QC-complete Seurat object using explicit gene, count and mitochondrial limits.
modality: [multiomics, scrnaseq]
lane: R
empirical_hits: 316
---
## When to Use / Do Not Use
- Use: raw count matrix (10x directory, RDS or CSV) for a Seurat-lane study, before any normalization.
- Use: several samples in one matrix with a cell metadata table holding `cell` and `sample` columns (`--metadata`).
- Do not use: an AnnData or h5ad front end (use `scanpy-qc`) or a SingleCellExperiment front end (use `scater-qc`).
- Do not use: normalized or batch-corrected values; QC needs raw integer counts.

## Canonical Pipeline Position
`(start)` --(raw counts)--> **seurat-qc** --(Seurat)--> `seurat-cluster`
Pipelines: `CP-001-scrnaseq-core/seurat`, `CP-051-multiomics-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--organism` / `--feature-type` | required | - | declare species and identifier type; never inferred |
| `--mito-pattern` | required | - | regex for mitochondrial genes, e.g. `^MT-` for human symbols |
| `--max-mito` | required | 10 (66) | strict upper percent limit; tissue dependent, state it |
| `--min-features` | required | 200 (66) | lower detected-gene limit per cell; state it |
| `--max-features` | required | 8000 (16) | upper detected-gene limit per cell; state it |
| `--min-counts` / `--max-counts` | required | - | library-size limits per cell |
| `--min-cells` | required | 3 (32) | genes kept when detected in this many cells; state it |
| `--create-min-features` | required | - | feature floor applied when the object is created |

## Minimal Calling Example
```json
{"module": "seurat-qc", "engine": "container", "args": {"input": "/workspace/data/filtered_feature_bc_matrix", "organism": "Homo_sapiens", "feature-type": "symbol", "mito-pattern": "^MT-", "min-cells": 3, "create-min-features": 200, "min-features": 200, "max-features": 8000, "min-counts": 500, "max-counts": 1000000000, "max-mito": 10}}
```

## Guardrails & Refusals
- `OS_MITO_FEATURES`: `--mito-pattern` matches no gene in the input.
- `OS_INVALID_PARAMETER`: a lower limit is not below its upper limit.
- `OS_QC_BLOCKER`: no cell remains under the stated limits; no draft is written.
- `OS_SAMPLE_MISMATCH`: metadata cells differ from the count matrix columns.
- Trap: copying limits from another tissue; every limit here is a study choice, not a default.

## Outputs & Figures
- `tables/cell_qc.csv`: per-cell QC metrics used by the filters.
- `tables/filter_flow.csv`: cells and genes left after each filter.
- `objects/seurat.rds` and `objects/handoff.json`: filtered Seurat object and its handoff record.
- `qc/qc_results.csv`: QC rule results.
- Figures: qc_metrics, qc_scatter_nFeature_RNA, qc_scatter_percent.mt.
