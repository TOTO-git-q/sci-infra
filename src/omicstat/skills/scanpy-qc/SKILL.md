---
name: scanpy-qc
description: Filter raw-count AnnData cells and genes with explicit thresholds and optional Scrublet doublet scoring or filtering.
modality: [scrnaseq]
lane: py
empirical_hits: 93
---
## When to Use / Do Not Use
- Use: a raw-count h5ad file in a Scanpy lane, before normalization.
- Use: doublet scoring only (`--doublet-mode score`) or doublet removal (`--doublet-mode filter`) with Scrublet.
- Do not use: a Seurat front end (use `seurat-qc`) or a SingleCellExperiment front end (use `scater-qc`).
- Do not use: normalized or batch-corrected values; QC needs raw integer counts.

## Canonical Pipeline Position
`(start)` --(raw counts h5ad)--> **scanpy-qc** --(AnnData)--> `scanpy-cluster`
Pipelines: `CP-001-scrnaseq-core/scverse`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--mito-prefix` | required | - | mitochondrial gene-name prefix, e.g. `MT-`; never inferred |
| `--max-mito-percent` | required | 20 (15) | inclusive upper percent; tissue dependent, state it |
| `--min-genes` | required | 200 (16) | inclusive lower detected-gene limit; state it |
| `--max-genes` | required | 6000 (4) | inclusive upper detected-gene limit; state it |
| `--min-counts` / `--max-counts` | required | - | library-count limits per cell |
| `--min-cells` | required | 3 (11) | genes kept when detected in this many cells |
| `--doublet-mode` | required | - | skip, score or filter; state the policy |
| `--expected-doublet-rate` / `--doublet-threshold` | none | - | both required unless mode is skip |

## Minimal Calling Example
```json
{"module": "scanpy-qc", "engine": "container", "args": {"mito-prefix": "MT-", "min-genes": 200, "max-genes": 6000, "min-counts": 500, "max-counts": 50000, "max-mito-percent": 20, "min-cells": 3, "doublet-mode": "skip"}}
```
Also pass the shared flags input, species, annotation, sample-col and counts-layer; they are not in this module's own flag declarations.

## Guardrails & Refusals
- `OS_INVALID_PARAMETER`: a minimum exceeds its maximum, or `--scrublet-pcs` is not below the retained dimensions.
- `OS_CONFLICTING_PARAMETERS`: doublet parameters supplied with `--doublet-mode skip`.
- `OS_EMPTY_DATA`: filtering leaves fewer than two cells or genes.
- `OS_OWNER_DECISION_PENDING`: doublet scoring or filtering without both explicit doublet values.
- Trap: copying thresholds from another tissue; every limit is a study choice, not a default.

## Outputs & Figures
- `tables/cell_qc.csv`: per-cell QC metrics and retention flags.
- `tables/gene_qc.csv`: per-gene detection counts.
- `tables/filter_flow.csv`: cells and genes left after each filter.
- `objects/adata.h5ad` and `objects/handoff.json`: filtered AnnData and its handoff record.
- Figures: qc_metrics.
