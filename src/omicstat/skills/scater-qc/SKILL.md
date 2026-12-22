---
name: scater-qc
description: Flag and remove low-quality cells from a raw-count SingleCellExperiment with MAD-based or fixed explicit QC thresholds.
modality: [scrnaseq]
lane: R
empirical_hits: 26
---
## When to Use / Do Not Use
- Use: a raw-count SingleCellExperiment in a Bioconductor lane, before normalization.
- Use: per-batch outlier thresholds (`--qc-mode mad` with `--batch-col`).
- Do not use: a Seurat front end (use `seurat-qc`) or an AnnData front end (use `scanpy-qc`).
- Do not use: empty-droplet calling on unfiltered matrices (use `dropletutils-emptydrops`).

## Canonical Pipeline Position
`dropletutils-emptydrops` --(SingleCellExperiment)--> **scater-qc** --(SingleCellExperiment)--> `scran-cluster`
Pipelines: `CP-001-scrnaseq-core/bioconductor`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--qc-mode` | required | - | mad or fixed; thresholds of the other mode are refused |
| `--nmads` | none | 3 (6) | required in mad mode; MADs from the median |
| `--mt-genes` | required | - | file with one mitochondrial feature ID per line |
| `--species` / `--id-type` | required | - | declared species and feature ID namespace |
| `--max-mito` | none | 10 (4) | fixed mode: maximum mitochondrial percent |
| `--min-counts` / `--min-features` | none | - | fixed mode lower limits |
| `--batch-col` | none | - | metadata column for per-batch MAD estimates |

## Minimal Calling Example
```json
{"module": "scater-qc", "engine": "container", "args": {"input": "/workspace/data/sce_raw_counts.rds", "mt-genes": "/workspace/data/mito_feature_ids.txt", "species": "Homo_sapiens", "id-type": "ensembl", "qc-mode": "mad", "nmads": 3}}
```

## Guardrails & Refusals
- `OS_MISSING_PARAMETER`: the QC mode or its required threshold is not stated.
- `OS_CONFLICTING_PARAMETERS`: thresholds of the other QC mode are supplied.
- `OS_INVALID_INPUT`: the mitochondrial file holds duplicate IDs or IDs absent from the features.
- `OS_QC_BLOCKER`: QC removes all cells.
- Trap: pooling batches in mad mode; MAD thresholds then describe the mixture, not each batch.

## Outputs & Figures
- `tables/metrics.csv`: per-cell QC metrics.
- `tables/thresholds.csv`: thresholds applied per metric and batch.
- `tables/flow.csv`: cells removed at each step.
- `qc/qc_results.csv`: QC rule results.
- Figures: qc_violin, detected, subsets_Mito_percent.
