---
name: scdblfinder-doublets
description: Score and call heterotypic doublets in one droplet library with scDblFinder from raw UMI counts and an explicit expected doublet rate; no cell is removed.
modality: [scrnaseq]
lane: R
empirical_hits: 69
---
## When to Use / Do Not Use
- Use: raw UMI counts of the called cells of one droplet library and a stated expected doublet rate.
- Use: a SingleCellExperiment with a counts assay that needs per-cell doublet scores before clustering.
- Do not use: empty-droplet calling or ambient RNA removal (use `dropletutils-emptydrops` or `decontx-ambient`).
- Do not use: several pooled libraries in one matrix; doublets form within a library, so run each library alone.

## Canonical Pipeline Position
(start) --(raw count matrix of called cells)--> **scdblfinder-doublets** --(SingleCellExperiment)--> clustering and annotation modules
Pipelines: `CP-001-scrnaseq-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--input` / `--format` | required | - | raw integer counts, features x cells; rds or csv |
| `--dbr` | required | - | expected rate from the loading protocol, or auto |
| `--nfeatures` | 1352 | - | top features used by the classifier |
| `--dims` | 20 | - | principal components; below cell and feature counts |
| `--include-pcs` | 19 | - | components added as features; at most `--dims` |
| `--score` | xgb | - | xgb, weighted or ratio |
| `--development-mode` | off | - | switch that every run of this module needs |
| `--seed` | required | - | fixes the artificial-doublet draw |

## Minimal Calling Example
```json
{"module": "scdblfinder-doublets", "engine": "container", "args": {"input": "/workspace/counts.rds", "format": "rds", "dbr": "0.05", "development-mode": true, "seed": 20261207}}
```

## Guardrails & Refusals
- `OS_INVALID_INPUT`: counts are fractional, negative or non-finite, ids repeat, or a cell has zero UMI.
- `OS_INVALID_PARAMETER`: `--dbr` is neither auto nor a rate in (0, 0.5), or `--include-pcs` exceeds `--dims`.
- `OS_INVALID_DESIGN`: `--dims` is not below the cell and feature counts.
- Trap: `--dbr auto` is a per-1000-cell default, not the loading of this library; state the rate.

## Outputs & Figures
- `tables/barcodes.csv`: one row per cell with class, score and cluster.
- `tables/summary.csv`: observed doublet fraction against the expected rate.
- `qc/qc_results.csv`: rules SDF-01..SDF-04.
- `objects/sce.rds`: SingleCellExperiment with the scDblFinder columns; all cells and counts retained.
- Figures: doublet score against total UMI.
