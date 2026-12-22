---
name: spatial-deconv
description: Estimate cell-type proportions of spatial transcriptomics pixels against a labelled single-cell reference with spacexr RCTD in doublet, multi or full mode.
modality: [spatial]
lane: R
empirical_hits: 17
---
## When to Use / Do Not Use
- Use: a SpatialExperiment of raw counts with coordinates and a raw-count reference with cell-type labels.
- Use: per-pixel cell-type weights to map composition across a tissue section.
- Do not use: bulk RNA-seq deconvolution or immune infiltration scores (use `immunedeconv-infiltration`).
- Do not use: counting cells per pixel or cell densities; weights are proportions, not counts.

## Canonical Pipeline Position
(start) --(SpatialExperiment + labelled reference)--> **spatial-deconv** --(cell_proportions)--> (tables for reporting)
Pipelines: `CP-021-spatial-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--spatial` / `--reference` | required | - | rds objects holding raw integer counts |
| `--cell-type-col` | required | - | reference colData column with the labels |
| `--mode` | required | - | doublet: at most two types; multi: several; full: unrestricted |
| `--umi-min` | 100 | - | pixels below it are dropped; report the number |
| `--ref-n-cells-min` | 25 | - | reference types with fewer cells are dropped |
| `--confidence-threshold` | 5 | - | likelihood change for a confident call |
| `--doublet-threshold` | 20 | - | penalty against calling a doublet |
| `--development-mode` | off | - | switch that every run of this module needs |

## Minimal Calling Example
```json
{"module": "spatial-deconv", "engine": "container", "args": {"spatial": "/workspace/spatial.rds", "reference": "/workspace/reference.rds", "cell-type-col": "cell_type", "mode": "doublet", "development-mode": true, "seed": 20261207}}
```

## Guardrails & Refusals
- `OS_MODULE_UNSEALED`: the run lacks `--development-mode`.
- `OS_INVALID_INPUT`: an input is not the expected object, counts are not integers, or the label column is missing.
- `OS_INVALID_DESIGN`: the reference has fewer than two cell types, or the inputs share fewer than two genes.
- `OS_INVALID_PARAMETER`: `--mode` is not doublet, multi or full, or a number is outside its range.
- Trap: a reference from another tissue or species still returns weights; the reference sets what can be found.

## Outputs & Figures
- `tables/pixel_weights.csv`: per pixel coordinates, spot class, dominant type and one weight column per cell type.
- `tables/celltype_summary.csv`: mean weight and dominant-pixel count per cell type.
- `qc/qc_results.csv`: rules SPD-01..SPD-05.
- `objects/rctd.rds`: SpatialExperiment with the native RCTD assays; `objects/proportions.rds`: the weight table.
- Figures: spatial map coloured by dominant cell type.
