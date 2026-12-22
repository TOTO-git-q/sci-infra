---
name: dropletutils-emptydrops
description: Separate cell-containing droplets from ambient-RNA empty droplets on unfiltered raw 10x single-cell count matrices using DropletUtils emptyDrops.
modality: [scrnaseq]
lane: R
empirical_hits: 16
---
## When to Use / Do Not Use
- Use: unfiltered raw droplet count matrices (`raw_feature_bc_matrix`) before cell-level QC.
- Do not use: already filtered cell matrices such as `filtered_feature_bc_matrix` (start at `seurat-qc` or `scater-qc`).
- Do not use: doublet detection or ambient count subtraction (use `scdblfinder-doublets` or `decontx-ambient`).

## Canonical Pipeline Position
(start) --(unfiltered raw matrix)--> **dropletutils-emptydrops** --(filtered_count_matrix)--> `seurat-qc` / `scater-qc`
Pipelines: `CP-001-scrnaseq-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--input` / `--format` | required | - | path to unfiltered droplet matrix and format |
| `--input-state` | required | - | must declare `unfiltered-raw` |
| `--species` | required | - | `human` or `mouse` |
| `--lower` | 100 | - | UMI ceiling defining the ambient pool |
| `--fdr` | 0.01 | - | BH FDR cutoff for calling cell droplets |
| `--niters` | 10000 | - | Monte Carlo iterations for emptyDrops P values |
| `--retain` / `--alpha` / `--ignore` / `--test-ambient` | required | - | stated explicitly, e.g. `none` (no knee retention), `multinomial`, `0`, `false` |
| `--refdata-id` / `--refdata-registry` / `--input-provenance` | required | - | registered raw-input identity and payload SHA |
| `--seed` | required | - | RNG seed for deterministic Monte Carlo calls |

## Minimal Calling Example
```json
{"module": "dropletutils-emptydrops", "engine": "container", "args": {"input": "/workspace/raw_matrix.rds", "format": "rds", "input-state": "unfiltered-raw", "species": "human", "lower": 100, "fdr": 0.01, "niters": 10000, "seed": 20261016, "alpha": "multinomial", "ignore": 0, "input-provenance": "/workspace/raw_matrix.rds.json", "journal": "nature", "refdata-id": "emptydrops_unfiltered_input", "refdata-registry": "/workspace/refdata_registry.json", "retain": "none", "test-ambient": "false", "development-mode": true}}
```

## Guardrails & Refusals
- `OS_INVALID_INPUT`: filtered, negative, fractional, nonfinite, or duplicate barcode matrix.
- `OS_INVALID_DESIGN`: no ambient droplets below `--lower`.
- `OS_REFDATA_MISSING`: missing required input provenance registration.
- Trap: running emptyDrops on already-filtered matrices destroys the ambient profile estimate.

## Outputs & Figures
- `tables/droplet_calls.csv`: per-barcode total UMI, log-probability, P value, FDR, and call.
- `objects/handoff.json`: filtered cell matrix handoff for downstream scRNA-seq QC.
- Figures: barcode-rank knee/inflection plot and emptyDrops FDR diagnostic.
