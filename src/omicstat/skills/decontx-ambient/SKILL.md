---
name: decontx-ambient
description: Estimate per-cell ambient RNA contamination and corrected counts for one droplet library with decontX from raw UMI counts bound by a provenance file.
modality: [scrnaseq]
lane: R
empirical_hits: 12
---
## When to Use / Do Not Use
- Use: raw UMI counts of called cells from one library, with a provenance JSON that pins the count file.
- Use: cluster labels you trust (`--clusters`) so contamination is estimated against real cell types.
- Do not use: calling nonempty droplets from unfiltered counts (use `dropletutils-emptydrops`).
- Do not use: doublet detection (use `scdblfinder-doublets`) or as input to count-only models without a stated rounding rule.

## Canonical Pipeline Position
(start) --(raw count matrix of called cells + provenance)--> **decontx-ambient** --(SingleCellExperiment / ambient_corrected_counts)--> clustering and annotation modules
Pipelines: `CP-001-scrnaseq-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--input` / `--format` | required | - | raw integer counts, features x cells; rds or csv |
| `--input-provenance` / `--refdata-id` | required | - | JSON with source, version, licence, SHA256, use |
| `--clusters` | none | - | csv barcode,cluster; omit to let decontX cluster |
| `--max-iter` | 500 | - | EM iteration cap |
| `--convergence` | 0.001 | - | EM stopping threshold |
| `--delta-native` / `--delta-contamination` | 10 / 10 | - | Dirichlet priors on native and contaminating counts |
| `--development-mode` | off | - | switch that every run of this module needs |
| `--seed` | required | - | fixes cluster estimation and EM start |

## Minimal Calling Example
```json
{"module": "decontx-ambient", "engine": "container", "args": {"input": "/workspace/counts.rds", "format": "rds", "input-provenance": "/workspace/counts.rds.json", "refdata-id": "decontx_raw_counts", "development-mode": true, "seed": 20261207}}
```

## Guardrails & Refusals
- `OS_REFDATA_MISSING`: the provenance JSON is absent or lacks a required field.
- `OS_REFDATA_MISMATCH`: payload SHA256 or `--refdata-id` differs from the provenance file.
- `OS_INVALID_INPUT`: counts are fractional, negative, normalized or non-finite, ids repeat, or a cell has zero UMI.
- Trap: the corrected matrix is floating point; rounding it silently turns an estimate into fake counts.

## Outputs & Figures
- `tables/contamination.csv`: per cell cluster, raw and corrected UMI, estimated contamination.
- `tables/cluster_summary.csv`: contamination range per cluster.
- `qc/qc_results.csv`: rules DCX-01..DCX-04.
- `objects/corrected_counts.rds`: floating-point corrected matrix; `objects/sce.rds` keeps the raw counts.
- Figures: contamination against raw UMI, raw against corrected totals.
