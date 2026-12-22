---
name: wgcna-network
description: Build signed or unsigned WGCNA co-expression modules from normalized bulk expression and correlate module eigengenes with numeric traits, as exploratory analysis.
modality: [bulk_rnaseq]
lane: R
empirical_hits: 32
---
## When to Use / Do Not Use
- Use: normalized continuous expression of enough samples and numeric traits, to find co-expression modules.
- Use: a module-trait table to choose modules for follow-up; the result is exploratory.
- Do not use: raw counts (normalize first, for example with `deseq2-qc`).
- Do not use: a differential test between groups (use `deseq2-wald`); modules are not tested for difference.

## Canonical Pipeline Position
`deseq2-qc` --(expression_matrix)--> **wgcna-network** --(module_eigengenes)--> report
Pipelines: `CP-006-bulk_rnaseq-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--input-scale` / `--preprocessing` / `--outlier-rule` | required | - | declare scale, normalization and prior sample exclusions |
| `--traits` | required | - | comma-separated numeric traits, nonconstant, at least three observed values |
| `--power` | required | soft power 14 (2) | choose from `tables/soft_threshold.csv`; state the value |
| `--network-type` | signed | signed (11) | signed keeps correlation direction; unsigned reproduces the liver tutorial |
| `--tom-type` | signed | - | TOM type |
| `--min-module-size` | none | 30 (4) | state the value; absent uses min(20, genes / 2) |
| `--deep-split` | 2 | 2 (3) | dynamic tree split sensitivity |
| `--merge-height` | 0.15 | 0.15 (1) | eigengene merge distance; the tutorial uses 0.25 |

## Minimal Calling Example
```json
{"module": "wgcna-network", "engine": "container", "args": {"from-run": "<outdir of the deseq2-qc run>", "input-scale": "vst", "preprocessing": "low-count genes removed, vst", "outlier-rule": "none-reviewed", "samples": "/workspace/samples.csv", "traits": "weight", "power": 12, "power-reason": "first power with scale-free fit above 0.8"}}
```

## Guardrails & Refusals
- `OS_INVALID_DESIGN`: a trait is non-numeric, constant or has fewer than three observed values.
- `OS_INVALID_INPUT`: goodSamplesGenes rejects samples or genes; preprocess explicitly.
- `OS_INVALID_PARAMETER`: `--powers` is not a set of unique positive numbers including `--power`.
- `OS_MISSING_COLUMN`: the traits are not unique columns of the sample table.
- Trap: choosing `--power` after reading module-trait results; fix it from the soft-threshold diagnostics first.

## Outputs & Figures
- `tables/gene_modules.csv`: module assignment and membership per gene.
- `tables/module_traits.csv`: module-trait correlations with P and adjusted P (exploratory).
- `tables/soft_threshold.csv`: scale-free fit by tested power.
- `draft/native_parameters.md`: every native WGCNA argument used.
- Figures: soft threshold, module-trait heatmap, sample dendrogram, gene dendrogram per block.
