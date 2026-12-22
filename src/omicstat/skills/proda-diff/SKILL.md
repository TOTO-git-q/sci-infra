---
name: proda-diff
description: Test two-group protein abundance with proDA, which models intensity-dependent dropout probabilistically and imputes nothing, on a protein-by-sample matrix.
modality: [proteomics]
lane: R
empirical_hits: 1
---
## When to Use / Do Not Use
- Use: a protein-by-sample intensity matrix with many missing values that depend on abundance.
- Use: two groups of independent biological samples, one prespecified contrast.
- Do not use: feature-level label-free MS tables with a replicate design (use `msstats-diff`).
- Do not use: a complete normalized matrix without dropout (use `limma-array` or `omicstat-intensity-diff`).

## Canonical Pipeline Position
`(start)` --(matrix and samples files)--> **proda-diff** --(feature_table)--> `clusterprofiler-ora`
Pipelines: `CP-026-proteomics-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--bio-col` | required | - | column of unique independent biological sample IDs |
| `--input-scale` | required | - | linear or log2; declared, never inferred |
| `--zero-policy` | required | - | linear zeros become missing; log2 zeros are observed |
| `--normalization` | required | - | none or median |
| `--reference` / `--target` | required | - | conditions of the contrast; fix before seeing results |
| `--feature-id-type` | required | - | declared protein identifier namespace |
| `--alpha` | 0.05 | - | BH display threshold; it does not refit |
| `--development-mode` | off | - | explicit run switch; without it the run stops |

## Minimal Calling Example
```json
{"module": "proda-diff", "engine": "container", "args": {"matrix": "/workspace/proteins.csv", "samples": "/workspace/samples.csv", "bio-col": "biological_id", "reference": "control", "target": "treated", "input-scale": "log2", "zero-policy": "observed", "normalization": "none", "feature-id-type": "UniProt", "development-mode": true}}
```

## Guardrails & Refusals
- `OS_PSEUDOREPLICATION`: duplicated biological IDs, or a group with fewer than two independent samples.
- `OS_INVALID_DESIGN`: missing condition or identifiers, or groups other than the declared two.
- `OS_ZERO_SEMANTICS`: observed log2 zeros in a complete matrix, which proDA would turn into missing values.
- Trap: declaring the wrong scale or zero policy; zero means missing in linear data and a value in log2 data.

## Outputs & Figures
- `tables/feature_table.csv`: one row per protein (log2fc, pvalue, padj, filtered_reason).
- `tables/engine_full.csv`: full proDA test table.
- `tables/fitted_log2_matrix.csv`: the log2 matrix given to proDA.
- `draft/analysis_audit.md`: settings and convergence of the run.
- Figures: volcano.
