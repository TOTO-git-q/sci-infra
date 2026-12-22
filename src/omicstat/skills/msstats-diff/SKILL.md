---
name: msstats-diff
description: Test two-condition protein abundance from label-free feature-level proteomics with the MSstats linear model and declared biological replication.
modality: [proteomics]
lane: R
empirical_hits: 12
---
## When to Use / Do Not Use
- Use: a canonical MSstats long table of label-free feature-level intensities with a declared replicate design.
- Use: independent or paired biological replicates compared as a target-vs-reference contrast.
- Do not use: abundance with intensity-dependent dropout modelled explicitly (use `proda-diff`).
- Do not use: TMT or isotope-labelled designs, or a protein-level matrix (use `limma-array`).

## Canonical Pipeline Position
`(start)` --(MSstats long table)--> **msstats-diff** --(feature_table)--> `clusterprofiler-ora`
Pipelines: `CP-026-proteomics-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--design` | required | - | independent or paired biological replicates |
| `--reference` / `--target` | required | - | conditions of the contrast; fix before seeing results |
| `--normalization` | required | equalize medians (1) | none, equalizeMedians or quantile; state the choice |
| `--censored-int` | required | - | which intensities are censored: NA, 0 or none |
| `--mb-impute` | required | - | model-based imputation decision; true needs a censoring policy |
| `--feature-id-type` | required | - | declared protein identifier namespace |
| `--alpha` | 0.05 | padj 0.05 (2) | BH display threshold; it does not refit |
| `--development-mode` | off | - | explicit run switch; without it the run stops |

## Minimal Calling Example
```json
{"module": "msstats-diff", "engine": "container", "args": {"input": "/workspace/msstats_long.csv", "design": "independent", "reference": "A", "target": "B", "normalization": "none", "censored-int": "NA", "mb-impute": "false", "feature-id-type": "UniProt", "development-mode": true}}
```

## Guardrails & Refusals
- `OS_PSEUDOREPLICATION`: a condition has one biological replicate.
- `OS_UNSUPPORTED_INPUT`: heavy-labelled or TMT input.
- `OS_AMBIGUOUS_FEATURE`: a peptide maps to more than one protein.
- `OS_INVALID_INPUT`: duplicated feature rows or negative intensities.
- Trap: counting technical runs of one sample as replicates; the design must state the biological relationship.

## Outputs & Figures
- `tables/feature_table.csv`: one row per protein (log2fc, pvalue, padj).
- `tables/engine_full.csv`: full MSstats comparison table.
- `tables/protein_level.csv`: summarized protein-level abundances.
- `draft/analysis_audit.md`: settings and denominators of the run.
- Figures: volcano.
