---
name: limma-array
description: Test one two-group contrast on normalized log2 microarray or other continuous intensity values with limma empirical Bayes moderated t statistics.
modality: [lipidomics_metabolomics, methylation, proteomics]
lane: R
empirical_hits: 24
---
## When to Use / Do Not Use
- Use: an already normalized log2 probe-by-array matrix and one prespecified target-vs-reference contrast.
- Use: normalized continuous methylation, metabolomics or proteomics intensities without dropout modelling.
- Do not use: raw RNA-seq counts (use `limma-voom` or `deseq2-wald`).
- Do not use: repeated measures on the same subject (use `limma-dupcor`).

## Canonical Pipeline Position
`(start)` --(matrix and samples files)--> **limma-array** --(feature_table)--> `clusterprofiler-ora` / `fgsea-prerank`
Pipelines: `CP-026-proteomics-core`, `CP-046-lipidomics_metabolomics-core`, `CP-055-methylation-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--reference` / `--target` | required | - | levels of `--condition`; fix before seeing results |
| `--platform` | required | - | agilent or other |
| `--controls-removed` | off | - | declare control probes removed, or give `--control-ids` |
| `--trend` / `--robust` | auto | - | auto applies the Agilent preset; other platforms must set both |
| `--covariates` | none | - | fixed-effect factors |
| `--alpha` | 0.05 | padj 0.05 (5) | BH level of the reported calls |
| `--min-effect-fc` | 1 | - | linear fold change above 1 tests a minimum effect with treat |

## Minimal Calling Example
```json
{"module": "limma-array", "engine": "container", "args": {"matrix": "/workspace/normalized_log2.csv", "samples": "/workspace/samples.csv", "reference": "control", "target": "treated", "platform": "agilent", "controls-removed": true}}
```

## Guardrails & Refusals
- `OS_MISSING_PARAMETER`: neither `--control-ids` nor `--controls-removed`, or `--above-background` without `--background-k`.
- `OS_CONFLICTING_PARAMETERS`: `--control-ids` and `--controls-removed` together.
- `OS_INVALID_INPUT`: the annotation or technical-ID table has duplicated or empty feature IDs.
- `OS_QC_BLOCKER`: fewer than 100 probes remain after filtering.
- Trap: passing unnormalized or linear-scale intensities; the module does not normalize or log-transform.

## Outputs & Figures
- `tables/feature_table.csv`: one row per tested probe (log2fc, pvalue, padj).
- `tables/limma_full.csv`: full limma table with moderated t statistics.
- `tables/direction_summary.csv`: counts of up, down and not significant features.
- `qc/qc_results.csv`: replicate, filter and design rules.
- Figures: volcano, MD plot.
