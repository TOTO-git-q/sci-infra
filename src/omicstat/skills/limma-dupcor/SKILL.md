---
name: limma-dupcor
description: Test one two-group contrast with correlated samples on arrays or raw RNA counts using limma duplicateCorrelation with a prespecified subject block.
modality: [methylation]
lane: R
empirical_hits: 21
---
## When to Use / Do Not Use
- Use: repeated measures, paired designs or donors with several samples, with the block column known before analysis.
- Use: either normalized log2 array values (`--mode array`) or uncorrected integer RNA counts (`--mode rna`).
- Do not use: independent samples without a block (use `limma-voom` or `limma-array`).
- Do not use: a technical batch as the block unless a rationale is given (put batch in `--covariates`).

## Canonical Pipeline Position
`(start)` --(matrix or counts, samples files)--> **limma-dupcor** --(feature_table)--> report
Pipelines: `CP-055-methylation-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--mode` | required | - | array for normalized log2 values, rna for raw counts |
| `--reference` / `--target` | required | - | levels of `--condition`; fix before seeing results |
| `--block` | required | - | sample-table column identifying the correlated unit |
| `--block-description` | required | - | plain-language meaning of the block |
| `--platform` | none | - | required in array mode |
| `--covariates` | none | - | fixed effects, e.g. batch |
| `--alpha` | 0.05 | fdr 0.05 (5) | BH level of the reported calls |

## Minimal Calling Example
```json
{"module": "limma-dupcor", "engine": "container", "args": {"mode": "array", "matrix": "/workspace/normalized_log2.csv", "samples": "/workspace/samples.csv", "reference": "baseline", "target": "followup", "block": "subject", "block-description": "repeated samples of one subject", "platform": "agilent"}}
```

## Guardrails & Refusals
- `OS_MISSING_PARAMETER`: array mode without `--platform`, or a technical block without `--block-rationale`.
- `OS_CONFLICTING_PARAMETERS`: `--matrix` with `--mode rna`, or `--counts` with `--mode array`.
- `OS_INVALID_INPUT`: RNA mode with corrected or non-integer counts, or a non-finite array matrix.
- `OS_INVALID_RESULT`: duplicateCorrelation returned a nonfinite or boundary consensus.
- Trap: a block that is confounded with the condition leaves no within-block contrast to estimate.

## Outputs & Figures
- `tables/feature_table.csv`: one row per tested feature (log2fc, pvalue, padj).
- `tables/limma_full.csv`: full limma table with moderated t statistics.
- `tables/direction_summary.csv`: counts of up, down and not significant features.
- `qc/qc_results.csv`: block, filter and design rules.
- Figures: volcano, MD plot.
