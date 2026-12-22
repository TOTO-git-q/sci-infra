---
name: limma-voom
description: Test one prespecified two-group contrast on raw bulk RNA-seq counts with voom precision weights and limma empirical Bayes moderated t statistics.
modality: [bulk_rnaseq]
lane: R
empirical_hits: 59
---
## When to Use / Do Not Use
- Use: raw integer counts with a linear-model design and one prespecified target-vs-reference contrast.
- Use: noisy samples where explicit sample quality weights are wanted (`--sample-weights`).
- Do not use: a repeated-measures design with a subject block (use `limma-dupcor`).
- Do not use: already normalized log2 microarray values (use `limma-array`).

## Canonical Pipeline Position
`deseq2-qc` --(count_matrix, sample_table)--> **limma-voom** --(feature_table)--> report
Pipelines: `CP-006-bulk_rnaseq-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--reference` / `--target` | required | - | levels of `--condition`; fix before seeing results |
| `--covariates` | none | - | fixed-effect factors, e.g. batch |
| `--interface` | voomLmFit | - | legacy reproduces voom plus lmFit |
| `--sample-weights` | off | voomwithqualityweights (2) | estimates sample quality weights |
| `--min-count` | 10 | - | filterByExpr minimum count |
| `--alpha` | 0.05 | padj 0.05 (15) | BH level of the reported calls |
| `--min-effect-fc` | 1 | - | linear fold change above 1 tests a minimum effect with treat |

## Minimal Calling Example
```json
{"module": "limma-voom", "engine": "container", "args": {"from-run": "<outdir of the deseq2-qc run>", "reference": "control", "target": "treated"}}
```

## Guardrails & Refusals
- `OS_INVALID_INPUT`: counts are not nonnegative integers, or fewer than 100 features support the voom trend.
- `OS_QC_BLOCKER`: fewer than 100 genes remain after filterByExpr.
- `OS_INVALID_RESULT`: sample quality weights were requested but not returned for every sample.
- `OS_MISSING_PARAMETER`: neither `--counts` with `--samples` nor `--from-run` is given.
- Trap: filtering by fold change after testing; use `--min-effect-fc` to test against a minimum effect.

## Outputs & Figures
- `tables/feature_table.csv`: one row per tested feature (log2fc, pvalue, padj).
- `tables/limma_full.csv`: full limma table with moderated t statistics.
- `tables/direction_summary.csv`: counts of up, down and not significant features.
- `qc/qc_results.csv`: replicate, filter and design rules.
- Figures: volcano, MD plot, voom mean-variance trend, MDS.
