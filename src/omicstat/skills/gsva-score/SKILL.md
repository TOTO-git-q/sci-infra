---
name: gsva-score
description: Score gene sets per sample from continuous expression with GSVA or ssGSEA and hand the score matrix on; no group inference is run on the scores.
modality: [bulk_rnaseq, clinical_survival, other]
lane: R
empirical_hits: 95
---
## When to Use / Do Not Use
- Use: one pathway score per sample from normalized expression, for display or as a covariate.
- Use: `--method ssgsea` for single-sample rank-based scores without a kernel.
- Do not use: a group test on the scores (refused; test genes with `limma-camera` or `deseq2-wald`).
- Do not use: raw counts with ssGSEA; counts need `--method gsva` with an explicit Poisson kernel.

## Canonical Pipeline Position
`deseq2-wald` --(expression_matrix)--> **gsva-score** --(score matrix)--> `survival-expr`
Pipelines: `CP-006-bulk_rnaseq-core`, `CP-031-clinical_survival-core`, `CP-041-other-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--input-scale` | required | - | declare vst, logcpm, normalized_array or counts |
| `--method` | gsva | ssgsea (30) | state the method; the corpus majority differs from the default |
| `--ssgsea-alpha` | 0.25 | - | rank weight exponent; ssgsea only |
| `--ssgsea-normalize` | true | - | range normalisation within the run; ssgsea only |
| `--kcdf` | auto | gaussian (3) | auto picks Gaussian below 200 samples; gsva only |
| `--collection` | msigdb_collections | - | registered collection ID, or user with `--gene-sets` |
| `--min-size` | 5 | 5 (2) | minimum set size after ID intersection |
| `--max-size` | 500 | - | maximum set size after ID intersection |

## Minimal Calling Example
```json
{"module": "gsva-score", "engine": "container", "args": {"from-run": "<outdir of the deseq2-wald run>", "input-scale": "vst"}}
```

## Guardrails & Refusals
- `OS_OWNER_DECISION_PENDING`: `--reference`, `--target` or `--covariates` asks for inference on the scores.
- `OS_INVALID_PARAMETER`: counts without an explicit Poisson kernel, or ssGSEA on counts.
- `OS_CONFLICTING_PARAMETERS`: `--kcdf` with `--method ssgsea`, or ssGSEA flags with `--method gsva`.
- `OS_EMPTY_DATA`: no set remains after ID intersection and size limits.
- Trap: comparing ssGSEA scores across runs; normalisation makes them comparable only within one run.

## Outputs & Figures
- `tables/scores.csv`: one score per set and sample.
- `tables/gene_set_sizes.csv`: per-set sizes with the exclusion reason.
- `results/gsva_score_results.json`: method, settings and counts.
- `qc/qc_results.csv`: rules GV-01..GV-06.
- Figures: score heatmap, score by group.
