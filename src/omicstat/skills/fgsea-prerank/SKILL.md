---
name: fgsea-prerank
description: Run fast preranked gene-set enrichment with fgsea on one full signed ranked gene list against an offline or user-supplied gene-set collection.
modality: [bulk_rnaseq, lipidomics_metabolomics, methylation, proteomics, scrnaseq, spatial]
lane: R
empirical_hits: 107
---
## When to Use / Do Not Use
- Use: a full ranked list with a named signed statistic and a stated direction of the positive end.
- Use: a ranked_list handed on by `deseq2-wald` or another differential module.
- Do not use: a thresholded gene list (use `clusterprofiler-ora`).
- Do not use: an unsigned ranking such as an LRT or F statistic; it is refused.

## Canonical Pipeline Position
`deseq2-wald` --(ranked_list)--> **fgsea-prerank** --(enrichment_table)--> report
Pipelines: `CP-001-scrnaseq-core/seurat`, `CP-006-bulk_rnaseq-core`, `CP-021-spatial-core`, `CP-026-proteomics-core`, `CP-046-lipidomics_metabolomics-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--ranked-list` / `--from-run` | none | - | a signed ranking file, or an upstream run with a ranked_list |
| `--rank-metric` | wald_stat | - | name of the statistic; `other` needs `--metric-name` |
| `--direction` | none | - | meaning of a positive score; required with `--ranked-list` |
| `--collection` | msigdb_collections | msigdb hallmark (5) | registered collection ID, or user with `--gene-sets` |
| `--min-size` | 15 | 15 (2) | minimum set size after rank intersection |
| `--max-size` | 500 | 500 (2) | maximum set size after rank intersection |
| `--alpha` | 0.05 | fdr 0.05 (12) | BH level of the reported calls |

## Minimal Calling Example
```json
{"module": "fgsea-prerank", "engine": "container", "args": {"from-run": "<outdir of the deseq2-wald run>"}}
```

## Guardrails & Refusals
- `OS_RANKING_UNDIRECTIONAL`: the ranking has no signed direction, for example an LRT statistic.
- `OS_MISSING_PARAMETER`: neither `--ranked-list` nor `--from-run`, or `--rank-metric other` without `--metric-name`.
- `OS_CONFLICTING_PARAMETERS`: `--rank-metric` disagrees with the ranked_list metadata.
- `OS_EMPTY_DATA`: no gene set remains after rank intersection and size limits.
- Trap: ranking by a thresholded or significance-filtered list; pass every finite gene.

## Outputs & Figures
- `tables/enrichment_table.csv`: one row per tested set (NES, P, BH adjusted P, leading edge).
- `results/fgsea_prerank_results.json`: counts, settings and package versions.
- `qc/qc_results.csv`: overlap, direction and size rules.
- Figures: enrichment curve, NES bar plot.
