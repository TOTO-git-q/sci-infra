---
name: clusterprofiler-gsea
description: Run preranked GO or user-supplied gene-set enrichment with clusterProfiler on one full signed ranking of a directional contrast, in human or mouse.
modality: [bulk_rnaseq]
lane: R
empirical_hits: 78
---
## When to Use / Do Not Use
- Use: every finite gene ranked by a signed statistic of one contrast, with the metric and the positive direction named.
- Use: the ranked_list of `deseq2-wald`, passed on with `--from-run`.
- Do not use: a thresholded gene list (use `clusterprofiler-ora`).
- Do not use: an undirectional statistic such as an LRT or F value; it is refused.

## Canonical Pipeline Position
`deseq2-wald` --(ranked_list)--> **clusterprofiler-gsea** --(enrichment_table)--> report
Pipelines: `CP-006-bulk_rnaseq-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--ranked` / `--ranking-metric` / `--direction` | none | - | all three with direct input; the metric names the signed statistic |
| `--statistic-kind` | test_statistic | - | effect_size needs `--lfc-type` |
| `--organism` | human | - | human uses org.Hs.eg.db, mouse uses org.Mm.eg.db |
| `--key-type` | ENTREZID | - | must match the ranked IDs |
| `--database` | GO | - | GO, or custom for a user-supplied GMT; KEGG and MSigDB are not bundled |
| `--ontology` | BP | - | BP, CC, MF or ALL |
| `--min-size` | 10 | 10 (3) | minimum set size after rank intersection |
| `--max-size` | 500 | 500 (3) | maximum set size after rank intersection |
| `--exploratory-fdr` | off | - | also flags BH below 0.25, separate from the 0.05 inference |

## Minimal Calling Example
```json
{"module": "clusterprofiler-gsea", "engine": "container", "args": {"from-run": "<outdir of the deseq2-wald run>"}}
```

## Guardrails & Refusals
- `OS_RANKING_UNDIRECTIONAL`: the ranking metric has no signed direction.
- `OS_MISSING_PARAMETER`: direct input without metric and direction, or an effect-size ranking without `--lfc-type`.
- `OS_CONFLICTING_PARAMETERS`: the stated metric or direction disagrees with the upstream ranking metadata.
- `OS_INVALID_INPUT`: ranked IDs are empty or duplicated, or a score is not finite.
- Trap: ranking only significant genes; pass every finite gene without filtering.

## Outputs & Figures
- `tables/enrichment_full.csv`: every tested set (NES, P, BH adjusted P, core enrichment).
- `results/clusterprofiler_gsea_results.json`: counts, ranking metadata and settings.
- `qc/qc_results.csv`: ranking and set-size rules.
- Figures: dot plot, sign-split dot plot, ridge plot, enrichment curve of the top set.
