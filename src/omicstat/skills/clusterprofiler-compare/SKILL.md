---
name: clusterprofiler-compare
description: Profile GO or user-supplied gene-set enrichment for several prespecified gene lists, with a shared universe only when their eligible populations are identical.
modality: [utility]
lane: R
empirical_hits: 25
---
## When to Use / Do Not Use
- Use: two or more named gene lists, each with its own eligible background, described in a manifest CSV.
- Use: lists from the same selectable population, to draw one comparison dot plot.
- Do not use: a single gene list (use `clusterprofiler-ora`).
- Do not use: a test of whether enrichment differs between lists; none is performed.

## Canonical Pipeline Position
`(start)` --(manifest of gene lists)--> **clusterprofiler-compare** --(enrichment_table)--> report
Pipelines: none; no corpus pipeline names this module.

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--manifest` | required | - | one row per list: group, genes, universe, population and selection rule |
| `--organism` | human | - | human uses org.Hs.eg.db, mouse uses org.Mm.eg.db |
| `--key-type` | ENTREZID | - | must match every list and universe |
| `--database` | GO | - | GO, or custom for a user-supplied GMT; KEGG and MSigDB are not bundled |
| `--ontology` | BP | all (2) | state the ontology; ALL needs an explicit `--pool` |
| `--min-size` | 10 | - | minimum set size |
| `--max-size` | 500 | - | maximum set size |
| `--top-n-per-group` | 5 | - | significant sets per list in the figure; display only |

## Minimal Calling Example
```json
{"module": "clusterprofiler-compare", "engine": "container", "args": {"manifest": "/workspace/lists.csv"}}
```

## Guardrails & Refusals
- `OS_INVALID_UNIVERSE`: a list has genes outside its universe, or equals its whole universe.
- `OS_INVALID_INPUT`: fewer than two named lists, or empty or duplicated IDs.
- `OS_MISSING_COLUMN`: the manifest lacks a required column, or a list file lacks `feature_id`.
- `OS_MISSING_PARAMETER`: ontology ALL without `--pool`.
- Trap: reading the comparison figure as a difference test; lists with different universes are tested separately.

## Outputs & Figures
- `tables/enrichment_full.csv`: every tested term per list (P, BH adjusted P within list and family).
- `tables/list_definitions.csv`: per-list input, background and effective denominators.
- `tables/test_families.csv`: testing family and adjustment scope per list.
- `qc/qc_results.csv`: universe and population rules.
- Figures: comparison dot plot, drawn only for a shared population.
