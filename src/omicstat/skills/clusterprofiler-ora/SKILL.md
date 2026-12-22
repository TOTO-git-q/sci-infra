---
name: clusterprofiler-ora
description: Test GO or user-supplied gene sets for over-representation in a thresholded gene list against an explicit eligible background, in human or mouse.
modality: [atac_chip, bulk_rnaseq, methylation, proteomics, scrnaseq, spatial]
lane: R
empirical_hits: 170
---
## When to Use / Do Not Use
- Use: a selected gene list plus the full list of genes that were eligible for selection (`--input`, `--universe`).
- Use: the feature_table of a differential module; finite padj rows define the universe (`--from-run`).
- Do not use: a full ranked list without a threshold (use `clusterprofiler-gsea` or `fgsea-prerank`).
- Do not use: a background that is the whole genome when only expressed genes could be selected.

## Canonical Pipeline Position
`deseq2-wald` / `edger-qlf` --(feature_table)--> **clusterprofiler-ora** --(enrichment_table)--> report
Pipelines: `CP-001-scrnaseq-core/seurat`, `CP-006-bulk_rnaseq-core`, `CP-016-atac_chip-core`, `CP-021-spatial-core`, `CP-026-proteomics-core`, `CP-055-methylation-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--input` / `--universe` / `--selection-rule` | none | - | all three with direct input; the rule states selection and eligibility |
| `--organism` | human | - | human uses org.Hs.eg.db, mouse uses org.Mm.eg.db |
| `--key-type` | ENTREZID | - | must match the IDs of both files |
| `--database` | GO | - | GO, or custom for a user-supplied GMT; KEGG and MSigDB are not bundled |
| `--ontology` | BP | bp (4) | state the ontology; ALL needs an explicit `--pool` |
| `--alpha` | 0.05 | padj 0.05 (32) | BH level of the separate flag and figure |
| `--min-size` | 10 | - | minimum set size |
| `--max-size` | 500 | - | maximum set size |
| `--simplify` | off | - | adds a Wang-simplified display table |

## Minimal Calling Example
```json
{"module": "clusterprofiler-ora", "engine": "container", "args": {"from-run": "<outdir of the deseq2-wald run>"}}
```

## Guardrails & Refusals
- `OS_INVALID_UNIVERSE`: a selected gene is outside the universe, or the selection is the whole universe.
- `OS_MISSING_PARAMETER`: direct input without `--universe` or `--selection-rule`, or ontology ALL without `--pool`.
- `OS_CONFLICTING_PARAMETERS`: `--from-run` with `--universe`, or `--pool` without ontology ALL.
- `OS_INVALID_PARAMETER`: `--key-type` is not supported by the OrgDb of `--organism`.
- Trap: Ensembl or symbol IDs with the default `--key-type ENTREZID`; most genes then fall outside the annotation.

## Outputs & Figures
- `tables/enrichment_full.csv`: every tested term (GeneRatio, BgRatio, P, BH adjusted P, test family).
- `tables/test_families.csv`: effective input and background per testing family.
- `tables/enrichment_full_symbols.csv`: the same terms with gene symbols.
- `qc/qc_results.csv`: universe, mapping and family rules.
- Figures: dot plot of the top terms.
