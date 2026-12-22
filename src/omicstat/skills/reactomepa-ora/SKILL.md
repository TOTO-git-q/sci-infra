---
name: reactomepa-ora
description: Test Reactome pathways for over-representation in a selected Entrez list against an explicit eligible background, using a frozen offline annotation snapshot.
modality: [utility]
lane: R
empirical_hits: 4
---
## When to Use / Do Not Use
- Use: a selected Entrez ID list and the full list of genes eligible for selection, tested against Reactome.
- Use: human, mouse, rat, C. elegans or yeast annotation declared with `--organism`.
- Do not use: GO terms or a user gene-set file (use `clusterprofiler-ora`).
- Do not use: a full ranked list (use `fgsea-prerank`).

## Canonical Pipeline Position
`(start)` --(selected and universe CSV files)--> **reactomepa-ora** --(enrichment_table)--> report
Pipelines: none; no corpus pipeline names this module.

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--input` / `--universe` | required | - | selected Entrez IDs and the eligible background |
| `--selection-rule` | required | - | prespecified selection and assay eligibility |
| `--organism` | required | - | species of the frozen annotation |
| `--universe-policy` | required | - | strict refuses annotation loss; annotated-intersection intersects explicitly |
| `--min-size` / `--max-size` | required | - | set sizes after intersection with the background |
| `--alpha` | required | - | BH reporting threshold |
| `--refdata-id` | required | - | registry ID; with `--refdata-registry`, `--refdata-input`, `--refdata-provenance` |
| `--development-mode` | off | - | explicit run switch; without it the run stops |

## Minimal Calling Example
```json
{"module": "reactomepa-ora", "engine": "container", "args": {"input": "/workspace/selected.csv", "universe": "/workspace/universe.csv", "id-column": "gene_id", "selection-rule": "padj < 0.05 among genes tested in the assay", "organism": "human", "universe-policy": "annotated-intersection", "min-size": 5, "max-size": 500, "alpha": 0.05, "top-n": 12, "refdata-id": "reactome_gene_sets", "refdata-registry": "/workspace/registry.json", "refdata-input": "/workspace/snapshot.json", "refdata-provenance": "/workspace/provenance.json", "journal": "nature", "seed": 20260925, "development-mode": true}}
```

## Guardrails & Refusals
- `OS_INVALID_UNIVERSE`: selected genes are not a proper subset of the universe, or unannotated genes under the strict policy.
- `OS_REFDATA_MISSING`: the registry has no entry for `--refdata-id`.
- `OS_REFDATA_MISMATCH`: the resource is registered for another consumer.
- Trap: using all annotated genes as the universe when only expressed genes could be selected.

## Outputs & Figures
- `tables/enrichment_table.csv`: every tested pathway (P, BH adjusted P, overlap).
- `tables/input_mapping.csv`: selected and universe IDs mapped to the annotation.
- `tables/effective_memberships.csv`: pathway memberships after intersection.
- `qc/qc_results.csv`: annotation loss and null-result rules.
- Figures: pathway dot plot (omitted when no pathway passes).
