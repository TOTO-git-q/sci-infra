---
name: aucell-score
description: Score gene-set activity per cell from a single-cell SingleCellExperiment with AUCell rankings and a user-supplied offline gene-set file.
modality: [multiomics, scrnaseq]
lane: R
empirical_hits: 29
---
## When to Use / Do Not Use
- Use: a SingleCellExperiment RDS and a user-licensed GMT, to score a pathway or marker set in each cell.
- Use: score distributions by cluster to see where a set is active.
- Do not use: a differential test of cells between conditions (use `muscat-pseudobulk`; cells are not replicates).
- Do not use: a sample-level score of bulk expression (use `gsva-score`).

## Canonical Pipeline Position
`(start)` --(SingleCellExperiment RDS or single-cell run)--> **aucell-score** --(AUC scores)--> report
Pipelines: `CP-001-scrnaseq-core/bioconductor`, `CP-051-multiomics-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--cluster-col` | required | - | grouping column for the score distributions |
| `--assay` | required | - | counts or logcounts; rankings are invariant to monotonic transforms |
| `--sets-file` | required | - | offline GMT; identifiers must match the features |
| `--sets-source` / `--sets-licence` / `--accept-licence` | required | - | declare provenance and permission for the file |
| `--auc-max-rank` | none | - | rank window; absent uses ceiling(0.05 * genes) |
| `--norm-auc` | TRUE | - | native AUC normalization |
| `--keep-zeroes-as-na` | FALSE | - | native zero handling |

## Minimal Calling Example
```json
{"module": "aucell-score", "engine": "container", "args": {"input": "/workspace/sce.rds", "cluster-col": "cluster", "assay": "logcounts", "sets-file": "/workspace/sets.gmt", "sets-source": "user-derived marker sets v1", "sets-licence": "own work", "accept-licence": "user-permitted"}}
```

## Guardrails & Refusals
- `OS_REFDATA_MISSING`: no `--sets-file`, or a gene-set collection that is not accepted offline (KEGG, PanglaoDB, DepMap).
- `OS_LICENCE_REQUIRED`: source and licence are not declared or permission is not acknowledged.
- `OS_CONFLICTING_PARAMETERS`: the gene-set source is declared twice with different values.
- Trap: treating per-cell scores as independent replicates in a group test.

## Outputs & Figures
- `tables/scores.csv`: AUC score per gene set and cell.
- `tables/sets_table.csv`: gene sets with sizes and matched genes.
- `objects/aucell.rds`: the AUCell result object.
- `objects/rankings.rds`: the cell rankings.
- Figures: AUC distributions, AUC heatmap.
