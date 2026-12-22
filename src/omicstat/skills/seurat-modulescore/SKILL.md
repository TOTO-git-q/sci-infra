---
name: seurat-modulescore
description: Score user-supplied gene sets per cell with Seurat AddModuleScore on the normalized assay of a clustered Seurat object.
modality: [scrnaseq, spatial]
lane: R
empirical_hits: 91
---
## When to Use / Do Not Use
- Use: a gene set from an offline GMT file scored per cell as a mean-expression module (cell-cycle or signature scores).
- Use: scoring against a Seurat object that already has clusters.
- Do not use: ranking-based activity scores (use `aucell-score`) or ranked-list enrichment (use `fgsea-prerank`).
- Do not use: gene-set collections KEGG, CADD, PanglaoDB or DepMap; none are bundled or accepted undeclared.

## Canonical Pipeline Position
`seurat-cluster` --(Seurat)--> **seurat-modulescore** --(Seurat)--> (none)
Pipelines: `CP-001-scrnaseq-core/seurat`, `CP-021-spatial-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--gene-sets` | required | - | offline GMT with name and source in the first two columns |
| `--set-organism` | required | - | must match the organism of the chain |
| `--ctrl` | 100 | 100 (2) | control genes per matched feature |
| `--nbin` | 24 | - | expression bins for the control pool |
| `--slot` | data | - | expression slot scored |
| `--name` | Cluster | - | prefix of the score columns |
| `--k` | false | - | true needs a DoKMeans object in `--kmeans-object` |

## Minimal Calling Example
```json
{"module": "seurat-modulescore", "engine": "container", "args": {"from-run": "<outdir of the seurat-cluster run>", "gene-sets": "/workspace/data/signatures.gmt", "set-organism": "Homo_sapiens"}}
```

## Guardrails & Refusals
- `OS_INVALID_PARAMETER`: the gene-set organism differs from the chain organism.
- `OS_INVALID_INPUT`: a GMT row lacks name, source or features, or set names repeat.
- `OS_REFDATA_MISSING`: a prohibited gene-set collection is supplied.
- `OS_MISSING_PARAMETER`: `--k true` without `--kmeans-object`.
- Trap: testing module scores between conditions cell by cell; cells are not replicates (use `muscat-pseudobulk`).

## Outputs & Figures
- `tables/module_scores.csv`: one score column per gene set and cell.
- `objects/seurat.rds` and `objects/handoff.json`: Seurat object with scores and its handoff record.
- `results/results.json`: machine-readable run summary.
- `qc/qc_results.csv`: QC rule results.
