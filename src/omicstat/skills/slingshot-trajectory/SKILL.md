---
name: slingshot-trajectory
description: Infer cluster lineages and pseudotime on a reduced-dimension embedding with Slingshot, optionally testing genes with tradeSeq.
modality: [scrnaseq]
lane: R
empirical_hits: 23
---
## When to Use / Do Not Use
- Use: a clustered SingleCellExperiment with a reduced-dimension embedding and a known early cluster.
- Use: gene associations along lineages (`--fit-gam true`).
- Do not use: a Seurat chain with UMAP graph learning (use `monocle3-trajectory`).
- Do not use: cells without clusters or an embedding; run `scran-cluster` first.

## Canonical Pipeline Position
`scran-cluster` --(SingleCellExperiment)--> **slingshot-trajectory** --(pseudotime table)--> (none)
Pipelines: `CP-001-scrnaseq-core/bioconductor`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--start-cluster` | required | - | known early cluster, or auto for unsupervised rooting |
| `--fit-gam` | true | - | tradeSeq GAM fit behind the association table |
| `--trajectory-rds` | none | - | optional cached native Slingshot object to reuse |
| `cluster-col` | required | - | shared flag: cluster column |
| `reduced-dim` | required | - | embedding used for lineages, e.g. `PCA` |

## Minimal Calling Example
```json
{"module": "slingshot-trajectory", "engine": "container", "args": {"start-cluster": "1", "reduced-dim": "PCA"}}
```
Pass the upstream run as `from-run` plus `cluster-col`; these shared flags are not in the module's own flag declarations.

## Guardrails & Refusals
- `OS_MISSING_COLUMN`: the requested embedding is absent.
- `OS_INVALID_INPUT`: a reused trajectory embedding differs from the input embedding or its cell order.
- Trap: the start cluster fixes the lineage direction; an unsupervised start is a guess, not a finding.

## Outputs & Figures
- `tables/pseudotime.csv`: pseudotime per cell and lineage.
- `tables/association.csv`: genes associated with the lineages.
- `objects/native.rds`: native Slingshot object.
- `qc/qc_results.csv`: QC rule results.
