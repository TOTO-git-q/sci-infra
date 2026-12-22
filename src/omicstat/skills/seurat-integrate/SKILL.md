---
name: seurat-integrate
description: Correct batch structure in the PCA reduction of a clustered Seurat object with Harmony, CCA or RPCA, then recluster and re-embed.
modality: [multiomics, scrnaseq]
lane: R
empirical_hits: 153
---
## When to Use / Do Not Use
- Use: a clustered Seurat object whose cells come from several technical batches (`--batch-col`).
- Use: Seurat v5 anchor integration (`CCAIntegration`, `RPCAIntegration`) or Harmony (`RunHarmony`, `HarmonyIntegration`).
- Do not use: one batch only, or a biological condition as the batch column; it removes the signal of interest.
- Do not use: condition-level differential expression on the result (use `muscat-pseudobulk`); raw counts stay uncorrected.

## Canonical Pipeline Position
`seurat-cluster` --(Seurat)--> **seurat-integrate** --(Seurat)--> `singler-annotate`
Pipelines: `CP-001-scrnaseq-core/seurat`, `CP-051-multiomics-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--method` | required | cca (20), rpca (7) | RunHarmony, HarmonyIntegration, CCAIntegration or RPCAIntegration; state it |
| `--batch-col` | required | - | technical batch column; layer routes take exactly one |
| `--dims` | required | 30 (6) | corrected PCs used for graph and UMAP; state it |
| `--neighbors` / `--umap-neighbors` | required | - | graph and UMAP neighbor counts |
| `--resolution` | required | - | cluster granularity on the corrected reduction |
| `--integrate-k-anchor` | 5 | - | anchor neighbors; CCA and RPCA routes only |
| `--sigma` | 0.1 | - | Harmony soft clustering width; Harmony routes only |
| `--harmony-project-dim` | TRUE | - | RunHarmony only; project loadings onto corrected PCs |

## Minimal Calling Example
```json
{"module": "seurat-integrate", "engine": "container", "args": {"from-run": "<outdir of the seurat-cluster run>", "method": "CCAIntegration", "batch-col": "stim", "dims": 30, "neighbors": 20, "umap-neighbors": 30, "resolution": 0.5}}
```

## Guardrails & Refusals
- `OS_INVALID_PARAMETER`: a layer route (HarmonyIntegration, CCAIntegration, RPCAIntegration) gets several batch columns or a non-RNA assay.
- `OS_MISSING_COLUMN`: the batch covariate is absent from the metadata.
- `OS_MISSING_PARAMETER`: neither `--input` nor `--from-run` is given.
- Trap: reading integrated embeddings as expression; only the reduction is corrected.

## Outputs & Figures
- `tables/harmony.csv`: corrected embedding of the Harmony routes; `tables/integrated_embeddings.csv` for CCA and RPCA.
- `tables/batch_clusters.csv`: cells per batch and cluster after integration.
- `objects/seurat.rds` and `objects/handoff.json`: integrated Seurat object and its handoff record.
- `qc/qc_results.csv`: QC rule results.
- Figures: integration_before, integration_after, integration_cluster, integration_sample.
