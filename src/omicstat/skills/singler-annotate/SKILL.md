---
name: singler-annotate
description: Assign reference-based cell-type labels to cells or clusters with SingleR against a labelled SingleCellExperiment reference.
modality: [multiomics, scrnaseq]
lane: R
empirical_hits: 62
---
## When to Use / Do Not Use
- Use: a clustered single-cell object plus a labelled reference of the same species and tissue.
- Use: per-cell or per-cluster labels (`--unit`) with score tables for review.
- Do not use: annotation from a hand-written marker panel (use `scanpy-annotate`).
- Do not use: label transfer inside a trained scVI model (use `scanvi-annotate`).

## Canonical Pipeline Position
`seurat-cluster` / `seurat-integrate` --(Seurat)--> **singler-annotate** --(SingleCellExperiment)--> `seurat-markers` / `muscat-pseudobulk` / `speckle-propeller` / `cellchat-communication`
`scran-cluster` / `batchelor-integrate` --(SingleCellExperiment)--> **singler-annotate** --(SingleCellExperiment)--> `scran-markers`
Pipelines: `CP-001-scrnaseq-core/seurat`, `CP-001-scrnaseq-core/bioconductor`, `CP-001-scrnaseq-core/scverse`, `CP-051-multiomics-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--reference` | required | - | labelled SingleCellExperiment RDS with normalized logcounts |
| `--reference-name` / `--reference-version` | required | immgen (4) | identity of the reference; recorded in Methods |
| `--reference-label-col` | required | - | reference label column; sets label granularity |
| `--species` | required | - | species shared by test data and reference |
| `--unit` | cell | - | cell or cluster annotation |
| `--de-method` | classic | - | wilcox or t suit single-cell references |
| `--fine-tune` | true | - | fine-tuning of top assignments |
| `--nmads` | 3 | - | outlier threshold that prunes weak labels |

## Minimal Calling Example
```json
{"module": "singler-annotate", "engine": "container", "args": {"reference": "/workspace/data/reference_sce.rds", "reference-name": "<reference dataset name>", "reference-version": "<reference version>", "reference-label-col": "label", "species": "human"}}
```
Pass the upstream run as `from-run`; the shared input flags are not listed in this module's own flag declarations.

## Guardrails & Refusals
- `OS_INVALID_INPUT`: reference is not a SingleCellExperiment, has fewer than two labels, lacks logcounts, or shares no features.
- `OS_CONFLICTING_PARAMETERS`: pruning thresholds are requested instead of per-cell pruning decisions.
- `OS_MISSING_DEPENDENCY`: a recipe needs a package missing from the locked image.
- Trap: treating predicted labels as ground truth; a mismatched reference tissue yields confident wrong labels.

## Outputs & Figures
- `tables/annotations.csv`: label, scores and pruned label per cell.
- `tables/cluster_labels.csv`: label summary per cluster.
- `tables/scores.csv`: score matrix across reference labels.
- `results/singler_annotate_results.json`: machine-readable run summary.
- Figures: scores, cluster_labels.
