---
name: cellchat-communication
description: Infer ligand-receptor communication between annotated cell groups with CellChat from a single-cell object and a chosen database subset.
modality: [scrnaseq]
lane: R
empirical_hits: 83
---
## When to Use / Do Not Use
- Use: annotated clusters in one dataset and the question which ligand-receptor pairs link them.
- Use: a human or mouse CellChat database subset chosen before the run (`--db-subset`).
- Do not use: differential communication between conditions; this single-network route is descriptive.
- Do not use: replicated condition inference on expression (use `muscat-pseudobulk`).

## Canonical Pipeline Position
`singler-annotate` --(SingleCellExperiment)--> **cellchat-communication** --(communication table)--> (none)
Pipelines: `CP-001-scrnaseq-core/seurat`, `CP-001-scrnaseq-core/bioconductor`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--db-species` | required | - | human or mouse database |
| `--db-subset` | required | - | Secreted Signaling, ECM-Receptor, Cell-Cell Contact, Non-protein Signaling or all |
| `--sample-col` | samples | - | column used to verify cell-level grouping |
| `cluster-col` | required | - | shared flag: annotated group column |
| `from-run` | none | - | shared flag: upstream single-cell run |

## Minimal Calling Example
```json
{"module": "cellchat-communication", "engine": "container", "args": {"db-species": "human", "db-subset": "Secreted Signaling"}}
```
Pass the upstream run as `from-run` and the group column as `cluster-col`; these shared flags are not in the module's own flag declarations.

## Guardrails & Refusals
- `OS_PSEUDOREPLICATION`: the grouping column is sample-level, or a dataset or alternate-group comparison is requested.
- `OS_MISSING_DEPENDENCY`: the pinned CellChat lacks projectData; use unprojected expression.
- Trap: reading communication probabilities as tests between conditions; they describe one pooled network.

## Outputs & Figures
- `tables/communication.csv`: inferred ligand-receptor interactions between cell groups.
- `tables/communication_fast.csv`: compact interaction summary.
- `objects/native.rds`: native CellChat object.
- `qc/qc_results.csv`: QC rule results.
