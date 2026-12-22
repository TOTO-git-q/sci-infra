---
name: speckle-propeller
description: Test cell-type proportion differences between conditions across replicated biological samples with speckle propeller.
modality: [scrnaseq]
lane: R
empirical_hits: 19
---
## When to Use / Do Not Use
- Use: whether the share of a cell type differs between conditions, with several samples per condition.
- Use: annotated clusters from a completed annotation step.
- Do not use: expression differences within a cell type (use `muscat-pseudobulk`).
- Do not use: one sample per condition; cells are not replicates.

## Canonical Pipeline Position
`singler-annotate` --(SingleCellExperiment)--> **speckle-propeller** --(differential table)--> (none)
Pipelines: `CP-001-scrnaseq-core/seurat`, `CP-001-scrnaseq-core/bioconductor`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--sample-col` | required | - | biological sample column; the replicate unit |
| `--condition-col` | required | - | condition column compared across samples |
| `cluster-col` | required | - | shared flag: cell-type column |
| `from-run` | none | - | shared flag: upstream annotated run |

## Minimal Calling Example
```json
{"module": "speckle-propeller", "engine": "container", "args": {"sample-col": "sample", "condition-col": "condition"}}
```
Pass the upstream run as `from-run` and the cell-type column as `cluster-col`; these shared flags are not in the module's own flag declarations.

## Guardrails & Refusals
- `OS_INVALID_DESIGN`: fewer than two independent sample replicates per group.
- Trap: counting cells as replicates; the test uses one proportion per sample and cell type.
- Trap: reading a proportion shift as a change in cell number; proportions are compositional.

## Outputs & Figures
- `tables/differential.csv`: proportion differences per cell type with adjusted P.
- `qc/qc_results.csv`: QC rule results including replicate counts.
- Figures: proportion bar.
