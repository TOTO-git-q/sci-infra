---
name: scvi-integrate
description: Learn a batch-corrected scVI latent space on CPU from raw counts, keeping original counts and clusters, with paired mixing diagnostics.
modality: [scrnaseq]
lane: py
empirical_hits: 54
---
## When to Use / Do Not Use
- Use: a clustered AnnData object from several technical batches in a Scanpy lane.
- Use: reusing a trained latent space for matched cells (`--latent-from-run`).
- Do not use: a Seurat object (use `seurat-integrate`) or a SingleCellExperiment (use `batchelor-integrate`).
- Do not use: more than 20000 cells or 400 epochs; the CPU lane refuses larger runs.

## Canonical Pipeline Position
`scanpy-cluster` --(AnnData)--> **scvi-integrate** --(AnnData)--> `scanvi-annotate` / `singler-annotate`
Pipelines: `CP-001-scrnaseq-core/scverse`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--batch-col` | required | - | technical batch, not an unexamined condition |
| `--cluster-col` | required | - | existing cluster column carried unchanged |
| `--max-epochs` | required | - | CPU training budget, at most 400 |
| `--n-neighbors` | required | - | graph neighbors on the latent space |
| `--n-latent` | 30 | 30 (13) | latent dimension |
| `--n-layers` | 2 | 2 (12) | hidden layers |
| `--gene-likelihood` | zinb | nb (3) | consensus differs from default, state it |
| `--dropout-rate` | 0.1 | 0.1 (4) | encoder and decoder dropout |

## Minimal Calling Example
```json
{"module": "scvi-integrate", "engine": "container", "args": {"batch-col": "sample", "cluster-col": "cluster", "max-epochs": 100, "n-neighbors": 15}}
```
Also pass the shared flags from-run (or input), species, annotation, sample-col and counts-layer; they are not in this module's own flag declarations.

## Guardrails & Refusals
- `OS_INVALID_DESIGN`: fewer than two declared batches.
- `OS_RESOURCE_LIMIT`: more than 400 epochs or more than 20000 cells.
- `OS_MISSING_REDUCTION`: no `scanpy-cluster` graph upstream for the paired diagnostics.
- `OS_RESULT_INCONSISTENT`: integration changed the carried cluster labels.
- Trap: using the latent space as expression; counts stay uncorrected, so test genes on counts with replicates.

## Outputs & Figures
- `tables/latent_coordinates.csv`: scVI latent coordinates per cell.
- `tables/batch_mixing.csv` and `tables/embedding_comparison.csv`: batch mixing before and after.
- `tables/training_history.csv`: loss per epoch.
- `objects/scvi_model`: trained model for `scanvi-annotate`.
- `results/scvi_integrate_results.json`: machine-readable run summary.
