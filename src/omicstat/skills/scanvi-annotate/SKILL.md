---
name: scanvi-annotate
description: Transfer cell labels from a labelled reference to unlabelled cells with scANVI initialized from a verified scVI run on CPU.
modality: [scrnaseq]
lane: py
empirical_hits: 15
---
## When to Use / Do Not Use
- Use: a completed `scvi-integrate` run, labels for reference cells and one reserved category for query cells.
- Use: per-cell label probabilities with a stated confidence cut (`--min-confidence`).
- Do not use: a hand-written marker panel (use `scanpy-annotate`) or an R reference (use `singler-annotate`).
- Do not use: runs above 20000 cells or 400 epochs; the CPU lane refuses them.

## Canonical Pipeline Position
`scvi-integrate` --(AnnData with trained model)--> **scanvi-annotate** --(AnnData)--> (none)
Pipelines: `CP-001-scrnaseq-core/scverse`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--labels-col` | required | - | reference labels incl. the unlabeled category |
| `--unlabeled-category` | required | - | exact label reserved for query cells |
| `--cluster-col` | required | - | cluster column for the label crosstab |
| `--max-epochs` | required | - | CPU training budget, at most 400 |
| `--min-confidence` | required | - | display and QC cut; labels are still kept |
| `--prediction-col` | scanvi_label | - | new column; observed labels are never overwritten |
| `--batch-size` | 128 | - | training and inference minibatch |

## Minimal Calling Example
```json
{"module": "scanvi-annotate", "engine": "container", "args": {"labels-col": "cell_type", "unlabeled-category": "Unknown", "cluster-col": "cluster", "max-epochs": 50, "min-confidence": 0.7}}
```
Also pass the shared flags from-run (the `scvi-integrate` run), species, annotation, sample-col and counts-layer; they are not in this module's own flag declarations.

## Guardrails & Refusals
- `OS_MISSING_PARAMETER`: no upstream `scvi-integrate` run is supplied.
- `OS_HANDOFF_MISMATCH`: the upstream is not scvi-integrate, the model is missing, or feature identifiers differ.
- `OS_INVALID_DESIGN`: no unlabeled category, fewer than two labels, or a label with fewer than two reference cells.
- `OS_RESOURCE_LIMIT`: more than 400 epochs or more than 20000 cells.
- Trap: treating predicted labels as ground truth; low-confidence cells keep a label and need review.

## Outputs & Figures
- `tables/annotations.csv`: predicted label and confidence per cell.
- `tables/label_probabilities.csv`: probability per label and cell.
- `tables/cluster_annotation_crosstab.csv`: clusters against predicted labels.
- `objects/scanvi_model`: trained scANVI model.
