---
name: scanpy-annotate
description: Name clusters descriptively from a user-supplied marker panel and explicit label map, leaving unassigned clusters unresolved.
modality: [scrnaseq]
lane: py
empirical_hits: 17
---
## When to Use / Do Not Use
- Use: a clustered AnnData object and a marker panel (JSON of types, genes, lineage and order).
- Use: an explicit cluster-to-label map (`--label-map`); unmapped clusters keep the unresolved label.
- Do not use: reference-based annotation (use `singler-annotate`) or model-based transfer (use `scanvi-annotate`).
- Do not use: labels as validated identities; the panel gives descriptive names only.

## Canonical Pipeline Position
`scanpy-cluster` --(AnnData)--> **scanpy-annotate** --(AnnData)--> (none)
Pipelines: `CP-001-scrnaseq-core/scverse`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--cluster-col` | required | - | cluster column to name |
| `--marker-panel` | required | - | JSON mapping type to genes, lineage and integer order |
| `--label-map` | none | - | JSON mapping cluster to panel name or the unresolved label |
| `--unresolved-label` | required | - | explicit label for unassigned clusters |
| `--expression-layer` | required | - | log expression layer for panel means |
| `--top-n` | 15 | - | evidence genes listed per cluster |

## Minimal Calling Example
```json
{"module": "scanpy-annotate", "engine": "container", "args": {"cluster-col": "cluster", "marker-panel": "/workspace/data/marker_panel.json", "unresolved-label": "Unresolved", "expression-layer": "logcounts"}}
```
Also pass the shared flags from-run, species, annotation, sample-col and counts-layer; they are not in this module's own flag declarations.

## Guardrails & Refusals
- `OS_MISSING_PARAMETER`: no upstream run is supplied.
- `OS_INVALID_INPUT`: a panel type lacks genes, lineage or an integer order, or the label map names unknown panel types.
- `OS_TOO_MANY_CATEGORIES`: the panel exceeds the shared palette and colours are not all supplied.
- Trap: treating the panel winner as a cell identity; unsupported clusters must stay unresolved.

## Outputs & Figures
- `tables/cluster_annotation.csv`: label and evidence genes per cluster.
- `tables/cell_metadata.csv`: per-cell metadata with the new label column.
- `objects/adata.h5ad` and `objects/handoff.json`: annotated AnnData and its handoff record.
- `qc/qc_results.csv`: QC rule results.
