---
name: scanpy-purity
description: Score neighbor label purity and flag isolated UMAP islands for display curation, listing cells for an explicit rerun.
modality: [utility]
lane: py
empirical_hits: 0
---
## When to Use / Do Not Use
- Use: checking which cells sit among neighbors of another label before a figure is finalized.
- Use: flagging small isolated UMAP islands with explicit DBSCAN settings.
- Do not use: quality control of cells (use `scanpy-qc`).
- Do not use: silent removal of cells; the module lists cells and never subsets the data.

## Canonical Pipeline Position
`(start)` --(clustered AnnData run)--> **scanpy-purity** --(AnnData and a retained-cell list)--> (none)
Pipelines: none (utility module)

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--label-col` | required | - | descriptive identity column |
| `--graph-key` / `--use-rep` | none | - | supply one: an existing graph or an `obsm` representation |
| `--n-neighbors` | none | - | required with `--use-rep` |
| `--purity-threshold` | required | - | purity cut on the graph or representation |
| `--embedding-neighbors` | required | - | UMAP neighbor count for display curation |
| `--embedding-purity-threshold` | required | - | purity cut in UMAP space |
| `--island-eps` / `--island-min-samples` | required | - | DBSCAN settings in UMAP units |
| `--island-min-size` | required | - | minimum retained island size |

## Minimal Calling Example
```json
{"module": "scanpy-purity", "engine": "container", "args": {"label-col": "cluster", "graph-key": "neighbors", "purity-threshold": 0.5, "embedding-neighbors": 15, "embedding-purity-threshold": 0.5, "island-eps": 0.5, "island-min-samples": 5, "island-min-size": 10}}
```
Also pass the shared flags from-run, species, annotation, sample-col and counts-layer; they are not in this module's own flag declarations.

## Guardrails & Refusals
- `OS_MISSING_PARAMETER`: no run, neither graph nor representation, or representation purity without `--n-neighbors`.
- `OS_MISSING_REDUCTION`: the chosen graph or representation is absent.
- `OS_INVALID_PARAMETER`: a neighbor count is not below the cell count.
- Trap: every cut here is a display rule fixed in advance; do not tune it on the figure.

## Outputs & Figures
- `tables/purity.csv`: purity and isolation flags per cell.
- `tables/retained_cells.csv`: cells kept for an explicit rerun.
- `objects/adata.h5ad` and `objects/handoff.json`: unchanged AnnData and its handoff record.
