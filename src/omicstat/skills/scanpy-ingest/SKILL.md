---
name: scanpy-ingest
description: Project query cells onto a fixed reference UMAP and neighbor graph with Scanpy ingest, keeping reference coordinates unchanged.
modality: [utility]
lane: py
empirical_hits: 4
---
## When to Use / Do Not Use
- Use: new cells that should be placed on an existing reference embedding without refitting it.
- Use: label agreement of query cells with their nearest reference neighbors (`--label-col`).
- Do not use: joint integration of reference and query (use `scvi-integrate`).
- Do not use: query cells that are already in the reference; the module refuses overlap.

## Canonical Pipeline Position
`(start)` --(reference run with UMAP and neighbors, plus a query run)--> **scanpy-ingest** --(AnnData)--> (none)
Pipelines: none (utility module)

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--reference-run` | required | - | fixed reference run holding UMAP and neighbors |
| `--query-run` | none | - | query run; a cell list may select cells |
| `--label-col` | required | - | existing label for reference-neighbor agreement |
| `--neighbors-key` | required | - | key of the reference neighbor graph in `uns` |
| `--n-neighbors` | required | - | reference neighbors used by ingest and agreement |
| `--queue-size` | 5 | - | nearest-neighbor query queue size |
| `--epsilon` | 0.1 | - | nearest-neighbor query epsilon |

## Minimal Calling Example
```json
{"module": "scanpy-ingest", "engine": "container", "args": {"reference-run": "<outdir of the reference run>", "query-run": "<outdir of the query run>", "label-col": "cluster", "neighbors-key": "neighbors", "n-neighbors": 15}}
```
Also pass the shared flags species, annotation, sample-col and counts-layer; they are not in this module's own flag declarations.

## Guardrails & Refusals
- `OS_HANDOFF_MISMATCH`: reference and query genes or their order differ.
- `OS_CELL_MISMATCH`: the query contains cells already in the reference.
- `OS_MISSING_REDUCTION`: the reference neighbor graph or UMAP is absent.
- `OS_RESULT_INCONSISTENT`: ingest would change the fixed reference coordinates.
- Trap: query cell types missing from the reference are forced onto their nearest reference cluster.

## Outputs & Figures
- `tables/projected_cells.csv`: query cells with projected coordinates and agreement.
- `tables/reference_coordinates.csv`: unchanged reference coordinates.
- `tables/cell_metadata.csv`: combined per-cell metadata.
- `objects/adata.h5ad` and `objects/handoff.json`: combined AnnData and its handoff record.
