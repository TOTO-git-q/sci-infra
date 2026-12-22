---
name: scanpy-markers
description: Rank descriptive marker genes per cluster with Scanpy rank_genes_groups on a log-normalized AnnData layer; never a condition test.
modality: [scrnaseq]
lane: py
empirical_hits: 40
---
## When to Use / Do Not Use
- Use: marker genes per cluster of a clustered AnnData object (`--purpose cluster-description`).
- Use: one named cluster against a stated reference group (`--reference`).
- Do not use: condition or treatment comparisons across samples (use `muscat-pseudobulk`).
- Do not use: a Seurat or Bioconductor front end (use `seurat-markers` or `scran-markers`).

## Canonical Pipeline Position
`scanpy-cluster` --(AnnData)--> **scanpy-markers** --(AnnData)--> (none)
Pipelines: `CP-001-scrnaseq-core/scverse`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--cluster-col` | required | - | observed cluster column |
| `--expression-layer` | required | - | natural-log1p layer; X must be named explicitly |
| `--purpose` | required | - | cluster-description; condition-inference is refused |
| `--test` | wilcoxon | wilcoxon (16) | t-test and t-test_overestim_var stay valid |
| `--corr-method` | benjamini-hochberg | benjamini-hochberg (4) | multiplicity within each cluster contrast |
| `--tie-correct` | off | - | Wilcoxon tie correction |
| `--reference` | rest | - | comparison group |
| `--top-n` | 5 | - | genes shown per cluster; full results are kept |

## Minimal Calling Example
```json
{"module": "scanpy-markers", "engine": "container", "args": {"cluster-col": "cluster", "expression-layer": "logcounts", "purpose": "cluster-description"}}
```
Also pass the shared flags from-run (or input), species, annotation, sample-col and counts-layer; they are not in this module's own flag declarations.

## Guardrails & Refusals
- `OS_PSEUDOREPLICATION`: the purpose is condition inference, or the grouping column is sample-level.
- `OS_INVALID_DESIGN`: fewer than two clusters with at least two cells each.
- `OS_INVALID_INPUT`: the layer is not finite, nonnegative natural-log1p expression.
- `OS_HANDOFF_MISMATCH`: the layer differs from the normalized upstream layer.
- Trap: reading cell-level P values as evidence of condition effects; they only rank genes between clusters.

## Outputs & Figures
- `tables/feature_table.csv`: one row per cluster and gene with score, log2 fold change and adjusted P.
- `tables/marker_details.csv`: native statistics per cluster and gene.
- `tables/rank_genes_groups_native.csv`: native Scanpy result.
- `objects/adata.h5ad` and `objects/handoff.json`: AnnData and its handoff record.
- Figures: marker_dotplot.
