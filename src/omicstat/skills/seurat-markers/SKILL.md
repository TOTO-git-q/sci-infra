---
name: seurat-markers
description: Rank descriptive cluster marker genes with Seurat FindAllMarkers, or one identity contrast with FindMarkers, on a clustered object.
modality: [multiomics, scrnaseq]
lane: R
empirical_hits: 252
---
## When to Use / Do Not Use
- Use: marker genes per cluster of a clustered Seurat object (`--mode all`).
- Use: one identity against another or against the rest (`--mode contrast` with `--ident-1`).
- Do not use: condition or treatment comparisons across samples (use `muscat-pseudobulk`).
- Do not use: a Scanpy or Bioconductor front end (use `scanpy-markers` or `scran-markers`).

## Canonical Pipeline Position
`seurat-cluster` / `singler-annotate` --(Seurat / SingleCellExperiment)--> **seurat-markers** --(marker table file)--> `clusterprofiler-ora` / `fgsea-prerank`
Pipelines: `CP-001-scrnaseq-core/seurat`, `CP-051-multiomics-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--mode` | all | - | all cluster markers or one contrast |
| `--test` | wilcox | wilcoxon (31) | native test; Wilcoxon is the corpus majority |
| `--min-pct` | 0.1 | 0.25 (34) | screening fraction; consensus differs from default, state it |
| `--logfc-threshold` | 0.25 | 0.25 (40) | pretest screen in log2 units, not an effect test |
| `--only-pos` | true | true (19) | positive markers only |
| `--return-thresh` | 0.01 | - | raw P value return threshold |
| `--ident-1` / `--ident-2` | none | - | contrast numerator and denominator |
| `--top-n` | 10 | - | genes drawn in figures |

## Minimal Calling Example
```json
{"module": "seurat-markers", "engine": "container", "args": {"from-run": "<outdir of the seurat-cluster run>"}}
```

## Guardrails & Refusals
- `OS_PSEUDOREPLICATION`: `--condition` or a sample-level `--group-by` column is requested; cells are not replicates.
- `OS_MISSING_PARAMETER`: contrast mode without `--ident-1`.
- `OS_MISSING_COLUMN`: the marker grouping column is absent.
- Trap: reading cell-level P values as evidence of condition effects; they only rank genes within the clusters.

## Outputs & Figures
- `tables/markers_full.csv`: native marker table with log2 fold change, percentages and adjusted P values.
- `objects/seurat.rds` and `objects/handoff.json`: Seurat object and its handoff record.
- `results/results.json`: machine-readable run summary.
- `qc/qc_results.csv`: QC rule results.
- Figures: marker_dotplot, marker_heatmap.
