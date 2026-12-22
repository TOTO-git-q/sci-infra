---
name: omicstat-intensity-diff
description: Test one two-group contrast on a log-scale or linear intensity matrix (proteomics, metabolomics, lipidomics) with limma-trend moderated t or Welch t and BH adjustment.
modality: [lipidomics_metabolomics, proteomics]
lane: R
empirical_hits: 40
---
## When to Use / Do Not Use
- Use: a feature-by-sample intensity matrix with missing values and one prespecified target-vs-reference contrast of independent samples.
- Use: label features by class (`--features`, `--class-col`) to count BH calls per lipid, metabolite or protein class.
- Do not use: raw integer counts from sequencing (use `deseq2-wald`, `edger-qlf` or `limma-voom`).
- Do not use: protein abundance where dropout depends on intensity (use `proda-diff`) or repeated measures (use `limma-dupcor`).

## Canonical Pipeline Position
`(start)` --(matrix and samples files)--> **omicstat-intensity-diff** --(feature_table, sample_table)--> report
Pipelines: `CP-026-proteomics-core`, `CP-046-lipidomics_metabolomics-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--reference` / `--target` | required | - | levels of `--condition`; fix before seeing results |
| `--log2-transform` | required | - | yes for linear intensities, no for log2; never inferred |
| `--test` | limma | - | limma-trend moderates variances along mean intensity; welch has none |
| `--min-valid` | 2 | - | observed values per group; untested features leave the BH family |
| `--zero-as-missing` | off | - | with yes only; otherwise zeros are refused |
| `--alpha` | 0.05 | - | BH level of the reported calls |
| `--class-col` | none | - | needs `--features`; summary only, no model term |

## Minimal Calling Example
```json
{"module": "omicstat-intensity-diff", "engine": "container", "args": {"matrix": "/workspace/intensity.csv", "samples": "/workspace/samples.csv", "reference": "control", "target": "treated", "log2-transform": "no"}}
```

## Guardrails & Refusals
- `OS_MISSING_PARAMETER`: `--log2-transform` is absent, or `--class-col` and `--features` are not given together.
- `OS_INVALID_INPUT`: linear zeros without `--zero-as-missing`, or negative linear intensities.
- `OS_INVALID_DESIGN`: more or fewer than two groups, a group below two samples, or samples that differ from the matrix columns.
- `OS_INVALID_PARAMETER`: `--reference` equals `--target`, or a level is not a value of `--condition`.
- Trap: declaring the wrong scale; a linear matrix passed as log2 (median above 50 or 99th percentile above 1000) raises the IDF-09 blocker.

## Outputs & Figures
- `tables/feature_table.csv`: tested features (log2fc, pvalue, padj, observed n per group).
- `tables/intensity_full.csv`: every input feature with mean log2 intensities (`mean_log2_intensity` is the feature table's `base_mean`, not a linear mean), observed counts and `filtered_reason`.
- `tables/class_summary.csv`: calls per class, only with `--class-col`.
- `qc/qc_results.csv`: rules IDF-01..IDF-09.
- Figures: volcano, PCA, top-feature heatmap.
