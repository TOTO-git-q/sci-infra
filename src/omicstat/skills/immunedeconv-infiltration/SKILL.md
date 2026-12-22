---
name: immunedeconv-infiltration
description: Estimate immune and stromal cell infiltration scores from human bulk TPM expression with one explicitly chosen offline immunedeconv method.
modality: [bulk_rnaseq]
lane: R
empirical_hits: 26
---
## When to Use / Do Not Use
- Use: human bulk RNA-seq TPM with gene symbols and one named deconvolution method (`--method`).
- Use: tumor samples scored with quanTIseq, MCP-counter, xCell, EPIC or a licensed CIBERSORT route.
- Do not use: mouse data or raw counts (convert to human TPM first).
- Do not use: single-cell data or cell-type annotation (use `singler-annotate`).

## Canonical Pipeline Position
`deseq2-qc` --(expression_matrix)--> **immunedeconv-infiltration** --(infiltration)--> report
Pipelines: `CP-006-bulk_rnaseq-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--method` | required | quantiseq (3) | name the method before running; scores are not comparable across methods |
| `--input-scale` | required | - | declare TPM; MCP-counter also accepts log2TPM |
| `--tumor` | true | - | tumor RNA-seq flag of the wrapper |
| `--scale-mrna` | true | - | mRNA abundance scaling |
| `--accept-licence` | none | - | epic or cibersort, academic non-commercial terms |
| `--indications` | none | - | cancer type per sample; required for TIMER and ConsensusTME |
| `--cibersort-source` / `--cibersort-matrix` | none | - | user-licensed files, never bundled |

## Minimal Calling Example
```json
{"module": "immunedeconv-infiltration", "engine": "container", "args": {"input": "/workspace/tpm_symbols.csv", "method": "quantiseq", "input-scale": "TPM"}}
```

## Guardrails & Refusals
- `OS_METHOD_UNAVAILABLE`: the method is not one of the locked human methods.
- `OS_LICENCE_REQUIRED`: epic or cibersort without `--accept-licence`.
- `OS_REFDATA_MISSING`: CIBERSORT source or matrix not supplied by the user, or a signature missing.
- `OS_INPUT_SCALE`: the declared scale is not TPM (or log2TPM for MCP-counter).
- Trap: comparing scores between methods or between cell types of a score-type method; each method has its own unit.

## Outputs & Figures
- `tables/infiltration.csv`: one row per sample and cell type with the method score.
- `qc/qc_results.csv`: input scale, gene coverage and licence rules.
- Figures: none.
