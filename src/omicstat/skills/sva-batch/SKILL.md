---
name: sva-batch
description: Correct a known batch with ComBat or ComBat-seq for display, or estimate surrogate variables with sva or svaseq that enter a later design as covariates.
modality: [bulk_rnaseq, methylation]
lane: R
empirical_hits: 57
---
## When to Use / Do Not Use
- Use: a known batch to remove for PCA and display (`combat` on log values, `combat_seq` on counts).
- Use: an unknown source of variation; `sva` or `svaseq` return `tables/sv_table.csv` for the design of `deseq2-wald`.
- Do not use: a corrected matrix as the input of a differential test (use the original counts with batch or surrogate variables in the design of `deseq2-wald`).
- Do not use: a study variable confounded with the batch; ComBat cannot separate them.

## Canonical Pipeline Position
`deseq2-qc` --(count_matrix, sample_table)--> **sva-batch** --(sv_table)--> `deseq2-wald`
Pipelines: `CP-006-bulk_rnaseq-core`, `CP-055-methylation-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--method` | required | combat (8) | combat, combat_seq, sva or svaseq; state the choice |
| `--study-var` | required | - | protected biological variable; never removed |
| `--batch` | none | - | known batch column; required for combat and combat_seq only |
| `--study-var-type` | categorical | - | combat_seq refuses continuous |
| `--covariates` | none | - | extra protected factors |
| `--num-sv-method` | be | - | num.sv method for sva and svaseq; leek is a sensitivity option |
| `--pca-ntop` | 500 | - | features of the before and after PCA; display only |

## Minimal Calling Example
```json
{"module": "sva-batch", "engine": "container", "args": {"from-run": "<outdir of the deseq2-qc run>", "method": "svaseq", "study-var": "condition"}}
```

## Guardrails & Refusals
- `OS_CONFLICTING_PARAMETERS`: sva or svaseq given a `--batch`, or `--study-var` equal to `--batch`.
- `OS_UNSUPPORTED_DESIGN`: ComBat_seq cannot encode the protected design.
- `OS_INVALID_PARAMETER`: unknown `--method`, or a continuous study variable with non-numeric values.
- `OS_MISSING_PARAMETER`: neither `--input` with `--samples` nor `--from-run`.
- Trap: the corrected matrix is typed batch_corrected_matrix and every differential module refuses it.

## Outputs & Figures
- `tables/corrected_matrix.csv`: corrected values for display and scoring only.
- `tables/sv_table.csv`: one row per sample, SV1..SVn (sva and svaseq only).
- `tables/batch_report.md`: method, design and batch summary.
- `qc/qc_results.csv`: rules SB-01..SB-07, including zero surrogate variables.
- Figures: before and after PCA, ComBat prior plots.
