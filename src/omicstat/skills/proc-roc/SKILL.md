---
name: proc-roc
description: Estimate biomarker discrimination for independent units with ROC curves, AUC, declared or exploratory cutoffs and paired DeLong comparisons using pROC.
modality: [bench_stats, clinical_survival]
lane: R
empirical_hits: 4
---
## When to Use / Do Not Use
- Use: one or more markers measured once per independent unit against a binary reference standard.
- Use: a prespecified cutoff with accuracy intervals, or exploratory cutoffs with internal validation.
- Do not use: time-to-event outcomes (use `glmnet-coxsig`).
- Do not use: repeated measures or several cells per animal; the unit must be independent.

## Canonical Pipeline Position
`(start)` --(measurements and sample sheet files)--> **proc-roc** --(effect_table)--> report
Pipelines: `CP-011-bench_stats-core`, `CP-031-clinical_survival-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--positive-class` / `--negative-class` | required | - | reference classes, never inferred |
| `--direction` | required | - | higher-is-positive or lower-is-positive; never reversed automatically |
| `--markers` | required | - | ordered marker IDs; the first is primary |
| `--cutpoint` | required | - | none, a prespecified value, youden or closest.topleft |
| `--confidence-level` | required | - | level of every interval |
| `--bootstrap-reps` | required | - | at least 100 draws for cutoff and band intervals |
| `--missing` | required | - | fail or complete-case |
| `--independent-unit` | required | - | animal, donor or biological-sample |

## Minimal Calling Example
```json
{"module": "proc-roc", "engine": "container", "args": {"input-kind": "feature_table", "input": "/workspace/measurements.csv", "sample-sheet": "/workspace/sample_sheet.csv", "id-col": "id", "reference-col": "truth", "markers": "marker1", "positive-class": "1", "negative-class": "0", "direction": "higher-is-positive", "labels": "/workspace/labels.json", "cutpoint": "0.5", "cutpoint-source": "prespecified", "cutpoint-rationale": "cutoff fixed in the protocol", "confidence-level": 0.95, "ci-method": "exact", "bootstrap-reps": 200, "missing": "fail", "indeterminate": "exclude", "independent-unit": "donor", "unit-description": "one sample per independent donor", "repeated-measures": "false", "dataset-name": "validation cohort", "score-unit": "assay units", "journal": "nature", "seed": 20260925, "development-mode": true}}
```

## Guardrails & Refusals
- `OS_MISSING_PARAMETER`: no declared `--direction`, or `--from-run` without `--object`.
- `OS_INVALID_PARAMETER`: an automatic direction.
- `OS_INVALID_DESIGN`: the positive and negative classes are the same.
- Trap: choosing the cutoff on the same data and reporting its accuracy as validated.

## Outputs & Figures
- `tables/auc_summary.csv`: AUC with DeLong interval per marker.
- `tables/roc_curve.csv`: sensitivity and specificity along the curve.
- `tables/cutpoint_table.csv`: cutoff, accuracy and counts.
- `tables/effect_table.csv`: canonical effect table.
- Figures: primary ROC curve with band.
