---
name: drc-calibrate
description: Fit a four- or five-parameter logistic standard curve on a plate and predict unknown concentrations or dilution titers with intervals and quantification limits.
modality: [bench_stats]
lane: R
empirical_hits: 1
---
## When to Use / Do Not Use
- Use: ELISA or similar plate standards with replicate wells, to read concentrations of unknown samples (`--mode calibration`).
- Use: a dilution series to report titers at a declared endpoint (`--mode titer`).
- Do not use: comparing doses between independent biological units (use `drc-dose`).
- Do not use: repeated subject curves (use `nlme-dose`).

## Canonical Pipeline Position
`(start)` --(plate CSV with standards, blanks and unknowns)--> **drc-calibrate** --(results)--> report
Pipelines: `CP-011-bench_stats-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--mode` | required | - | calibration or titer |
| `--model` | required | - | LL4 or LL5, fixed beforehand |
| `--blank-policy` | required | - | subtract-mean or none |
| `--max-cv` | required | - | maximum technical CV in percent |
| `--unit-col` | required | - | biological identity of the unknown samples |
| `--dose-unit` | required | - | concentration unit or reciprocal dilution |
| `--lloq` / `--uloq` | none | - | validated quantification limits in well units |
| `--titer-definition` | none | - | halfmax or endpoint; endpoint needs `--endpoint-response` |
| `--ci-level` | required | - | confidence level |

## Minimal Calling Example
```json
{"module": "drc-calibrate", "engine": "container", "args": {"input": "/workspace/plate.csv", "unit-col": "sample_id", "mode": "calibration", "model": "LL4", "blank-policy": "subtract-mean", "max-cv": 20, "dose-unit": "ng/mL", "ci-level": 0.95, "seed": 20260925, "development-mode": true}}
```

## Guardrails & Refusals
- `OS_INVALID_DESIGN`: a well appears twice.
- `OS_INVALID_PARAMETER`: a range such as the quantification limits is invalid.
- `OS_MISSING_PARAMETER`: `--unit-col` is absent.
- Trap: reporting values outside the validated quantification range as measurements.

## Outputs & Figures
- `tables/results.csv`: predicted concentration or titer per unknown with interval.
- `tables/standards.csv`: the standards used for the curve.
- `tables/technical_precision.csv`: replicate CV per sample.
- `tables/effect_table.csv`: canonical effect table.
- Figures: standard curve, estimates.
