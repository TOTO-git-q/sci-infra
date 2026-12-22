---
name: drc-dose
description: Estimate dose-response curves and effective doses from independent biological units with a prespecified three- or four-parameter log-logistic model.
modality: [bench_stats]
lane: R
empirical_hits: 0
---
## When to Use / Do Not Use
- Use: one response per biological unit and dose, with untransformed nonnegative doses and a prespecified model.
- Use: effective doses (ED10, ED50 and so on) at declared response levels with intervals.
- Do not use: standard curves that predict unknown samples (use `drc-calibrate`).
- Do not use: repeated measurements per subject across doses (use `nlme-dose`).

## Canonical Pipeline Position
`(start)` --(curated response CSV)--> **drc-dose** --(effect_table)--> report
Pipelines: `CP-011-bench_stats-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--response` / `--dose` / `--unit` | required | - | response, untransformed dose and unique biological-unit columns |
| `--dose-unit` | required | - | measurement unit of the dose |
| `--model` | required | - | LL3 or LL4, fixed beforehand |
| `--response-levels` | required | - | comma-separated ED levels |
| `--response-type` | required | - | relative or absolute reading of the levels |
| `--reference` | required | - | control or upper reference of the ED |
| `--ci-level` | required | - | confidence level |

## Minimal Calling Example
```json
{"module": "drc-dose", "engine": "container", "args": {"input": "/workspace/curated.csv", "response": "OD", "dose": "dose", "unit": "biological_id", "dose-unit": "ng/mL", "model": "LL4", "response-levels": "10,50,90", "response-type": "relative", "reference": "control", "ci-level": 0.95, "seed": 20260925, "development-mode": true}}
```

## Guardrails & Refusals
- `OS_INVALID_INPUT`: a biological unit appears more than once.
- `OS_CONTRACT_MISMATCH`: the bound study contract digest does not match the contract file.
- `OS_UNKNOWN_FLAG`: a flag that the module does not declare.
- Trap: log-transforming the dose before fitting; the model expects the untransformed dose.

## Outputs & Figures
- `tables/parameters.csv`: curve parameters with intervals.
- `tables/effect_table.csv`: effective doses with intervals.
- `tables/curve_predictions.csv`: fitted curve over the dose range.
- `tables/curve_residuals.csv`: residuals per observation.
- Figures: dose-response curve, effective doses, residuals, zero-dose controls.
