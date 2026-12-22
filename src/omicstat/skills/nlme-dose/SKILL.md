---
name: nlme-dose
description: Fit a nonlinear mixed-effects dose-response model with nlme for repeated biological subjects, with one prespecified scalar random effect on the curve.
modality: [bench_stats]
lane: R
empirical_hits: 0
---
## When to Use / Do Not Use
- Use: each subject measured at several doses, with a monotone response and a stated direction.
- Use: a subject-level random shift of the upper asymptote or of logED50.
- Do not use: one response per unit and dose (use `drc-dose`).
- Do not use: a linear mixed model of a repeated endpoint (use `lme4-lmm`).

## Canonical Pipeline Position
`(start)` --(repeated-subject CSV)--> **nlme-dose** --(effect_table)--> report
Pipelines: `CP-011-bench_stats-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--response` / `--dose` / `--unit-col` | required | - | response, positive untransformed dose and subject columns |
| `--random-parameter` | required | - | Asym or logED50; one scalar random effect |
| `--direction` | required | - | increasing or decreasing, fixed beforehand |
| `--method` | required | - | ML or REML |
| `--residual` | required | - | independent residual structure |
| `--technical-policy` | required | - | reject repeated unit and dose rows |
| `--singular-tol` | required | - | boundary tolerance of the random SD |
| `--max-iter` | required | - | optimizer iteration limit |
| `--ci-level` | required | - | confidence level |

## Minimal Calling Example
```json
{"module": "nlme-dose", "engine": "container", "args": {"input": "/workspace/repeated.csv", "response": "response", "dose": "dose", "unit-col": "subject", "technical-policy": "reject", "random-parameter": "logED50", "direction": "increasing", "method": "ML", "residual": "independent", "singular-tol": 0.0001, "max-iter": 100, "dose-unit": "ng/mL", "ci-level": 0.95, "seed": 20260925, "development-mode": true}}
```

## Guardrails & Refusals
- `OS_INVALID_DESIGN`: a subject has two rows at the same dose.
- `OS_INVALID_INPUT`: a dose is not positive.
- `OS_MISSING_PARAMETER`: the unit column is absent.
- Trap: a random effect at its boundary (singular fit) means the data cannot support it; drop it.

## Outputs & Figures
- `tables/effect_table.csv`: population parameters with intervals.
- `tables/parameters.csv`: fixed and random parameter estimates.
- `tables/predictions.csv`: fitted curves per subject and population.
- Figures: population curve, subject curves, residuals, response summary.
