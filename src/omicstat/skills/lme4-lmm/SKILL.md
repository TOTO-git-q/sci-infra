---
name: lme4-lmm
description: Fit a Gaussian linear mixed-effects model with lme4 for repeated measurements per biological subject from an explicit fixed and random-effects formula.
modality: [bench_stats]
lane: R
empirical_hits: 26
---
## When to Use / Do Not Use
- Use: a continuous endpoint measured repeatedly on the same subjects, with a random intercept per subject.
- Use: fixed effects such as group, time and their interaction, with a stated estimation method.
- Do not use: one measurement per subject (use `omicstat-groupcompare`).
- Do not use: a saturating dose-response curve per subject (use `nlme-dose`).

## Canonical Pipeline Position
`(start)` --(long CSV, one row per measurement)--> **lme4-lmm** --(development_lmerMod)--> `emmeans-contrast`
Pipelines: `CP-011-bench_stats-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--response` | required | - | numeric endpoint column |
| `--subject` | required | - | biological-unit grouping column |
| `--formula` | required | - | explicit fixed terms plus a random intercept term for the subject |
| `--estimation` | required | - | REML or ML; ML is needed to compare fixed-effect structures |
| `--singular-tolerance` | required | - | tolerance of the singular-fit check |
| `--ci-level` | required | - | confidence level of the intervals |
| `--effect-plot` | off | - | adds a fixed-effect forest plot |

## Minimal Calling Example
```json
{"module": "lme4-lmm", "engine": "container", "args": {"input": "/workspace/repeated.csv", "response": "Reaction", "subject": "Subject", "formula": "Reaction ~ period * cohort + (1 | Subject)", "estimation": "REML", "singular-tolerance": 0.0001, "ci-level": 0.95, "seed": 20260925, "development-mode": true}}
```

## Guardrails & Refusals
- `OS_INVALID_INPUT`: the response column is missing or not numeric.
- `OS_CONTRACT_MISMATCH`: the bound study contract digest does not match the contract file.
- `OS_UNKNOWN_FLAG`: a flag that the module does not declare.
- Trap: a singular fit means a variance component sits at its boundary; simplify the random-effects structure.

## Outputs & Figures
- `tables/fixed_effects.csv`: fixed-effect estimates with intervals.
- `tables/variance_components.csv`: random-effect variances and residual variance.
- `tables/model_summary.csv`: fit statistics and the singularity check.
- `tables/effect_table.csv`: canonical effect table.
- Figures: residuals, response profile, subject profiles.
