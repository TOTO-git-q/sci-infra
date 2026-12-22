---
name: omicstat-samplesize
description: Plan the number of independent biological units before a study for two-sample or paired means, ANOVA, proportions or hazard ratios from declared a priori inputs.
modality: [bench_stats]
lane: R
empirical_hits: 3
---
## When to Use / Do Not Use
- Use: an a priori sample-size calculation with an effect size and variance taken from a stated source.
- Use: a power grid to see how n changes between target powers.
- Do not use: observed or post-hoc power of a finished study; it is refused.
- Do not use: counting technical repeats toward n; they never count.

## Canonical Pipeline Position
`(start)` --(declared planning inputs)--> **omicstat-samplesize** --(scenario table)--> report
Pipelines: `CP-011-bench_stats-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--design` | required | - | mean_2sample, mean_paired or anova |
| `--alpha` | required | 0.05 (2) | per-test level; state it |
| `--power` | required | 0.8 (2) | target power; state it |
| `--dropout` | required | 0.1 (1) | anticipated loss fraction; zero is an explicit assumption |
| `--sided` / `--direction` | required | - | sidedness and effect orientation, never inferred |
| `--effect-source` / `--effect-rationale` | required | - | where the planning effect comes from |
| `--biological-unit` | required | - | animal, donor or biological-sample |
| `--power-grid` | required | - | increasing powers containing `--power` |

## Minimal Calling Example
```json
{"module": "omicstat-samplesize", "engine": "container", "args": {"design": "mean_2sample", "alpha": 0.05, "power": 0.8, "sided": "two", "direction": "two-sided", "ratio": 1, "dropout": 0, "groups": "A,B", "power-grid": "0.8,0.9", "biological-unit": "animal", "unit-description": "independent animals, one per cage", "technical-replicates": 3, "technical-policy": "excluded-from-n", "planning-stage": "a-priori", "effect-source": "external-literature", "effect-rationale": "difference reported in a prior study", "outcome-unit": "assay units", "mean1": 0, "mean2": 0.5, "sd": 1, "journal": "nature", "seed": 20260925, "development-mode": true}}
```

## Guardrails & Refusals
- `OS_MISSING_PARAMETER`: a required planning input such as `--alpha` is absent.
- `OS_INVALID_PARAMETER`: a probability outside (0, 1), for example a zero alpha.
- `OS_CONFLICTING_PARAMETERS`: mixed standard-deviation inputs, such as `--sd` with `--sd1`.
- `OS_INVALID_DESIGN`: the direction conflicts with the signed planning effect.
- Trap: taking the effect size from the study being planned; use an external or minimal-important difference.

## Outputs & Figures
- `tables/scenarios.csv`: required n per group for each power in the grid.
- `tables/plan.csv`: the declared plan and the primary result.
- `tables/planning_effect.csv`: the planning effect and its source.
- Figures: sample size versus power curve.
