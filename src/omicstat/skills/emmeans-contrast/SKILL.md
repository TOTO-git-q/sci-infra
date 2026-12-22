---
name: emmeans-contrast
description: Estimate declared marginal means and pairwise contrasts from a fitted lme4-lmm model with emmeans, a stated degrees-of-freedom method and one multiplicity rule.
modality: [bench_stats]
lane: R
empirical_hits: 11
---
## When to Use / Do Not Use
- Use: pairwise contrasts of one categorical factor after a verified `lme4-lmm` fit.
- Use: contrasts within the levels of a conditioning factor (`--by`) or at each timepoint (`--longitudinal`).
- Do not use: a model that was not fitted by `lme4-lmm`; the run is verified before use.
- Do not use: raw data tests without a model (use `omicstat-groupcompare`).

## Canonical Pipeline Position
`lme4-lmm` --(development_lmerMod)--> **emmeans-contrast** --(development_emmGrid)--> report
Pipelines: `CP-011-bench_stats-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--from-run` | required | - | the lme4-lmm run directory |
| `--factor` | required | - | categorical factor of the fitted model |
| `--by` | none | - | one conditioning factor |
| `--weights` | required | - | equal or proportional averaging population |
| `--df-method` | required | - | kenward-roger, satterthwaite or asymptotic; stated, not defaulted |
| `--adjust` | required | tukey (2) | multiplicity within each `--by` level; state the method |
| `--ci-level` | required | - | confidence level |
| `--longitudinal` | off | - | group-by-time mode; needs `--time-levels` and `--dataset-name` |

## Minimal Calling Example
```json
{"module": "emmeans-contrast", "engine": "container", "args": {"from-run": "<outdir of the lme4-lmm run>", "factor": "period", "weights": "equal", "df-method": "kenward-roger", "adjust": "tukey", "ci-level": 0.95, "seed": 20260925, "development-mode": true}}
```

## Guardrails & Refusals
- `OS_INVALID_INPUT`: the factor does not exist in the fitted model.
- `OS_MISSING_PARAMETER`: longitudinal mode without `--by`.
- `OS_INVALID_PARAMETER`: longitudinal mode with an asymptotic degrees-of-freedom method.
- `OS_CONFLICTING_PARAMETERS`: `--time-levels`, `--dataset-name` or Holm adjustment without `--longitudinal`.
- Trap: choosing the adjustment after seeing the unadjusted contrasts.

## Outputs & Figures
- `tables/marginal_means.csv`: estimated marginal means with intervals.
- `tables/effect_table.csv`: pairwise contrasts with adjusted P values.
- `tables/inference_families.csv`: the multiplicity family of each adjustment.
- `tables/contrasts_native.csv`: the native emmeans contrast table.
- Figures: marginal means, effect intervals.
