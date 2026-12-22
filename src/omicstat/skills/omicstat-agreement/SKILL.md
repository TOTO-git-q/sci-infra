---
name: omicstat-agreement
description: Quantify agreement between two methods or raters with Bland-Altman limits, ICC forms, Cohen or Fleiss kappa, declaring the design and the independent unit.
modality: [bench_stats]
lane: R
empirical_hits: 2
---
## When to Use / Do Not Use
- Use: two measurement methods on the same independent units, with Bland-Altman limits (`--analysis bland-altman`).
- Use: categorical ratings from two or more raters (kappa, Fleiss) or continuous ratings with an explicit ICC model.
- Do not use: a correlation as a measure of agreement; correlation ignores bias.
- Do not use: repeated or clustered measurements; they are unsupported.

## Canonical Pipeline Position
`(start)` --(ratings or paired measurements file)--> **omicstat-agreement** --(effect_table)--> report
Pipelines: `CP-011-bench_stats-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--analysis` | required | - | kappa, fleiss, icc or bland-altman |
| `--format` | required | - | wide, long or counts; ICC and Bland-Altman need wide |
| `--confidence-level` | required | - | interval level strictly inside (0, 1) |
| `--independent-unit` | required | - | animal, donor or biological-sample |
| `--method-a-col` / `--method-b-col` | none | - | the two numeric method columns for Bland-Altman |
| `--difference` | none | - | a-minus-b or b-minus-a; no default |
| `--icc-model` / `--icc-definition` / `--icc-unit` | none | - | choose from the design; never inferred |
| `--acceptability-limit-lower` / `--acceptability-limit-upper` | none | - | prespecified limits, with a rationale |

## Minimal Calling Example
```json
{"module": "omicstat-agreement", "engine": "container", "args": {"analysis": "bland-altman", "input": "/workspace/continuous.csv", "labels": "/workspace/labels.json", "format": "wide", "confidence-level": 0.95, "missing": "fail", "independent-unit": "biological-sample", "unit-description": "independent samples, one paired occasion each", "repeated-measures": "false", "outcome-unit": "ng/mL", "dataset-name": "method comparison", "id-col": "id", "method-a-col": "method_a", "method-b-col": "method_b", "difference": "a-minus-b", "journal": "nature", "seed": 20260925, "development-mode": true}}
```

## Guardrails & Refusals
- `OS_MISSING_PARAMETER`: no `--confidence-level`, or another required declaration is absent.
- `OS_INVALID_PARAMETER`: a zero or out-of-range confidence level.
- `OS_CONFLICTING_PARAMETERS`: kappa weights given for an analysis that does not use them.
- `OS_MISSING_COLUMN`: a named method or rater column is absent.
- Trap: reading a kappa value against a universal adequacy threshold; thresholds are descriptive conventions.

## Outputs & Figures
- `tables/effect_table.csv`: the agreement estimate with its interval.
- `tables/pairs.csv`: the paired values used.
- `tables/acceptability.csv`: share of differences inside prespecified limits, when given.
- `draft/methods.txt`: methods text with the declared design.
- Figures: Bland-Altman plot.
