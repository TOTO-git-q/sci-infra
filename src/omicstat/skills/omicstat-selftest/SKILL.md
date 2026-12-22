---
name: omicstat-selftest
description: Check that the omicstat R environment, shared runtime, plotting stack, and publication contracts work end-to-end.
modality: [utility]
lane: R
empirical_hits: 0
---
## When to Use / Do Not Use
- Use: after installing or updating the R environment, to confirm packages, figure rendering and the output contract.
- Use: with `--strict` in a gate that must fail when any blocker or error rule triggers.
- Do not use: to analyse data; the fixture is synthetic and no input file is read.
- Do not use: to check the Python lane (use `omicstat-selftest-py`).

## Canonical Pipeline Position
`(start)` --(no input files)--> **omicstat-selftest** --(feature_table, colour_registry)--> report
Pipelines: none; it belongs to no analysis pipeline.

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--outdir` | required | - | output directory |
| `--strict` | off | - | exit non-zero when a blocker or error rule triggers |
| `--seed` | 20260925 | - | seed of the synthetic fixture |
| `--journal` | nature | - | figure preset of the test volcano plot |

## Minimal Calling Example
```json
{"module": "omicstat-selftest", "engine": "container", "args": {}}
```

## Guardrails & Refusals
- `OS_INVALID_PARAMETER`: the output directory cannot be created.
- `OS_MISSING_PACKAGE`: a figure-layer package cannot be loaded.
- `OS_ENV_CHECK_FAILED`: `--strict` and at least one blocker or error rule triggered.
- Trap: reading a passing self-test as validation of any analysis result.

## Outputs & Figures
- `tables/feature_table.csv`: synthetic feature table in the shared schema.
- `qc/qc_results.csv`: the environment and contract rules.
- Figures: volcano plot of the synthetic table.
