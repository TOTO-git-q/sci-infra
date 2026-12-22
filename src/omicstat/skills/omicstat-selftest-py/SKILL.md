---
name: omicstat-selftest-py
description: Check the omicstat Python (scverse) environment and its cross-lane figure and handoff contract on synthetic fixtures; it is an environment test, not an analysis.
modality: [utility]
lane: py
empirical_hits: 0
---
## When to Use / Do Not Use
- Use: after installing or updating the Python lane, to confirm packages, set_seed and the R figure render step.
- Use: with `--from-run` to continue an earlier self-test run and check the handoff.
- Do not use: to analyse data; the fixtures are synthetic.
- Do not use: to check the R lane (use `omicstat-selftest`).

## Canonical Pipeline Position
`(start)` --(no input files)--> **omicstat-selftest-py** --(feature_table, AnnData)--> report
Pipelines: none; it belongs to no analysis pipeline.

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--outdir` | required | - | output directory |
| `--strict` | off | - | exit non-zero when a blocker or error rule triggers |
| `--seed` | 20260925 | - | seed of the synthetic fixtures |
| `--from-run` | none | - | earlier omicstat-selftest-py run to continue |
| `--journal` | nature | - | figure preset of the R render step |

## Minimal Calling Example
```json
{"module": "omicstat-selftest-py", "engine": "container", "args": {}}
```

## Guardrails & Refusals
- `OS_HANDOFF_MISMATCH`: `--from-run` is not an omicstat-selftest-py run, or its objects changed.
- `OS_INVALID_PARAMETER`: a flag value is outside its declared range.
- Trap: reading a passing self-test as validation of any analysis result.

## Outputs & Figures
- `tables/feature_table.csv`: synthetic feature table in the shared schema.
- `objects/adata.h5ad`: synthetic AnnData object.
- `results/selftest_summary.json`: versions and rule outcomes.
- `qc/qc_results.csv`: the environment and contract rules.
