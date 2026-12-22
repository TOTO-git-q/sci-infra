---
name: survival-expr
description: Associate prespecified genes with right-censored survival using continuous Cox models, proportional-hazards checks and Kaplan-Meier curves on a declared cutoff.
modality: [clinical_survival]
lane: R
empirical_hits: 63
---
## When to Use / Do Not Use
- Use: a verified expression handoff, a clinical table with one row per subject and a prespecified gene list.
- Use: a Kaplan-Meier display of one named gene at a median, prespecified or explicitly exploratory cutoff.
- Do not use: a multi-gene signature trained on the data (use `glmnet-coxsig`).
- Do not use: batch-corrected or display-only expression; it is refused.

## Canonical Pipeline Position
`deseq2-qc` / `gsva-score` --(expression_matrix)--> **survival-expr** --(effect_table)--> report
Pipelines: `CP-031-clinical_survival-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--genes` / `--km-gene` | required | - | prespecified exact gene IDs; the KM gene is one of them |
| `--unit-col` / `--time-col` / `--event-col` | required | - | subject ID, positive time, event coded 1 and censored 0 |
| `--covariates` | required | - | numeric covariates, or none |
| `--cutoff` | required | - | median, prespecified (with `--cutpoint`) or optimal (with `--exploratory`) |
| `--adjust` / `--family-size` | required | - | multiplicity across the planned gene family |
| `--ties` | required | - | efron, breslow or exact |
| `--min-events` | required | - | prespecified minimum observed events |
| `--ph-transform` / `--ph-alpha` | required | - | PH diagnostic only, never a gene filter |

## Minimal Calling Example
```json
{"module": "survival-expr", "engine": "container", "args": {"from-run": "<outdir of the deseq2-qc run>", "clinical": "/workspace/clinical.csv", "unit-col": "unit", "time-col": "time", "event-col": "event", "time-unit": "days", "genes": "GENE1", "covariates": "none", "expression-scale": "normalized-log2", "scaling": "none", "ties": "efron", "min-events": 10, "max-iter": 50, "cox-eps": 1e-9, "ph-transform": "km", "ph-alpha": 0.05, "adjust": "none", "family-size": 1, "ci-level": 0.95, "km-gene": "GENE1", "cutoff": "median", "risk-times": "0,100,200,400", "journal": "nature", "seed": 20260925, "development-mode": true}}
```

## Guardrails & Refusals
- `OS_BATCH_CORRECTED_INPUT` / `OS_DISPLAY_ONLY_INPUT`: the expression handoff is batch-corrected or display-only.
- `OS_INVALID_DESIGN`: duplicated subjects, `--km-gene` outside `--genes`, or `--family-size` below the tested family.
- `OS_INVALID_INPUT`: event coding other than zero for censored and one for event.
- Trap: choosing the KM cutoff after looking at the data; use `--cutoff median` or a prespecified `--cutpoint`.

## Outputs & Figures
- `tables/coefficients.csv`: Cox coefficient, hazard ratio and interval per gene.
- `tables/ph_tests.csv`: proportional-hazards diagnostics.
- `tables/km_test.csv`: log-rank test of the displayed gene.
- `tables/effect_table.csv`: canonical effect table.
- Figures: Kaplan-Meier curves with risk table, Cox hazard-ratio forest.
