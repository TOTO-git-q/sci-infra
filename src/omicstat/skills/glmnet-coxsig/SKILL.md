---
name: glmnet-coxsig
description: Train a LASSO-Cox expression signature on prespecified genes with glmnet and validate its frozen coefficients with time-dependent ROC and risk-group curves.
modality: [clinical_survival]
lane: R
empirical_hits: 3
---
## When to Use / Do Not Use
- Use: training a gene-only signature on one cohort (`--mode train`) with biological-unit folds.
- Use: external validation of frozen coefficients on a second cohort (`--mode validate`).
- Do not use: testing single genes for a survival association (use `survival-expr`).
- Do not use: clinical covariates inside the signature; the boundary is gene-only.

## Canonical Pipeline Position
`deseq2-qc` --(expression_matrix)--> **glmnet-coxsig** --(cox_signature)--> `glmnet-coxsig` --mode validate
Pipelines: `CP-031-clinical_survival-core`

## Key Parameters & Empirical Defaults
| Flag | Default | Empirical consensus | Guidance |
|---|---|---|---|
| `--mode` | required | - | train, or validate with `--signature-run` |
| `--genes` | required | - | ordered prespecified genes entering the signature search |
| `--folds` | none | 10 (2) | training CSV unit,fold; folds follow biological units |
| `--selection` | none | - | lambda.min, lambda.1se or fixed (with `--lambda`) |
| `--cv-measure` | none | - | deviance or C |
| `--cutoff` | none | - | risk split frozen on the training set |
| `--roc-times` / `--risk-times` | required | - | sorted horizons, declared before training |
| `--min-events` | required | - | minimum observed events |

## Minimal Calling Example
```json
{"module": "glmnet-coxsig", "engine": "container", "args": {"mode": "train", "from-run": "<outdir of the deseq2-qc run>", "clinical": "/workspace/clinical.csv", "unit-col": "unit", "time-col": "time", "event-col": "event", "time-unit": "months", "genes": "G1,G2,G3", "covariates": "none", "expression-scale": "normalized-log2", "min-events": 10, "folds": "/workspace/folds.csv", "standardize": "true", "nlambda": 100, "lambda-min-ratio": 0.0001, "selection": "lambda.min", "cv-measure": "deviance", "cv-grouped": "true", "max-iter": 100000, "thresh": 1e-7, "cox-ties": "breslow", "cutoff": "median", "roc-times": "12,24,36", "risk-times": "0,12,24,36", "ci-level": 0.95, "journal": "nature", "seed": 20260925, "development-mode": true}}
```

## Guardrails & Refusals
- `OS_INVALID_DESIGN`: folds that do not match the biological units.
- `OS_CONFLICTING_PARAMETERS`: a penalty rule without its value, or training settings given in validation mode.
- `OS_BATCH_CORRECTED_INPUT`: the expression handoff is batch-corrected.
- Trap: validating on the training cohort; the reported performance is then optimistic.

## Outputs & Figures
- `tables/coefficients.csv`: frozen nonzero coefficients.
- `tables/cross_validation.csv`: cross-validation path and selected penalty.
- `tables/auc.csv`: time-dependent AUC at the declared horizons.
- `objects/model.rds`: the frozen signature for validation.
- Figures: LASSO path, risk-group Kaplan-Meier, time-dependent ROC.
