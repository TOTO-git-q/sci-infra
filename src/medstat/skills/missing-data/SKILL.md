---
name: missing-data
description: >
  Handle missing data properly in an epidemiology, clinical-cohort or health-checkup
  analysis: quantify what is missing and in what patterns, run multiple imputation by
  chained equations (MICE) with real convergence diagnostics, and produce the
  complete-case versus multiply-imputed comparison table with both sets of numbers side
  by side rather than a bare "results were similar". Use this whenever an analysis
  variable has missing values and someone is about to run a regression on complete cases
  alone, or has been asked for a missing-data sensitivity analysis, or needs the Methods
  paragraph describing an imputation. Handles NHANES-style complex survey data
  end to end - the design is built inside each imputed dataset and the imputations are
  combined with the design degrees of freedom as the complete-data df, which
  mitools' own default silently gets wrong and narrows every confidence interval by
  about 10%. Trigger words: multiple imputation, MICE, chained equations, imputed
  datasets, Rubin's rules, complete-case analysis, missing data sensitivity analysis,
  fraction of missing information, FMI, how many imputations, m = 5 or m = 20,
  convergence of imputation chains, missingness pattern, Little's MCAR test, MAR, MNAR,
  delta adjustment, pattern mixture, listwise deletion, 缺失值, 缺失数据, 多重插补,
  链式方程, 插补, 完全病例分析, 完整病例, 敏感性分析 缺失, 缺失机制, 缺失模式,
  缺失信息比例, 插补收敛, 复杂抽样 多重插补. Also reach for this before dropping rows
  with `complete.cases()`, before mean/median-filling a column, before carrying the last
  observation forward, and before recomputing complete cases on already-imputed data -
  those are the four patterns this module exists to replace. Produces the missing-values
  table, the pattern table, the missingness-predictor table, the complete-case vs
  imputed comparison table and forest figure, an MD-01..MD-16 guardrail report, drafted
  Methods and Results, and a reusable imputation object other modules consume instead of
  imputing again. NOT for longitudinal dropout / repeated-measures missingness (a mixed
  model is usually already unbiased under MAR there), and NOT for the exposure-outcome
  analysis itself (see assoc-workflow, which consumes this module's output).
license: MIT
---

# Multiple imputation, and the comparison table that has to go with it

Missing data is where a well-designed study quietly turns into a smaller, differently
selected one. The default in every statistics package is listwise deletion: R drops the
incomplete rows without saying so, and the analysis silently becomes a complete-case
analysis of a population that no longer matches the one described in Table 1.

This module does three things about that. It **quantifies** what is missing and whether
missingness is predictable from observed variables. It **imputes** with a specification
that is defensible line by line — the outcome in the imputation model, the design
variables in the imputation model, categorical variables never rounded, chains actually
checked for convergence. And it **compares**: every effect estimate appears twice, once
from complete cases and once from the imputed data, with the direction and significance
agreement computed rather than asserted.

Method basis: `research/phase2/P1-missing-data.md` (this module's own specification,
built from verified real-paper Methods sections, methodological reviews, and experiments
re-run on this machine) plus the shared `_shared/` layer's `survey_design.R`
(design discipline, `ms_mi_combine()`), `effect_table.R` (the tidy result schema),
`forest.R` and `report_engine.R`.

## The one thing to internalise

**After imputation, `complete.cases()` is TRUE for everybody.**

There are no missing values left, so any downstream code that recomputes the
complete-case set on imputed data gets the entire sample back and never errors. A
"complete-case sensitivity analysis" built that way is a copy of the main analysis with a
different label.

The engine computes the complete-case indicator **once, before imputation**, and copies
it into every imputed dataset as the column `.ms_cc`. Downstream, that column — never a
fresh `complete.cases()` — defines the complete-case subset. It is also why the two arms
of the comparison table can have genuinely different N (in a typical run, 1,046 versus
1,455) and why the smoke test asserts the flag is not all TRUE.

The complete-case arm's intervals use the reference distribution that `assoc-workflow` uses for
the same model, so the two modules agree on one fit: a linear model uses `t` on the residual df;
logistic, count (quasi-Poisson) and Cox models use the Wald `z`; a design-based (survey) fit uses
the design df. The imputed arm is pooled with Rubin's rules and its own Barnard-Rubin df.

## Workflow

### Step 1 — Decide what may be imputed, before looking at any estimate

- **`--vars`** is an explicit list. The engine will not expand "every column with a
  missing value" for you, because which variables are imputed is a modelling decision
  that belongs in the Methods section, not in a wildcard.
- **`--covars`** are adjustment variables that are *not* imputed. If one of them still
  has missing values you get a hard error naming it and the two ways to fix it, rather
  than a quietly logged event inside the imputation.
- **`--aux`** are auxiliary variables: predictors in the imputation model, excluded from
  the analysis model. This is the right home for laboratory values or repeated measures
  that improve prediction but would over-adjust the substantive model.
- **`--factor-vars`** for numeric columns that are really category codes (`race` stored
  as 1..4). Nothing here guesses categorical from "few distinct values". Pair it with
  **`--level-labels`** if the codes should read as text in the tables/figures/draft (e.g.
  `race=1:Mexican American,2:Other Hispanic,...`) — without it, a `--factor-vars` column
  prints its raw numeric level (`Race and ethnicity: 2`) everywhere reader-facing, because
  `factor()` has nothing else to name the level.
- The **outcome** is a predictor in the imputation model unconditionally. There is no
  flag to turn that off; see `references/imputation-model.md` for why.

### Step 2 — Run it

```bash
Rscript scripts/run_mi.R \
  --data nhanes.csv --vars bmi,pir,crp,smoke,alcohol \
  --outcome sbp --outcome-type continuous --exposure bmi \
  --covars age,sex,race --factor-vars race --aux hdl,ldl \
  --seed 4321 \
  --weights WTMEC2YR --svy-strata SDMVSTRA --svy-psu SDMVPSU \
  --labels 'bmi=Body mass index;pir=Poverty-income ratio;sbp=Systolic blood pressure' \
  --outdir out/
```

**Via MCP (when the `medstat` server is connected):** call `medstat_run(module="missing-data", args={"data": "nhanes.csv", "vars": "bmi,pir,crp,smoke,alcohol", "outcome": "sbp", "outcome-type": "continuous", "exposure": "bmi", "covars": "age,sex,race", "factor-vars": "race", "aux": "hdl,ldl", "seed": "4321", "weights": "WTMEC2YR", "svy-strata": "SDMVSTRA", "svy-psu": "SDMVPSU", "labels": "bmi=Body mass index;pir=Poverty-income ratio;sbp=Systolic blood pressure", "outdir": "out/"})` with the same flags as keys (drop the leading `--`; `true` for bare switches). The returned manifest lists artifacts, triggered QC rules, `engine_warnings` and the effect table; use `medstat_read(path)` for any file. The Rscript command above remains valid without MCP.

`Rscript scripts/run_mi.R --help` lists everything. The options that matter most beyond
the required `--data`/`--vars`/`--outcome`/`--outcome-type`/`--seed`:

| Option | Use it when |
|---|---|
| `--exposure` | always, if there is a focal exposure — its row is the one quoted in the drafted text |
| `--covars a,b,c` | adjustment variables not on `--vars` |
| `--aux a,b,c` | auxiliary predictors, excluded from the analysis model |
| `--m N` `--maxit N` | overriding the defaults of 20 and 20 (both four times mice's own defaults, for measured reasons) |
| `--weights --svy-strata --svy-psu` | NHANES and other complex-survey data — all three or none |
| `--domain 'age >= 20'` `--domain-label TEXT` | restricting the analysis population *after* imputation, as a design subset |
| `--survival-outcome time,status` | a time-to-event outcome; adds the event indicator and the Nelson-Aalen cumulative hazard to the imputation model |
| `--primary cc\|mi` | which arm the drafted prose calls the primary analysis (default `cc`) |
| `--mnar-delta -1,-0.5,0,0.5,1` `--mnar-target NAME` | a pattern-mixture departure-from-MAR sensitivity analysis; off by default |
| `--bounds 'crp=0.05,60'` | constraining imputed values of a numeric variable to a plausible range |
| `--labels` / `--labels-file` | reader-facing display names; every `.csv`/`.json` keeps the raw column names |
| `--level-labels 'race=1:Mexican American,2:...'` | reader-facing text for a `--factor-vars` variable's LEVELS (numeric codes otherwise print verbatim, e.g. `Sex: 2`); every `.csv`/`.json` keeps the raw codes |
| `--force` | proceeding past a blocked draft after reading `qc/warnings.md` |
| `--lang en\|cn\|both` | English is the full draft; Chinese is a compact, numerically-real summary, not a parallel translation |

`--spec spec.yaml` reads the shared schema's `data`, `survey`, `exposure`, `outcome`,
`models.model3` and `output` keys. That schema has no missing-data block, so `--vars`,
`--seed`, `--m`, `--maxit`, `--aux`, `--method`, `--primary` and `--mnar-delta` still
come from the command line alongside it.

### Step 3 — Read `qc/warnings.md` before the draft

Sixteen guardrail rules run on every execution and each reports why it did or did not
fire *in this run*. Five of them withhold the drafts by default (MD-01 through MD-05),
because each corresponds to a defect that makes the numbers themselves wrong rather than
merely under-reported. A blocked draft is a finding, not a bug: fix the underlying issue,
or re-run with `--force` once you have made a deliberate decision (the override is
recorded in `provenance/`).

The non-trigger messages carry numbers too, and MD-03's is worth reading on any weighted
run: it prints the degrees of freedom actually used, the degrees of freedom the unguarded
default would have produced, and the resulting interval narrowing — on your own data.

### Step 4 — Read the comparison table honestly

`tables/cc_vs_mi.md` puts both arms on every row with `Same direction` and
`Same significance` columns. When one says `NO`, that is the interesting result. A term
that is significant in the complete-case analysis and not after imputation is telling you
the complete-case sample was selected on something, and reporting it is a finding —
burying it under "results were similar" is the single most common failure in this
literature (see `references/reporting-templates.md` for the measured rate).

### Step 5 — Hand the imputation object downstream, do not impute twice

`objects/imputations.rds` carries the imputation, the imputation list ready for
`build_design()`, the fraction of missing information, the design degrees of freedom,
the `.ms_cc` column name and a `model_spec_hash`. Downstream modules consume it. Two
separate imputations of the same data are two different analyses, and a table from one
next to a figure from the other is exactly what the hash exists to make detectable.

## What gets produced

| File | Contents |
|---|---|
| `tables/missing_summary.{csv,md}` | every analysis and auxiliary variable: role, n and % missing, imputation method, whether it is a predictor in the imputation model |
| `tables/missing_pattern.{csv,md}` | the distinct missingness patterns with record counts; collapsed past 25 patterns, where the grid stops being readable |
| `tables/missingness_predictors.{csv,md}` | odds of being missing per unit of each fully observed analysis variable, plus Little's MCAR test with its correct interpretation attached |
| `tables/missingness_group_comparison.csv` | the same information laid out as a Table-1-style missing-vs-observed comparison |
| **`tables/cc_vs_mi.{csv,md}`** | **the module's headline artefact**: both arms' estimate, CI, P and N per term, plus FMI, relative change, and direction/significance agreement |
| `tables/cc_vs_mi_effect_table.csv` | the same numbers in the suite's shared `effect_table.R` schema, with `fmi` and `n_imputations` extension columns |
| `tables/mnar_delta.{csv,md}` | delta sensitivity: estimate and P per shift, plus the tipping point (only with `--mnar-delta`) |
| `figures/missing_var.{png,pdf}` | proportion missing by variable |
| `figures/missing_upset.{png,pdf}` | co-occurrence of missingness (drawn when there are 6 to 25 patterns) |
| `figures/mi_convergence.{png,pdf}` | chain traces for each imputed variable |
| `figures/mi_density.{png,pdf}` | observed versus imputed distributions — rare in published work and cheap credibility |
| `figures/cc_vs_mi_forest.{png,pdf}` | both arms as a two-series forest plot |
| `qc/mi_diagnostics.{csv,md}` | convergence statistics, FMI, the imputations the two-stage rule calls for, the degrees-of-freedom comparison, overall tests for multi-level categorical variables, the engine's logged events, and the survey design audit |
| `qc/warnings.{md,csv}` | MD-01..MD-16 by severity, blocking rules called out, every rule stating why it did or did not fire |
| `draft/methods.md`, `draft/results.md` | drafted prose with every number filled in (+ a Chinese summary with `--lang cn/both`); withheld with an explanation if a blocking rule fired |
| `objects/imputations.rds` | the downstream contract (see `references/imputation-model.md`) |
| `provenance/spec_used.yaml`, `provenance/session_info.txt` | replayable settings, including everything the shared spec schema cannot yet express, plus a `--force` audit trail |
| `mi_results.json` | machine-readable key numbers |

## Hard rules

Each corresponds to a measured defect; the numbers are in `references/troubleshooting.md`.

- Never delete records with a missing outcome before the survey design is built. They leave
  the analysis domain, not the design: a PSU whose records all lack the outcome would
  otherwise drop out of the variance. Point estimates are unaffected; SEs and CIs follow the
  full-design subpopulation computation (`references/imputation-model.md`).
- Never leave the outcome out of the imputation model. It attenuates the exposure-outcome
  association toward the null, in a direction a complete-case comparison cannot reveal.
- Never treat mice's defaults of `m = 5` and `maxit = 5` as deliverable. At m = 5,
  changing only the seed moved a P value across a 392-fold range on one fixed dataset;
  at maxit = 5, two of four incomplete variables failed the convergence threshold.
- Never combine imputations under a survey design without a finite complete-data degrees
  of freedom. The point estimate and standard error are untouched, so nothing else
  catches it — only the interval and the P value are wrong, by about 10%.
- Never impute a categorical variable with a continuous method and round the result.
  Rounding inflates prevalence systematically.
- Never use mean or median filling, last observation carried forward, or any other single
  imputation as the primary analysis. One value per missing cell means no
  between-imputation variance, and Rubin's rules are built on that variance.
- Never build the survey design on averaged or stacked imputations. The design goes
  inside each imputed dataset.
- Never recompute `complete.cases()` after imputation and call the result the
  complete-case set.
- Never take a descriptive statistic from the first imputed dataset. Pool it.
- Never write that Little's test being significant means the data are MAR, or that it
  being non-significant means they are MCAR. It can reject complete randomness; it can
  establish nothing.
- Never let a downstream module run its own imputation on data this module already
  imputed.
- Never report a bare "results were similar" for the complete-case versus imputed
  comparison. Both sets of numbers, every time.

## When this is the wrong tool

- **Longitudinal dropout or repeated-measures missingness** — a mixed model for repeated
  measures is already unbiased under MAR and often needs no imputation at all. The
  correct handling is coupled to the analysis model, so a general-purpose module would
  ship the wrong defaults. (The one exception implemented here is the Nelson-Aalen term
  for a survival outcome, because imputing baseline covariates in a cohort study is a
  real need today and omitting that term is a specific, biasing error.)
- **The exposure-outcome analysis itself** — Model 1/2/3, quartile trends, subgroup
  forests. That is `assoc-workflow`, which consumes this module's imputation object.
- **Missing data at the study-design stage** — how to avoid it, follow-up strategy,
  measurement redundancy. Nothing here helps with that.
- **Structurally missing values** — a pregnancy variable for men, a question not asked in
  a given survey cycle. Those are not missing data; they are inapplicable, and imputing
  them invents a quantity that does not exist. Subset first, or model the cycles
  separately.
- **More than about 40% of a variable missing** — the engine will do it and MD-08 will
  say so, but past that point the imputation model is inventing more than it recovers,
  and dropping the variable is usually the more defensible decision.

## Reference files

Read these when the situation calls for them rather than up front.

| Situation | File |
|---|---|
| Writing the Methods/Results paragraphs, or answering a reviewer on missing data | `references/reporting-templates.md` |
| Deciding what belongs in the imputation model, what `--m`/`--maxit` should be, or what the downstream object contains | `references/imputation-model.md` |
| A guardrail rule fired, or you are deciding whether to `--force` | `references/qc-rules.md` |
| A number looks wrong, a package misbehaved, or you want the evidence behind a default | `references/troubleshooting.md` |

## Known limitations

What this module is deliberately NOT for is stated in the routing description in the frontmatter above (the "NOT for ..." sentences). Known gaps, deferred items, and the disposition of every audited defect are tracked in this module's adversarial audit records (`tests/audit-findings.md` + item-by-item `tests/audit-resolution.md`) and the suite acceptance record (`acceptance/reports/missing-data-acceptance.md`) -- consult those before extending scope rather than assuming an absent feature is an oversight.

