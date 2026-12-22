---
name: assoc-workflow
description: >
  Run the standard observational exposure-outcome workup that goes into roughly 70% of a
  quantitative NHANES-style paper: Model 1/2/3 progressive adjustment (crude, partially, fully
  adjusted), the exposure re-expressed as quartiles with a group-median P for trend, a
  pre-specified subgroup forest plot with a design-based P for interaction, an 11-item
  sensitivity-analysis menu (trim 1st/99th percentile, unweighted vs weighted, complete-case vs
  multiple imputation, E-value for unmeasured confounding, FDR), and a PLOS-Biology-2025-informed
  QC guardrail report (AW-01..AW-17, plus route-specific AW-18..AW-48) that catches the reviewer complaints before a reviewer does.
  Use this whenever someone has one continuous exposure and one outcome (Cox/logistic/linear/
  Poisson) from a cohort, cross-sectional, or case-control study - especially NHANES or another
  complex-survey dataset - and wants "Table 2", a quartile trend table, a subgroup forest figure,
  and a sensitivity table, not just a single regression. Trigger words: model 1 model 2 model 3,
  三模型, 递进调整, quartile/tertile P for trend, 分位数 趋势检验, subgroup forest plot,
  亚组森林图, P for interaction, 交互检验, sensitivity analysis NHANES, E-value, 敏感性分析,
  complex survey design association, 复杂抽样 关联分析, Table 2 fallacy. Also reach for this
  before manually cutting a continuous exposure into quartiles and reporting a bare OR/HR per
  quartile with no trend test or complete-case discipline - that is exactly the pattern this
  module exists to replace. NOT for the shape of a dose-response curve (use rcs-analysis for
  that, or let this module hand off to it with --with-rcs), NOT for combining multiple published
  studies (that is meta-analysis, a different statistical object even though it also draws a
  forest plot), and NOT for generating Table 1 baseline characteristics (a separate module).
  Two further opt-in routes: delayed entry / left truncation for a Cox outcome (--entry-time, age as the
  time scale; 左截断, 年龄为时间尺度) and non-inferiority / equivalence framing of the Model 3 exposure
  contrast against a stated margin (--ni-margin / --equivalence-margin; 非劣效, 等效性, 界值). Trigger
  words for these: delayed entry, left truncation, age as the time scale, non-inferiority, equivalence, margin.
  The exposure may also be binary (0/1), categorical (a factor, with a reference level and an optional
  informative-missing level), or a continuous variable cut at pre-specified points (--exposure-type,
  --exposure-ref, --exposure-cuts; 分类暴露, 预设切点, 二分类暴露).
license: MIT
---

# Model 1/2/3, quartiles, subgroups, sensitivity - one shared analysis set

A single continuous exposure meeting a single outcome sounds like "run a regression." What a
journal actually expects is four to six coordinated artefacts built from exactly one analysis
set: a progressive adjustment table, a quartile/trend table, a subgroup forest figure with a real
interaction test, a sensitivity menu, and a guardrail report that pre-empts the standard reviewer
complaints. Building these by hand from five separate scripts is how a paper ends up with Model 1
on the full sample and Model 3 on a smaller complete-case sample, an unweighted quartile cut-off
presented as "the population quartile," a forest plot's P-interaction that is actually the
smallest of four individual coefficient P-values, and a sensitivity table that says "materially
unchanged" next to a number that moved the other way. Every one of those is a real, previously
measured defect (see `references/troubleshooting.md`); this skill's engine is built specifically
so none of them is possible to produce by accident.

Method basis: `research/phase2/P0-assoc-workflow.md` (this module's own spec, itself built from
re-run experiments, real NHANES-paper Methods excerpts with verified PMIDs, and PLOS Biology
2025's critique of formulaic NHANES articles, PMID 40338847) plus the shared `_shared/` layer's
`survey_design.R` (complex-survey design discipline), `effect_table.R` (the tidy result schema
every table and the forest plot share), `forest.R` (the subgroup forest renderer), and
`report_engine.R` (the prose primitives).

## The one thing to internalise

**Model 1, Model 2, and Model 3 must be fit on the exact same rows.** Not "approximately the
same" - identical N, identical complete-case set, computed once from Model 3's variable list
(the fullest one) and reused for every tier. The engine enforces this mechanically (it builds one
`design`/complete-case set with `prep_analysis()` and only ever changes the model *formula*
across tiers, never the *rows*) and asserts N is identical across tiers before writing anything.

This single rule is worth more than the rest of the module combined. Comparing Model 1 (fit on
everyone) against Model 3 (fit on complete cases) and calling the difference "how much adjustment
changed the estimate" silently mixes two different things - sample turnover and adjustment - and
a real worked example (`references/troubleshooting.md`) shows the two effects can partially
cancel, making the apparent adjustment effect look 28% smaller than the true one, in either
direction, unpredictably.

## Workflow

### Step 1 - Decide the specification before looking at the outcome

Fix these before running anything, and say in the write-up that they were pre-specified:

- **Adjustment tiers.** `--model1`/`--model2`/`--model3` (or `spec.yaml`'s `models:` block).
  Model 2's covariates must be a subset of Model 3's - the engine hard-errors
  (`MS_MODEL_NOT_NESTED`) otherwise, because "Model 2 adds a few, Model 3 adds more" is what
  "progressive adjustment" means; three unrelated covariate lists are not a progression. Attach a
  one-line `--model2-rationale`/`--model3-rationale` per tier (AW-06 flags a missing one) - "per
  prior NHANES literature" is thin but real; "no reason given" is what reviewers actually flag.
- **Subgroups.** `--subgroups a,b,c`, in the order you want them plotted (the forest figure never
  reorders by significance - AW rules exist specifically to stop that). Four or more subgroups
  without `--sensitivity ...,fdr` is flagged HIGH and withholds the draft by default (AW-09); see
  `references/qc-rules.md` for the exact false-positive-rate math this is based on. A subgroup
  column must be categorical: every `--subgroups` column is checked up front with the shared
  classifier, and a continuous one (a numeric column with more than 6 distinct values - `age`, `bmi`,
  a lab value) is refused with `MS_INVALID_PARAMETER: --subgroups column 'age' is continuous; ...`
  BEFORE any model is fitted. Either create the categorical column yourself (`age_group =
  ifelse(age < 65, '<65', '>=65')`) or let the engine do the common case: `--subgroup-cuts 'age=65'`
  builds the groups `<65` and `>=65` (levels labelled exactly `<c` / `>=c`, one cut per variable,
  several variables separated by `;`, e.g. `'age=65;bmi=25'`). The variable must still be listed in
  `--subgroups`; the derived column is named `<var>_group`, the continuous original is untouched (it
  can stay in `--model3`), the forest header reads `age (cut at 65)`, and the replay spec records
  `subgroups: ['age']` plus `subgroup_cuts: 'age=65'`. A numeric code with 3 to 6 distinct values
  (region 1/2/3, a stage 1-4) is still read as a categorical stratifier, as before.
- **Sensitivity menu.** `--sensitivity token,token,...` from the 11-item list in
  `references/sensitivity-menu.md`. Four tokens are actually re-fit (`trim_1_99`, `unweighted`,
  `evalue`, `cc_vs_mi`'s complete-case arm); `fdr` actually applies Benjamini-Hochberg correction
  across the declared `--subgroups` interaction tests (raw and adjusted P both kept, never one
  overwriting the other); the rest produce a Methods-sentence placeholder with brackets to fill in
  and run by hand. `evalue` on a logistic or Cox outcome requires an explicit `--outcome-rare true|false`
  - the engine refuses to guess (a Cox HR goes through `evalues.HR(rare=)`), because guessing wrong
  moves the E-value from 2.53 to 4.40 for the same OR (`references/sensitivity-menu.md`).
- **Design type.** `--design cross-sectional|cohort|case-control` (default `cross-sectional`).
  Feeds AW-05's causal-language scan of the drafted text - a real, previously observed defect
  is a cross-sectional Results section that quietly says "X caused a decrease in Y."

### Step 2 - Run the engine

```bash
Rscript scripts/run_assoc.R \
  --data nhanes.csv --exposure bmi --outcome mortstat --model cox --time permth_exm \
  --model2 age,sex,race --model2-rationale "Tier 2: core sociodemographic confounders" \
  --model3 age,sex,race,smoke,alcohol,pa,htn,dm,egfr --model3-rationale "Tier 3: full adjustment" \
  --subgroups agegrp,sex,race,smoke \
  --weights WTMEC8YR --svy-strata SDMVSTRA --svy-psu SDMVPSU \
  --sensitivity trim_1_99,unweighted,evalue,fdr \
  --outdir out/
```

**Via MCP (when the `medstat` server is connected):** call `medstat_run(module="assoc-workflow", args={"data": "nhanes.csv", "exposure": "bmi", "outcome": "mortstat", "model": "cox", "time": "permth_exm", "model2": "age,sex,race", "model2-rationale": "Tier 2: core sociodemographic confounders", "model3": "age,sex,race,smoke,alcohol,pa,htn,dm,egfr", "model3-rationale": "Tier 3: full adjustment", "subgroups": "agegrp,sex,race,smoke", "weights": "WTMEC8YR", "svy-strata": "SDMVSTRA", "svy-psu": "SDMVPSU", "sensitivity": "trim_1_99,unweighted,evalue,fdr", "outdir": "out/"})` with the same flags as keys (drop the leading `--`; `true` for bare switches). The returned manifest lists artifacts, triggered QC rules, `engine_warnings` and the effect table; use `medstat_read(path)` for any file. The Rscript command above remains valid without MCP.

Or drive it from the shared `spec.yaml` (same file `rcs-analysis` reads, so the two modules
share one adjustment set and one design object by construction):

```bash
Rscript scripts/run_assoc.R --spec spec.yaml
```

`Rscript scripts/run_assoc.R --help` lists every option. The ones that matter most beyond the
required `--data`/`--exposure`/`--outcome`/`--model` (`--time` too, for `cox`):

| Option | Use it when |
|---|---|
| `--model1`/`--model2`/`--model3` | always; Model 2 must be `<=` Model 3 |
| `--quantiles K` `--qrule RULE` `--trend-score median\|mean\|rank` | overriding the default 4-group, group-median trend scoring |
| `--exposure-type continuous\|binary\|categorical` `--exposure-ref LEVEL` `--exposure-order a,b,c` `--exposure-missing-level LEVEL` | a binary (0/1) or categorical exposure -- see "Binary, categorical and cut-point exposures" below |
| `--exposure-cuts a,b` `--exposure-cuts-closed left\|right` | a continuous exposure cut at PRE-SPECIFIED points (not quantiles); mutually exclusive with `--quantiles` |
| `--weights --svy-strata --svy-psu` | NHANES and other complex survey data - all three or none |
| `--subgroups a,b,c` `--min-subgroup-n N` | the forest figure and P-interaction; N floor flags thin strata. Continuous columns are refused up front (see Subgroups above) |
| `--subgroup-cuts 'age=65'` | split a numeric `--subgroups` variable into `<65` / `>=65` without preprocessing (one cut per variable; `'age=65;bmi=25'` for several) |
| `--period-interaction --cycle-var NAME` | testing exposure x NHANES-cycle stability |
| `--mediators a,b` `--collider a,b` | QC-only declarations that catch Table-2-fallacy / collider adjustment |
| `--sensitivity ...` `--outcome-rare true\|false` | the sensitivity menu; `--outcome-rare` required with `evalue` + logistic or cox |
| `--with-rcs` | write (never execute) the matching rcs-analysis command for this exposure. Any `--labels` you gave are translated into rcs-analysis's own dialect (`--exposure-label` / `--outcome-label` / `--covar-labels`) so the handed-off run does not open by firing rcs's RC-17 on raw column names. One exception, reported on the console: a covariate display name containing a comma cannot be encoded in `--covar-labels`, whose entries are comma-separated, so that one flag is withheld. |
| `--force` | proceed past a blocked draft after reading `qc/*_qc.md` |
| `--lang en\|cn\|both` | English is the full draft; Chinese is a compact, numerically-real summary, not a full parallel translation (see `references/troubleshooting.md`) |
| `--labels 'a=Label a;b=Label b'` / `--labels-file PATH` | give raw column names (exposure/outcome/covariates/subgroups) a reader-facing display name in Methods/Results/the figure/the tables - every `.csv`/`.json` still keeps the raw name, so nothing that re-parses this run's output is affected. Same CLI convention as `baseline-table`'s `--labels`. |
| `--alpha A` | significance level; also changes the CI width AND every "95% CI" label to match (e.g. `--alpha 0.10` -> "90% CI" everywhere, consistently) |
| `--offset VAR` `--rate-unit N` `--offset-unit-label TEXT` `--count-family F` | the outcome is an event COUNT over unequal exposure time (person-years, device-days) -- see "Two opt-in routes" below |
| `--cluster VAR` `--cluster-method glmm\|gee` `--glmm-engine E` `--gee-se T` | observations are nested inside hospitals/wards/schools/practices -- see "Two opt-in routes" below |
| `--entry-time COL` `--time-scale-label T` `--time-unit U` | Cox only: participants entered observation late (age as the time scale, prevalent cohorts, left truncation) -- see "Delayed entry and non-inferiority / equivalence" below |
| `--ni-margin M` `--ni-direction higher-is-worse\|lower-is-worse` `--equivalence-margin M` `--margin-rationale T` | the question is non-inferiority or equivalence of the Model 3 contrast against a stated margin, not "is it different from the null" -- see the same section |

Read `out/<prefix>_qc.md` first if the run says a rule triggered, then `out/draft/<prefix>_draft.md`.
Do not retype numbers into prose from the console; if an estimate changes, re-run.

### Step 3 - Read the QC report before the draft

`qc/<prefix>_qc.md` runs AW-01 through AW-17 (plus AW-47 / AW-48 when `--entry-time` or a margin is given; `references/qc-rules.md` has the full table, its
PLOS Biology 2025 basis, and exactly which six rules withhold the draft by default:
AW-02, AW-05, AW-07, AW-09, AW-10, AW-16). A blocked draft is not a bug - it means a real,
previously-documented failure mode was detected (too many uncorrected subgroup tests, causal
language in a cross-sectional write-up, a mediator sitting in the adjustment set, ...). Fix the
underlying issue, or re-run with `--force` once you have made a deliberate decision to proceed
anyway (the override is recorded in `provenance/`, not silently taken).

### Step 4 - Read the quartile table and trend test honestly

P for trend answers "is there some monotone ordering across quartiles," nothing more. A real
simulation in `references/troubleshooting.md` shows a symmetric U-shaped association giving
P for trend = 0.283 while the 3-df joint test on the same quartiles is P = 5e-220, and a
plateauing association giving P for trend = 3e-42 with zero additional effect past Q2. Never
write "P for trend was significant, therefore the dose-response relationship is linear" - report
the trend result, and if the shape matters, hand off to `rcs-analysis` (`--with-rcs`) rather than
inferring shape from a single trend statistic.

### Step 5 - Read the subgroup forest with the interaction test, not instead of it

"Significant in men but not in women" is not evidence of effect modification by itself - only a
significant P for interaction is. The engine's own Results prose never makes a bare cross-subgroup
comparison without citing P for interaction next to it (AW-10 exists as a safety net over that,
not the primary control). The stratifying variable is automatically dropped from its own
within-stratum adjustment set - not a style choice, a linear-algebra necessity (it has zero
within-stratum variance there and R would set its coefficient to `NA` if you tried).

## Two opt-in routes: rate outcomes and clustered binary outcomes

Neither route does anything unless you pass its flag. Every command written before these existed
produces byte-identical tables and numerically identical estimates.

### Rate outcomes: `--model poisson --offset VAR`

Use it when the outcome is a COUNT of events and participants were not all observed for the same
length of time -- exacerbations per person-year, infections per 1000 device-days, falls per 1000
patient-days. `--offset` names the **raw, positive** exposure-time column; the engine inserts
`offset(log(VAR))` exactly once. Never hand it an already log-transformed column: the contract is
raw time, and it is never inferred from the values.

```bash
Rscript scripts/run_assoc.R \
  --data copd.csv --exposure blood_eosinophils --outcome exacerbations --model poisson \
  --offset followup_years --count-family auto \
  --rate-unit 100 --offset-unit-label person-years \
  --model2 age,sex --model3 age,sex,fev1_pct_predicted,smoking_status \
  --subgroups sex,gold_stage --outdir out/
```

Exponentiated coefficients become **incidence rate ratios (IRR)** everywhere -- tables, forest
axis, Results, legend. Two extra tables appear: a crude incidence-density table (ratio of SUMS,
never a mean of row-level rates, with exact Poisson limits) and a count-model family diagnostics
table.

`--count-family auto` is a deterministic, auditable route, not a statistical law:

| Pearson dispersion `phi` | primary family |
|---|---|
| `phi <= 1.50` | Poisson |
| `phi > 1.50`, and negative binomial converges with finite positive theta and cuts AIC by at least 2 | negative binomial |
| `phi > 1.50` otherwise | quasi-Poisson |
| any `phi`, complex survey design declared | design-based quasi-Poisson (`svyglm`); `MASS::glm.nb` is never given survey weights |

The `1.50` and the 2-point AIC gap are **engineering thresholds chosen for determinism**, printed
as such in the Methods draft. Quasi-Poisson never gets an AIC -- it has no likelihood. All
candidates, their dispersion and their exposure estimates land in
`tables/<prefix>_count_model_diagnostics.csv`, with exactly one row marked primary, and every one
of them also appears as a row in the sensitivity table. Each row's `Dispersion (phi)` is that
model's **own** Pearson dispersion, so an overdispersed-family row sits near 1; the routing
decision used the canonical Poisson value, and the table footnote says so. The design-based name
belongs to the quasi-Poisson row only -- under a survey design the unweighted Poisson mean model
is still reported as `Poisson`, with its real AIC.

Every refit inherits the offset, including `--sensitivity unweighted` under a survey design: that
row ignores the weights but keeps the exposure-time denominator and the selected count family, so
it is the same estimand as the primary estimate rather than a bare count log-linear coefficient.

Nine extra QC rules apply (AW-18..AW-26): missing/nonfinite/non-positive exposure-time denominator,
zero events (no estimable IRR), a displayed crude stratum with zero or with 1-4 events, Pearson
over- or under-dispersion, an unstable/non-convergent negative-binomial fit, a Poisson-vs-negative-
binomial exposure log-IRR disagreement, and excess zeros against the Poisson-predicted zero share.

### Clustered binary outcomes: `--model logistic --cluster VAR --cluster-method glmm|gee`

Use it when patients sit inside hospitals, wards, practices, villages or schools and that nesting
is a real source of correlation. **The method is a scientific choice made before fitting, and the
engine will never pick the one with the smaller P value** -- they estimate different things:

| You want | Route | What the OR means |
|---|---|---|
| the association for two otherwise comparable people **in the same cluster**, and the cluster heterogeneity itself matters | `--cluster-method glmm` | cluster-specific (conditional) OR from a random-intercept logistic model, plus latent ICC and median odds ratio |
| the **average** association over the population of clusters, with robust marginal inference | `--cluster-method gee` | population-averaged (marginal) OR from exchangeable logistic GEE with a robust sandwich SE |
| a pure **within**-cluster contrast controlling every stable cluster characteristic | not automated here | a conditional/fixed-effects logistic analysis: a different estimand, it cannot estimate a cluster-invariant exposure, and adding hundreds of cluster dummies is not a substitute for it |

```bash
Rscript scripts/run_assoc.R \
  --data cohort.csv --exposure frailty_score --outcome readmit30 --model logistic \
  --cluster hospital_id --cluster-method glmm --glmm-engine lme4 \
  --model2 age,sex --model3 age,sex,comorbidity_count \
  --subgroups sex,hospital_type --outdir out/
```

For GLMM only, the engine reports the random-intercept variance, the latent-scale ICC
(`var / (var + pi^2/3)`) and the median odds ratio (`exp(qnorm(0.75) * sqrt(2 * var))`), with
limits obtained by transforming **one** profile-likelihood interval for the random-intercept SD.
If the profile fails, the point estimates are shown and the limits are left missing (AW-40) --
never a relabelled Wald interval. For GEE the exchangeable working correlation is reported as
`alpha_working` and ICC/MOR are explicitly **not applicable**, never manufactured from it.

`P for interaction` follows the method: a nested-model likelihood-ratio test for GLMM, a robust
joint Wald test for GEE (an estimating-equations fit has no likelihood to ratio).

Seventeen extra QC rules apply (AW-27..AW-43): cluster count, cluster size, singleton share,
constant-outcome clusters, separation, optimizer/gradient/Hessian/singularity audit, GEE solver
status and working-correlation boundary, profile failure, optimizer sensitivity, missing cluster
IDs, and events per fixed-effect parameter.

## Delayed entry and non-inferiority / equivalence (opt-in)

Neither flag does anything unless you pass it; every earlier command is unchanged (checked
byte for byte on a Cox survey run, a plain Cox run, logistic, linear, Poisson with an offset, and survey Poisson).

### `--entry-time COL`: left truncation for a Cox outcome

Use it when people enter the cohort at different times and the risk set must respect that:
**age as the time scale** (everyone enters at their baseline age, `--time` is exit age),
prevalent cohorts, calendar-time analyses where follow-up starts at enrolment. Without it, a
Cox fit on `Surv(time, event)` silently treats every participant as at risk from time 0, which
is biased when entry is late (Cain 2011; Korn 1997 on the time scale). With it, **every** Cox
fit becomes `Surv(entry, time, event)`.

```bash
Rscript scripts/run_assoc.R --data cohort.csv --exposure x --outcome ev --time exit_age --model cox \
  --entry-time entry_age --time-scale-label age --time-unit years \
  --model3 sex,bp --model3-rationale "per protocol" --design cohort --outdir out/
```

`--time-scale-label` and `--time-unit` only fill the Methods sentence; both need `--entry-time`.
Rows need `entry >= 0` and `entry < time` (`MS_INVALID_TIME` otherwise). Where the entry time
goes:

| Route | With `--entry-time` |
|---|---|
| Model 1/2/3 continuous term; quantile-group terms; P for trend | carries the entry time (one formula builder, `.ac_surv_lhs()`) |
| subgroup strata and the joint P for interaction (both nested fits); `--period-interaction` | carries it |
| sensitivity `trim_1_99`; `unweighted` (also under a survey design) | refits carry it |
| sensitivity `evalue`, `fdr`, `cc_vs_mi` | no refit; they read the primary estimate / interaction table |
| survey design | `svycoxph` on the counting-process `Surv`, same single design object |
| AW-44 events per parameter, AW-45 separation, AW-46 Schoenfeld test | computed on the entry-aware Model 3 fit |
| `--with-rcs` | **refused**, `MS_NOT_IMPLEMENTED`: rcs-analysis has no entry-time option, so its command would drop the entry |
| `--model logistic`, `linear`, `poisson` | **refused**, `MS_INVALID_PARAMETER` (left truncation is a Cox concept here) |
| `--offset`, `--cluster` | cannot meet it: those routes already refuse a Cox model |

QC **AW-47** (warning, never blocking): fewer than 10 participants at risk at the first event time
once entry is respected (`entry < t <= time`). Early hazards then rest on a very thin risk set.

### `--ni-margin` / `--equivalence-margin`: non-inferiority and equivalence framing

Reframes how the **Model 3 exposure contrast** is reported. It adds no estimator: the coefficient
and covariance are the Model 3 fit's own, so a run with and without a margin has identical
Model 1-3 tables. The margin lives on the effect scale of `--model`: a **ratio** for
cox / logistic / poisson, a **difference** for linear. The estimate is per one unit of the raw
exposure, so for a treatment contrast code the exposure 0/1.

```bash
# non-inferiority: higher HR is worse, the new arm is acceptable up to HR 1.30
Rscript scripts/run_assoc.R ... --model cox --time t --ni-margin 1.30 --ni-direction higher-is-worse \
  --margin-rationale "retains at least half of the active-control benefit"
# equivalence (TOST): bounds 1/1.25 and 1.25
Rscript scripts/run_assoc.R ... --equivalence-margin 1.25 --margin-rationale "pre-specified clinical equivalence band"
```

- The decision interval is the **two-sided (1 - 2 x alpha) CI** (90% at the default alpha 0.05;
  `--alpha 0.10` gives 80%), the interval that corresponds to a one-sided test at level alpha.
  Methods, Results, the table and its footnote all state that level; it is **not** the 95% interval
  of the Model 1-3 table.
- NI: `--ni-direction` is mandatory and never inferred. The margin must lie on the harmful side
  (higher-is-worse: ratio > 1 or difference > 0; lower-is-worse: ratio in (0, 1) or difference < 0),
  else `MS_INVALID_PARAMETER`. The one-sided P is `pnorm((log(est) - log(M)) / se)` for higher-is-worse
  (`1 -` that for lower-is-worse), with the same t-or-z reference as the primary CI (design df under
  a survey design, residual df for an unweighted linear fit).
- Verdict, built from the numbers: **non-inferiority was demonstrated** only when the decision
  interval excludes the margin; otherwise **inferior** when the same interval excludes the null on the
  harmful side; otherwise **inconclusive**. If non-inferiority holds while the interval also excludes
  the null on the harmful side, the sentence says so (a statistically real excess that stays within
  the margin).
- Equivalence (TOST): bounds `1/M` and `M` (ratio, `M > 1`) or `-M` and `+M` (difference); P is the
  larger of the two one-sided P values; verdicts **equivalence was demonstrated** / **not equivalent**
  (the whole interval lies beyond a bound) / **inconclusive**. `--ni-margin` and
  `--equivalence-margin` are separate questions and cannot be combined.
- **AW-48 (blocking without `--force`)**: a margin without `--margin-rationale`. A margin is a
  clinical judgement and a draft that states a verdict against an unexplained margin is withheld.
  The NI table is still written (its rationale cell reads "not given").

Output: `tables/<prefix>_ni.csv` (one row: estimate, decision CI and its level, margin(s), the
relevant P values, verdict, rationale, N, survey flag) and `tables/<prefix>_ni.md`, plus one
Methods and one Results paragraph. `references/delayed-entry-and-ni-notes.md` records the rulings.

## Binary, categorical and cut-point exposures (opt-in)

None of these flags does anything unless you pass it; every earlier command is unchanged (checked file by
file on eight command shapes: survey Cox with subgroups/sensitivity/RCS hand-off, binary logistic with and
without `--quantiles 2`, linear, Poisson with and without an offset, delayed-entry Cox with a margin, `--lang both`).

| Route | What it does |
|---|---|
| `--exposure-type binary` | Officially supported. The exposure must be numeric 0/1 (any other two-level coding goes through `categorical` with `--exposure-ref`). Model 1/2/3 rows are the exposed-vs-unexposed contrast, subgroups / sensitivity / margins all work as for any single exposure, and the quantile table is suppressed with a one-line note (`tables/<prefix>_quantile_detail.md`). Combining it with `--quantiles` is refused. |
| `--exposure-type categorical` | A factor exposure. One row per non-reference level in every tier, a **joint P** for all level contrasts (design-based Wald F with design df under a survey design, otherwise a nested likelihood-ratio test; F for a linear outcome), the same complete-case set in every tier. `--exposure-ref` names the reference (default: the first level of `--exposure-order`, else the first level in factor / sort order; Methods say which). `--exposure-order a,b,c` adds a per-step trend term (ordinal position 1..m as one continuous term); levels left out of the order enter that model as separate indicators so the rows stay identical. More than 10 distinct values is refused as "this is a continuous variable". |
| `--exposure-cuts a,b` | A continuous exposure cut at the stated points into k+1 groups, lowest group = reference. Intervals are **left-closed** `[a, b)` by default; `--exposure-cuts-closed right` gives `(a, b]` (needed when a published band is "0 / >0-50% / >50%" and values equal to a cut point exist). Per-group rows plus a per-grade trend term (grade 1..k). Methods say "pre-specified cut points", never quantiles; the table footnote states which side is closed. |

**A level the user names as a missing category** (for example `Not recorded`) is a legitimate level: the participant
is kept in its own level, the contrast against the reference level is reported like any other, and **it encodes
informative missingness; it is not imputation and its contrast is not an exposure effect**. Declare it with
`--exposure-missing-level LEVEL` and the Methods and Results say exactly that (it cannot be the reference or part of
`--exposure-order`). The missing value must already be written as a level in the data column (an empty cell is still
a missing value and drops the row, as everywhere in this module). AW-50 nudges when a level looks like a missing category
(`not recorded`, `unknown`, `missing`, ...) but was not declared.

Reported per tier: reference row, each level contrast (HR/OR/RR/difference with the usual CI and P), `P overall (joint test)`,
and `P for trend` when an order or cuts exist. Extra files: `tables/<prefix>_exposure_levels.{csv,md}` (definition, n,
events, weighted share, trend score), `tables/<prefix>_joint_test.{csv,md}`; `quantile_detail` is not written. QC adds AW-49
(an exposure level with fewer than 10 participants or fewer than 5 events; engineering guides, warning) and AW-50.

Refused on `categorical` and `--exposure-cuts` runs, with `MS_NOT_IMPLEMENTED` and the reason, because each needs one exposure
contrast: `--sensitivity`, `--period-interaction`, `--ni-margin` / `--equivalence-margin`, `--offset`, `--cluster`,
`--lang cn|both` (English only), and `--with-rcs` on `categorical`. Use `--exposure-type binary` (or one contrast at a time)
when those are needed. Delayed entry (`--entry-time`) and survey designs work unchanged.

**`--subgroups` on these routes shows one fixed contrast.** It is allowed only when you declare the contrast: `--headline-level L`
(the level shown) **and** `--exposure-ref R` (the level it is compared with); if either is missing the run stops with
`MS_INVALID_PARAMETER` - the engine never picks or substitutes a level (on `--exposure-cuts` the reference is always the lowest
group, so `--exposure-ref` must name it, for example `--exposure-ref '<25' --headline-level '>=30'`). Within every subgroup level the
fully adjusted model (Model 3) is refitted with the exposure as a factor with all its levels and `R` as reference, and the `L` versus
`R` effect is reported on the usual scale (OR / HR / beta) with its CI; under a survey design each stratum is a **domain of the full
design** (`subset(design, ...)`), never a design rebuilt on filtered rows. The subgroup table and forest keep the binary route's
schema plus the columns `contrast` (`"L vs R"`), `n_level`, `n_reference`, `events_level`, `events_reference`, `flag` and
`p_interaction_contrast`. `p_interaction` is the joint test of **all** exposure-level x subgroup product terms on the full sample
(df = (k-1)(m-1); design-based Wald F under a survey design, otherwise a likelihood-ratio test); `p_interaction_contrast` tests only
the product terms of the L-vs-R contrast (df = m-1). Benjamini-Hochberg correction across the subgroup variables is applied
automatically on these routes (the `fdr` token cannot be asked for, as `--sensitivity` is refused), raw `p_interaction` kept next to
`p_adjusted`. A stratum in which L or R has no events, too few participants, or an inestimable contrast keeps its row with the
estimate and CI empty and a `flag` (for example `zero_events_level`); the run still succeeds and QC does not treat it as fatal.

## What gets produced

| File | Contents |
|---|---|
| `tables/<prefix>_model_progression.{csv,md}` | Model 1/2/3, continuous exposure + Q1-QK (Q1 reference) + a "P for trend" row per tier, shared N in the footnote |
| `tables/<prefix>_trend_test.{csv,md}` | the same P-for-trend numbers, one row per model tier, plus the trend term's own coefficient |
| `tables/<prefix>_exposure_levels.{csv,md}`, `tables/<prefix>_joint_test.{csv,md}` | grouped-exposure runs only (`categorical`, `--exposure-cuts`): level definitions / counts / weighted share, and the joint P per tier; replace `quantile_detail` |
| `tables/<prefix>_quantile_detail.{csv,md}` | cut-points, unweighted N, weighted population %, trend score per quantile group; an extension run adds events / exposure time / incidence density (rate) or clusters represented / events / non-events (cluster), rendered with display headers in the `.md` and machine names in the `.csv` |
| `tables/<prefix>_sensitivity_summary.{csv,md}` | every requested scenario, automated or placeholder, with a direction-consistency flag |
| `tables/<prefix>_subgroup_detail.csv` `tables/<prefix>_interaction_tests.csv` | the forest figure's underlying numbers (each subgroup variable's bold header line is a structural row marked `row_role = subgroup_header`: its effect_type/estimate/n_unweighted are empty by design and the effect-table validator exempts exactly those marked rows; every stratum row carries `stratum_var` = the subgroup variable and `stratum` = the level, so two subgroup variables that both have 0/1 levels stay distinguishable to the publication layer); `interaction_tests.csv` gets a `p_adjusted`/`p_adj_method` column (BH) when `--sensitivity ...,fdr` is given |
| `figures/<prefix>_subgroup_forest.{png,pdf}` | the forest plot (only if `--subgroups` given; on a categorical / cuts route it shows the one declared contrast) |
| `draft/<prefix>_draft.md` | Methods / Results / figure legend (+ Chinese summary with `--lang cn/both`); withheld with an explanation if QC blocked it |
| `draft/<prefix>_rcs_handoff_command.txt` | the equivalent rcs-analysis command (only with `--with-rcs`; never executed) |
| `qc/<prefix>_qc.{md,csv}` | AW-01..AW-17, grouped by severity, blocking rules called out; every rule states why it did or did not trigger |
| `provenance/<prefix>_spec_used.yaml`, `provenance/session_info.txt` | a replayable spec (`--spec provenance/<prefix>_spec_used.yaml`) covering everything `_shared/scripts/spec.R`'s schema currently supports (including the full survey design), plus a `--force` audit-trail comment; see the file's own header comment for what that schema cannot yet express |
| `tables/<prefix>_crude_incidence_density.{csv,md}` | rate route only: events, exposure time, incidence density per `--rate-unit`, exact Poisson CI -- Overall plus each exposure group |
| `tables/<prefix>_count_model_diagnostics.{csv,md}` | rate route only: every count family fitted, its dispersion, AIC/theta where they exist, its exposure IRR, and why it holds its role; exactly one row is primary |
| `tables/<prefix>_cluster_diagnostics.{csv,md}` | cluster route only: cluster count and size distribution, singleton and constant-outcome shares, event split, and the full optimizer / solver audit |
| `tables/<prefix>_ni.{csv,md}` | `--ni-margin` / `--equivalence-margin` only: one row with the Model 3 estimate, the two-sided (1 - 2 alpha) CI and its level, the margin(s), the one-sided / TOST P values, the verdict and the margin rationale |
| `tables/<prefix>_cluster_heterogeneity.{csv,md}` | cluster route only: GLMM random-intercept SD/variance, latent ICC and median odds ratio with transformed profile limits; GEE working-correlation alpha with ICC/MOR marked not applicable |
| `<prefix>_results.json` | machine-readable key numbers, for downstream text/QA; gains a `rate_analysis` or `cluster_analysis` object in an extension run |
| `qc/model_diagnostics.{json,csv}` | WP-I2: one record per fitted model slot (`model1`, `model2`, `model3`): analysed N, outcome-model family, converged, rank, parameters, full rank, finite coefficients, finite standard errors, the fit-time warnings (recorded, not muffled), and for plain logistic fits `complete_or_quasi_separation` from the signed-design feasibility LP (`lpSolve`). `all_covariate_patterns_have_events_and_nonevents` / `any_covariate_pattern_cell_below10` are filled only when every right-hand-side variable is categorical or binary. Anything not defined for a fit (separation under a survey design, for Cox, or without `lpSolve`; pattern counts with a continuous term) is `null` with a stated `*_reason`, never a guess. AW-51 appears in the QC report only when a record flags a problem. |

**The `contrast` column marks the primary per-unit row (WP-I2).** `tables/<prefix>_model_progression.csv` carries the optional `contrast` column of the shared effect-table schema (`_shared/docs/effect_table_schema.md`; free text, no closed vocabulary). For the continuous and binary-exposure routes the values are `per_unit` (the exposure coefficient per one unit; for a 0/1 exposure that is exposed versus unexposed), `reference` (the Q1 row), `vs_reference` (Q2..QK against Q1) and `trend` (the "P for trend" row). Select the primary contrast with `contrast == "per_unit"` and `analysis_id == "model3"` instead of looking for a blank `level`. The categorical and `--exposure-cuts` routes have no single per-unit row and do not write the marker. The `contrast` column exists only in this table; other effect tables keep their column set.

## Hard rules

These exist because each corresponds to a real, previously measured defect (see
`references/troubleshooting.md` for the numbers behind every one of these).

- Never fit Model 1/2/3 on different N. One complete-case set, computed from Model 3's variables,
  reused unchanged across all three tiers.
- Never build a domain (a subgroup, a trim, complete cases) by filtering a data frame and
  re-building the survey design. Always `subset()`/`safe_domain()` off the one design built from
  the full data - filtering first can silently halve a standard error while leaving the point
  estimate untouched.
- Never compute quartile cut-points from the unweighted sample when a survey design is declared -
  use `svyquantile()`, so "Q1" actually means the bottom ~25% of the *weighted* population.
- Never read P for trend as evidence about shape (linear vs. U-shaped vs. plateau). It tests
  monotonicity, not linearity, and it has essentially zero power against a symmetric U shape.
- Never use the single smallest individual-coefficient P-value as "P for interaction." Always the
  joint test of the full interaction term.
- Never run `anova(..., test="Chisq")` on a weighted (`svyglm`/`svycoxph`) nested-model comparison
  - it is systematically anti-conservative under a design. Always the F/t reference with design
  degrees of freedom.
- Never report an E-value without stating whether the outcome was treated as rare - the same OR
  gives a materially different E-value either way.
- Never let the subgroup forest figure and the Model 1/2/3 table come from different covariate
  sets or a different complete-case set (this module and `rcs-analysis` share the mechanism -
  `model_spec_hash` - that makes this machine-checkable, not just a house rule).
- Never silently drop a high-severity QC finding to produce a draft. Withhold the draft, or
  require an explicit, recorded `--force`.

## When this is the wrong tool

- **The question is about the shape of the dose-response curve** (J/U/L-shaped, threshold,
  saturation) rather than a linear/quartile summary - use `rcs-analysis`, or let this module hand
  off to it with `--with-rcs` once the quartile table hints at non-monotonicity.
- **Combining effect estimates from multiple published studies** - that is meta-analysis. It also
  draws a forest plot, but each row is an independent study, not a subset of one cohort; a
  different statistical object entirely (see `references/troubleshooting.md`'s note on why the
  845-skill library's other "forest plot" hits are all meta-analysis and none of them cover this
  module's use case).
- **Table 1 baseline characteristics** - a separate `baseline-table` module (not yet shipped);
  this module's tables are all effect estimates, never descriptive statistics of the sample.
- **The exposure is categorical to begin with** (already discrete groups, not a continuous
  variable being cut into quartiles) - `--quantiles` has nothing to bin; use
  `--exposure-type categorical` (or `--exposure-type binary` for 0/1), see "Binary, categorical and
  cut-point exposures" above.
- **Additive-scale interaction is the actual target** (RERI/AP/S, not just "does the ratio differ
  by subgroup") - this module only tests the multiplicative scale (AW-13 says so in every run);
  route to `interaction-analysis` (not yet shipped) for additive-scale measures.
- **Mediation is the actual question**, not confounding control - if a candidate mediator sits in
  the Model 3 adjustment set, AW-07 will say so (and block the draft); the fix is a mediation
  analysis, not adding the variable to a regression.

## Reference files

Read these when the situation calls for them rather than up front.

| Situation | File |
|---|---|
| Need the exact Methods/Results wording for each artefact, verbatim | `references/reporting-templates.md` |
| A QC rule triggered and you want the full rationale, or you're deciding severity/blocking | `references/qc-rules.md` |
| Choosing which sensitivity tokens to run, or writing the placeholder ones by hand | `references/sensitivity-menu.md` |
| Something broke, a number looks wrong, or you want the evidence behind a hard rule | `references/troubleshooting.md` |
| Choosing between GLMM and GEE, reading an ICC/MOR, or deciding a count family, and you want the sources | `references/rate-and-cluster-routes.md` |
| Using `--entry-time` or a non-inferiority / equivalence margin and you want the rulings and sources | `references/delayed-entry-and-ni-notes.md` |

## Known limitations

What this module is deliberately NOT for is stated in the routing description in the frontmatter above (the "NOT for ..." sentences). Known gaps, deferred items, and the disposition of every audited defect are tracked in this module's adversarial audit records (`tests/audit-findings.md` + item-by-item `tests/audit-resolution.md`) and the suite acceptance record (`acceptance/reports/assoc-workflow-acceptance.md`) -- consult those before extending scope rather than assuming an absent feature is an oversight.

### Added with the rate and clustered-binary routes

These are scope decisions, not oversights. Each one is a place where the honest answer was "a
different analysis", and the engine says so rather than approximating it.

- **An offset is not a recurrent-event model.** `offset(log(time))` corrects for unequal exposure
  time. It does nothing about correlation between repeated events in the same person. Andersen-Gill,
  frailty and conditional-Poisson models are out of scope, and the rate Methods draft says so in
  every run.
- **Excess zeros are diagnosed, never modelled.** AW-26 compares the observed zero fraction with
  the mean Poisson-predicted zero probability and blocks the draft past 0.10. It does not fit a
  zero-inflated or hurdle model, and a triggered AW-26 is not permission to invent one.
- **The count-family thresholds are engineering, not evidence.** `phi > 1.50` and a 2-point AIC gap
  exist to make `--count-family auto` deterministic and auditable. They are printed as such and
  must never be quoted as a statistical rule. Pin the family with `--count-family` when the
  analysis plan already decided.
- **Quasi-Poisson and negative binomial are not interchangeable.** They assume different
  mean-variance relationships and can give different coefficients, not just different standard
  errors (Ver Hoef 2007, PMID 18051645). AW-25 blocks the draft when the Poisson and
  negative-binomial exposure log-IRRs disagree by more than 0.25 or in sign.
- **A GLMM OR and a GEE OR are different targets.** For a nonlinear link the conditional and the
  marginal odds ratio differ even when both fits are correct (Zeger 1988, PMID 3233245). The engine
  refuses to rank them; if you run both, present both estimands explicitly.
- **A GEE working correlation is not an ICC.** It is reported as `alpha_working` and ICC/MOR rows
  are marked "Not applicable" for GEE. Nothing derives one from the other.
- **No named finite-sample GEE correction is implemented.** `--gee-se jack|j1s|fij` are geepack's
  own covariance options. They are NOT Mancl-DeRouen, Fay-Graubard or Kauermann-Carroll, and must
  never be relabelled as such. With fewer than 40 clusters AW-28 blocks the draft for exactly this
  reason.
- **Only one clustering level, only a random intercept.** No random slopes, no nested or crossed
  effects, no clustered rate models (`--cluster` with `--offset` is refused), and no ordinal or
  multinomial GEE.
- **Survey design plus clustering is refused.** Probability weights are not silently reinterpreted
  as GLMM prior weights or GEE frequency weights. A surveyed marginal model needs its own
  researched contract.
- **Fixed-effects (conditional) logistic regression is documented, not implemented.** It answers a
  within-cluster question, cannot estimate a cluster-invariant exposure, and brings its own
  separation and incidental-parameter problems. It is never selected automatically.
- **A single observed outcome class is a hard error, not a QC row.** No clustered logistic fit
  exists in that state, so there is no report to attach a finding to; the error quotes AW-32's
  wording verbatim.
- **`--glmm-engine GLMMadaptive` is not implemented.** A requested-but-unavailable (or
  unimplemented) engine is a named hard error that points at `--glmm-engine lme4`. It is never
  silently substituted, because the engine is provenance-relevant.
- **Extension keys ride a module-local spec bridge.** `_shared/scripts/spec.R` validates against a
  strict unknown-key whitelist and is read-only for this module, so `run_assoc.R` lifts the eight
  extension keys out of a `--spec` file itself before handing the rest to the shared reader.
  Replay is exact, but teaching `spec.R` these keys is an open item for the suite.


### Added with the grouped-exposure routes (WP-M3)

- **One exposure contrast is the unit of the forest, the sensitivity menu and the margins.** A categorical or cut-point
  exposure has several, so those features are refused there rather than silently reduced to one level.
- **Cut-point intervals default to left-closed**, as stated in the table footnote; `--exposure-cuts-closed right` exists
  because published bands such as "0 / >0-50% / >50%" are right-closed and tied values sit exactly on the cut point.
- **The per-step trend is a log-linear summary**, not evidence of shape; the draft says the level contrasts are the
  primary result. Scores are the ordinal position of the level, never the level's numeric value.
- **A joint test is not a trend test.** The joint P tests all level contrasts at once (design-based Wald F under a survey
  design, otherwise a nested LRT; Cox LRT is the partial-likelihood one).
- **The AW-49 thresholds (10 participants, 5 events) are engineering guides**, not statistical rules.

### Added with delayed entry and NI / equivalence framing

- **Entry is not part of `model_spec_hash`.** The hash fingerprints covariates and N; the entry
  column is common to every artefact of one run, so the figure/table consistency check is unaffected.
- **The risk-set warning looks at the first event time only** (AW-47, threshold 10). It does not scan
  every event time; a thin risk set later in follow-up is not flagged.
- **Margins are never inferred or defaulted**, and a margin on the wrong side of the null is refused
  rather than reinterpreted. The module does not choose or defend a margin; AW-48 only insists that one
  was stated.
- **NI/equivalence reuse Model 3 as fitted.** A per-protocol vs intention-to-treat contrast, a
  hazard-difference margin or an absolute-risk margin are different estimands and are not computed.
- **Equivalence bounds are symmetric** on the analysis scale (`1/M`, `M` for ratios). Asymmetric
  bounds are not supported.
