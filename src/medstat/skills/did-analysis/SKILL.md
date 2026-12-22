---
name: did-analysis
description: >
  Evaluate a policy, programme or system change that hit SOME units and not others, using a comparison
  group: canonical two-by-two difference-in-differences (DiD) as a two-way fixed-effects regression
  with unit and period effects and cluster-robust standard errors; an event study (dynamic DiD) with
  leads and lags relative to treatment, the reference period -1 and a joint pre-trend test as the
  parallel-trends diagnostic; the Callaway-Sant'Anna estimator when adoption is STAGGERED (the plain
  two-way fixed-effects estimate is biased under heterogeneous effects, so the run is refused without
  the did package unless --force); continuous, binary (linear probability model primary, logistic
  interaction secondary) and count outcomes (quasi-Poisson, log-exposure offset, ratio of rate
  ratios); placebo treatment-time and placebo-outcome tests; a wild cluster bootstrap P when clusters
  are few; analytic weights; a parallel-trends figure, an event-study figure, an effect table and
  drafted Methods and Results with every number read from the fit. Use this whenever the question is
  "did the policy change the outcome relative to a comparison group": a hospital payment reform,
  a smoking ban, a screening programme rolled out in some regions, a new clinical pathway in some
  wards. Trigger words: difference-in-differences, difference in differences, DiD, DID, diff-in-diff,
  双重差分, 倍差法, 政策评估, 对照组, 事件研究, event study, dynamic DiD, parallel trends, 平行趋势,
  pre-trend, 前趋势, two-way fixed effects, TWFE, 双向固定效应, staggered adoption, staggered DiD,
  交错实施, Callaway Sant'Anna, Goodman-Bacon, Sun and Abraham, placebo test, 安慰剂检验, wild cluster
  bootstrap, 小样本聚类稳健, policy evaluation with a control group. NOT for ONE series with no
  comparison group (use its-analysis), NOT for the same people measured repeatedly when the question
  is group-by-time change in a trial or cohort (use longitudinal-change), NOT for confounding by
  indication in individual-level data (use propensity-score), NOT for synthetic control, regression
  discontinuity or instrumental-variable designs (not implemented), and NOT a substitute for a
  randomised comparison.
license: MIT
---

# A difference-in-differences estimate is only as good as the parallel-trends argument behind it, so the module makes you look at the pre-period.

DiD compares the change in the treated units with the change in comparison units. It removes any
stable difference between the groups and any shock common to both, and nothing else. The estimate
carries a causal reading only if, without the policy, the treated units would have followed the
comparison units' trend. That assumption cannot be tested in the post-period. The pre-period
coefficients of an event study are the only empirical window on it, so this module draws the window
by default in the QC report and asks for it by name (`--event-study`). It also refuses the one
design where the textbook estimator is known to mislead: staggered adoption analysed with two-way
fixed effects.

Method basis: Bertrand, Duflo and Mullainathan 2004 (QJE 119:249) for clustering at the level of
treatment; Goodman-Bacon 2021 (J Econometrics 225:254), de Chaisemartin and D'Haultfoeuille 2020
(AER 110:2964), Callaway and Sant'Anna 2021 (J Econometrics 225:200) and Sun and Abraham 2021
(J Econometrics 225:175) for staggered timing; Roth 2022 (AER Insights 4:305) and Roth et al. 2023
(J Econometrics 235:2218) for pre-trends and falsification; Cameron, Gelbach and Miller 2008
(Rev Econ Stat 90:414) and Kline and Santos 2012 (J Econometric Methods 1:23) for few clusters;
Wooldridge 2023 (Econometrics J 26:C31) for count outcomes. Every ruling this module makes beyond
those sources is in `references/method-notes.md`.

## The things to internalise

1. **The unit is where treatment is assigned.** A hospital, a region, a ward. Several rows per
   unit and period (patients nested in hospital-periods) are fine: standard errors are clustered at
   the unit, never at the row. Treatment is always `treated unit AND period at or after its
   treatment time`; it is absorbing.
2. **The estimate is an average of comparisons, and which comparisons depends on timing.** With one
   treatment period it is the classical difference in changes. With staggered timing, two-way fixed
   effects uses already-treated units as comparisons and can be wrong, even in sign, when effects
   change over time (rule DD-03). The module then runs Callaway-Sant'Anna as the primary estimate
   and reports two-way fixed effects only as a comparison. Without the `did` package the run is
   refused (typed `MS_MISSING_PACKAGE`, only the QC record is written); `--force` runs two-way fixed
   effects alone and says so in every drafted sentence.
3. **A non-rejected pre-trend test is not proof.** Rule DD-02 fires when the lead coefficients are
   jointly different from zero and the drafted Results then say "pre-trends were detected" and that
   the parallel-trends assumption is not supported. When the test does not reject, the text says the
   test has limited power (Roth 2022). Without `--event-study` the QC says parallel trends were not
   examined at all.
4. **Few clusters make the usual P value too small.** Under 20 clusters (DD-04) a wild cluster
   bootstrap P (B = 999, seeded) is computed and printed beside the Wald P; read the larger one.
5. **A binary outcome has two answers on two scales.** The primary estimate is a linear probability
   model (a difference in risk changes). The logistic interaction odds ratio is a secondary
   estimate on the odds scale, with group and period effects only (unit effects in a logit suffer the
   incidental-parameters problem). They answer different questions and the table labels both.
6. **A count outcome is modelled as a rate.** Quasi-Poisson with a log link, unit and period fixed
   effects and an optional `--offset` for exposure. The estimate is a ratio of rate ratios.
7. **Weights are analytic, not a design.** `--weights` enter a weighted least-squares or weighted
   quasi-likelihood fit; strata and primary sampling units are not modelled (DD-09). For a design-based
   analysis use `survey-design`.
8. **No covariates in this version.** The estimand is the unconditional (no-covariate) DiD; time-varying
   confounders are not adjusted for. State that parallel trends is assumed without conditioning.

## Workflow

### Step 1 - Shape the data: one row per unit and period

| Column | Flag |
|---|---|
| outcome | `--outcome` (continuous, 0/1, or a count with `--outcome-type count`) |
| unit | `--unit` (the level at which treatment is assigned) |
| numeric period | `--time` (a year or period number; dates are refused) |

### Step 2 - Declare the treatment (exactly one of three ways)

| You have | Flags |
|---|---|
| A treated-group 0/1 and a post-period 0/1 | `--treated g --post p` (`g` constant within a unit; `p` the same for all units in a period, 0 to 1 once) |
| A treated-group 0/1 and one treatment period | `--treated g --treatment-time 2015` |
| Each unit's own first treated period (blank = never treated) | `--treatment-time first_treated` (different values = staggered adoption) |

### Step 3 - Run it

```bash
Rscript scripts/run_did.R --data panel.csv --outcome admit_rate --unit hospital --time year \
  --treated reform --post post --event-study --placebo-time 2012 \
  --labels "admit_rate=Admission rate per 1000;year=Year" --outdir did-output --prefix reform
```

**Via MCP (when the `medstat` server is connected):** call `medstat_run(module="did-analysis",
args={"data": "panel.csv", "outcome": "admit_rate", "unit": "hospital", "time": "year", "treated":
"reform", "post": "post", "event-study": "true", "placebo-time": "2012", "labels": "admit_rate=Admission
rate per 1000;year=Year", "outdir": "did-output", "prefix": "reform"})` with the same flags as keys
(drop the leading `--`; `true` for bare switches such as `event-study` and `force`). The manifest lists
artifacts, triggered QC rules and the effect table; `medstat_read(path)` opens any file.
`Rscript scripts/run_did.R --help` lists every option.

Variants:

```bash
# staggered adoption (first treated period per unit; blank = never treated)
Rscript scripts/run_did.R --data panel.csv --outcome y --unit county --time year \
  --treatment-time adopt_year --event-study --outdir stag-output
# count outcome with an exposure offset, clustered by a region that contains whole units
Rscript scripts/run_did.R --data panel.csv --outcome events --unit ward --time quarter \
  --treated pilot --post post --outcome-type count --offset bed_days --cluster hospital --outdir count-output
```

### Step 4 - Read `qc/<prefix>_qc.md`, then the event-study figure, then the draft

DD-02, DD-03 and DD-04 decide whether the headline number can be quoted as it is.

## Flags

| Flag | Use it when |
|---|---|
| `--data`, `--outcome`, `--unit`, `--time`, `--outdir` | always |
| `--treated`, `--post`, `--treatment-time` | the treatment definition (see Step 2); `--post` and `--treatment-time` are exclusive |
| `--outcome-type auto\|continuous\|binary\|count` | default `auto` (0/1 is binary, else continuous); a count must be declared |
| `--offset NAME` | count outcome: log-exposure offset |
| `--weights NAME` | analytic weights (DD-09) |
| `--cluster NAME` | cluster variable that contains whole units (default: the unit) |
| `--event-study` | event-study coefficients and the joint pre-trend test; needs at least two pre-periods (DD-01) |
| `--max-lead N`, `--max-lag N` | event-study window; two-way fixed-effects end points are binned, Callaway-Sant'Anna end points dropped |
| `--placebo-time T` | fake treatment at period T inside the pre-treatment window |
| `--placebo-outcome NAME` | same specification on an outcome the policy cannot affect |
| `--wild-bootstrap auto\|on\|off`, `--boot-reps N` | wild cluster bootstrap P; default auto = under 20 clusters, 999 replications, seeded |
| `--labels PATH\|'a=A;b=B'` | reader-facing labels |
| `--digits N`, `--prefix`, `--alpha`, `--seed`, `--spec FILE` | decimals, file prefix, two-sided alpha, seed, replayable YAML |
| `--force` | proceed despite DD-01, DD-03 or DD-06; recorded in the QC report |

## What gets produced

| File | Contents |
|---|---|
| `tables/<prefix>_did_main.{csv,md}` | every estimate: primary, secondary (logistic) or comparison (two-way fixed effects under staggering); CI, P, wild-bootstrap P, units, treated units, periods, clusters, standard-error type |
| `tables/<prefix>_event_study.{csv,md}` | `--event-study`: coefficient by period relative to treatment with the reference row and the joint pre-trend test in the footnote; both estimators when staggered |
| `tables/<prefix>_placebo.{csv,md}` | when a placebo flag is given |
| `tables/<prefix>_group_means.csv` | group (or cohort) means by period, rates when an offset is declared |
| `tables/<prefix>_effect_table.csv` | every released estimate in the shared tidy schema (`beta`, `prop_diff`, `OR`, `IRR`) |
| `figures/<prefix>_parallel_trends.png`, `<prefix>_event_study.png` | group means over time with the treatment time marked; event-study coefficient plot |
| `draft/<prefix>_{methods,results}.md` | English drafts, every number read from the fitted results |
| `qc/<prefix>_qc.{csv,md}` `_diagnostics.csv` | DD-01..DD-13 with severity, action and source |
| `provenance/<prefix>_{results.json,resolved_spec.yml,session_info.txt}` | key results, a replayable spec (`--spec`), package versions |

## QC rules

| Rule | Severity | One-line source |
|---|---|---|
| DD-01 Event study has at least two pre-treatment periods | blocking (`--force`) | WP-N5 spec; Roth 2022 |
| DD-02 Pre-trends: leads do not reject parallel trends | warning | Roth 2022; Kahn-Lang and Lang 2020 |
| DD-03 Staggered adoption analysed with a heterogeneity-robust estimator | blocking (`--force`) | Goodman-Bacon 2021; Callaway and Sant'Anna 2021 |
| DD-04 Enough clusters (at least 20) | warning | Bertrand et al. 2004; Cameron et al. 2008 |
| DD-05 Balanced panel | warning | Callaway and Sant'Anna 2021 |
| DD-06 At least two treated and two comparison units | blocking (`--force`) | Conley and Taber 2011 |
| DD-07 Outcome scale and functional form disclosed | info | Angrist and Pischke 2009; Wooldridge 2023 |
| DD-08 Complete-case exclusions disclosed | warning | suite convention |
| DD-09 Weights are analytic, not design-based | warning | Solon et al. 2015 |
| DD-10 Placebo tests do not reject | warning | Roth et al. 2023 |
| DD-11 Several rows per unit and period | info | Bertrand et al. 2004 |
| DD-12 Labels cover every reader-facing variable | warning | suite convention |
| DD-13 Treatment definition and clustering declared | refusal in the argument layer | Roth et al. 2023 |

Full trigger conditions and required actions: `references/qc-rules.md`.

## Hard rules

- Never describe parallel trends as supported without the pre-period coefficients in front of you.
- Never report a two-way fixed-effects estimate under staggered adoption as the effect; without a
  heterogeneity-robust estimator the module refuses.
- Never quote the Wald P alone when there are fewer than 20 clusters.
- Never read the logistic interaction odds ratio as a difference in risks.
- A missing package is typed `MS_MISSING_PACKAGE`: `did` missing refuses a staggered design with only
  the QC record written; `sandwich` or `ggplot2` missing refuses every run.
- Never print a raw column name on a reader-facing surface.

## When this is the wrong tool

- **One series, no comparison group.** `its-analysis`.
- **Repeated measures on people, group-by-time change.** `longitudinal-change`.
- **Individual-level confounding by indication.** `propensity-score` or `target-trial`.
- **Synthetic control, regression discontinuity, instrumental variables.** Not implemented.
- **Design-based variances for a complex survey.** `survey-design` and a svyglm formulation.

## Reference files

| Situation | File |
|---|---|
| A DD-* guardrail triggered | `references/qc-rules.md` |
| Why a default is what it is (clustering, df, bootstrap, binning, count and binary models, placebo definition) | `references/method-notes.md` |

## Known limitations

- **No covariates.** Unconditional parallel trends only; time-varying confounders are not modelled.
- **Dense dummy-variable fit.** Unit and period effects are dummy variables, so a panel with several
  thousand units is slow; refusal is not enforced, aggregate the unit level if needed.
- **Callaway-Sant'Anna for continuous and binary outcomes only,** with never-treated (or, absent
  those, not-yet-treated) comparisons, an outcome-regression estimator without covariates and
  pointwise (not uniform) event-study intervals. A count outcome under staggered timing is refused.
- **The wild cluster bootstrap is for the two-way fixed-effects estimate** (and the logistic and
  placebo fits), not for Callaway-Sant'Anna. Rademacher weights have only 2^G distinct draws, so
  with fewer than about 12 clusters the bootstrap P is coarse.
- **Binary outcomes: no heterogeneity-robust logit.** The logistic estimate is a secondary two-group
  interaction.
- **Analytic weights only,** no strata or PSU machinery.
