---
name: interval-censored-survival
description: >
  Analyse time-to-event data where the event is only known to lie BETWEEN two visits (interval censoring) or where
  participants enter the risk set late (left truncation, delayed entry, age as the time scale). Interval-censored route:
  the Turnbull non-parametric maximum likelihood estimator drawn as step curves with the Turnbull intervals shaded
  (never as a smooth line through the gaps), survival at fixed times with identified bounds, a generalised log-rank
  group test (interval::ictest when installed, otherwise a built-in Sun 1996 score test with a permutation reference),
  the semi-parametric proportional hazards model (icenReg::ic_sp with bootstrap standard errors), parametric Weibull
  proportional hazards plus lognormal and loglogistic accelerated failure time models (survreg, AIC across the three),
  and a midpoint-imputation Cox model reported beside the interval-censored estimate as a sensitivity analysis that is
  shown to understate the standard error. Delayed-entry route: Kaplan-Meier and Cox models with the risk set built
  after entry, the number at risk after entry, and a Cox model that ignores entry as the sensitivity comparison.
  Model 1/2/3 progression, hazard-ratio forest plot, effect table, drafted Methods and Results. Use this whenever the
  event is detected at scheduled examinations rather than observed exactly: seroconversion, HIV infection, caries,
  progression on imaging, screening cohorts, registry cohorts with prevalent cases and age as the time scale. Trigger
  words: interval censoring, interval-censored, Turnbull, NPMLE, non-parametric maximum likelihood, icenReg, ic_sp,
  left truncation, delayed entry, late entry, left-truncated, age as the time scale, seroconversion, screening cohort,
  midpoint imputation, 区间删失, 区间删失数据, 左截断, 延迟进入, 年龄作为时间尺度, 血清转换, 筛查队列, 中点插补,
  Turnbull 估计, 非参数最大似然. Also reach for it the moment someone imputes the midpoint of the visit interval and runs
  Cox, or runs Cox on an age scale without an entry time. NOT for exact event times with ordinary right censoring (use
  survival-nonph for Kaplan-Meier, RMST and non-proportional hazards, or assoc-workflow --model cox), NOT for competing
  events (competing-risks), NOT for a repeated event in the same person (recurrent-events), NOT for an exposure that
  starts during follow-up (time-dependent-exposure), and NOT for complex survey designs (refused with MS_NOT_IMPLEMENTED).
license: MIT
---

# When the event is only known to lie between two visits, the exact-time analysis is the wrong analysis.

A person tested negative at 12 months and positive at 18 has no event time; they have an interval. Treating the
visit date, or the midpoint, as the event time looks harmless and is not: it manufactures precision the data never
contained and it moves the hazard ratio. This module keeps the interval as the datum. It also handles the other
common departure from a textbook survival data set, delayed entry, where people are only observed from some entry
time onwards (prevalent cohorts, age as the time scale), by building the risk set after entry instead of at time zero.

Method basis: Turnbull 1976 (J R Stat Soc B 38:290) for the non-parametric maximum likelihood estimator; Sun 2006 (The
Statistical Analysis of Interval-censored Failure Time Data) for the framework; Sun 1996 (Biometrics 52:25) for the
generalised log-rank score; Fay and Shih 1998 (Biometrics 54:1093) for permutation tests with interval-censored data;
Anderson-Bergman 2017 (J Stat Softw 81:12) for icenReg; Lindsey and Ryan 1998 (Stat Med 17:219) for the cost of
midpoint imputation; Klein and Moeschberger 2003 and Therneau and Grambsch 2000 for delayed entry. Every statistical
ruling made beyond those sources is written down in `references/method-notes.md`.

## The things to internalise

1. **The Turnbull estimate is not a curve; it is mass inside intervals.** The data fix how much probability lies
   inside each Turnbull interval but not where. The figure therefore draws a step function that is flat outside the
   intervals and SHADES each interval; it never draws a line through them. A survival probability asked for at a
   time inside an interval is reported with its identified lower and upper bound (rule IC-08), and the default
   evaluation times are snapped to visit times, where survival is point-identified.
2. **Midpoint imputation is a sensitivity analysis, never the analysis.** It is always run (IC-04) and reported in a
   comparison table beside the interval-censored estimate with the standard errors side by side. Where its standard
   error is the smaller one, the table says the extra precision is an artefact (Lindsey and Ryan 1998).
3. **A hazard ratio and a time ratio point in opposite directions.** Proportional-hazards engines (semi-parametric,
   Weibull PH, Cox) report a hazard ratio: above 1 means an earlier event. Accelerated failure time engines
   (Weibull AFT, lognormal, loglogistic) report a time ratio: above 1 means a later event. The tables and drafted
   prose say which is which. The Weibull hazard ratio is the re-parameterisation exp(-b / scale) with a
   delta-method interval.
4. **The group test has a typed fallback chain.** `interval::ictest` if installed, else the built-in generalised
   log-rank score test (Sun 1996) evaluated at the pooled Turnbull estimate with a permutation P value (which
   assumes the inspection process is the same in every group), else a permutation test on the NPMLE. The route
   actually taken is named in the QC report (IC-12) and the drafted Methods.
5. **Delayed entry changes the risk set, not just the data.** With `--entry-time` a participant is at risk only from
   entry to exit. The number-at-risk table is built that way, the Cox model uses `Surv(entry, exit, event)`, and a
   Cox model that ignores entry is shown as the biased comparison. Rule IC-03 warns when fewer than 10 participants
   are at risk at the first event time.
6. **If every time is exact, this is the wrong module.** With no interval-censored or left-censored row (or no entry
   time above zero) the run is refused and routed to `survival-nonph` (IC-05); `--force` overrides and is recorded.
   An invalid interval (L above R, a negative time) is refused and cannot be forced (IC-01).
7. **Missing optional engines are typed, not silent.** icenReg missing: `--engine auto` skips the semi-parametric
   model with an `MS_MISSING_PACKAGE` note and the Weibull model becomes the primary hazard ratio; `--engine sp`
   refuses with no scientific artifact. No survey design: refused with `MS_NOT_IMPLEMENTED`.

## Workflow

### Step 1 - Code the timing columns

- Interval layout: `--left L --right R`. The event lies in (L, R]. Right-censored: R empty (or Inf). Left-censored
  (event before the first visit): L = 0. Exactly observed: L = R. A missing L is a missing-data row, not left censoring.
- Delayed-entry layout: `--time exit --event 0/1 --entry-time entry` (for age as the time scale give attained ages).
  Interval censoring combined with delayed entry is not implemented (`MS_NOT_IMPLEMENTED`).

### Step 2 - Declare the exposure and the covariate tiers

`--exposure` is required. Model 1 is the unadjusted exposure; `--covars` is the fully adjusted tier (Model 3 when
`--model2` is also given, otherwise Model 2); `--model2` must be a subset of `--covars`. A categorical exposure with
2 to 8 levels gets one Turnbull curve per level and the group test; a continuous exposure gets one pooled curve and the
hazard-ratio models carry the effect.

### Step 3 - Supply `--labels` and `--time-unit`

Tables and prose never show a raw column name (IC-11). `--time-unit months` is used in axis labels and sentences.

### Step 4 - Run it

```bash
Rscript scripts/run_icsurv.R --data screen.csv --left L --right R --exposure arm \
  --model2 age --covars age,sex \
  --labels "arm=Treatment arm;age=Age (years);sex=Sex" --time-unit months \
  --outdir icsurv-output --prefix hiv

Rscript scripts/run_icsurv.R --data cohort.csv --time exit_age --event died --entry-time entry_age \
  --exposure smoker --covars sex --time-unit years --outdir icsurv-lt
```

**Via MCP (when the `medstat` server is connected):** call `medstat_run(module="interval-censored-survival",
args={"data": "screen.csv", "left": "L", "right": "R", "exposure": "arm", "model2": "age", "covars": "age,sex",
"labels": "arm=Treatment arm;age=Age (years);sex=Sex", "time-unit": "months", "outdir": "icsurv-output", "prefix":
"hiv"})` with the same flags as keys (drop the leading `--`; `true` for bare switches such as `force`). The manifest
lists artifacts, triggered QC rules and the effect table; `medstat_read(path)` opens any file. The Rscript command
above remains valid without MCP. `Rscript scripts/run_icsurv.R --help` lists every option.

### Step 5 - Read `qc/<prefix>_qc.md` before the draft

IC-08 (bounds) and IC-12 (which engines and which group-test route actually ran) change how the numbers may be quoted.

## Flags

| Flag | Meaning | Default |
|---|---|---|
| `--data` | CSV or RDS, one row per participant | required |
| `--exposure` | exposure column | required |
| `--outdir` | output directory | required |
| `--left`, `--right` | interval layout: (L, R] | -- |
| `--time`, `--event`, `--entry-time` | delayed-entry layout | -- |
| `--model2`, `--covars` | covariate tiers (Model 1 is always the exposure alone) | none |
| `--categorical`, `--predictor-ref` | treat numeric columns as categories; reference levels | -- |
| `--engine` | `auto`, `sp` (require icenReg), `param` (skip it); interval layout only | `auto` |
| `--n-boot` | bootstrap resamples (semi-parametric SE, NPMLE survival intervals), at least 20 | 200 |
| `--n-perm` | permutations for the group test, at least 100 | 2000 |
| `--times` | evaluation times for survival | quartiles of the finite follow-up (snapped to visit times) |
| `--time-unit` | unit used in labels and prose | `time units` |
| `--labels` | file or `a=Label;b=Label` | tidied names (IC-11) |
| `--digits`, `--prefix`, `--alpha`, `--seed` | formatting, file prefix, two-sided alpha, seed | 2, `icsurv`, 0.05, 20250813 |
| `--spec` | replayable YAML (the run writes `provenance/<prefix>_resolved_spec.yml`) | -- |
| `--force` | run despite IC-05; recorded in the QC report | off |
| `--weights`, `--svy-strata`, `--svy-psu` | refused: `MS_NOT_IMPLEMENTED` | -- |

## What gets produced

`<outdir>/tables`: `survival_at_times` (Turnbull with identified bounds, or Kaplan-Meier with delayed entry),
`hr_main` (hazard ratios by tier and engine), `aft` (time ratios), `aic` (three families), `midpoint_comparison`,
`group_test`, `risk_table` (delayed entry), `effect_table.csv`. `figures`: `turnbull.png` (or `km_entry.png` with the
number at risk after entry) and `forest.png`. `draft`: `methods.md`, `results.md` with every number read from the fit.
`qc`: `qc.csv`, `qc.md`, `diagnostics.csv`, `conditions.csv`. `provenance`: `results.json`, `resolved_spec.yml`,
`session_info.txt`.

## QC rules

| Rule | Severity | One-line source |
|---|---|---|
| IC-01 Valid interval or entry-exit pair (L <= R, L >= 0, R > 0; entry < exit) | blocking, not forceable | Sun 2006 ch. 1; the likelihood is undefined otherwise |
| IC-02 More than 30% of finite intervals wider than 3x the median | warning | Turnbull 1976; Sun 2006 ch. 2 |
| IC-03 Fewer than 10 at risk at the first event time (delayed entry) | warning | Therneau and Grambsch 2000 sec. 3.7 |
| IC-04 Midpoint imputation always run and reported as a sensitivity | info | Lindsey and Ryan 1998 |
| IC-05 No interval-censored/left-censored row (or no entry above zero): wrong module | blocking, `--force` | WP-N7; route to survival-nonph |
| IC-06 Own Turnbull EM versus survival::survfit disagree by more than 1e-3 | warning | suite two-engine convention |
| IC-07 Weibull more than 2 AIC units worse than the best family | warning | Burnham and Anderson 2002 |
| IC-08 A reported survival probability is not point-identified (bound width above 0.05) | warning | Turnbull 1976 |
| IC-09 Fewer than 10 events per covariate parameter | warning | Peduzzi et al. 1995 |
| IC-10 Complete-case exclusions disclosed | warning | suite convention |
| IC-11 Labels missing | warning | suite convention |
| IC-12 Engine availability and the group-test route recorded | info / warning | WP-N7; Fay and Shih 1998 |

Full trigger conditions and required actions: `references/qc-rules.md`.

## Hard rules

- Never treat the midpoint (or the visit date) as the event time in the primary analysis.
- Never draw the Turnbull estimate as a smooth line through the gaps.
- Never quote a survival probability inside a Turnbull interval without its bounds.
- Never read a time ratio as a hazard ratio or the reverse.
- Never run Cox on an age scale without the entry age; never describe a Cox model that ignores entry as unbiased.
- Never print a raw column name on a reader-facing surface.
- A missing package is typed: icenReg missing skips (auto) or refuses (`--engine sp`); a missing ggplot2 or survival
  refuses before any artifact is written.

## When this is the wrong tool

- **Exact event times with right censoring.** `survival-nonph` (Kaplan-Meier, RMST, non-proportional hazards) or
  `assoc-workflow --model cox`.
- **Several event types competing for the same follow-up.** `competing-risks`.
- **The same event happening repeatedly in one person.** `recurrent-events`.
- **An exposure that starts during follow-up.** `time-dependent-exposure`.
- **A binary outcome at a single fixed time.** `assoc-workflow --model logistic`.
- **Complex survey design.** Not implemented; analyse unweighted and say so, or use `survival-nonph` on a right-censored version.

## Reference files

| Situation | File |
|---|---|
| An IC-* guardrail triggered and you want the trigger, severity and action | `references/qc-rules.md` |
| You want the reason behind a default (why step curves with shaded intervals, the fallback chain, Weibull PH re-parameterisation, bootstrap caveats, midpoint comparison) | `references/method-notes.md` |

## Known limitations

- **Interval censoring with delayed entry is not implemented.** The NPMLE and icenReg models here take no entry time.
- **Non-parametric bootstrap intervals for the Turnbull estimate are descriptive.** The bootstrap is not guaranteed
  consistent for this estimator (cube-root convergence in the current-status case); the table footnote says so.
- **The permutation group test assumes the same inspection process in every group.** Different visit schedules by group
  invalidate it; use the semi-parametric model with the schedule as a covariate, or stratify.
- **No time-varying covariates, no clustered or frailty models, no cure models.**
- **The semi-parametric model is the proportional hazards model only** (icenReg `model = "ph"`); the proportional odds
  variant is not offered.
- **No complex survey design.**
