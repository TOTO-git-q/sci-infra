---
name: survival-nonph
description: >
  Diagnose and work around a violated proportional-hazards (PH) assumption in a Cox survival
  analysis: four-transform Schoenfeld-residual testing with the residual SLOPE (not just the P
  value) turned into a reportable end-to-end hazard-ratio change, a piecewise/period-stratified
  hazard-ratio table (plus a true landmark Cox fit among those still at risk), restricted
  mean survival time (RMST) with a pre-specified tau and an unconditional tau-sensitivity table,
  milestone (definite-time-point) survival-rate differences, and the complex-survey variants of
  all of the above (a design-based Wald PH test, since cox.zph() on a svycoxph object silently
  returns an uninformative result). Rejects a missing pre-specified tau or an undeclared primary
  analysis outright at the command line, and produces a QC guardrail report (NP-01..NP-11) plus
  Methods/Results drafts with the numbers already filled in. Use this whenever a Cox model's proportional-hazards
  assumption is in question, or an effect might plausibly change over follow-up time. Trigger
  words: proportional hazards assumption, non-proportional hazards, PH violation, Schoenfeld
  residuals, cox.zph, 比例风险假定, 非比例风险, Schoenfeld 残差, restricted mean survival time,
  RMST, 限制平均生存时间, time-varying hazard ratio, time-dependent coefficient, 时依系数,
  piecewise hazard ratio, 分时段 HR, landmark analysis, landmark 分析, milestone survival,
  里程碑生存率, weighted log-rank, Fleming-Harrington, survival curves cross, crossing hazard
  ratio, HR reverses direction. Also reach for this before reporting a single Cox HR from a model
  where cox.zph() gave P<0.05 and the P value was waved away as "large sample size makes it
  always significant" - a real 200-repeat Monte Carlo in this module's own spec shows that a
  truly proportional hazard stays calibrated even at n=100,000 (rejection rate ~5%), so a real
  P<0.05 needs the slope-magnitude triage this module runs, not a shrug. NOT for the SHAPE of a
  dose-response curve across a continuous EXPOSURE (use rcs-analysis - this module is about shape
  across TIME, which is orthogonal and can co-occur), NOT for competing risks / cause-specific
  events (use competing-risks - if both apply, this module's RMST maps to that module's RMTL, but
  the CIF/sub-distribution-hazard diagnostics stay in competing-risks), and NOT for the Model
  1/2/3 progressive-adjustment workup itself (assoc-workflow calls this module as one of its
  sensitivity-analysis entries when a quartile exposure needs its RMST computed, which is why the
  RMST path routes through eventglm rather than survRM2 for >=3 groups).
  A second engine (`--engine rp`) fits Royston-Parmar flexible parametric survival models on the
  log cumulative hazard: a CONTINUOUS hazard-ratio curve with a confidence band instead of a
  step function, a smoothed baseline hazard, survival that can be extrapolated past the observed
  follow-up (labelled as a projection), relative/net survival with background mortality subtracted
  (excess hazard ratios, a mandatory life-table source declaration, and the Pohar-Perme-vs-Ederer
  naming rule enforced mechanically), and mixture cure models with a cure fraction, uncured
  survival, time to cure and cure prevalence. Trigger words for that engine: Royston-Parmar,
  Royston Parmar model, flexible parametric survival model, flexible parametric, FPM, stpm2,
  rstpm2, flexsurvspline, 灵活参数生存模型, 弹性参数模型, restricted cubic spline baseline hazard,
  spline on log cumulative hazard, continuous time-varying hazard ratio, HR(t) curve,
  时变风险比曲线, smoothed baseline hazard, 平滑基线风险, extrapolate survival, survival
  extrapolation, long-term projection, 生存外推, standardised survival difference, relative
  survival, 相对生存, net survival, 净生存, excess hazard, excess hazard ratio, EHR, 超额风险,
  background mortality, life table, expected survival, Ederer I, Ederer II, Pohar-Perme, relsurv,
  population-based cancer registry survival, cure model, cure fraction, 治愈模型, 治愈比例,
  mixture cure model, non-mixture cure model, flexsurvcure, time to cure, TTC, cure prevalence,
  already cured, uncured survival.
  A third route (`--primary descriptive`) is the plain, unadjusted Kaplan-Meier survival bundle a
  clinical paper's Table 2 / Figure 1 asks for: Kaplan-Meier curves by group with a number-at-risk
  block, median survival with a 95% CI per group (NR when not reached), survival at fixed times
  (1/3/5 years) with CI, incidence rates per 1000 person-time, RMST to a tau, the log-rank test with
  the Peto-Peto companion, the crude Cox hazard ratio and a proportional-hazards screen, with the
  design-based variants under a complex survey design. Trigger words for that route: Kaplan-Meier,
  Kaplan-Meier curve, log-rank, log-rank test, median survival, median survival time, number at risk,
  numbers at risk, at-risk table, survival curve by group, survival at 1/3/5 years, incidence rate per
  1000 person-years, Peto-Peto, 生存曲线, 中位生存时间, log-rank 检验, 风险人数表, 生存率.
license: MIT
---

# PH violated? Four things to report, not one thing to explain away

A Cox model's proportional-hazards (PH) assumption failing is not rare (a stable ~24% of
oncology-trial comparisons across three independent literature audits, and structurally common in
long-follow-up observational cohorts - Hernan 2010's point that even a randomized HR drifts as
susceptible people are depleted). What a journal now expects when it happens is not a single
sentence explaining the P value away, but four coordinated artefacts built from the same fitted
model: a diagnosis that separates "statistically detectable" from "clinically large," a
description of the effect's SHAPE over time, an absolute-scale summary at specific time points,
and a single-number summary that survives even when the hazard ratio reverses direction partway
through follow-up. This module's engine produces exactly those four things every run, regardless
of which one ends up as the paper's primary analysis.

Method basis: `research/phase2/P2-survival-nonph.md` (this module's own spec - 10 methodological
papers plus 8 applied papers with verified PMIDs, 13 R experiments including two Monte Carlo
studies, all re-run on this machine) plus the shared `_shared/` layer's `survey_design.R`
(complex-survey design discipline), `effect_table.R` (the tidy result schema), `forest.R` (the
piecewise-HR forest renderer), and `report_engine.R` (the prose primitives).

## The one thing to internalise

**The P value from `cox.zph()` triggers the workflow; the Schoenfeld-residual SLOPE decides what
to do about it.** A 200-repeat Monte Carlo across five sample sizes in this module's own spec
shows a truly proportional hazard (HR=0.70 throughout) staying calibrated even at n=100,000
(rejection rate ~5.5%) - "large samples make `cox.zph` always significant" is simply false as a
statement about true PH. What IS true is a different thing entirely: a real but clinically
negligible drift (HR 0.70->0.80) gets detected with near-certainty at NHANES/cohort-scale sample
sizes (100% rejection at n=100,000) while its magnitude (the residual slope) stays essentially
flat across every sample size. This module's `zph_classify()` never reads the P value alone -
`--zph-magnitude-threshold` (default 0.20, an engineering default recorded in `provenance/`, not
a literature threshold) gates the severity classification on the end-to-end log-hazard-ratio
change the slope implies, and the drafted prose leads with the slope, not the P value.

## Two engines behind one entry point

`--engine cox` (the default, and what the rest of this document describes) answers "the hazard
ratio is not constant - describe how it changed, and give me a summary number that survives that."
`--engine rp` answers a different question: "give me the hazard ratio AS A FUNCTION of time, a
smooth baseline hazard, survival I can project past the last event, mortality with the general
population's share subtracted out, or a cure fraction." Same command, same data flags, same
`--labels`/`--level-labels`/`--time-unit` conventions; a disjoint set of outputs, all prefixed
`*_rp_*`. The default engine's behaviour is unchanged by the second one's existence - verified by
byte-level comparison of every table, figure, draft and QC file across four representative runs.

Pick between them by what the paper needs, not by which is newer:

| Situation | Engine |
|---|---|
| `cox.zph()` fired and you need diagnosis -> shape -> absolute rate -> one number | `cox` (default) |
| Curves cross, or a bare HR would mislead, and you want RMST as the summary | `cox` (default) |
| The hazard ratio's SHAPE over time is itself a finding you want to plot with a CI band | `rp` |
| The paper reports survival at time points beyond the observed follow-up | `rp` (labelled projections) |
| Population/registry data where general-population mortality has to be subtracted | `rp` (`--bhazard*`) |
| A plateau in the survival curve implies a cured subgroup | `rp --cure true` |
| You want both: the piecewise table AND the continuous curve, checked against each other | `rp --cuts ...` |

The two are complementary, not exclusive: `--engine rp --cuts 60,120` refits the default engine's
piecewise HR table and asserts that every segment's confidence interval overlaps the range HR(t)
takes over the same period, writing the comparison to `qc/*_rp_piecewise_consistency.csv`. That
cross-check is the reason both may appear in one manuscript without contradicting each other.

The second engine's full option list, its rule set (RP-01..RP-13) and its numerical anchors are in
`references/rp-engine.md`. `Rscript scripts/run_nonph.R --help` lists every flag of both.

## Workflow

### Step 1 - Decide the primary analysis before looking at the results

- **`--primary cox|rmst|piecewise` (or `descriptive`, below).** Required, no default (`MS_MISSING_PRIMARY`). This engine
  never substitutes one analysis for another on the user's behalf - for an observational cohort,
  `primary: cox` (Cox stays primary, the non-PH content is reported as description/sensitivity)
  is the most common and defensible choice; only switch to `rmst`/`piecewise` when the paper's own
  question is genuinely about the shape or the area, not the instantaneous rate.
- **`--tau N` and `--tau-rationale TEXT`.** Both required, no default (`MS_MISSING_TAU`). Three
  independent methodological sources (Uno 2014, Pak 2017, Kim/Uno/Wei 2017) converge on tau being
  the ONE number in this whole workflow that must be chosen a priori with a stated clinical
  justification - picking it after seeing the P value is exactly the failure mode Freidlin & Korn
  2019 warn against, and this module's own tau-sensitivity experiment shows why: in one worked
  example the RMST difference walks from -0.017 to +0.283 (P from 0.21 to 0.125) as tau sweeps a
  plausible range. `--tau-rationale` may be an empty string, but the flag must be given.
- **`--cuts N,N,...` and, if wanted, `--landmark N`.** Interior cut points for the piecewise
  model; a landmark analysis is a separate Cox fit among the subjects still at risk at that time
  (time > landmark) with the same covariates (`landmark_cox()`), reported as the landmark row. It
  coincides with the last piecewise segment ONLY when the model has no covariates, because the
  piecewise model shares its covariate coefficients across follow-up (audit example, `--model3
  age,sex`, cut 10: last segment 1.058 vs true landmark 1.094). If `--landmark` is not already one
  of `--cuts`, it is added automatically. A piecewise period in which either exposure arm has no
  events is reported as not estimable (NA with a note, QC row NP-11), never as the boundary fit
  coxph prints (HR 0.0000, CI 0-Inf).
- **`--time-origin N` (opt-in, default engine only).** When the time column counts from one event
  (ICU admission) but the analysis starts later (a 24-hour landmark, day 1), `--time-origin N` subtracts
  N from the time column before ANY step, so `--cuts`, `--landmark`, `--tau`, `--tau-sensitivity` and
  `--milestones` are all stated on the shifted axis (time measured from day N). Rows whose time is
  at or before N were not at risk after the origin: they are refused with `MS_INVALID_TIME` unless
  `--drop-before-origin` is also given, which excludes them (the case flow, Methods and results.json
  state the count). Methods then say "Time was measured from day N" (the unit word comes from
  `--time-unit`). With a declared survey design the design is built from the shifted frame once, as
  always. Not available with `--engine rp` or `--primary descriptive` (`MS_NOT_IMPLEMENTED`). A run
  without the flag is byte-identical to before.

### Step 2 - Run the engine

```bash
Rscript scripts/run_nonph.R \
  --data nhanes.csv --time permth_exm --event mortstat --exposure bmi_group \
  --primary cox --cuts 60,120 --landmark 60 \
  --tau 120 --tau-rationale "15-year horizon used by the CKM staging literature" \
  --milestones 60,120,180 \
  --model3 age,sex,race,smoke,pa,htn,dm,egfr \
  --adjust true --adjust-method rmst2_ipcw \
  --weights WTMEC8YR --svy-strata SDMVSTRA --svy-psu SDMVPSU \
  --outdir out/
```

**Via MCP (when the `medstat` server is connected):** call `medstat_run(module="survival-nonph", args={"data": "nhanes.csv", "time": "permth_exm", "event": "mortstat", "exposure": "bmi_group", "primary": "cox", "cuts": "60,120", "landmark": "60", "tau": "120", "tau-rationale": "15-year horizon used by the CKM staging literature", "milestones": "60,120,180", "model3": "age,sex,race,smoke,pa,htn,dm,egfr", "adjust": "true", "adjust-method": "rmst2_ipcw", "weights": "WTMEC8YR", "svy-strata": "SDMVSTRA", "svy-psu": "SDMVPSU", "outdir": "out/"})` with the same flags as keys (drop the leading `--`; `true` for bare switches). The returned manifest lists artifacts, triggered QC rules, `engine_warnings` and the effect table; use `medstat_read(path)` for any file. The Rscript command above remains valid without MCP.

`Rscript scripts/run_nonph.R --help` lists every option. The ones that matter most beyond the
required `--data`/`--time`/`--event`/`--exposure`/`--primary`/`--tau`/`--tau-rationale`:

| Option | Use it when |
|---|---|
| `--exposure-type binary\|multilevel` | binary (default) expects at most two levels; multilevel routes RMST through `eventglm::rmeanglm()` instead of `survRM2::rmst2()`, which silently drops every group past the first two (`MS_INVALID_ARM` catches a `{0,1,2}`-coded exposure passed as binary). Under `--engine rp` multilevel expands the exposure into one indicator term per non-reference level, so every level gets its own row, its own HR(t) curve and its own time slices |
| `--zph-transform km\|rank\|identity\|log` `--zph-magnitude-threshold N` | the transform used for the primary PH classification (default `km`, `survival`'s own default); the four-transform table is always produced regardless, since P can shift by nearly two orders of magnitude between transforms for a borderline term |
| `--adjust-method rmst2_ipcw\|gformula_strata` `--n-boot N` | `rmst2_ipcw` (default) is unbiased and needs no bootstrap; `gformula_strata` produces the adjusted-survival-curve figure but forces `strata(exposure)` in the outcome model - an unstratified Cox outcome model here is +86% biased under real non-PH, measured in this module's own 120-repeat Monte Carlo |
| `--weights --svy-strata --svy-psu` `--nest` | NHANES and other complex-survey data - all three or none. Switches PH diagnosis to a design-based Wald test (`cox.zph()` on a `svycoxph` object is silently useless: GLOBAL P=1.00 on data with a real, measured violation) and RMST/milestone to a pseudo-observation + `svyglm()` route (`survfit(weights=)`'s SE is ~50x too small). The design is built ONCE on every input row (shared `build_design()`) with the complete-case flag kept as a column, and every design-based estimate (PH Wald test, landmark Cox, weighted RMST/milestone, design-based KM) reaches its complete-case set through `safe_domain()`/`subset()`, never filter-then-`svydesign()` - so the stratum/PSU bookkeeping of excluded rows is retained and a thinned PSU cannot silently shrink an SE. Lonely PSUs follow `survey_design.R`'s library default (`survey.lonely.psu = "adjust"`). **`--engine rp` does not support a design**: combining `--engine rp` with any of the three flags stops with `MS_NOT_IMPLEMENTED` (use the default engine, or drop the flags and state the limitation) - nothing is written |
| `--weighted-logrank fh01,fh11,...` `--weighted-logrank-prespecified true\|false` | opt-in only, never in the default output - Fleming-Harrington weighted log-rank tests give only a P value, no effect size, and choosing which (rho,gamma) to report is itself a new "researcher degrees of freedom" risk; the prespecified/post-hoc determination is recorded in `provenance/` and stated in Methods (default `false` = post hoc) |
| `--labels 'a=Label a;b=Label b'` `--labels-file PATH` `--time-unit TEXT` | reader-facing display names for raw column names in prose/figures/table term columns (never changes what is computed); if a requested variable has no label, reader-facing output uses a generic phrase rather than the raw name |
| `--level-labels 'code=Label;code=Label'` | reader-facing display names for the exposure levels (e.g. `0=Low risk;1=High risk`); used consistently in RMST/milestone sentences, tables, and the KM figure legend; raw codes are never appended to a supplied label |
| `--force` | proceed past a blocked draft after reading `qc/*_warnings.md` |

Read `qc/*_warnings.md` first if the run says a rule triggered, then `draft/*_draft.md`. Do not
retype numbers into prose by hand from the console; if an estimate changes, re-run.

### Step 3 - Read the QC report before the draft

`qc/*_warnings.md` runs NP-01 through NP-11 (`references/qc-rules.md` has the full table and
which three rules withhold the draft by default: NP-05, NP-06, NP-08). A blocked draft means a
real gap - a missing pre-specified tau, an undeclared primary analysis - not a bug; fix it, or
re-run with `--force` once you have made a deliberate decision (the override is recorded in
`provenance/`, not silently taken).

### Step 4 - Read the four artefacts in the order they were built for

Diagnosis (`tables/*_ph_summary.md`, full diagnostics in `qc/*_ph_diagnostics.{csv,md}`, `figures/*_ph_diagnostic.png`) -> shape
(`tables/*_piecewise_hr.{csv,md}`, `figures/*_timevarying_hr.png`) -> absolute rate
(`tables/*_milestone.{csv,md}`) -> one number (`tables/*_rmst.{csv,md}`,
`tables/*_rmst_tau_sensitivity.{csv,md}`, `figures/*_km_rmst.png`). This is the narrative order a
real published re-analysis (LITESPARK-005, PMID 42150922) uses, and the one `draft/*_draft.md`
follows: what changed (Schoenfeld), how it changed (piecewise HR), what it meant at specific
times (milestone rates), and a single defensible summary number (RMST) even when a bare hazard
ratio would mislead - the module's own worked example (curves cross, HR looks like a mild 0.93
benefit, RMST catches an early net harm log-rank P=0.51 completely missed).

## What gets produced

| File | Contents |
|---|---|
| `figures/*_ph_diagnostic.{png,pdf}` | Schoenfeld-residual slope per covariate at the primary transform |
| `figures/*_timevarying_hr.{png,pdf}` | `tt()` time-varying HR curve with the piecewise HR overlaid as a step function |
| `figures/*_km_rmst.{png,pdf}` | Kaplan-Meier curves with the tau cutoff marked |
| `figures/*_adjusted_curves.{png,pdf}` (conditional, `--adjust-method gformula_strata`) | covariate-adjusted survival curves, `strata(exposure)` forced in the outcome model |
| `figures/*_piecewise_forest.{png,pdf}` | piecewise HR by period as a forest plot |
| `tables/*_ph_summary.md` | concise exposure-level proportional-hazards assessment for the main manuscript table sequence |
| `qc/*_ph_diagnostics.{csv,md}` | complete four-transform diagnostic detail retained for QC/supplementary review |
| `tables/*_piecewise_hr.{csv,md}` | period / HR / CI at 1 - `--alpha` / P / n-at-risk / n-events (and a `note` column for not-estimable periods), plus P for interaction with time; the landmark Cox fit is stated in the table footnote and in `*_effect_table.csv` (`analysis_id = landmark_hr`) |
| `tables/*_rmst.{csv,md}` | RMST per group, difference, ratio, RMTL ratio, unadjusted and (if requested) adjusted |
| `tables/*_rmst_tau_sensitivity.{csv,md}` | supplementary RMST sensitivity grid (25/50/75/100% of the pre-specified tau), with reader-facing treatment-group and horizon labels |
| `tables/*_milestone.{csv,md}` | per-level (vs reference) survival rate and CRUDE risk difference at each requested time point, plus a separate adjusted risk difference column when Model 3 covariates are given (never merged into the crude column) |
| `tables/*_rmst_multigroup.{csv,md}` (multilevel exposure) | `eventglm::rmeanglm()` contrasts with CI, one row per non-reference level |
| `tables/*_rmst_weighted.csv` `tables/*_milestone_weighted.csv` (complex survey) | pseudo-observation + `svyglm()` route, design degrees of freedom |
| `tables/*_weighted_logrank.{csv,md}` (opt-in) | Fleming-Harrington (rho,gamma) test statistics, with the prespecified/post-hoc determination in the footnote |
| `draft/methods.md` `draft/results.md` `draft/*_draft.md` | prose, in the diagnosis -> shape -> rate -> number order; withheld with an explanation if QC blocked it |
| `qc/*_warnings.{md,csv}` | NP-01..NP-11, blocking rules called out |
| `qc/*_tt_forms.csv` | `tt()` under the three P2 sec 3.4-mandated functional forms (`log(t+1)`/`t`/`sqrt(t)`), full precision, for audit against post hoc form selection |
| `provenance/*_spec_used.yaml` `provenance/session_info.txt` | replayable spec (`--spec`) and R/package versions |
| `*_effect_table.csv` `*_results.json` | machine-readable results, canonical `effect_table.R` schema |

### `--engine rp` only (disjoint from everything above)

| File | Contents |
|---|---|
| `tables/*_rp_main.{csv,md}` | the constant ratio with 95% CI (from the proportional version of the same fit) plus one column per requested follow-up time; a ratio the likelihood-ratio test finds time-varying is reported as a RANGE, never a point estimate |
| `tables/*_rp_timevarying.{csv,md}` | which terms are time-varying, the range of ratios, and the likelihood-ratio P |
| `tables/*_rp_hrt_pointwise.csv` | the HR(t) curve point by point (supplementary; the body text gets slices, the figure gets the curve) |
| `tables/*_rp_baseline_hazard.csv` | the smoothed baseline hazard a Cox model cannot give you |
| `tables/*_rp_survival.{csv,md}` | model-based survival (or relative/net survival) as PERCENTAGES with CIs, projections flagged |
| `tables/*_rp_df_selection.{csv,md}` (`--knots-by aic\|bic`) | the -2logL/AIC/BIC comparison across the df grid and the winner |
| `tables/*_rp_relsurv_nonparam.{csv,md}` (`--relsurv-ratetable`) | Ederer I/II or Pohar-Perme estimates with the test of equality across strata |
| `tables/*_rp_relsurv_identity.csv` (`--bhazard-lifetable`) | the shared grid carrying R(t) from the fit, S*(t) from the life table (column `surv_expected_ederer1`: Ederer I expected survival, cohort average) and S(t) from a Kaplan-Meier estimate with its band - three independent sources, so the R = S/S* comparison is auditable from disk and can actually fail |
| `tables/*_rp_bg_sensitivity.{csv,md}` (`--bg-sensitivity`) | the excess hazard ratio refitted with the background rates scaled 0.8/1.0/1.2 |
| `tables/*_rp_cure.{csv,md}` `tables/*_rp_cure_curves.csv` (`--cure true`) | cure fraction with CI per group, survival at the mean covariate values with CI at each reported time (cure fraction and curves share ONE covariate profile: numeric covariates at their mean, categorical at their reference level), the AAC_S column, and the overall/uncured/hazard/cure-prevalence curves |
| `tables/*_rp_cure_aac.csv` (`--cure true`) | the annual average change in survival (at the mean covariate values) over the reported window, with a seeded parametric-bootstrap 95% CI |
| `tables/*_rp_cure_extras.{csv,md}` (`--cure-extras true`) | time to cure (printed `>horizon` when never reached) and cure prevalence |
| `figures/*_rp_hrt.{png,pdf}` | the continuous HR(t) curve: ratio-scale ticks, dashed null line, CI band, NO risk table |
| `figures/*_rp_survival.{png,pdf}` | survival / relative survival: axis may exceed 100%, dotted 100% line, curves labelled at their ends, numbers-at-risk block aligned with the x-axis ticks, projection start marked |
| `figures/*_rp_baseline_hazard.{png,pdf}` | the smoothed baseline hazard with its CI band |
| `figures/*_rp_cure.{png,pdf}` (`--cure true`) | paired panels per group - survival at mean covariate values above, hazard below - both with CI bands, and the cure fraction as a dashed line drawn at the table's own point estimate and named in the shared bottom legend |
| `qc/*_rp_warnings.{md,csv}` | RP-01..RP-13, each row carrying the exemplar or methodological source that admitted the rule |
| `qc/*_rp_selfchecks.csv` | the ten numerical self-consistency checks and what they measured |
| `qc/*_rp_ph_diagnostics.csv` | the DEFAULT engine's Schoenfeld diagnostics, called not reimplemented |
| `qc/*_rp_piecewise_consistency.csv` (`--cuts`) | each piecewise period against the HR(t) range over the same period |
| `draft/*_rp_draft.md` | Methods / Results / Discussion / figure legends, withheld if a blocking rule fired |
| `provenance/*_rp_spec_used.yaml` `*_rp_effect_table.csv` `*_rp_results.json` | replayable spec and machine-readable results |


## The descriptive Kaplan-Meier route (`--primary descriptive`)

A clinical paper's "Table 2 / Figure 1" survival bundle, UNADJUSTED. Use it when the question is "how
long do people in each group survive and do the groups differ", not "is proportional hazards violated".
It is a route of the default engine (cannot be combined with `--engine rp`), lives in
`scripts/km_descriptive.R`, and never changes what the other routes compute.

```bash
Rscript scripts/run_nonph.R \
  --data d.csv --time months --event death --exposure arm --primary descriptive \
  --surv-times 12,36,60 --tau 60 --time-unit months \
  --labels 'arm=Treatment' --level-labels '0=Control;1=Treated' --ci-bands --annotate-p \
  --outdir out/
```

**Via MCP:** `medstat_run(module="survival-nonph", args={"data": "d.csv", "time": "months", "event": "death", "exposure": "arm", "primary": "descriptive", "surv-times": "12,36,60", "tau": "60", "time-unit": "months", "ci-bands": "true", "outdir": "out/"})`.

| Option | Meaning |
|---|---|
| `--data --time --event --exposure --primary descriptive` | required; `--exposure` may have any number of groups >= 2 (`--exposure-type multilevel` is accepted; `binary` expects exactly two) |
| `--surv-times N,N,...` | times at which survival is reported with a CI; default 25/50/75% of `--tau` (or of the smallest group's maximum follow-up when no `--tau`), recorded in `provenance/` |
| `--tau N` (`--tau-rationale TEXT`) | optional here; the RMST columns appear only when given; `MS_INVALID_TAU` beyond the smallest group's last observation |
| `--ci-method log-log\|log\|plain` | transformation for the median CI and the survival CIs (default `log-log`); the median CI is Brookmeyer-Crowley (`survfit`) |
| `--ci-bands`, `--annotate-p` | CI bands on the curves; the log-rank P on the panel (both off by default) |
| `--zph-transform`, `--zph-magnitude-threshold` | the PH screen (the module's own Schoenfeld diagnostics) |
| `--weights --svy-strata --svy-psu [--nest]` | complex survey design: `survey::svykm()` curves / medians / survival CIs (t reference on the design df), `svylogrank()`, `svycoxph()`, a design-based incidence rate; ONE design on the full rows, each group reached through `safe_domain()` |
| `--labels --labels-file --level-labels --time-unit --alpha --seed --outdir --prefix --force` | as in the main workflow; `--force` is accepted for symmetry but changes nothing for a not-reached median (KM-01 is a non-blocking warning; the draft is always written) |

Refused with `MS_INVALID_PARAMETER` (this route has no covariates, so it never silently ignores them):
`--model1/2/3 --cuts --landmark --milestones --adjust --adjust-method --n-boot --tau-sensitivity
--weighted-logrank`.

| File | Contents |
|---|---|
| `tables/*_km_summary.{csv,md}` | one row per group: n, events, person-time, incidence rate per 1000 person-time (exact Poisson CI), median survival (95% CI; `NR` when not reached, also for an unreached limit), survival at each `--surv-times` (`NE` when beyond the group's last observation), RMST to `--tau` (the module's `rmst_unweighted()` / `rmst_weighted()`) |
| `tables/*_km_tests.{csv,md}` | log-rank (rho = 0, primary), Peto-Peto (rho = 1), the crude Cox HR with Wald CI (one row per non-reference group, plus an overall Wald test for 3+ groups); the footnote states that the log-rank is primary and, when the PH screen flags, points to `--primary rmst\|piecewise\|cox` and `--engine rp` |
| `tables/*_km_survival.csv` `*_km_risk_table.csv` `*_km_curves.csv` | long-form survival at the requested times; numbers at risk at the axis ticks (unweighted counts under a design); the step-curve data |
| `figures/*_km_curves.{png,pdf}` | Kaplan-Meier curves (300 dpi), censor marks, optional bands, optional log-rank annotation, a number-at-risk block aligned to the axis ticks (the drawing routine of the `--engine rp` survival figure, `rp_risk_block()`; the counts come from the shared `nonph_risk_at()`) |
| `draft/methods.md` `draft/results.md` `draft/*_km_draft.md` | prose built from the fitted objects; a not-reached median is printed as "not reached (NR)" with the survival at the reported fixed times beside it (KM-01 warns, never withholds) |
| `qc/*_km_warnings.{md,csv}` `qc/*_km_ph_diagnostics.csv` | KM-01..KM-03 and the four-transform Schoenfeld table |
| `*_km_effect_table.csv` `*_km_results.json` `provenance/*_km_spec_used.yaml` | canonical effect table (an NR median is an empty estimate with an NR note), results, and a spec replayable with `--spec` |

**QC rules (`qc/*_km_warnings.md`, `references/qc-rules.md`):** KM-01 (warning, non-blocking)
a median was not reached in a group - printed as NR, never a number, and the drafted Results state
that a difference in medians is not stated and give the fixed-time survival instead; KM-02 (warning) fewer than 10
events in a group; KM-03 (warning) the PH screen P < 0.05 - the log-rank P is reported with the
Peto-Peto companion and the text says the curves may cross.

**Not for:** adjusted survival comparisons (`--primary cox`, or `assoc-workflow` for Model 1/2/3),
the HR as a function of time (`--engine rp`), competing events (`competing-risks`: 1 - KM overstates the
cumulative incidence there), and a time-varying exposure (`time-dependent-exposure`).
Under a declared design the group RMST is the module's pseudo-observation approximation, the incidence
rate is the design-based ratio of weighted events to weighted person-time, and `survey::svykm(se = TRUE)`
is quadratic in the group size (a console note says so for very large groups).

## Hard rules

Each corresponds to a real, measured defect (see `references/troubleshooting.md` for the numbers).

- Never translate `cox.zph()`'s P<0.05 into "must abandon Cox," or P>=0.05 into "PH is proven" -
  the test's own power is what is being asked, not a yes/no verdict (Uno 2014's own caveat).
- Never use "large samples make `cox.zph` always significant" as a reason to ignore a real P<0.05
  - a truly proportional hazard stays calibrated even at n=100,000 in this module's own Monte
  Carlo; what scales with n is detection of a real (possibly negligible) drift, not a false
  positive rate.
- Never pick tau after looking at the data, or scan a tau grid for the smallest P and report that
  one as primary - the pre-specified tau is the only one that goes in Methods as primary; the
  sensitivity table is there specifically so a reader can see the road not taken.
- Never feed a >=3-level exposure to `survRM2::rmst2()` - it silently drops every group past the
  first two, with no error or warning, verified reproducible to 4 decimal places.
- Never standardize a G-formula adjusted survival curve through an unstratified Cox outcome model
  under real non-PH - +86% bias, measured, invisible in a single run and only visible across
  repeated simulation.
- Never trust `cox.zph()` run on a `svycoxph` object - GLOBAL P=1.00 on data with a real,
  measured, design-based-Wald-confirmed violation.
- Never report `survfit(weights = <sampling weight>)`'s `se(rmean)` for a weighted RMST - it
  understates the true design-based SE by roughly 50-fold.
- Never call the RMST ratio a "risk ratio," or the RMST difference a "median survival
  difference" - different scales, not interchangeable words.
- Never present a landmark HR/rate as if it applied to the whole cohort - it only describes those
  event-free at the landmark time; the required phrase is "conditional on being event-free at."
- Never call the landmark HR "identical to the last piecewise segment" unless the model has no
  covariates.
- Never present a single hazard ratio as the whole story when the survival curves cross within
  follow-up - RMST is the only summary number that still means something there.

### `--engine rp` only

Each of these is appendix D of the flexparam-survival exemplar pack; `references/rp-engine.md`
carries the source line for every one, and no rule without a source line is implemented.

- Never report a time-varying ratio as a single number - when the likelihood-ratio test supports
  time-dependence the estimate is a RANGE plus the HR(t) curve, because a single value is "an
  oversimplification" (PLoS Med 40794818's own words after peer review).
- Never give the time-dependent term as many degrees of freedom as the baseline - the baseline
  hazard's shape is generally more complex than any departure from it.
- Never estimate relative or net survival without naming the life table it came from - the run is
  rejected at the command line (`MS_MISSING_BHAZARD_SOURCE`), not warned about.
- Never call a Pohar-Perme estimate "relative survival," or an Ederer estimate "net survival" -
  the estimator decides the noun, not the journal, and the drafted text is scanned for the
  forbidden term before it is written (a blocking QC rule).
- Never call a ratio from a model with `bhazard()` a hazard ratio - it is an excess hazard ratio.
  Whether it comes out at or below its all-cause counterpart is a WARNING, not a rule: that
  direction follows only when the exposure and background mortality move together (main-session
  ruling of 2026-08-28 on appendix D rule 9; the printed 4/4 evidence uses age groups).
- Never truncate a relative survival estimate above 100% - it means better survival than the
  general population and is reported as it stands, with the explanatory sentence.
- Never report an estimate past the observed follow-up without labelling it a projection - in the
  table column head, on the figure, and in the sentence.
- Never read the exposure coefficient of a model that also carries time-dependent spline terms as
  "the hazard ratio" - it is the log ratio at the spline basis origin. The constant estimate comes
  from the proportional version of the same fit (measured on this module's own fixture: 0.38 from
  the time-dependent model's main effect versus 0.99 from the proportional model and from Cox).
- Never read `-2 log L` off an `stpm2` object with `logLik()` - there is no applicable method; it
  is `2 * fit@details$value`.
- Never fit a categorical exposure of three or more groups as a numeric code - that reports a
  slope per code step, not a group contrast (`MS_INVALID_ARM`; pass `--exposure-type multilevel`).
- Never report a ratio whose 95% CI does not strictly contain it - an upper bound equal to the
  point estimate, or a negative lower bound on a ratio scale, is a boundary fit. It happens when
  the REFERENCE level has no excess mortality at all, and the run says so
  (`reported_ratios_estimable`) instead of printing the divergent number as an estimate.

## When this is the wrong tool

- **The question is about the shape of the dose-response curve across a continuous EXPOSURE**
  (J/U/L-shaped, threshold, saturation) - that is `rcs-analysis`; this module is about shape
  across TIME, a different axis that is orthogonal and can co-occur with a non-linear exposure
  effect (share `design_cc`/`spec.yaml`/`model_spec_hash`; build the spline basis before
  `survSplit()` expands the data, not after).
- **Competing risks / cause-specific events** - use `competing-risks` for the CIF and
  sub-distribution-hazard diagnostics; this module's RMST is that module's RMTL counterpart when
  both apply together (long-follow-up cohort with death-from-other-causes competing).
- **The Model 1/2/3 progressive-adjustment workup itself** (quartiles, subgroup forest,
  sensitivity menu) - that is `assoc-workflow`, which calls this module as one entry in its own
  sensitivity menu when a quartile-coded exposure needs an RMST computed (routed through
  `eventglm`, not `rmst2`, for exactly the reason above).
- **Max-combo / a formal multiplicity-corrected weighted-log-rank test as the PRIMARY analysis**
  of a confirmatory RCT - `nphRCT` 0.1.1 (this module's log-rank engine) has no `maxcombo()`
  export, and the applied literature this module's spec reviewed treats weighted log-rank tests
  as secondary/exploratory, consistent with Freidlin & Korn 2019's position on confirmatory
  primary analyses.

## Reference files

Read these when the situation calls for them rather than up front.

| Situation | File |
|---|---|
| Need the exact Methods/Results wording for each artefact, verbatim | `references/reporting-templates.md` |
| A QC rule triggered and you want the full rationale, or you're deciding severity/blocking | `references/qc-rules.md` |
| Something broke, a number looks wrong, or you want the evidence behind a hard rule | `references/troubleshooting.md` |
| Using `--engine rp`: its full option list, rules RP-01..RP-13 with sources, numerical anchors, table/figure/prose conventions | `references/rp-engine.md` |

## Known limitations

What this module is deliberately NOT for is stated in the routing description in the frontmatter above (the "NOT for ..." sentences). Known gaps, deferred items, and the disposition of every audited defect are tracked in the suite acceptance record (`acceptance/reports/survival-nonph-acceptance.md`, incl. both fix-log rounds) -- consult those before extending scope rather than assuming an absent feature is an oversight. Known exemplar-audit limitations: no publication-ready composite KM/landmark/RMST panel is assembled (PMIDs 38446482 and 39576229), and the Results text does not assign clinical benefit/harm direction without analyst-supplied outcome context (PMIDs 38446482 and 35176685).

