---
name: target-trial
description: >
  Emulate a target trial from longitudinal observational data, with the seven-component protocol
  table as a hard gate: eligibility, treatment strategies, assignment procedure, follow-up,
  outcome, causal contrast and analysis plan must all be written down and mapped to columns before
  a single model is fitted, and a missing or non-executable component stops the run with a typed
  error instead of quietly producing an estimate. Supports three routes from one engine -- a
  marginal structural model with longitudinal stabilized IPTW/IPCW (the default when treatment is
  reconsidered at two or more decision times and time-varying confounders are affected by prior
  treatment), clone-censor-weight (when a sustained strategy permits a clinically declared grace
  period), and sequential trials (when eligibility recurs and the question is initiate-now versus
  not) -- and produces standardized cumulative risks, the risk difference with full-pipeline
  bootstrap intervals, weight and positivity diagnostics (probability ranges, weight distribution,
  truncation, Kish effective sample size, per-decision-time covariate balance), a mandatory
  untruncated sensitivity analysis, and drafted Methods/Results/limitations text that never calls
  the data randomized. Use this whenever a treatment decision is REPEATED over follow-up and past
  treatment influences the confounders that drive the next decision. Trigger words: target trial
  emulation, 目标试验模拟, 靶试验, emulated trial, marginal structural model, MSM, 边缘结构模型,
  IPTW longitudinal, 纵向逆概率加权, time-varying confounding affected by prior treatment,
  时依混杂, treatment-confounder feedback, clone-censor-weight, CCW, 克隆-删失-加权, grace period,
  宽限期, sequential trial emulation, 序贯试验, per-protocol effect, 符合方案效应, sustained
  treatment strategy, g-methods, immortal time bias, 永恒时间偏倚, TARGET reporting statement,
  Hernan Robins target trial. Also reach for this whenever someone is about to answer a
  "treat continuously versus never" question with a baseline propensity score plus a single
  time-updated covariate in an ordinary Cox model -- adjusting for a post-treatment confounder as
  an ordinary covariate blocks part of the effect and conditions on a collider, which is exactly
  the failure this module exists to replace. NOT for a baseline-only exposure that never changes
  (that is skills/propensity-score, and this module refuses it by name), NOT for the shape of a
  continuous dose-response (skills/rcs-analysis), NOT for an irreversible one-off hospital-acquired
  exposure analysed as a time-dependent covariate (skills/time-dependent-exposure), NOT for
  instrumental variables, g-formula/g-estimation, continuous-treatment density weights, or
  transportability weighting -- all explicitly out of scope in this module's spec.
license: MIT
---

# The protocol is the gate, and the report is never allowed to say "randomized"

Target-trial emulation is not a model you fit; it is a protocol you write down first and then map,
line by line, onto the data you actually have. This module enforces that order. The seven-component
protocol table is a **required CLI input**, it is validated before any analysis column is read, and
if a component is missing, duplicated, blank, or written as a relative label with no numeric bound
("early treatment", "usual care") the run stops with a typed `MS_*` error and writes an auditable QC
ledger instead of a result. Nothing downstream can recover from a protocol that was never written.

Method basis: `research/phase3/P3-target-trial.md` (this module's own spec: 35 numbered MUST rules,
a TT-01..TT-32 QC contract, and 27 PubMed-verified citations), plus the shared `_shared/` layer's
`effect_table.R` (the canonical tidy effect schema) and `report_engine.R`.

## The two things to internalise

**1. Adjusting for a time-varying confounder as an ordinary outcome-model covariate is wrong when
that confounder is itself affected by earlier treatment.** Severity today drives the ventilation
decision today; ventilation today changes severity tomorrow. Put severity in the outcome model as a
covariate and you block the part of the effect that travels through it, and you condition on a
collider. Put it in the longitudinal weight history instead and you get the marginal contrast the
protocol actually asked for. That is the whole reason this module exists, and it is why a
baseline-only exposure is refused here (`MS_WRONG_MODULE_BASELINE`, pointing at
`skills/propensity-score`) rather than answered.

**2. Emulation does not manufacture randomization.** The design removes immortal-time and
selection biases that come from misaligning eligibility, assignment and follow-up. It does nothing
at all about unmeasured confounding, measurement error, interference, or structural nonpositivity.
The engine enforces this at the wording level: every reader-facing string is scanned before the
report is finalized, and the words "randomized"/"randomised"/"randomization", "randomly assigned",
"the trial proved", "proves that", "no confounding", "eliminates confounding", "established
causation" are hard failures (`MS_CLAIM_CEILING`, QC TT-32). There is no flag to switch that off.
The scan is negation-aware: saying the data were **not** randomized is the point of the exercise,
so a negator followed by at most one article and then the word is permitted (which is how the
spec's own mandatory limitations paragraph is emitted verbatim). "The randomized trial", "we did
not exclude randomized participants" and "the emulated randomized trial" are still failures.

## Workflow

### Step 1 - Write the seven-component protocol table

A UTF-8 CSV/TSV with exactly seven rows and the columns `component_id`,
`target_trial_specification`, `observational_mapping`, `rationale`, `source_or_owner`. The
`component_id` values are fixed: `eligibility`, `strategies`, `assignment`, `follow_up`, `outcome`,
`causal_contrast`, `analysis_plan`.

Two machine-readable tokens live inside `observational_mapping` and are parsed:

| Token | Where | Effect |
|---|---|---|
| `time_zero=<number>` | `eligibility`, `strategies`, `assignment`, `follow_up` | All declared values must agree, or the run stops with `MS_TIME_ZERO_MISMATCH` (TT-04). This is the immortal-time gate. If no component declares one, all four default to 0. |
| `competing_event=<competing_risk\|censor\|composite>` | `follow_up`, `outcome` or `causal_contrast` | How a competing event enters the estimand. A competing event present in the data with no declared handling stops the run with `MS_UNDEFINED_COMPETING_EVENT` (TT-19). Discharge is never silently treated as noninformative censoring. |

The `strategies` row must be executable: if its specification uses a relative word (early, late,
usual care, as needed, delayed, conventional, PRN) and contains no digit at all, the run stops with
`MS_NONEXECUTABLE_STRATEGY` (TT-03).

**Write these cells in publication English.** The `target_trial_specification` and
`observational_mapping` columns are reproduced **verbatim** into Table 1 of the drafted report --
that verbatim copy is the audit record TT-02 and TT-19 rest on, so Table 1 is the one reader-facing
surface exempt from the TT-26 raw-name scan. The exemption is not a licence: every exemplar
protocol table in `acceptance/exemplars/target-trial.md` writes clinical English there, and
database field names in that column go straight into your manuscript. Say "eligibility is assessed
on the day-0 record", not "eligible_flag assessed on the day-0 record". The two `key=value` tokens
above are the only machine-readable content and they name protocol concepts, not source columns.
The shipped demo protocol in `acceptance/_runs/target-trial/protocol.csv` is written this way and
is the one to copy.

### Step 2 - Write the configuration

Restricted-YAML subset: mappings, scalars, bracketed scalar lists, and bracketed lists of
bracketed lists (for the truncation grid). Block sequences, anchors, aliases, tags, merge keys,
duplicate keys, tabs and backticked expressions are all rejected with `MS_INVALID_CONFIG` -- this
reader is deliberately not a general YAML engine. Strategy records are therefore written as a
**nested mapping keyed by `strategy_id`**, not as a `- ` list.

**Validation is schema-first and unknown keys FAIL** (spec section 8), at the top level and inside
every nested mapping, with the offending dotted key path named and the nearest declared key
suggested. This is not pedantry: a misspelled `truncaton_upper: 0.90` used to run to completion at
the default 1/99 truncation while the drafted Methods reported the default percentiles as if you
had asked for them. The same rule applies to the command line -- `--force`, `--nonsense`, a
misspelled `--overwrit`, or a stray positional token all stop the run.

**Publication labels are mandatory for every displayed variable** -- the treatment, the outcome,
and every declared baseline covariate and time-varying confounder. Without them the run stops with
`MS_UNSAFE_LABEL` (TT-26) before anything is fitted, because the alternative is a raw database
field name on the Figure 3 y-axis and in `balance_by_time.csv`. A label may be keyed by the source
column name or, for the treatment and the outcome, by the role name (`treatment:` / `outcome:`); a
name mapped to itself does not count. Note that spec section 8's illustrative config labels only
three of its seven displayed variables and would therefore be refused; the example below is
complete.

```yaml
analysis_id: icu_daily_tte_v1
route: msm                  # msm | ccw | sequential | auto
id: patient_id
time_start: day_start
time_stop: day_stop
eligible: eligible_flag
treatment: ventilation_flag
outcome_event: death_28d
censor_event: lost_followup
competing_event: discharge_alive
site: site
baseline_covariates: [age_group, baseline_score]
time_varying_confounders: [daily_severity, vasopressor]
publication_labels:          # required for every DISPLAYED variable
  ventilation_flag: Invasive ventilation
  death_28d: 5-day mortality
  daily_severity: Daily severity score
  vasopressor: Vasopressor use
  age_group: Age group
  baseline_score: Baseline severity score
estimand:
  population: Eligible adults in the unit
  horizon: 5
  time_unit: day
  contrast: per_protocol
  primary_measures: [risk, risk_difference]
competing_event_action: competing_risk
weighting:
  stabilized: true
  truncation_lower: 0.01
  truncation_upper: 0.99
outcome_model:
  type: pooled_logistic
  time_terms: [time, time_squared]
bootstrap:
  replicates: 1000
  confidence_level: 0.95
sensitivity:
  truncation: [[0.005, 0.995], [0.025, 0.975]]
  bootstrap: true             # per-analysis intervals (default); false -> "not estimated"
  bootstrap_replicates: 1000  # optional, defaults to bootstrap.replicates
strategies:
  sustained_ventilation:
    label: Sustained invasive ventilation
    type: static              # static | dynamic | initiation_window | never
    rule: always_treat
    adherence_tolerance: 0
    clinical_rationale: Sustained ventilation from time zero is the guideline-consistent strategy.
  no_ventilation:
    label: No invasive ventilation
    type: never
    rule: never_initiate
    adherence_tolerance: 0
    clinical_rationale: Withholding ventilation is the comparator of clinical interest.
```

**Strategy rule grammar** -- a closed declarative operator set. Arbitrary R is never evaluated.

| Rule | Meaning |
|---|---|
| `always_treat` | treated at every decision time from time zero |
| `never_initiate` | untreated at every decision time |
| `initiate_within(n)` | initiation permitted through decision index `n`; requires `type: initiation_window`, `grace_value` and `grace_unit`, or `MS_MISSING_GRACE` (TT-17) |
| `treat_if <var> <op> <number>` | dynamic rule on a declared confounder; `<op>` is one of `>=`, `>`, `<=`, `<`, `==` |

A rule naming a variable that is not a declared covariate is refused; a rule naming anything that
looks like future information (`next_`, `lead(`, `future_`, `_next`, `t+1`, `tomorrow`, ...) is
refused with `MS_FUTURE_INFORMATION` (TT-18). A nonzero grace period is never inferred from observed
uptake; the default is `grace_value: 0`.

### Step 3 - Run the engine

```powershell
& 'C:\Program Files\R\R-4.6.0\bin\Rscript.exe' `
  'skills\target-trial\scripts\run_tte.R' `
  --data 'C:\study\longitudinal.csv' `
  --protocol 'C:\study\target_trial_protocol.csv' `
  --config 'C:\study\target_trial.yml' `
  --outdir 'C:\study\target_trial_output' `
  --seed 240822
```

**Via MCP (when the `medstat` server is connected):** call `medstat_run(module="target-trial", args={"data": "C:/study/longitudinal.csv", "protocol": "C:/study/target_trial_protocol.csv", "config": "C:/study/target_trial.yml", "seed": 240822})` with the same flags as keys (drop the leading `--`; `true` for bare switches). The returned manifest lists artifacts, triggered QC rules, `engine_warnings` and the effect table; use `medstat_read(path)` for any file. The Rscript command above remains valid without MCP.

`scripts/run_targettrial.R` (the entry-point name used in the spec) is a thin alias for the same
engine; both commands work and there is exactly one implementation.

| Flag | Notes |
|---|---|
| `--data --protocol --config --outdir --seed` | all required. There is no default seed. |
| `--labels PATH` or `--labels 'a=A;b=B'` | publication-safe English labels, merged over the config's `publication_labels`. Every reader-facing surface uses them -- the drafted prose, the tables, the `variable_label` column of `balance_by_time.csv`, and the figure axis labels, all of which are scanned. A raw source column name reaching any of them, or a displayed variable with no label at all, is `MS_UNSAFE_LABEL` (TT-26). |
| `--overwrite true` | reuse a non-empty `--outdir` |
| `--format csv\|tsv` | otherwise inferred from the extension |
| `--quiet` | suppress progress lines |

That table is the **complete** flag set. Any other `--flag`, any stray positional token, and a
non-boolean value for `--overwrite`/`--quiet` stop the run with `MS_INVALID_CONFIG`: there is no
`--force`, and silently swallowing one would let you believe it had taken effect. No flag relaxes a
QC rule. A hard failure means the run refuses to produce a primary estimate; the diagnostics
already written stay on disk.

### Step 4 - Read `qc/qc_summary.md` before the draft

Thirty-two rules, TT-01 to TT-32, each with a typed `MS_*` condition, an exact public English
message, an evidence artifact and a named fireable fixture (`references/qc-rules.md` has the full
table). The ones that most often decide whether an analysis is reportable:

- **TT-11 / TT-13** -- no observed treatment support in a fitted risk set, or a denominator
  probability below 0.001 / a separated weight model. These are identification failures, not
  numerical hiccups; the run stops.
- **TT-15** -- Kish effective sample size below `max(20, 10% of subjects)`. Convergence is not
  precision.
- **TT-12 / TT-14 / TT-16** -- warnings for near-positivity, extreme weights, and residual
  imbalance above 0.10. They change the reported positivity sentence and stay visible in
  `results.json` and the limitations.
- **TT-20 / TT-21 / TT-22** -- event support, the 500-replicate production floor, and the 95%
  bootstrap success rule.

### Step 5 - Read the absolute risks first, the hazard ratio last

The primary estimand is the pair of standardized cumulative risks at the configured horizon and
their difference, both with full-pipeline bootstrap percentile intervals; the risk-difference P
value is read off the bootstrap distribution (C12) and standardization averages per-person
survival, not hazards (C2). A weighted Cox hazard
ratio is produced only on request (`secondary_hazard_ratio: true` or `HR` in
`estimand.primary_measures`), is always labelled secondary, and is qualified whenever the
proportional-hazards check rejects (TT-23). A pooled-logistic odds ratio is never reported as the
effect; the standardized predicted risks are.

## What gets produced

All paths relative to `--outdir`. The run writes nothing anywhere else (TT-28 verifies it).

| File | Contents |
|---|---|
| `tables/target_trial_protocol.csv` | the supplied protocol, copied verbatim |
| `tables/protocol_mapping.csv` | the normalized audit copy: specification, mapping, rationale, owner, deviation/limitation, declared time zero, route ruling |
| `tables/cohort_flow.csv` | records supplied, unique individuals, eligible at time zero, analysis units, person-periods, artificial censoring, natural loss, competing events, outcome events |
| `tables/weight_summary.csv` | per decision time: rows, individuals, treated n (%), weight mean/SD/CV/min/max and P1/P5/P50/P95/P99 raw and truncated, weight sum, percent truncated, `kish_ess_raw` **and** `kish_ess_truncated` (their ratio is how much information the extreme weights destroyed), per-strategy truncated ESS, maximum weighted SMD |
| `tables/probability_summary.csv` | per decision time: numerator/denominator probability minima, percentiles, and observed treatment prevalence |
| `tables/balance_by_time.csv` | absolute SMD before and after weighting, with a publication-safe `variable_label` and a `comparison` column naming what the two groups are. MSM: every declared confounder at every decision time. CCW and sequential: **baseline covariates at time zero only** -- after time zero the assigned arms differ in treatment by construction, so a difference in a treatment-affected covariate is the design, not residual confounding |
| `tables/effect_estimates.csv` | the canonical suite effect schema: strategy risks (`effect_type="risk"`), the risk difference (`prop_diff`), and the optional Cox contrast (`HR`); `n_unweighted` is always the unique original-person count |
| `tables/standardized_risk_curve.csv` | the curve the figure reads: strategy, time, risk, interval, unweighted number at risk, weighted ESS |
| `tables/sensitivity_estimates.csv` | primary, untruncated, alternative truncation rules, alternative time form, grace variants, competing-event handling, per site. **Every row carries its own percentile bootstrap interval**, plus `std_error`, `interval_method`, `bootstrap_replicates`, `bootstrap_successful` and `resampling_unit`. No row reuses another row's standard error; a row whose own bootstrap does not clear the 95% success rule has an empty interval and says `not estimated` |
| `tables/bootstrap_summary.csv` | replicates requested/run/successful, resampling unit, RNG kind and state, production eligibility |
| `tables/clone_flow.csv` | CCW only: per original person and strategy -- compatible at time zero, periods contributed, artificially censored, deviation period |
| `tables/sequential_trial_flow.csv` | sequential only: trial id, trial start, original id, assignment, periods, artificial censoring |
| `figures/cohort_flow.{png,pdf}` | the flow diagram (Figure 1) |
| `figures/weights_by_time.{png,pdf}` | median and P1-P99 of the cumulative weight before and after truncation, dashed reference line at 1 (Figure 2) |
| `figures/balance_by_time.{png,pdf}` | Love plot of absolute SMD before and after weighting, 0.10 reference line (Figure 3) |
| `figures/cumulative_risk.{png,pdf}` | standardized cumulative incidence per strategy with bootstrap bands (Figure 4) |
| `figures/sensitivity_forest.{png,pdf}` | the sensitivity ladder with Favours labels under the axis (Figure 5) |
| `report/methods_results_draft.md` | Methods (design/estimand + route), Results (cohort/weights, primary effect, sensitivity), and the mandatory limitations paragraph, numbers filled |
| `report/table_shells.md` | Table 1 (protocol and mapping), Table 2 (weight diagnostics), Table 3 (standardized effects) |
| `report/figure_legends.md` | the five legends with their fields filled |
| `qc/qc_results.csv` `qc/qc_summary.md` `qc/bootstrap_failures.csv` | the TT ledger and every failed bootstrap replicate with its reason |
| `provenance/analysis_bundle.rds` | the ONE fitted object, weight components, standardization grid, bootstrap draws, formulas, thresholds, and the `model_spec_hash` every other artifact carries. The only artifact that holds row-level values. |
| `provenance/model_manifest.csv` `provenance/config_normalized.yml` `provenance/input_hashes.csv` `provenance/session_info.txt` | every fitted formula, the normalized configuration, SHA-256 of data/protocol/config, session info |
| `manifest.csv` `results.json` `package_manifest.csv` | every artifact with its SHA-256, media type, privacy class and model-spec hash; the machine-readable key numbers; the package availability/fallback record |

## Hard rules

Each corresponds to a defect this module's own build measured, or to a numbered MUST in the spec.

- **Never fit anything before the protocol gate passes.** The seven-component table is read,
  validated and copied before any analysis column is touched.
- **Never analyse a baseline-only exposure here.** One decision time with no within-subject
  treatment change is `MS_WRONG_MODULE_BASELINE`, naming `skills/propensity-score`.
- **Never let eligibility, assignment, covariate assessment and follow-up start at different
  times.** That is immortal time, and one interval is enough to create it.
- **Never adjust for a treatment-affected confounder in the outcome model.** It belongs in the
  longitudinal weight history.
- **Never report a truncated estimate without the untruncated one.** The untruncated analysis is
  mandatory and shares every other setting.
- **Never reuse the original sample's truncation cut points inside a bootstrap replicate.** Cut
  points are re-estimated in every replicate, along with cloning, weighting, fitting and
  standardization -- bootstrapping only the final regression understates pipeline uncertainty.
- **Never resample person-period rows.** Clone rows and sequential-trial memberships are
  correlated; resampling is by original person (or by site when site is the sampling unit).
- **Never let clone or person-period counts inflate participant or event counts.** `n_unweighted`
  is the unique original-person count everywhere.
- **Never report `1 - Kaplan-Meier` when a competing event is mapped as `competing_risk`.** The
  curve is a discrete-time cumulative-incidence function built from both cause-specific hazards.
- **Never treat discharge (or any competing event) as noninformative censoring without saying so.**
  It is an explicit estimand choice, reported as a sensitivity analysis when chosen.
- **Never censor a clone whose follow-up simply ended inside its grace window.** Clamping the
  deviation index to the last observed period deletes exactly the interval that carries the events
  and manufactures immortal time (a real bug caught on this module's own CCW fixture).
- **Never call the data randomized, and never claim the emulation removed unmeasured
  confounding.** Scanned and enforced, with no override.
- **Never print `P = 0.000` or `P=<0.001`.** Finite P values render as `P = 0.xxx`, below 0.001 as
  `P < 0.001`.
- **Never write row-level predictions, probabilities or weights into a public artifact.** They live
  only in `provenance/analysis_bundle.rds`, which the manifest marks `private-row-level`.

## When this is the wrong tool

- **A baseline-only binary or multinomial exposure, no treatment changes** -- `skills/propensity-score`.
  This module refuses it by name rather than duplicating that implementation.
- **One irreversible hospital-acquired exposure with an onset time, analysed against in-hospital
  death and discharge** -- `skills/time-dependent-exposure`, which handles the multi-state cLOS and
  attributable-fraction machinery this module does not.
- **The shape of a continuous exposure-outcome curve** -- `skills/rcs-analysis`.
- **Competing risks as the question itself, with a fixed baseline exposure** -- `skills/competing-risks`.
- **Instrumental variables, g-formula/g-estimation, continuous-treatment density weights,
  reinforcement-learning policies, interference/network effects, transportability weighting, causal
  discovery** -- all out of scope for this implementation, by the spec's own scope ruling.
- **Multinomial or continuous treatment** -- refused with `MS_MISSING_PACKAGE`: no multinomial
  longitudinal weighting route is validated in this environment, and answering the question as if
  it were binary would change the estimand silently.

## Reference files

| Situation | File |
|---|---|
| A QC rule triggered and you want the rationale and the named fixture | `references/qc-rules.md` |
| You need the exact Methods/Results wording and why it is fixed rather than generated | `references/reporting-templates.md` |
| Something broke, a number looks wrong, or you want the evidence behind a hard rule | `references/troubleshooting.md` |

## Known limitations and open issues

1. **RESOLVED 2026-08-23. Spec sections 10.1 and 10.8 are now emitted verbatim.** The first
   implementation reworded three clauses -- "treatment was not randomized" and "was not a
   randomized trial" (documented) and "not as **proof** that either strategy caused" rendered as
   "not as evidence" (undocumented, never forced by any pattern, and an overshoot: an emulation IS
   evidence about causation under its assumptions, it is simply not proof). TT-32 is now
   negation-aware: a negator ("not", "never", "no") followed by at most one article and then the
   word is masked before the forbidden-pattern sweep, so the spec's own limitation sentences pass
   while "the randomized trial proved", "randomized patients", "the emulated randomized trial" and
   "we did not exclude randomized participants" are all still caught. Ten cases pin that behaviour
   in `tests/run_smoke_test.R`.
2. **`_shared/scripts/forest.R` cannot draw this module's Figure 5.** Its subgroup preset
   hard-codes a hyphen-separated confidence interval, which is unreadable once an estimate is
   negative ("-0.077-0.076"), and an always-present "P for interaction" column that is empty for a
   sensitivity ladder. Figure 5 is therefore drawn locally. A `ci_sep=` argument and an optional
   P-interaction column in `forest.R` would let this module use the shared renderer.
3. **Diagnostics live in `tables/`, not `qc/`.** The suite build brief prefers diagnostics under
   `qc/`; the spec's artifact contract (section 9) explicitly places `weight_summary.csv`,
   `probability_summary.csv` and `balance_by_time.csv` under `tables/`. The spec wins here.
4. **`ipw` and `TrialEmulation` are absent from the verified environment.** Both are recorded
   `available=false` in `package_manifest.csv`. The weight models are implemented module-locally
   with `stats::glm()` -- the route the spec itself names as primary for numerator, denominator,
   censoring and pooled-logistic models -- and clone-censor-weight and sequential expansion are
   implemented independently from the published method descriptions. Nothing is faked, and no
   vendor implementation body is copied.
5. **Balance is diagnosed with the current-period unstabilized treatment weight**, not the
   stabilized cumulative one. Stabilized cumulative weights are not expected to balance marginally
   after time zero even when they are exactly right, and the unstabilized cumulative product is so
   skewed that a handful of rows dominate every weighted mean. The rationale, and the numbers that
   forced the choice, are in `references/troubleshooting.md`.
6. **Multinomial treatment, continuous treatment, recurrent and multi-state outcomes, and
   checkpoint/resume for very long bootstraps** are all deferred, as the spec's open-issue list
   anticipates.
7. **RESOLVED by the orchestrator.** The suite's WSL router now forwards the `MEDSTAT_*` variables,
   so the full smoke matrix runs unchanged through plain `Rscript` in the `medstat-r` container as
   well as natively. Both environments are green.
8. **Runtime.** 400 subjects x 5 decision times with 1,000 full-pipeline bootstrap replicates,
   every sensitivity analysis given its own interval, takes about six minutes on the reference
   machine (346 s for the shipped acceptance run); 500 replicates took about three minutes before
   the per-analysis intervals were added. The bootstrap subsets the analysis frame once per
   replicate through precomputed per-unit row indices; an earlier version that rebuilt the frame by
   `rbind`-ing one small data.frame per drawn subject was roughly an order of magnitude slower and
   would have made a 1000-replicate production run impractical. Giving every sensitivity analysis
   its own honest interval (issue 9) is the other half of that budget: same-sample sensitivities
   are recomputed inside each primary replicate and reuse that replicate's weight fit, so they cost
   one extra outcome-model fit each rather than a whole extra bootstrap; only an analysis on a
   different sample runs a loop of its own. Set `sensitivity.bootstrap_replicates` lower, or
   `sensitivity.bootstrap: false`, if that is too slow -- with `false`, non-primary intervals are
   reported as "not estimated" rather than silently borrowed.
9. **Sensitivity intervals are per-analysis, and the diagnostic figures are supplementary-grade.**
   Every sensitivity row is bootstrapped as the analysis it names; nothing reuses the primary
   standard error. Separately, Figures 2 (weight distribution) and 3 (Love-style balance) are
   reviewer/diagnostic figures: none of the five exemplar papers prints either in the main text, so
   treat them as supplementary unless a reviewer asks.

## Citations

Every reference below was verified against PubMed on 2026-08-22 as part of this module's spec; the
full 27-row table is in `research/phase3/P3-target-trial.md` section 15.

- Hernan MA, Robins JM. Using big data to emulate a target trial when a randomized trial is not
  available. Am J Epidemiol 2016. PMID 26994063.
- Hernan MA, Sauer BC, Hernandez-Diaz S, Platt R, Shrier I. Specifying a target trial prevents
  immortal time bias and other self-inflicted injuries in observational analyses. J Clin Epidemiol
  2016. PMID 27237061.
- Robins JM, Hernan MA, Brumback B. Marginal structural models and causal inference in
  epidemiology. Epidemiology 2000. PMID 10955408.
- Hernan MA, Brumback B, Robins JM. Marginal structural models to estimate the causal effect of
  zidovudine on the survival of HIV-positive men. Epidemiology 2000. PMID 10955409.
- Cole SR, Hernan MA. Constructing inverse probability weights for marginal structural models.
  Am J Epidemiol 2008. PMID 18682488.
- Shinozaki T, Suzuki E. Understanding marginal structural models for time-varying exposures:
  pitfalls and tips. J Epidemiol 2020. PMID 32684529.
- Maringe C, Benitez Majano S, Exarchakou A, et al. Reflection on modern methods: trial emulation in
  the presence of immortal-time bias. Int J Epidemiol 2020. PMID 32386426.
- Danaei G, Garcia Rodriguez LA, Cantero OF, Logan RW, Hernan MA. Electronic medical records can be
  used to emulate target trials of sustained treatment strategies. J Clin Epidemiol 2018.
  PMID 29203418.
- Gaber CE, Ghazarian AA, Strassle PD, et al. A clone-censor-weight primer. Cancer Med 2024.
  PMID 39642890.
- Gran JM, Roysland K, Wolbers M, et al. A sequential Cox approach for estimating the causal effect
  of treatment in the presence of time-dependent confounding. Stat Med 2010. PMID 20803557.
- Keogh RH, Gran JM, Seaman SR, Davies G, Vansteelandt S. Causal inference in survival analysis
  using longitudinal observational data: sequential trials and marginal structural models.
  Stat Med 2023. PMID 37086186.
- Cashin AG, Hansford HJ, Hernan MA, et al. Transparent reporting of observational studies
  emulating a target trial: the TARGET Statement. BMJ 2025;390:e087179. doi:10.1136/bmj-2025-087179.
  PMID 40903028. (Co-published as Cashin AG, Hansford HJ, Hernan MA, et al. Transparent Reporting
  of Observational Studies Emulating a Target Trial - The TARGET Statement. JAMA
  2025;334(12):1084-1093. doi:10.1001/jama.2025.13350. PMID 40899949.) Re-verified against PubMed
  on 2026-08-23; `research/phase3/P3-target-trial.md` section 15 carried the BMJ PMID against the
  JAMA journal and DOI and has been corrected with an errata note.
- VanderWeele TJ, Ding P. Sensitivity analysis in observational research: introducing the E-value.
  Ann Intern Med 2017. PMID 28693043.
