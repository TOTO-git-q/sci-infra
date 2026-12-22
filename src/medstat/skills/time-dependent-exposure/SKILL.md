---
name: time-dependent-exposure
description: >
  Analyse a hospital-acquired exposure whose onset happens AFTER admission - ICU-acquired
  infection, hospital-onset bacteraemia, delirium, a device or a complication that a patient does
  not have on day 1 - without crediting the exposed group with the survival time they accumulated
  before they were exposed. Builds one canonical counting-process object with survival::tmerge()
  and drives four coordinated routes from it: cause-specific time-dependent Cox models for
  in-hospital death AND for discharge alive as competing terminal events, the mandatory
  same-cohort comparison of the incorrect naive "ever exposed" baseline model against the correct
  time-dependent model, landmark and risk-set (sequential-stratification) matched sensitivities,
  multi-state attributable excess length of stay (cLOS) via etm::clos() with a whole-patient
  bootstrap, and a time-indexed population attributable fraction whose causal version is locked
  behind an explicit assumptions gate. Use this whenever the exposure is an EVENT DURING THE STAY
  rather than a baseline characteristic. Trigger words: immortal time bias, 不朽时间偏倚, time-dependent
  covariate, 时依协变量, 时变暴露, time-varying exposure, counting process, tmerge, hospital-acquired
  infection, ICU-acquired infection, 医院获得性感染, nosocomial, hospital-onset, attributable length of
  stay, excess length of stay, 归因住院日, cLOS, multistate model, 多状态模型, Aalen-Johansen, landmark
  analysis, 界标分析, risk-set matching, sequential stratification, 风险集匹配, population attributable
  fraction, PAF, 人群归因分值, discharge alive competing risk, in-hospital mortality time-dependent.
  Also reach for this the moment someone is about to add an "acquired infection (yes/no)" column to
  a baseline Cox model, compare total length of stay between patients who did and did not develop a
  complication, or match on a propensity score estimated at admission for an exposure that happens
  on day 6 - those three are exactly the patterns this module exists to replace, and its own worked
  example turns a naive protective HR of 0.62 into a time-dependent harmful HR of 3.16 on the same
  20 patients. NOT for a baseline exposure fixed at admission (use assoc-workflow or
  competing-risks), NOT for a reversible or recurrent exposure state that switches on and off
  (ventilation episodes, repeated device use - refused by design with MS_UNSUPPORTED_EXPOSURE_PATH),
  NOT for post-discharge outcomes or repeated admissions without an explicitly declared index stay,
  and NOT for a full marginal structural model beyond the limited censor-at-exposure causal PAF
  branch.
license: MIT
---

# The exposure clock, and the four things that go wrong when you ignore it

A patient who acquires a bloodstream infection on ICU day 6 was **not** infected on day 1. Coding
them as "infected" from admission hands the infected group five days of guaranteed survival that
they earned by not dying, and the resulting hazard ratio can point the wrong way entirely. On this
module's own 20-patient trap fixture (the literal in the build spec, reproduced verbatim in
`tests/tde_testdata.R`), a naive ever-exposed baseline Cox model returns **HR 0.62** - the
complication looks protective - while the counting-process model on the identical 20 patients, the
identical endpoint and the identical adjustment set returns **HR 3.16**. Same data, opposite
conclusion. That contrast is not a footnote here; it is the module's signature output and it is
emitted on every run, even when the two estimates agree.

Method basis: `research/phase3/P3-time-dependent-exposure.md` (this module's own spec, built on
Suissa 2008 and van Walraven 2004 for immortal time, Beyersmann 2008 and Wolkewitz 2009 for the
internal time-dependent covariate with competing terminal events, Anderson 1983 and Dafni 2011 for
landmarks, Li 2001 / Lu 2005 / Thomas 2020 for risk-set matching, Schulgen 1996 and Allignol 2011
for cLOS, Samuelsen 2008 / Schumacher 2007 / von Cube 2019 and 2023 for the time-indexed
attributable fraction - every PMID verified). It uses the shared `_shared/` layer for the effect
table, the forest renderer and the Methods/Results primitives.

## The four things to internalise

1. **Discharge alive is not censoring.** A patient who goes home cannot subsequently die in
   hospital. Treating discharge as noninformative censoring for in-hospital death inflates the
   apparent mortality. This module always fits the discharge-alive transition alongside the death
   transition and always summarises absolute risk with Aalen-Johansen state probabilities, never
   with `1 - Kaplan-Meier`.
2. **The naive model is evidence, not an alternative.** The naive ever-exposed row exists to be
   shown as wrong. It is never presented alone, never promoted to a sensitivity analysis, and its
   difference from the time-dependent estimate is labelled a diagnostic of exposure-time
   classification, not a formal bias estimate.
3. **A hazard ratio is not an attributable fraction and not an extra day of stay.** Excess length of
   stay comes from a multi-state estimator on the observed administrative horizon; the attributable
   fraction comes from time-indexed risks. Substituting a Cox HR into a baseline-exposure PAF
   formula is the single most common error in this literature and there is no flag that will do it.
4. **Day-0 onset is prevalent, not incident.** An onset recorded at time zero is a baseline
   characteristic, and an epsilon offset would invent an ordering that the data do not contain.
   Same-day onset under date-only precision is classified the same way, with a warning that says so.

## Workflow

### Step 1 - Get the five role columns right before anything else

| Role | Flag | Contract |
|---|---|---|
| index-stay id | `--id` | one scalar id per stay, unique after index-stay reduction |
| admission | `--entry` | the analysis clock origin; numeric or a parseable datetime |
| exit | `--exit` | same clock as `--entry`; must be strictly after it |
| first exposure onset | `--exposure-onset` | missing for never exposed; a single value, never a list |
| terminal status | `--terminal-event` | `0=censored, 1=in-hospital death, 2=discharge alive` |

`--event-labels` decides the topology, not the observed codes: declaring code 2 selects the
four-state cause-specific model even when no discharge happens to be observed, and declaring only
codes 0 and 1 selects the documented two-state exit code, which yields **total cLOS only** and
refuses the death model, Fine-Gray, the cLOS components and the mortality PAF with
`MS_TERMINAL_TYPE_MISSING`. Repeated stays are an error unless you pass `--index-stay-rule`.

### Step 2 - Supply `--labels`. It is not optional.

Every reader-facing surface - table cells, drafted prose, figure text - uses your labels. A missing
label stops the run with `MS_MISSING_LABEL` before the output directory is created, so a refused run
leaves no artifact directory at all; the release gate also scans the finished Markdown for surviving
raw column names, and a failure there removes the tables, figures and drafts while keeping `qc/` and
`provenance/`. Pass a CSV with `variable,label`
columns or an inline `'a=Label a;b=Label b'` string.

### Step 3 - Run the engine

```bash
Rscript scripts/run_tde.R \
  --data cohort.csv \
  --id stay_id --entry admission_time --exit exit_time \
  --exposure-onset complication_time --terminal-event exit_status \
  --event-labels "0=Censored,1=In-hospital death,2=Discharge alive" \
  --covariates age,sex,baseline_severity \
  --time-varying-confounders sofa,lactate --tvc-data sofa_history.csv \
  --time-unit days --timepoints 7,14,28 \
  --analysis all --bootstrap 1000 --seed 20260822 \
  --labels labels.csv --outdir tdexp-output --prefix primary
```

**Via MCP (when the `medstat` server is connected):** call `medstat_run(module="time-dependent-exposure", args={"data": "cohort.csv", "id": "stay_id", "entry": "admission_time", "exit": "exit_time", "exposure-onset": "complication_time", "terminal-event": "exit_status", "event-labels": "0=Censored,1=In-hospital death,2=Discharge alive", "covariates": "age,sex,baseline_severity", "time-varying-confounders": "sofa,lactate", "tvc-data": "sofa_history.csv", "time-unit": "days", "timepoints": "7,14,28", "analysis": "all", "bootstrap": "1000", "seed": "20260822", "labels": "labels.csv", "outdir": "tdexp-output", "prefix": "primary"})` with the same flags as keys (drop the leading `--`; `true` for bare switches). The returned manifest lists artifacts, triggered QC rules, `engine_warnings` and the effect table; use `medstat_read(path)` for any file. The Rscript command above remains valid without MCP.

`Rscript scripts/run_tde.R --help` lists every option. `scripts/run_tdexp.R` is an alias for the
same engine, because the build spec names the entry point that way. The options that matter most:

| Option | Use it when |
|---|---|
| `--analysis all\|cox,landmark,multistate,paf` | you want fewer than all four routes; the naive-versus-time-dependent contrast is always produced |
| `--alpha A` | a confidence level other than 95%. It governs every interval AND the level printed on every table, figure and sentence; nothing in the module hard-codes "95% CI" |
| `--day0-policy baseline\|exclude\|separate` | deciding what a time-zero onset means in your data; never an epsilon shift. `baseline` and `separate` both put a prevalent (day-0) indicator into the time-dependent AND the naive right-hand side, so a stay that was already exposed at admission is never modelled as never exposed; `separate` additionally releases that indicator as its own prespecified stratum row. `exclude` drops those stays from the cohort. The resolved formula is in `provenance/<prefix>_model_hashes.csv` |
| `--tie-policy error\|exposure_first\|terminal_first` + `--tie-justification` | the source establishes the ordering of an onset that shares a timestamp with the terminal event; without a justification the run still stops |
| `--index-stay-rule first_admission\|last_admission` | the extract has more than one stay per id |
| `--landmarks auto\|t1,t2,t3` + `--landmark-primary T` | an explicit clinical landmark is labelled prespecified; the automatic grid (onset-time quartiles) is labelled data-driven |
| `--matching riskset\|off`, `--match-ratio`, `--match-caliper`, `--control-later-exposure` | the design-based sensitivity; baseline propensity matching is refused by name |
| `--matching-partial-estimand` | you accept a restricted target population when some onsets cannot be matched (default: the branch is refused) |
| `--finegray-td sensitivity` | you want the subdistribution-hazard sensitivity, with its interpretation caveat stamped on every artifact |
| `--los-horizon T` | a fixed clinical horizon (day 28) instead of the observed administrative maximum. The multi-state history is administratively censored at that time before `etm::clos()`, in the point estimate and in every bootstrap replicate, so the estimate really does change |
| `--paf-mode association\|causal\|both`, `--intervention`, `--assumptions` | the attributable fraction; causal requires all six declarations plus a measured time-varying confounder history. Under `both`, Figure 4 draws one panel per released estimand and the drafted legend names the same panels, in the same order, from the same object |
| `--tvc-data FILE` | the measured within-patient history of the declared time-varying confounders: long format, one row per (id, time), with the id column, a numeric `time` in `--time-unit` since admission, and one column per confounder. Without it a declared confounder is one baseline value per stay, which is not a time-varying history, and TD-17b refuses the causal branch with `MS_PAF_TIME_INVARIANT_CONFOUNDERS` |
| `--weight-truncation 0.01,0.99` | causal PAF weight truncation; untruncated and 5/95 are always reported alongside |
| `--bootstrap N --seed N` | production default 1000; 50 is fine for a smoke run and is recorded as such |
| `--spec FILE` | a replayable YAML; command-line values override it and the resolved values land in provenance |

### Step 4 - Read `qc/<prefix>_qc.md` before the draft

TD-01 through TD-20 all report, pass or fail, with the typed error they would raise. A refused
branch is not a crash: the run continues and provenance records the branch as `refused` rather than
leaving its absence ambiguous.

### Step 5 - Read the excess-LOS components carefully

`etm::clos()` attributes stay time only to paths that reach a terminal state inside the observed
horizon, so under administrative censoring the discharge and death components do **not** sum to the
total. The engine says so in the drafted Results with the censored count; it never clips a negative
component and never rescales the two to force agreement.

## What gets produced

| File | Contents |
|---|---|
| `tables/<prefix>_cohort_flow.{csv,md}` | Table 1: input stays, exclusions by reason, never/prevalent/incident exposure, deaths, discharges, censoring, and the eligible count for each branch |
| `tables/<prefix>_naive_vs_td.{csv,md}` | **Table 2, the signature output**: endpoint x {N/events, naive ever-exposed HR, time-dependent HR, naive/TD ratio, log-HR shift, bias direction} |
| `tables/<prefix>_cause_specific_effects.{csv,md}` | every fitted hazard row in the suite's 20-column effect-table schema (`naive_cs_death`, `td_cs_death`, `naive_cs_discharge`, `td_cs_discharge`, landmark, matched, Fine-Gray) |
| `tables/<prefix>_absolute_probabilities.csv` | Aalen-Johansen state probabilities at `--timepoints`, each with a confidence interval from `etm::trcov()` (complementary log-log), its variance, the confidence level, the interval method, and the number still under observation |
| `tables/<prefix>_state_occupation.csv` `_transition_probabilities.csv` | the full estimation grid behind Figure 3 |
| `tables/<prefix>_finegray_sensitivity.csv` | only with `--finegray-td sensitivity`: sdHR, expanded-row count, weight range, and the mandatory caveat in its own column |
| `tables/<prefix>_landmark_sensitivity.csv` | every candidate landmark with eligible N, exposed/unexposed counts, events, HR/CI/P, and an explicit support note for the ones that were dropped |
| `tables/<prefix>_riskset_support.csv` `_riskset_balance.csv` | matched/unmatched onsets, unique controls, reuse, caliper and realized distance; before/after absolute SMD per covariate by label |
| `tables/<prefix>_excess_los.csv` | horizon, total cLOS with percentile CI, discharge and death components, successful/requested replicates, seed, estimator |
| `tables/<prefix>_naive_los_comparator.csv` | the immortal-time-biased eventual-exposure LOS difference, labelled as such in its own column |
| `tables/<prefix>_paf.csv` | estimand, time, observed death risk, standardized no-exposure risk, PAF, CI, replicate counts, weight ESS, and the exact permitted claim |
| `figures/<prefix>_naive_vs_td_forest.{png,pdf}` | Figure 1, both series on one axis grouped by endpoint, every interval rendered through the module's single CI formatter, a per-endpoint interpretation line instead of a favours arrow (the two endpoints run in opposite directions), declared truncation if any |
| `figures/<prefix>_landmark_sensitivity.{png,pdf}` | Figure 2, filled symbols prespecified, open symbols data-driven, dashed line at the time-dependent primary estimate |
| `figures/<prefix>_state_diagram.png` | the allowed transitions, terminal states marked |
| `figures/<prefix>_state_occupation.{png,pdf}` | Figure 3, stacked Aalen-Johansen probabilities with the number under observation below the axis |
| `figures/<prefix>_paf_curve.{png,pdf}` | Figure 4, one panel per released PAF estimand with bootstrap intervals; the drafted legend names the same panels in the same order, from the same object |
| `draft/<prefix>_{methods,results,table_shells,figure_legends}.md` | English drafts with every number already filled from the stored results object |
| `qc/<prefix>_qc.{csv,md}` | TD-01..TD-20 with severity, typed error, message and action |
| `qc/<prefix>_ph_diagnostics.csv` `_bootstrap_diagnostics.csv` `_weight_diagnostics.csv` | scaled Schoenfeld per term and model; replicate counts and seed; weight quantiles/ESS under three truncation settings |
| `provenance/<prefix>_results.json` | the single serialization source behind every table cell, plot annotation and drafted sentence |
| `provenance/<prefix>_{resolved_spec.yml,provenance.json,model_hashes.csv,session_info.txt}` | replayable spec, input checksum and role map, one hash AND the fitted model formula per estimated object (naive, time-dependent, Fine-Gray, each landmark, each matched model, cLOS, the naive LOS comparator, each PAF estimand, cohort, intervals), package versions, UTC execution time |

## Hard rules

Each corresponds to a real failure mode, and most were caught during this module's own build.

- Never enter an eventual-exposure indicator into the primary model, the onset-risk score, an
  imputation model, or a causal weight model. It appears in exactly one place: the naive comparator.
- Never jitter a day-0 onset. It is prevalent exposure, carried by its own baseline indicator, and
  excluded from the incident-exposure landmark, matching, cLOS and PAF branches by default.
- Never resolve an onset/terminal tie by software convention. The run stops with
  `MS_EVENT_TIME_TIE` until the source establishes the ordering or a justified policy is supplied.
- Never treat discharge alive as censoring for in-hospital death. Fit its cause-specific transition
  and report Aalen-Johansen probabilities.
- Never call a time-dependent Fine-Gray coefficient a risk ratio, a cumulative-incidence effect, or
  a causal effect. It is a subdistribution hazard association, it is off by default, and it is
  refused for any exposure path that is not irreversible.
- Never pool a landmark estimate with an admission-origin estimate, and never describe the patients
  excluded before a landmark as censored. Every landmark sentence begins "Among patients alive,
  still admitted, and event-free at ...".
- Never substitute baseline propensity-score matching for risk-set matching. `--matching` accepts
  only `riskset` or `off`; controls must be eligible at the exact onset time, may later become
  exposed, and may re-enter later risk sets, so both subject and matched-set identifiers are kept
  and inference is clustered on the subject.
- Never release matched output when a treated exposure time could not be matched, unless the user
  explicitly asks for the restricted target population with `--matching-partial-estimand`.
- Never bootstrap intervals by resampling long rows. Whole patients are resampled and a patient
  drawn twice keeps two complete, separately-identified event histories.
- Never clip a negative cLOS component or a negative PAF, and never rescale components to sum.
- Never compute a PAF by putting a Cox hazard ratio into a baseline-exposure formula.
- Never let the association PAF acquire causal wording. "Preventable", "caused", "avoided" and
  "attributable" in the causal sense are released only after the six-declaration gate passes.
- Never substitute a missing `AF`, `graphPAF` or `rsmatch` package with a method having a different
  estimand. Their absence is a provenance note, not a licence to change the estimand.
- Never print `P = 0.000`, `P = <0.001` or `P = 1.000`.
- Never print a raw column name or a machine `analysis_id` on a reader-facing surface.

## When this is the wrong tool

- **The exposure is fixed at admission.** A baseline characteristic has no exposure clock to get
  wrong. Use `assoc-workflow`, or `competing-risks` if death and discharge still compete.
- **The exposure switches on and off** (ventilation episodes, intermittent device use, a drug that
  is started and stopped). Refused by design with `MS_UNSUPPORTED_EXPOSURE_PATH`; a reversible state
  needs its own path contract and a re-evaluation of Fine-Gray, matching and PAF.
- **The outcome happens after discharge** (30-day readmission, one-year mortality). The admission
  clock and the in-hospital competing structure both stop making sense at discharge.
- **You want the dose-response shape of a continuous, baseline-measured exposure.** That is
  `rcs-analysis`.
- **You want a full marginal structural model with time-varying treatment.** Only the limited
  censor-at-exposure IPCW route for the causal PAF lives here, and it is documented as experimental.

## Reference files

Read these when the situation calls for them, not up front.

| Situation | File |
|---|---|
| A TD-* guardrail triggered and you want the trigger, severity and required action | `references/qc-rules.md` |
| You need the exact Methods/Results wording and the claim ceiling that goes with each branch | `references/reporting-templates.md` |
| A number looks wrong, a branch refused, or you want the evidence behind a hard rule | `references/troubleshooting.md` |

## Known limitations

- **`row_role = "estimand"` is not emitted.** The build spec offers it as an opt-in column for PAF
  rows, but `ROW_ROLE_VOCAB` in `_shared/scripts/effect_table.R` is a closed vocabulary that rejects
  it as a hard error, and `_shared` is read-only for this module. The estimand travels in the
  free-text `contrast` column and in `notes` instead.
- **TD-19's leak scan cannot see through ordinary English.** A column literally named `onset`,
  `exit`, `time`, `state` or another word this module's own templates use in prose is exempt from
  the leak half of the check (the coverage half - a label must exist - always applies). Rename such
  a column if you want the leak scan to protect it.
- **The causal PAF is experimental.** The censor-at-exposure IPCW / weighted Aalen-Johansen route
  has not been validated against known generating mechanisms. The association PAF is the production
  default, and the build spec records this as an open item for the suite orchestrator.
- **`AF`, `graphPAF` and `rsmatch` are absent** in the verified environment and are documented
  conceptual comparators only. Every run records their absence in provenance.
- **Only one intermediate state.** Two coexisting complications, or a complication plus a treatment
  state, need a different topology; this module owns the single irreversible 0-to-1 onset.

## Citations

Verified PMIDs (see `references/qc-rules.md` and the build spec's citation table for the full list
and what each supports): Suissa 2008 (18056625); van Walraven 2004 (15358395); Beyersmann 2008,
*J Clin Epidemiol* (18619803); Beyersmann and Schumacher 2008, *Biostatistics* (18434297); Poguntke
2018 (30012114); Austin 2020 (31660633); Wolkewitz 2009 (19183943); Anderson 1983 (6668489); Dafni
2011 (21586725); Lu 2005 (16135023); Thomas 2020 (32242973); Schulgen 1996 (9384634); Beyersmann
2006 (16671031); Barnett 2011 (21402305); De Angelis 2011 (21481492); Wolkewitz 2017 (28633679);
Wolkewitz 2019 (31151418); Samuelsen and Eide 2008 (17694507); Schumacher 2007 (17938785); von Cube
2019 (31162706); von Cube 2023 (36413012); Ferguson and O'Connell 2024 (38971917); Suzuki 2020
(32102195); Pouwels 2020 (32047916); Saade 2021 (34036411); Zhu 2022 (35932009); Tomazini 2025
(39754200). Non-PubMed methods sources: Li, Propert and Rosenbaum 2001, *JASA*; Allignol, Schumacher
and Beyersmann 2011, *J Stat Softw* 38(4), doi:10.18637/jss.v038.i04; Allignol, Schumacher and
Beyersmann 2011, *Comput Stat*, doi:10.1007/s00180-010-0200-x.
