---
name: self-controlled
description: >
  Estimate the transient effect of a point exposure using only people who had the event, by
  comparing each person against themselves - the self-controlled family: self-controlled case
  series (SCCS) over a whole observation period, self-controlled risk interval (SCRI) over a fixed
  risk window against a fixed control window, and case-crossover over case days against
  self-matched control days. One command routes to the right member, builds the risk windows,
  fits the conditional Poisson or conditional logistic model, and produces the design schematic,
  the window table with events AND person-time on every row, the forest plot, the attributable-risk
  table, and drafted Methods/Results/Limitations with the numbers already filled in. Use this
  whenever the design idea is "each patient is their own control": vaccine and drug safety signals
  after a prescription or a dose, and acute environmental exposures (heat, air pollution, power
  outages) meeting a same-day event. Trigger words: self-controlled case series, SCCS, 自身对照病例系列,
  自对照病例系列, self-controlled risk interval, SCRI, 自控风险区间, case-crossover, 病例交叉设计,
  病例交叉, time-stratified case-crossover, 时间分层病例交叉, case-time-control, case-case-time-control,
  CCTC, 病例时间对照, within-person design, 自身对照, 个体内比较, risk window, 风险窗, 风险期,
  washout interval, 洗脱期, control interval, 对照期, pre-exposure window, 暴露前窗口, relative
  incidence, 相对发生率, incidence rate ratio IRR 自对照, conditional Poisson regression, 条件泊松回归,
  conditional logistic regression 病例交叉, clogit, gnm eliminate, event-dependent exposure,
  事件依赖暴露, event-dependent observation period, modified SCCS, healthy vaccinee effect,
  健康接种者效应, 疫苗安全性信号, 药物警戒 自对照, 短期暴露 急性事件. Also reach for this the moment
  someone proposes a cohort or case-control comparison of vaccinated versus unvaccinated people for
  a short-lived risk after a dose, or is about to compare event rates before and after a drug start
  without carving the follow-up into named windows - both are exactly what this design replaces.
  NOT for a baseline exposure fixed at study entry (use assoc-workflow), NOT for a population-level
  interrupted time series (use its-analysis), NOT for a within-cohort exposure that starts during
  follow-up and then persists (use time-dependent-exposure), and NOT for the shape of a continuous
  baseline exposure (use rcs-analysis).
license: MIT
---

# Everyone in the analysis had the event. The only question is when.

A self-controlled design throws away the unexposed and keeps only the cases, then asks a narrower
question than a cohort study can: *within this person*, was the event more likely during the days
that followed the exposure than during the rest of their own observed time? Because the comparison
never leaves the individual, every confounder that does not change over the observation period -
genotype, stable socioeconomic position, chronic comorbidity, how readily this person seeks care -
is removed by the design, measured or not. What survives is confounding that moves *with* time, and
that is what the flags in this module are for.

Method basis: the exemplar pack at `acceptance/exemplars/self-controlled/PACK.md` (13 A-layer papers
read in full, 31 B-layer papers tallied for convention frequencies, four recomputation anchors), the
open-access SCCS monograph (Farrington, Whitaker and Ghebremichael-Weldeselassie 2018,
doi:10.1201/9780429491313) for the assumptions and the likelihood, and Armstrong, Gasparrini and
Tobias 2014 (PMID 25417555, CC-BY) for the conditional-Poisson-versus-conditional-logistic
equivalence that the case-crossover route rests on.

## The five things to internalise

1. **The reference period is a modelling choice, and it is never silent.** SCCS compares the risk
   windows with *all remaining observation time*. SCRI compares them with a *fixed control window*
   after the exposure. A case-crossover compares the case day with *self-matched control days*.
   These answer different questions, and the direction is written into the schematic and into the
   Methods paragraph on every run.
2. **A pre-exposure window is how you find out whether the design is broken.** If the event defers
   or contraindicates the next exposure, the assumption that exposure is independent of the event
   fails, and the damage shows up as a raised rate in the days *before* exposure. SCCS therefore
   fits a pre-exposure window by default and refuses to guess its length.
3. **Two doses whose risk windows overlap need three parameters, not two.** Folding the overlap
   into either dose overestimates that dose's relative incidence by 6.0-26.0% (dose 1) or 7.3-34.0%
   (dose 2). The overlap is detected from your data and the run stops.
4. **Conditional logistic regression cannot carry overdispersion.** On aggregated counts it will
   report an interval that is too narrow. The aggregated route therefore screens with a
   quasi-Poisson fit *before* it reports anything, and estimates with conditional Poisson.
5. **A death outcome breaks the standard SCCS.** Death precludes later exposure and ends the
   observation period - two of the four assumptions at once. The standard route refuses it by name.

## Workflow

### Step 1 - Decide which member of the family you are in, or let the columns decide

| What you have | Route | How to force it |
|---|---|---|
| A whole observation period per case, with one or more exposure dates | `sccs` | `--obs-start --obs-end` |
| The same, but the outcome is death or the event ends observation | `sccs-modified` | `--outcome-is-death` or `--event-dependent observation` (needs `--censor`) |
| Only a fixed span around one exposure, risk window against a control window | `scri` | `--control-window a-b` |
| A daily or hourly exposure series and acute events | `case-crossover` | `--case-date` (individual) or `--count` (aggregated) |

`--design` overrides the routing at any time. The full table with its sources is in
`references/design-choice.md`.

### Step 2 - Put every time column on one clock

`--obs-start`, `--obs-end`, `--event` and `--exposure` must all be measured the same way. When you
pass `--age-groups`, that clock has to be age (the SCCS engine bands the age axis directly), which
is why the packaged examples carry ages in days rather than calendar dates.

### Step 3 - Name the windows in days relative to the exposure day

Day 0 is the day of exposure. `--risk-window 1-42` is the six weeks after it; `--risk-split 1,15,29`
cuts that into three sub-windows; `--pre-exposure-window 90` adds days -90 to -1;
`--washout 43-56` and `--control-window 57-112` turn the run into an SCRI. Everything the engine
fits appears in `tables/<prefix>_design_windows.md` and in the schematic, in the same order.

### Step 4 - Supply `--labels`. It is not optional.

Every reader-facing surface - table cells, drafted prose, figure text - uses your labels, so a
missing one is reported by SC-16 rather than leaking a column name into a Methods paragraph.

### Step 5 - Run it

```bash
Rscript scripts/run_selfctrl.R \
  --data cases.csv --id case_id \
  --obs-start obs_start --obs-end obs_end --event event_day \
  --exposure dose1,dose2 \
  --risk-window 1-42 --risk-split 1,15,29 --pre-exposure-window 90 \
  --age-groups 427,488,549,610,671 --dob birth_date \
  --day0 exclude --effect-label IRR --doses 2400000 \
  --sensitivity --labels labels.csv --outdir selfctrl-output --prefix primary
```

**Via MCP (when the `medstat` server is connected):** call `medstat_run(module="self-controlled", args={"data": "cases.csv", "id": "case_id", "obs-start": "obs_start", "obs-end": "obs_end", "event": "event_day", "exposure": "dose1,dose2", "risk-window": "1-42", "risk-split": "1,15,29", "pre-exposure-window": "90", "age-groups": "427,488,549,610,671", "dob": "birth_date", "day0": "exclude", "effect-label": "IRR", "doses": "2400000", "sensitivity": true, "labels": "labels.csv", "outdir": "selfctrl-output", "prefix": "primary"})` with the same flags as keys (drop the leading `--`; `true` for bare switches). The returned manifest lists artifacts, triggered QC rules, `engine_warnings` and the effect table; use `medstat_read(path)` for any file. The Rscript command above remains valid without MCP.

`Rscript scripts/run_selfctrl.R --help` lists every option. The ones that matter most:

| Option | Use it when |
|---|---|
| `--pre-exposure-window N` / `--no-pre-exposure-window` | SCCS refuses to run until you take a position. A01 used 90 days; A02 derived 21 days from an event-dependence check |
| `--day0 exclude\|include\|separate` | `exclude` (default) drops cases whose event fell on an exposure day, which is what four of four exemplars that take a position do; `separate` gives day 0 its own interval; `include` folds it into the risk window |
| `--event-dependent exposure` | the event contraindicates the next dose (assumption A3 fails) - routes to `SCCS::eventdepenexp` |
| `--event-dependent observation` + `--censor` | the event itself raises short-term mortality (A2 fails) - routes to `SCCS::eventdepenobs`, whose EWA/EWI/EGA/EGI fit statistics land in provenance |
| `--dose-parameters shared\|separate` | one relative incidence across doses, or one per dose |
| `--age-groups` + `--dob` + `--season-groups` | the two time-varying adjustments SCCS/SCRI expect. The calendar band needs `--dob`, and a run without it says so instead of implying the adjustment happened |
| `--semiparametric` | adds the semi-parametric age model to the sensitivity table |
| `--referent time-stratified\|fixed-offset`, `--referent-offset N`, `--strata-extra`, `--unit`, `--hour` | case-crossover referent selection. Time-stratified (year x month x day of week) is the default and the majority convention |
| `--overdispersion auto\|poisson\|quasipoisson` | aggregated counts only; `auto` switches to quasi-Poisson above a dispersion of 1.2 and records the value either way |
| `--lag N`, `--lag-df`, `--var-df`, `--exposure-ref`, `--exposure-at` | opens the distributed lag branch and its two figures. Off until you ask for it |
| `--modifier NAME` | effect modification on the `sccs`, `scri` and individual-level case-crossover routes. Exactly two levels. Each stratum gets its **complete** set of window rows, and the between-stratum comparison is an interaction term released as a relative effect - never two stratum estimates printed side by side. Refused, by name, on `sccs-modified`, on any `--event-dependent` correction, and on the aggregated-count case-crossover route |
| `--doses N` | releases the attributable-risk table, AF = (RI - 1)/RI |
| `--effect-label IRR\|RI\|OR` | IRR is the default for SCCS/SCRI; `RI` is the vaccine-safety school's label; the aggregated case-crossover reports a rate ratio and a percentage change |
| `--ci-sep hyphen\|to\|comma\|endash`, `--p-style plain\|jama`, `--thousands none\|space\|comma` | the journal-family typographic habits. None of these is a statistical rule, so none of them is ever refused |
| `--alpha A` | governs every interval AND the level printed on every table, figure and sentence |
| `--spec FILE` | a replayable YAML; command-line values override it |

### Step 6 - Read `qc/<prefix>_qc.md` before the draft

SC-01 through SC-19 all report, pass or fail, each with the PACK section it comes from.

## What gets produced

| File | Contents |
|---|---|
| `tables/<prefix>_design_windows.{csv,md}` | every fitted window, its days relative to exposure, and its role; the reference direction in the footnote |
| `tables/<prefix>_main_results.{csv,md}` | the main table. SCCS/SCRI: window, events, person-years, crude incidence per 100 person-years with an exact Poisson interval, adjusted effect, P. Case-crossover: exposure counts on case and control days (individual) or events, strata, rate ratio and percentage change (aggregated) |
| `tables/<prefix>_sensitivity.{csv,md}` | with `--sensitivity`: single-window, unadjusted-for-age, semi-parametric (SCCS); the other Poisson family (aggregated case-crossover) |
| `tables/<prefix>_attributable_risk.{csv,md}` | with `--doses`: attributable fraction, attributable cases, attributable risk per million exposures |
| `tables/<prefix>_effect_modification.{csv,md}` `_effect_modification_ror.csv` | with `--modifier`: on SCCS/SCRI a stratified block per level repeating the complete set of window rows, with the interaction-term relative effect in the last column and one interaction estimate per window in the `_ror` file; on the individual-level case-crossover the A11 stratum/ROR table. A window carrying fewer than two events in either stratum is released as `NA` in both |
| `tables/<prefix>_selection_flow.csv` | the counts behind the selection flow diagram, one row per box |
| `tables/<prefix>_lag_estimates.csv` `_exposure_response.csv` | with `--lag`: the grid behind Figures 3 and 4 |
| `tables/<prefix>_effect_table.csv` | every released estimate in the suite's shared tidy schema |
| `figures/<prefix>_design_schematic.png` | **Figure 1, the signature output**: one hypothetical participant's timeline, generated from the window configuration, with risk-related windows drawn above the axis and the reference period below it. If the picture is wrong, the model is wrong |
| `figures/<prefix>_selection_flow.png` | the STROBE-style selection flow: a spine of counts with a side box naming the number removed at each prespecified exclusion, drawn from the counts the engine already carries |
| `figures/<prefix>_forest.png` | the risk windows on a log scale with a reference line at 1 |
| `figures/<prefix>_subgroup_forest.png` | with `--modifier`: one row per stratum and window |
| `figures/<prefix>_lag_pattern.png` `_exposure_response.png` | with `--lag` |
| `draft/<prefix>_{methods,results,limitations,figure_legends,abstract,table_shells}.md` | English drafts with every number filled from the stored results object |
| `qc/<prefix>_qc.{csv,md}` `_diagnostics.csv` | SC-01..SC-19 with severity, action and source; the resolved engine, dispersion, day-0 policy and window count |
| `provenance/<prefix>_{results.json,resolved_spec.yml,session_info.txt}` | the single serialization behind every table cell and sentence, a replayable spec, package versions |

## Hard rules

Each corresponds to a documented failure, and the PACK section it comes from is printed next to it
in the QC report.

- Never fold an overlapping second-dose risk window into either dose. The overlap gets its own
  parameter or the run stops with `MS_OVERLAPPING_RISK_WINDOWS`.
- Never run a standard SCCS on a death outcome. It stops with `MS_ASSUMPTION_VIOLATED` and names
  the two assumptions that fail.
- Never let an SCCS run without a decision about the pre-exposure window. It stops with
  `MS_PRE_WINDOW_REQUIRED`; the length is yours, and there is no hidden default.
- Never report an estimate for a risk window holding fewer than two events. It is released as `NA`
  with the reason in the table footnote, and `NA` is not a null result.
- Never fold washout time into the control interval. When a washout is declared, SCRI leaves the
  SCCS package's contiguous-observation parameterisation and builds the intervals explicitly,
  because the package cannot express a gap.
- Never report an aggregated case-crossover estimate before the overdispersion screen has run, and
  never estimate aggregated counts with conditional logistic regression.
- Never claim a calendar-time adjustment that was not fitted. Without `--dob` the engine cannot band
  calendar time, and the QC report and the Methods draft both say so.
- Never answer "is the effect different between these two groups" by printing two stratum-specific
  estimates. That question is answered by an interaction term, released as an ROR. A stratified
  block repeats the complete set of window rows rather than one summary estimate per stratum, and a
  window that could not be estimated in one stratum releases `NA` for its interaction term too.
- Never write a direction word the interval does not support. An interval containing 1 is written as
  a null result, in the main windows, in the percentage form and in the effect-modification sentence
  alike.
- Never draft a sentence for an operation the run did not perform. The day-0 paragraph appears only
  on the routes that actually exclude day 0, and the attenuation-over-lag sentence appears only when
  `--lag` fitted a distributed lag model - and then reads its number off the lag table.
- Never treat the confidence-interval separator, the P-value style or the thousands separator as a
  correctness rule. They are journal-family habits, they are rendering options, and A09 uses two of
  them in one paper.
- Never print a raw column name on a reader-facing surface.

## When this is the wrong tool

- **The exposure is a fixed baseline characteristic.** There is no within-person contrast to make.
  Use `assoc-workflow`.
- **The exposure starts during follow-up and then persists** (a hospital-acquired infection, a
  device). That is an immortal-time problem in a cohort, not a self-controlled one. Use
  `time-dependent-exposure`.
- **The question is about a population-level change at a known date** (a policy, a formulary
  switch). Use `its-analysis`.
- **The effect is not transient.** A self-controlled design cannot see an exposure whose effect
  persists across the whole observation period, because that effect is inside the reference period
  too.
- **You want the dose-response shape of a continuous baseline exposure.** That is `rcs-analysis`.

## Reference files

Read these when the situation calls for them, not up front.

| Situation | File |
|---|---|
| Choosing between SCCS, SCRI and case-crossover; what each one's reference period means | `references/design-choice.md` |
| An assumption looks doubtful, or a reviewer asked about healthy-vaccinee effects, event-dependence, or why time-stratified referents are unbiased | `references/assumptions.md` |
| An SC-* guardrail triggered and you want the trigger, severity and required action | `references/qc-rules.md` |
| You need the exact Methods/Results wording, the table skeletons, or the limitations menu | `references/reporting-templates.md` |

## Known limitations

- **No Table 1 of baseline characteristics is produced, deliberately.** The exemplar shape for this
  family (A05) is a *two-column* table putting everyone who received the exposure next to the case
  subset that entered the self-controlled analysis, and its whole point is to show that the analysed
  cases are older and sicker than the exposed population at large. This module never receives the
  exposed population: its input is cases only, so the left-hand column is not derivable from
  anything it is given, and a one-column table of the cases alone would not make the argument the
  two-column table exists to make. Build it with the suite's `baseline-table` module from the source
  cohort, choosing the shape by design variant: SCCS a single descriptive column (or, following A01,
  columns splitting events and person-time into exposed and unexposed time); SCRI the two-column
  exposed-population-versus-analysed-cases comparison; an individual-level case-crossover two
  columns with **standardised mean differences and no P values**; an aggregated case-crossover a
  description of the *exposure* distribution rather than of patient characteristics.
- **Effect modification is a two-level, standard-likelihood analysis.** `--modifier` needs exactly
  two levels, and it is refused on `sccs-modified`, on any `--event-dependent` correction and on the
  aggregated-count case-crossover route rather than being accepted and dropped: the first two
  reweight the likelihood, so a product term inside them is not the relative incidence ratio the
  design calls for, and the third has unit-periods rather than individuals for a person-level
  modifier to sit on.
- **A calendar-time restricted cubic spline is not available.** `SCCS` offers non-parametric age
  (`semisccs`, `smoothagesccs`) and a spline exposure-response (`smoothexposccs`), but no spline on
  the calendar axis, so the A03-style "calendar time as a restricted cubic spline" sensitivity
  cannot be reproduced here. `--semiparametric` gives the semi-parametric age model instead, and
  this substitution is stated rather than papered over.
- **The calendar band needs a date of birth.** `SCCS::standardsccs` maps a season or calendar band
  onto the analysis clock through `dob`. Without `--dob` no calendar term is fitted, and V-8's
  default adjustment is only half applied.
- **The distributed lag branch fits an unconditional Poisson model.** `dlnm::crosspred` needs a
  `glm`, so the lag branch fits the stratum as a factor rather than eliminating it. This is not an
  approximation: anchor C-3 shows the two parameterisations return identical coefficients and
  standard errors to 1e-8. It is slower on many strata.
- **The three-part overlap model is an interlock, not an estimator.** Overlapping dose windows are
  detected and refused with the bias magnitudes attached; the module does not yet fit the AJE 2026
  three-part model itself, so shorten the window or drop the second dose.
- **Case-time-control and case-case-time-control are not implemented.** The PACK records the design
  (A06) and its estimator construction, but the future-case comparator needs a second cohort this
  module does not take as input.
- **The individual-level case-crossover matches referents within the case day's own calendar
  month.** That is the standard time-stratified scheme; bidirectional and symmetric-bidirectional
  referent schemes are deliberately absent, because they are not equivalent to a self-controlled
  case series and are the ones the overlap-bias literature argues against.
- **The forest plot falls back to the module's own renderer** whenever `--ci-sep` is not the
  default hyphen, because the shared renderer hard-codes a hyphen between interval bounds and a
  figure must not disagree with the table beside it about the same number.

## Citations

Verified PMIDs from the exemplar pack: 40306941 (BMJ 2025, gabapentinoids and self-harm, SCCS with a
90-day pre-exposure window); 37285378 (PLoS Med 2023, myocarditis after mRNA booster, relative
incidence and attributable risk); 41579287 (Eur J Epidemiol 2026, COVID-19 vaccination and
short-term mortality, modified SCCS); 38416489 (JAMA Netw Open 2024, hourly heat and acute ischaemic
stroke, time-stratified case-crossover with DLNM); 38252436 (JAMA Netw Open 2024, PPSV23 adverse
events, SCRI with risk/washout/control intervals); 37758279 (BMJ 2023, anticholinergic burden,
case-case-time-control); 39196558 (JAMA Netw Open 2024, first-generation antihistamines and
seizures, two control periods); 40462345 (Am J Epidemiol 2026, the three-part model for overlapping
risk periods); 39503924 (Eur J Epidemiol 2024, menstrual disturbance, Cox and SCCS triangulation);
41818642 (PLoS Med 2026, power outages, conditional Poisson on aggregated counts); 41396588 (JAMA
Intern Med 2026, air conditioning in nursing homes, fixed-offset referent and interaction ROR);
38502075 (JAMA 2024) and 39899291 (JAMA Intern Med 2025) for the relative-plus-absolute reporting
convention; 25417555 (Armstrong, Gasparrini and Tobias 2014, BMC Med Res Methodol, the conditional
Poisson equivalence and the London ozone worked example). Non-PubMed: Farrington CP, Whitaker HJ,
Ghebremichael-Weldeselassie Y, *Self-Controlled Case Series Studies: A Modelling Guide with R*,
Chapman & Hall/CRC 2018, doi:10.1201/9780429491313 (open access via OAPEN) - the source of
assumptions A1-A4, of the three likelihood forms, and of the `SCCS` R package this module wraps.
