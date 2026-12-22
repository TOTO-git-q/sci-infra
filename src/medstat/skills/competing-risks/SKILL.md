---
name: competing-risks
description: >
  Fit cause-specific (csHR) and Fine-Gray subdistribution (sdHR) hazard models side by side for
  every event type, estimate cumulative incidence with the Aalen-Johansen estimator (never
  1-minus-Kaplan-Meier, which over-estimates incidence when competing events are present),
  compute adjusted standardised absolute risk with confidence intervals, and generate the CIF
  figure, hazard-ratio table, and Methods/Results drafts with correct sdHR wording built in. Use
  this whenever an outcome has two or more mutually exclusive event types competing for the same
  follow-up time - death from a specific cause versus death from other causes, disease progression
  versus death before progression, any "primary event vs precludes-the-primary-event" pair - and
  the competing event is not rare (Austin's rule of thumb: >10% of all outcomes). Trigger words:
  competing risk(s), 竞争风险, Fine-Gray, subdistribution hazard, 子分布风险, cumulative incidence
  function, CIF, 累积发生率, cause-specific hazard, 病因别风险, Aalen-Johansen, Gray's test, Gray
  检验, sHR, sdHR, csHR, cause of death, 死因别死亡, competing-risks regression, crr, finegray.
  Also reach for this whenever someone is about to run an ordinary Kaplan-Meier/Cox analysis on a
  cause-specific outcome (cardiovascular death, cancer death, disease progression) where death from
  OTHER causes is being treated as censoring - that silent substitution is exactly the pattern
  this module exists to replace, and it inflates the apparent event probability by 20-280% in
  this module's own worked NHANES-style example depending on how common the competing event is.
  ALSO fits GENERAL MULTISTATE MODELS via --multistate, of which competing risks is the degenerate
  special case: several intermediate/transient states, illness-death models, reversible
  (bidirectional) transitions, panel / intermittently observed data, transition-specific hazard
  ratios, state occupation probabilities, expected length of stay in each state, the state
  transition diagram, and the stacked occupation-probability plot. Trigger words for that half:
  multistate model, multi-state model, 多状态模型, 多状态分析, illness-death model, 疾病-死亡模型,
  state transition, 状态转移, transition probability, 转移概率, state occupation probability,
  状态占据概率, transition intensity, 转移强度, length of stay in state, 状态停留时间, mean sojourn
  time, 平均逗留时间, expected length of stay, ELOS, reversible transition, 可逆转移, bidirectional
  transition, 双向转移, disease progression pathway, 疾病进展路径, multimorbidity trajectory,
  多病共存轨迹, Aalen-Johansen transition matrix, mstate, msm package, flexsurv multistate,
  probtrans, pmatrix, statetable, survcheck, Markov assumption, 马尔可夫假设, semi-Markov,
  clock-reset, clock-forward, 半马尔可夫. NOT for a single all-cause outcome with no competing event
  (plain assoc-workflow/rcs-analysis Cox model is correct there), NOT for cost-effectiveness or
  decision-analytic Markov COHORT SIMULATIONS (cycling a transition-probability matrix over a
  hypothetical cohort to compute costs and QALYs is a health-economic modelling exercise, not a
  model fitted to participant data - refused with a typed error), NOT for classifying people BY
  their trajectory shape (that is latent-class/LCGA, a different question from modelling
  transitions between OBSERVED states), and NOT for choosing which model to trust when
  cause-specific and subdistribution hazard ratios disagree in direction (both can be correct
  simultaneously - see "The one thing to internalise" below, not a bug to resolve by picking one).
license: MIT
---

# csHR + sdHR side by side, CIF instead of 1-KM, and the sdHR wording nobody gets right

A "competing risk" sounds like a technical footnote until the numbers are checked: on this module's
own worked NHANES-style example, treating a competing event as censoring and reporting 1 minus the
Kaplan-Meier estimate over-states 20-year cumulative incidence by **110%** when the competing event
is common, and even by **7-8%** when it is comparatively rare. The fix is not "use a fancier model
instead of Cox" - it is running TWO complementary model families (cause-specific hazard and
Fine-Gray subdistribution hazard) for EVERY event type, reporting cumulative incidence from the
correct estimator (Aalen-Johansen, never 1-KM), and - the part every other tool skips - getting the
subdistribution hazard ratio's wording right, because it is the single most commonly misreported
effect measure in this literature (Austin & Fine 2017 found 55/55 surveyed papers either slightly
over-claimed or flatly misstated what an sHR means).

Method basis: `research/phase2/P1-competing-risks.md` (this module's own spec, built from Austin's
three foundational papers plus six further methods papers, all PMID/DOI-verified, and ten
experiments actually re-run on `survival::mgus2` and constructed data) plus the shared `_shared/`
layer's `effect_table.R` (the tidy result schema every table shares), `report_engine.R` (the
slot-fill template primitives behind the mandated sdHR/csHR wording), and `survey_design.R`
(complex-survey design discipline for the NHANES-style weighted path).

## The one thing to internalise

**A cause-specific hazard ratio and a Fine-Gray subdistribution hazard ratio can point in opposite
directions for the SAME variable and the SAME outcome, and both can be correct.** This is not a
contradiction to resolve by picking the "right" model - it is two different, both-true statements
about two different questions. This module's own worked example: age's cause-specific hazard ratio
for progression to a plasma-cell malignancy is 1.16 (higher RATE among those still at risk, not
significant) while its subdistribution hazard ratio for the same outcome is 0.83 (LOWER cumulative
INCIDENCE, significant). Both are correct simultaneously, because older participants tend to die of
something else before they get the chance to progress. `--objective etiologic|prognostic` (no
default - the engine will not guess) tells the drafted text which family is the PRIMARY analysis;
both families are always fitted and reported regardless, because reporting only one and calling it
"accounting for competing risks" is exactly the pattern the underlying methods literature warns
against (Latouche 2013, Austin 2016: report both, always).

## Workflow

### Step 1 - Recode the outcome to 0/1..k BEFORE anything else

`--status` must already be `0 = censored, 1..k = event type codes`, consecutive, no gaps. If the
raw data has separate outcome/cause-of-death columns, recode first (`references/troubleshooting.md`
has the `survival::compete`-vignette-style recipe this module's own test data uses). Getting this
step right matters more than it looks: `cr_status()` is the ONE place this module structurally
avoids the single most dangerous silent landmine found while researching this module -
`prodlim::Hist()`'s default `cens.code="0"` treats any censoring level not literally named `"0"` as
a THIRD event type, and gives wrong coefficients with no warning (see `references/troubleshooting.md`
landmine A). `cr_status()`'s canonical numeric coding sidesteps this by construction.

### Step 2 - Decide `--objective` and, if you want absolute risk, `--treatment`

- `--objective etiologic|prognostic` - **required, no default**. Etiologic questions ("does this
  variable change the rate of the event among those still at risk") are answered by the
  cause-specific model; prognostic/predictive questions ("what is this person's absolute risk") are
  answered by the Fine-Gray model. Both are fitted and reported either way; this field only decides
  which one the drafted Results section frames as primary.
- `--treatment NAME` - a 2-level covariate to use as the standardised absolute-risk contrast group
  (P1 sec 3.3). Optional, but reporting an sdHR without an accompanying absolute-risk number is
  blocked by QC rule CR-02 (P1 sec 4.1 MUST-4) - if `--treatment` is a discretisation of
  `--exposure` (a high/low split of a continuous biomarker), do NOT also list the continuous
  version in `--covariates` for the absolute-risk contrast; see `--absrisk-adjust` in
  `Rscript scripts/run_cmprsk.R --help` and `references/troubleshooting.md` landmine L for why.

### Step 3 - Run the engine

```bash
Rscript scripts/run_cmprsk.R \
  --data nhanes.csv --time permth_exm --status cr_status \
  --event-labels "1=CVD death,2=Non-CVD death" \
  --objective etiologic --covariates age,sex,race,bmi --exposure bmi --treatment bmi_hi \
  --timepoints 60,120,180 \
  --weights WTMEC8YR --svy-strata SDMVSTRA --svy-psu SDMVPSU \
  --outdir out/
```

**Via MCP (when the `medstat` server is connected):** call `medstat_run(module="competing-risks", args={"data": "nhanes.csv", "time": "permth_exm", "status": "cr_status", "event-labels": "1=CVD death,2=Non-CVD death", "objective": "etiologic", "covariates": "age,sex,race,bmi", "exposure": "bmi", "treatment": "bmi_hi", "timepoints": "60,120,180", "weights": "WTMEC8YR", "svy-strata": "SDMVSTRA", "svy-psu": "SDMVPSU", "outdir": "out/"})` with the same flags as keys (drop the leading `--`; `true` for bare switches). The returned manifest lists artifacts, triggered QC rules, `engine_warnings` and the effect table; use `medstat_read(path)` for any file. The Rscript command above remains valid without MCP.

`Rscript scripts/run_cmprsk.R --help` lists every option. The ones that matter most beyond the
required `--data`/`--time`/`--status`/`--objective`/`--covariates`/`--exposure`/`--timepoints`:

| Option | Use it when |
|---|---|
| `--event-labels '1=X,2=Y'` `--event-of-interest CODE` | naming event types; which one drives the >10% competing-event triage (default: smallest code) |
| `--treatment NAME` `--absrisk-adjust a,b,c` | the adjusted absolute-risk contrast and its (possibly different from `--covariates`) adjustment set |
| `--weights --svy-strata --svy-psu` | NHANES and other complex survey data - all three or none; forces the Fine-Gray path to `finegray()+svycoxph()` (the only route that supports weights, P1 sec 6.3). The design is built ONCE on the full rows and the complete-case set is a domain (`subset()`) of it for BOTH model families: the cause-specific `svycoxph()` runs on that domain, and the Fine-Gray expansion runs on the full rows (carrying a complete-case flag) before being subset to the same domain, so a PSU that complete-case selection empties still counts in its stratum. `survey.lonely.psu` follows the suite default (`adjust`, from `build_design()`'s `ms_lonely_psu_default`) for the duration of the fits and is restored afterwards |
| `--alpha A` | significance level (default 0.05); the interval level is `1 - A` everywhere: hazard-ratio, CIF and adjusted absolute-risk intervals are computed at it, and every table header, footnote, figure legend and drafted sentence prints that same level (`95% CI` at the default, `90% CI` at `--alpha 0.1`) |
| `--engine finegray\|tidycmprsk` | `finegray` (default) supports weights/`cox.zph()`/`tt()`; `tidycmprsk` is refused under a survey design |
| `--rcs` `--rcs-nk N` `--rcs-knots 'v1,v2,...'` | a non-linear dose-response term for `--exposure`, built pre-`finegray()`-expansion (P1 sec 7.2). Reports joint Overall/Non-linearity Wald P values for BOTH model families instead of a single hazard ratio (P1 sec 7.4/MUST-12) - there is no single HR for a spline term |
| `--allow-fg-multi-cif` | also compute the total-failure-probability check when you need individualised absolute risk for MORE THAN ONE event type at once (off by default - P1 sec 4.3: separately-fitted Fine-Gray CIFs are not constrained to sum to <=1) |
| `--cycle-var NAME` `--raw-cause-var NAME` | NHANES-style pooled-cycle cause-of-death granularity check (P1 sec 6.2) |
| `--labels 'a=Label a;b=Label b'` `--labels-file PATH` | reader-facing display names for `--exposure`/`--treatment`/`--covariates`, substituted into the draft and Table 1/2/3 and the CIF figure; unmapped columns keep their raw name |
| `--scan-draft PATH` | also feed a file of your own manuscript prose through CR-02's sdHR/csHR misreading scan, alongside this engine's own generated text |
| `--force` | proceed past a blocking QC rule after reading `qc/*_warnings.md` |

### Step 4 - Read the QC report before the draft

`qc/<prefix>_warnings.md` runs CR-01 through CR-06 (`references/qc-rules.md` has the full table and
rationale). CR-02 (sdHR/csHR misreading, or an sdHR with no absolute-risk companion) and CR-03
(cause-of-death granularity inconsistent across pooled cycles) withhold the draft by default. A
withheld draft is not a bug - it means a real, previously-documented failure mode was detected.

### Step 5 - Never read cumulative incidence off a Kaplan-Meier curve

This is the module's hardest rule and the one reason it exists at all: 1 minus the Kaplan-Meier
estimate is NOT the cumulative incidence when a competing event is present, and the over-estimate
gets worse, not better, with longer follow-up (P1 sec 1.2: +24% at 5 years, +282% at the last
observed time in this module's own worked example). `tables/*_cif_timepoints.csv` always comes from
the Aalen-Johansen estimator; there is no CLI flag that routes a 1-KM number into that table. A
descriptive KM curve (`figures/*_km_vs_cif.png`) is still produced when useful for a reviewer who
expects to see one, but only alongside the CIF figure and with an explicit "descriptive purposes
only" caption - never as a stand-in for the CIF number itself.

## What gets produced

| File | Contents |
|---|---|
| `tables/<prefix>_hazard_models.md` | csHR and sdHR in ADJACENT COLUMNS per event type (Term x {event: csHR, event: sdHR, ...}); under `--rcs`, Overall/Non-linearity joint Wald P values instead of a coefficient (P1 sec 7.4) |
| `tables/<prefix>_hazard_models.csv` | the full effect_table.R schema (one row per model x term, machine `analysis_id`) behind the .md above |
| `tables/<prefix>_cif_timepoints.md` | Aalen-Johansen CIF, rows = event type x group, columns = requested time points, cells = `xx.x (xx.x-xx.x)` percent; log-log CI at `1 - --alpha` (95% by default) when unweighted, no CI (P1 sec 6.4) when weighted |
| `tables/<prefix>_cif_timepoints.csv` | the full `tidycmprsk::tidy()`-shaped table (every internal diagnostic column) behind the .md above |
| `tables/<prefix>_gray_tests.csv` | Gray's test (never log-rank) for each event type's group comparison; not produced under a complex survey design (no design-based Gray's test implemented, P1 sec 6.4) |
| `tables/<prefix>_absolute_risk.{csv,md}` | adjusted standardised absolute risk + risk difference (only with `--treatment`); CI-bearing when unweighted, honestly `NA`/"not estimable" when weighted (see `references/troubleshooting.md` landmine G) |
| `tables/<prefix>_cif_risk_table.csv` | number of participants still event-free at each time point (always unweighted, even under a survey design), for the CIF figure's risk table |
| `figures/<prefix>_cif_curves.png` | Aalen-Johansen CIF for every event type/group as an actual curve (full estimation grid, not just `--timepoints`), Gray's test P, risk table |
| `figures/<prefix>_km_vs_cif.png` | descriptive-only KM-vs-CIF comparison (only produced when the competing-event share is >=5%) |
| `qc/<prefix>_warnings.{md,csv}` | CR-01..CR-06, blocking rules called out |
| `qc/<prefix>_km_vs_cif.csv` `qc/<prefix>_km_sum_check.csv` | the numeric evidence behind CR-01/the KM-vs-CIF caption |
| `qc/<prefix>_cox_zph.csv` | per-term + GLOBAL `cox.zph()` proportional-subdistribution-hazards result for every Fine-Gray model (P1 MUST-15) |
| `qc/<prefix>_total_failure_probability.md` | only with `--allow-fg-multi-cif`: the sum-of-separately-fitted-CIFs-exceeds-1 check (P1 sec 4.3) |
| `qc/<prefix>_ucod_granularity.csv` | only with `--cycle-var`: the cause-of-death code set actually observed in each pooled cycle |
| `draft/<prefix>_draft.md` | Methods / Results / figure legend, with the mandated sdHR/csHR wording built in; withheld with an explanation if QC blocked it |
| `provenance/<prefix>_spec_used.yaml` `provenance/session_info.txt` | a replayable spec (this module's OWN `--spec` reader, see `references/troubleshooting.md` on why it does not go through `_shared/scripts/spec.R`) and package/version provenance |
| `<prefix>_results.json` | machine-readable key numbers |

## Hard rules

These exist because each corresponds to a real, previously measured defect (see
`references/troubleshooting.md` for the numbers behind every one).

- Never report cumulative incidence from 1 minus the Kaplan-Meier estimate. Always the
  Aalen-Johansen estimator.
- Never describe a subdistribution hazard ratio as a risk ratio, relative risk, or an "X-fold"
  change in risk - it indicates direction, not magnitude (QC rule CR-02 scans for and blocks this
  in the engine's own drafted text always, and in your own manuscript prose too when you pass it
  via `--scan-draft`).
- Never report a subdistribution hazard ratio without also reporting the absolute-risk number at a
  specified time point (QC rule CR-02, P1 sec 4.1 MUST-4).
- Never infer a claim about cumulative incidence from a cause-specific hazard ratio's direction or
  significance - the two are formally independent (Austin 2017).
- Never fit only the Fine-Gray model and call it "accounting for competing risks" - both model
  families are always fitted and reported for every event type.
- Never let a spline basis, or a quantile cut-point, be computed on `finegray()`-expanded data - it
  silently shifts (P1 sec 7.2). This module's only code path builds it before expansion.
- Never use `cmprsk::crr()`/`tidycmprsk::crr()`/`riskRegression::FGR()` for a weighted (complex
  survey) analysis - none of the three accepts sampling weights. The Fine-Gray path is always
  `finegray()+svycoxph()` under a declared survey design.
- Never label an absolute-risk contrast's two groups "hi"/"lo" by sorting the level NAME strings -
  a `"high"`/`"low"` column sorts alphabetically as `high < low`, the opposite of what those words
  mean (a real bug this module's own build caught; fixed by comparing actual fitted risk instead).
- Never re-derive an absolute-risk contrast's A/B sign convention by sorting level name strings
  instead of reading it off `riskRegression::ate()`'s own `diffRisk$A`/`diffRisk$B` - a factor
  `--treatment` column with a non-alphabetical level order flips the two (a real bug this module's
  own build caught: the point estimate fell outside its own reported CI).
- Never claim a complex survey design is "incorporated" for an estimate that was not actually
  computed with `weights=` - if a declared survey design changes `--weights/--svy-strata/--svy-psu`
  and an output does not change, that output was not weighted; say so.
- Never report a restricted-cubic-spline basis column's coefficient as if it were the exposure's own
  hazard ratio - report the joint Overall/Non-linearity Wald tests instead (P1 sec 7.4/MUST-12).
- Never let a figure's risk-table numbers be indexed differently from its axis labels - both must
  come from the same row-index source (`cif_risk_table_plot_rows()`), or a group's numbers can land
  on another group's row with no visible error.
- Never silently skip a blocking QC finding to produce a draft. Withhold it, or require an
  explicit, recorded `--force`.

## The other half: general multistate models (`--multistate`)

Competing risks IS a multistate model - the degenerate one, with a single transient state, several
mutually exclusive absorbing states, and no way back. Add `--multistate` and the same command fits
the general case: several intermediate states, transitions that can be reversed, and data observed
only as periodic snapshots.

```bash
# exact transition times (registry / EHR / trial), mstate long form
Rscript scripts/run_cmprsk.R --multistate --data d.csv --ms-id id \
  --ms-tstart Tstart --ms-tstop Tstop --ms-status status --ms-from from --ms-to to \
  --ms-states 'Healthy,Impaired,Disabled,Death' --ms-clock forward \
  --ms-timepoints 1,3,5 --ms-time-units years --ms-covariates age,sex --outdir out/

# panel data (waves of follow-up; exact transition times unknown)
Rscript scripts/run_cmprsk.R --multistate --data panel.csv --ms-id id \
  --ms-time visit_year --ms-state state --ms-clock forward --ms-timepoints 5,10 --outdir out/
```

`Rscript scripts/run_cmprsk.R --multistate --help` lists every option. The three that decide
everything else:

| Option | Why it matters |
|---|---|
| **input shape** - `--ms-tstart/--ms-tstop` + (`--ms-status/--ms-from/--ms-to` OR `--ms-event/--ms-istate`), or `--ms-time/--ms-state` | this is what the engine router reads. Exact transition times unlock the flexible models; panel snapshots do not, and there is no way around that |
| **`--ms-clock forward\|reset`** | REQUIRED, no default. clock-forward = Markov (hazards indexed by time since entry); clock-reset = semi-Markov (hazards indexed by time in the current state). 20 of the 28 papers in this module's exemplar corpus never state which they used; this engine will not guess |
| **`--engine auto\|mstate\|msm\|flexsurv\|survival`** | default `auto`, which routes BY DATA SHAPE and prints its reason. Exact times -> `mstate` (non-parametric Aalen-Johansen + transition-stratified Cox); panel -> `msm` (continuous-time Markov intensities); `--ms-clock reset` -> `flexsurv` (parametric, simulated transition probabilities) |

What comes out (all prefixed `<prefix>_ms_`, so it never collides with the competing-risks files):

| File | Contents |
|---|---|
| `tables/*_ms_transitions.{csv,md}` | who became whom and how many, with row percentages; every row satisfies destinations + no event = total entering |
| `tables/*_ms_transition_hr.{csv,md}` | transition-specific hazard ratios; transitions as COLUMNS under a two-level header (`Transition from {origin} to:` spanning the destinations), reference categories written out in full as `Reference`. A transition the model could not bound prints `--`, never a point estimate. The `.csv` is the suite's canonical `effect_table.R` schema |
| `tables/*_ms_occupation.{csv,md}` | probability of occupying each state at each `--ms-timepoints` with 95% CIs, and the `**Total**` row printing the sum-to-1 identity. The multistate runner has no `--alpha`: its intervals are fixed at 95%. With `--engine flexsurv` and `--ms-covariates` the probabilities are for ONE reference profile (numeric covariates at their mean over SUBJECTS, not over long-format rows; categorical covariates at the reference level) and the table footnote says so |
| `tables/*_ms_los.{csv,md}` | expected time in each state within `--ms-horizon`, with 95% bootstrap CIs (`--los-boot`) and the caliber stated in the footnote |
| `figures/*_ms_statefig.png` | state transition diagram, absorbing states rightmost, observed counts on the arrows |
| `figures/*_ms_occupation.png` | stacked state occupation probabilities, worst state at the bottom |
| `figures/*_ms_hr_forest.png` `*_ms_swimmer.png` `*_ms_sankey.png` | opt-in via `--hr-display forest\|both`, `--swimmer`, `--sankey` |
| `qc/*_ms_guards.{md,csv}` | G-1..G-10; blocking rules withhold the draft |
| `qc/*_ms_entering_check.csv` `*_ms_engine_extras.csv` `*_ms_survcheck_events.csv` `*_ms_hr_convergence.csv` | the second transition-count identity; engine-native extras (msm intensities/sojourn/total length of stay); `survcheck()`'s events table; any transition whose hazard ratio the model could not bound, with the fitting warning that raised it |
| `draft/*_ms_draft.md` | Methods (states and their type, permitted and excluded transitions with counts, the time scale, the baseline-hazard specification, software), Results in the corpus's own section order, figure legends |
| `provenance/*_ms_spec_used.yaml` `provenance/session_info.txt` `*_ms_results.json` | replayable spec, package versions, machine-readable key numbers |

The three things most likely to bite, all with their own guard:

- **State occupation probabilities are robust to a violated Markov assumption; transition
  probabilities out of an intermediate state are not.** That asymmetry is why the default primary
  figure is the occupation-probability plot. `--test-markov` runs `markovMSM::AUC.test`, and gives
  a typed refusal naming the package if it is not installed rather than silently skipping.
- **A hazard ratio for a transition OUT of an intermediate state is conditional on a post-baseline
  variable** (having reached that state). Guard G-4 fires whenever such a transition exists and the
  warning goes into the table footnote and the drafted Results.
- **Length of stay needs its convention declared.** `--los-caliber full` (default) accrues time
  after absorption to the absorbing state, so the state-wise times sum exactly to the horizon;
  `--los-caliber alive` stops the clock at absorption. Both conventions appear in the literature
  and the footnote always says which one was used.

`references/multistate-guide.md` has the full flag table, the guard rationale with sources, and the
four reproducible complexity anchors the engine is validated against.

## When this is the wrong tool

- **A single all-cause outcome with no competing event** - plain `assoc-workflow`/`rcs-analysis`
  Cox model is correct and simpler; there is no risk set to correct for.
- **The competing event is genuinely rare (well under 10% of outcomes) AND the question is purely
  descriptive** - 1-KM's over-estimate is small enough that the choice matters less, though CIF is
  still the more defensible default and this module's triage (CR-06) will say so at low severity,
  not block anything.
- **Recurrent events** (the same event happening repeatedly to the same person) - a different
  estimation problem. Note that more than one intermediate/transient state, an illness-death
  structure, or a state a participant can leave and re-enter is NOT a reason to go elsewhere any
  more: that is what `--multistate` below is for.
- **A cost-effectiveness or decision-analytic Markov cohort simulation** - cycling a
  transition-probability matrix over a hypothetical cohort to produce costs and QALYs is a
  health-economic modelling exercise, not a model fitted to participant follow-up data.
  `--ms-cohort-simulation` exists only to refuse it explicitly (guard G-10).
- **Classifying people by the SHAPE of their trajectory** (growth mixture models, latent class
  growth analysis, latent transition analysis) - `latent-class`. Multistate models the transitions
  between states you OBSERVED; latent-class invents the groups.
- **The dose-response SHAPE of a continuous exposure is the actual question, with no competing
  event involved** - `rcs-analysis`. This module's own `--rcs` flag handles the competing-risks
  version of that question (a spline term inside the csHR/sdHR models), not the general case.
- **Comparing exposure-outcome associations across Model 1/2/3 tiers with quartile trend tests, but
  the outcome has no competing event** - `assoc-workflow`.

## Reference files

Read these when the situation calls for them rather than up front.

| Situation | File |
|---|---|
| Need the exact Methods/Results wording, verbatim, and why it is fixed rather than free prose | `references/reporting-templates.md` |
| A QC rule triggered and you want the full rationale, or you're deciding whether to `--force` | `references/qc-rules.md` |
| Something broke, a number looks wrong, or you want the evidence behind a hard rule | `references/troubleshooting.md` |
| Running `--multistate` and you need the full flag table, the G-1..G-10 guard rationale with sources, or the numeric anchors the engine is validated against | `references/multistate-guide.md` |

## Known limitations

What this module is deliberately NOT for is stated in the routing description in the frontmatter above (the "NOT for ..." sentences). Known gaps, deferred items, and the disposition of every audited defect are tracked in this module's adversarial audit records (`tests/audit-findings.md` + item-by-item `tests/audit-resolution.md`) and the suite acceptance record (`acceptance/reports/competing-risks-acceptance.md`) -- consult those before extending scope rather than assuming an absent feature is an oversight.

