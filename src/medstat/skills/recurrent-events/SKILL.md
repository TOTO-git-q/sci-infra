---
name: recurrent-events
description: >
  Analyse an outcome the same participant can have more than once - heart-failure
  rehospitalisation, COPD exacerbation, ED visit, fall, self-harm, infection admission, recurrent
  stone or gout - without censoring follow-up at the first one. One command builds the first-event
  and the total-event analyses, prints them side by side in the shape the cardiology and respiratory
  literatures actually use, and drafts the Methods and Results with the numbers already in place.
  Estimators: negative binomial annualised rate (with its log-time offset and overdispersion
  statement), Andersen-Gill, Lin-Wei-Yang-Ying proportional rates, Prentice-Williams-Peterson on
  either time scale, Wei-Lin-Weissfeld by event order with its consistency test, and a joint frailty
  model when death is a terminal event. Produces the first-versus-total dual-block table, the
  seven-row count table with rate difference and NNT, the joint frailty table, the Wei-Lin-Weissfeld
  by-order table, the first-event-versus-mean-cumulative-function dual panel, the Nelson-Aalen or
  Ghosh-Lin cumulative curve, the dual-block forest and the events-per-person histogram. Use this
  whenever the count of events matters and not only whether one happened. Trigger words: recurrent
  events, 复发事件, 反复发作, repeat events, total events, 总事件, 事件总数, multiple events per
  patient, 多次事件, event count outcome, exacerbation rate, 加重率, 急性加重, annualized rate,
  年化率, 年化事件率, rehospitalisation, 再住院, readmission, 反复住院, recurrent hospitalization,
  Andersen-Gill, 安德森-吉尔, AG model, LWYY, Lin-Wei-Yang-Ying, proportional rates model,
  比例率模型, Prentice-Williams-Peterson, PWP, gap time, 间隔时间, total time model,
  Wei-Lin-Weissfeld, WLW, 按事件序号, joint frailty, 联合脆弱模型, frailtypack, shared frailty,
  共享脆弱, mean cumulative function, MCF, 平均累积函数, Nelson-Aalen mean events, Ghosh-Lin,
  cumulative mean count, negative binomial rate ratio, 负二项 率比, rate ratio 复发, incidence rate
  ratio 重复事件, NNT 率差, terminal event, 终末事件, 死亡作为竞争风险 复发, first and recurrent
  events, 首次与复发. Also reach for this the moment someone is about to run a plain Cox or
  Kaplan-Meier analysis of "time to first" on an outcome that recurs, or to compare crude event
  counts between arms with a chi-square - both discard the recurrences this module exists to use.
  NOT for two mutually exclusive event TYPES competing for the same follow-up (use competing-risks),
  NOT for a fixed set of clinically named states (use multistate), NOT for a single event whose
  hazard ratio varies over time (use survival-nonph), and NOT for a within-person point exposure
  (use self-controlled).
license: MIT
---

# The recurrences are the data. Do not throw them away at the first one.

A recurrent-event analysis differs from an ordinary survival analysis in exactly one structural way:
**follow-up is not censored when the outcome happens.** Everything else in this module follows from
that. A patient hospitalised four times for heart failure carries four times the information about
the treatment as one hospitalised once, and a time-to-first analysis records them identically. The
cost of using that information is that you have to say what a within-person repeat *means* - are the
events independent given the covariates, does the risk change after the first one, does death stop
the process - and each answer is a different estimator with a different name for its estimate.

Method basis: the exemplar pack at `acceptance/exemplars/recurrent-events/PACK.md` - 10 A-layer
papers read in full across six specialties, 36 B-layer papers tallied for convention frequencies,
every PMID verified by `efetch` title echo - together with Terry Therneau's own regression-test file
for the `survival` package (`tests/bladder.R` and `bladder.Rout.save`), which supplies the numeric
anchors this module's smoke test reproduces to six decimal places.

## The six things to internalise

1. **The specialty decides the default estimator, because three traditions grew up separately.**
   Respiratory medicine is 10 of 11 explicit negative binomial with no runner-up. Cardiology splits
   negative binomial and LWYY with joint frailty as a sensitivity analysis. Nothing else has a
   majority. A single global default would be wrong for two of the three.
2. **First and total are reported side by side.** That is 14 of 18 cardiology papers, and it is this
   module's default everywhere. `--events first` or `--events total` earns a typed warning; under
   `--specialty cardiology` it is refused.
3. **A rate model reports a rate ratio and an intensity model reports a hazard ratio.** They are not
   two words for one thing, and `RR` also means relative risk to an epidemiologist, so it is spelled
   out at its first appearance in every draft.
4. **Death has to be dealt with explicitly.** Eleven of twenty-one exemplar full texts say nothing
   about it. `--terminal-event` has no default and the run stops without it.
5. **Reshaping between the wide and long layouts is where the silent bug lives.** `?bladder` records
   a common transform mistake that adds follow-up for a dozen subjects and shrinks every coefficient
   towards the null with no error message. Every reshape here ends in a total-follow-up assertion,
   and a mismatch is refused rather than warned.
6. **Two estimators disagreeing is a finding.** A marginal model and a frailty-conditional model
   answer different questions; the drafts report both and say why they differ.

## Workflow

### Step 1 - Get the data into one of three shapes

| What you have | Shape | Columns |
|---|---|---|
| One row per interval between events | `long` | `--id --start --stop --event` |
| One row per subject per event order | `wide` | `--id --time --event --enum` |
| One row per subject, counts only | `count` | `--id --n-events --followup` |

`--data-form auto` picks from the columns you supplied. The long shape is the one every model here
except the negative binomial actually needs; from the wide shape the module builds it, and from the
count shape only the negative binomial is computable (asking for anything else is refused by name).

### Step 2 - Take a position on the terminal event. There is no default.

`--terminal-event censored|joint_frailty|composite`. The last two need `--death`.
`references/terminal-events.md` has the three branches and what each assumes.

### Step 3 - Name the specialty, or the estimator

`--specialty respiratory|cardiology|nephrology|other` sets the default estimator;
`--estimator` overrides it. Overriding the respiratory default is allowed and warned about, because
no respiratory exemplar in the corpus uses a second estimator and the Methods draft will not be able
to cite the field's convention for it. `references/estimator-choice.md` has the full table.

### Step 4 - Supply `--labels`. It is not optional.

Every reader-facing surface uses your labels. Arm labels use a `column:level` key
(`arm:placebo=Placebo`), and covariate levels the same way, so a joint frailty table prints
"Dukes stage: Stage D" rather than `dukesD`. `--labels` accepts this inline `key=value;key=value`
string directly on the command line, or a `PATH` to a CSV (`variable,label` columns) as used in
Step 5's example below - same flag, either form, per `--help`'s `--labels PATH|'a=A;b=B'`.

### Step 5 - Run it

```bash
Rscript scripts/run_recur.R \
  --data events.csv --id patient --start start --stop stop --event hosp \
  --group arm --reference placebo --covariates age,sex,egfr \
  --death died --terminal-event joint_frailty \
  --specialty cardiology --estimator negbin --sensitivity --wlw \
  --time-unit days --per 100 --period-label "26-month follow-up" \
  --labels labels.csv --outdir recur-output --prefix primary
```

**Via MCP (when the `medstat` server is connected):** call `medstat_run(module="recurrent-events", args={"data": "events.csv", "id": "patient", "start": "start", "stop": "stop", "event": "hosp", "group": "arm", "reference": "placebo", "covariates": "age,sex,egfr", "death": "died", "terminal-event": "joint_frailty", "specialty": "cardiology", "estimator": "negbin", "sensitivity": true, "wlw": true, "time-unit": "days", "per": "100", "period-label": "26-month follow-up", "labels": "labels.csv", "outdir": "recur-output", "prefix": "primary"})` with the same flags as keys (drop the leading `--`; `true` for bare switches). The returned manifest lists artifacts, triggered QC rules, `engine_warnings` and the effect table; use `medstat_read(path)` for any file. The Rscript command above remains valid without MCP.

`--labels labels.csv` here is the CSV-path form; the inline `'column:level=Label'` string form
described in Step 4 works equally well on the same flag - both are accepted, not two different
options.

`Rscript scripts/run_recur.R --help` lists every option. The ones that matter most:

| Option | Use it when |
|---|---|
| `--terminal-event censored\|joint_frailty\|composite` | always; there is no default and the run stops without it |
| `--specialty` | it sets the default estimator per V-1a. Respiratory forces the negative binomial |
| `--estimator` | you want a specific model. `negbin`, `ag`, `lwyy`, `pwp-total`, `pwp-gap`, `wlw`, `joint-frailty` |
| `--also a,b` / `--sensitivity` | report a second estimator **alongside** the first. W-10 reports both rather than choosing |
| `--events both\|first\|total` | dropping one of the two analyses. Warned outside cardiology, refused inside it |
| `--wlw` `--wlw-orders K` | releases the by-event-order table with its consistency test |
| `--prior-event-covariate` | Andersen-Gill only: adjust for the participant's own previous events as a time-varying count, as PMID 37552480 does |
| `--frailty-hazard` | the joint model's baseline: `Weibull` (default), `Splines`, `Piecewise-per` |
| `--time-unit`, `--per` | the clock the input times are on, and the person-time denominator for every rate |
| `--period-label` | the phrase the annualised-rate table names its observation window with |
| `--no-mcf`, `--mcf-boot N` | suppress the cumulative-event figure, or set the bootstrap size for the Ghosh-Lin band |
| `--ci-sep`, `--p-style`, `--thousands`, `--minus` | journal-family typographic habits. None is a statistical rule, so none is ever refused |
| `--alpha A` | governs every interval AND the level printed on every table, figure and sentence |
| `--spec FILE` | a replayable YAML; command-line values override it |

### Step 6 - Read `qc/<prefix>_qc.md` before the draft

RE-01 through RE-24 all report, pass or fail, each with the PACK section (or audit finding) it
comes from. RE-21, RE-22 and RE-23 are the convergence-and-degeneracy gate: a model that did not
converge, an effect estimate whose confidence interval has zero width, and an estimate lying
outside its own interval each fail at critical severity, and the block they belong to is withheld
from the tables and the drafts rather than printed as a finding. When any rule fails, the console
names it and points here.

## What gets produced

| File | Contents |
|---|---|
| `tables/<prefix>_dual_block.{csv,md}` | **T-1, the signature table**: time-to-first over total-number-of-events in one column set, with the three footnotes that disambiguate the twice-used `N events` column |
| `tables/<prefix>_first_vs_recurrent.{csv,md}` | T-2, the same two analyses with bare rates per arm; the table the forest figure is drawn from |
| `tables/<prefix>_recurrent_counts.{csv,md}` | T-3: patients, events, mean follow-up, rate, rate ratio, rate difference, NNT - in that fixed order, one column per exposure level |
| `tables/<prefix>_annualized_rate.{csv,md}` | T-5, the respiratory shape: an annualised-rate block over a time-to-first block |
| `tables/<prefix>_wlw_by_order.{csv,md}` | with `--wlw`: T-6, one hazard ratio per event order, closed by the consistency test row |
| `tables/<prefix>_joint_frailty.{csv,md}` | with a joint frailty fit: T-4, a recurrent block and a terminal block with the frailty variance and the association parameter between them |
| `tables/<prefix>_effect_table.csv` | every released estimate in the suite's shared tidy schema |
| `tables/<prefix>_event_distribution.csv` | participants by number of events, the counts behind F-8 |
| `figures/<prefix>_dual_panel.png` | **F-1, the signature figure**: cumulative incidence of the first event beside the mean cumulative function of all events, on identical geometry with the matching effect estimate printed in each panel |
| `figures/<prefix>_mcf.png` or `_ghosh_lin.png` | F-2/F-3, or F-4 when a terminal event is present. The legend names the estimator, and the competing risk when there is one |
| `figures/<prefix>_dual_forest.png` | F-5, two bold blocks with the same outcomes in the same order |
| `figures/<prefix>_annualized_rate.png` | F-6: the adjusted annualised rate as bars with the relative change between them, beside the cumulative NUMBER of events |
| `figures/<prefix>_event_distribution.png` | F-8: how many events each participant had |
| `draft/<prefix>_{methods,results,limitations,figure_legends,abstract,table_shells}.md` | English drafts with every number filled from the stored results object |
| `qc/<prefix>_qc.{csv,md}` `_diagnostics.csv` | RE-01..RE-24 with severity, action and source; the resolved estimator, effect measure, terminal-event branch and overdispersion |
| `provenance/<prefix>_{results.json,resolved_spec.yml,session_info.txt}` | the single serialization behind every table cell and sentence, a replayable spec, package versions |

## Hard rules

Each corresponds to a documented convention or a documented failure, and the PACK section it comes
from is printed next to it in the QC report.

- Never censor follow-up at the first event. That sentence appears verbatim in every Methods draft,
  because it is the only structural difference between this analysis and a time-to-first one.
- Never leave the terminal event undeclared. The run stops with `MS_TERMINAL_EVENT_REQUIRED`. Not
  writing anything is what the majority of the exemplar corpus did, and it is an omission rather than
  a third option.
- Never let a reshape change the total observed follow-up. Wide to long, long to wide, per-subject
  aggregation and the composite folding all end in the assertion, and a mismatch is
  `MS_FOLLOWUP_NOT_INVARIANT` rather than a warning - the bias it guards is silent and pulls
  coefficients towards the null. The one carve-out, because it is a different operation and not a
  loophole: the `--wlw` by-event-order table replicates each participant across K marginal models
  rather than re-expressing their follow-up, so somebody observed past their K-th event carries no
  time past it. That direction is reported as `MS_WLW_FOLLOWUP_TRUNCATED` with the amount and the
  number of participants; follow-up being *added* stays a refusal on that branch too.
- Never let one degenerate event order take the others with it. An event order in which nobody had an
  event is dropped from the Wei-Lin-Weissfeld fit with `MS_EMPTY_EVENT_ORDER` and printed as an NA
  row of its own; the remaining orders and the consistency test are unaffected.
- Never report only one of the two analyses in a cardiology run. It stops with
  `MS_DUAL_COLUMN_REQUIRED`; elsewhere it is a typed warning and an RE-03 failure in the report.
- Never report a model that did not converge. The fitting package's own convergence status is read
  (`istop` for `frailtypack`, whose documented codes are 1 = converged, 2 = not converged,
  3 = hessian not positive definite, 4 = a numerical problem in the likelihood). Anything but 1
  raises `MS_MODEL_NONCONVERGED` and fails RE-21. As a sensitivity analysis the whole block is
  withheld -- `--` in every estimate cell with a footnote, no row in `effect_table.csv`, and the
  Results say only "The joint frailty model did not converge; estimates are not reported." As the
  PRIMARY estimator there is nothing left to carry the headline number, so the run stops instead.
  The values an optimiser stops on are not estimates, however finite they look.
- Never call a rate-model estimate a hazard ratio, or an intensity-model estimate a rate ratio. And
  never print a bare `RR` before it has been spelled out once.
- Never write Anderson-Gill, Wei-Lin-Weisfeld or Lin-Wei-Ying-Yang. Three of seven top-journal uses
  in the corpus misspell the first; a person's name is not settled by frequency.
- Never derive a rate ratio from the quotient of two printed rates. On a weighted or adjusted model
  the two disagree, and the quotient is the wrong one.
- Never print a finite NNT interval where the rate-difference interval spans the null. The
  reciprocal runs through infinity there; the cell reads `NNTB x (NNTB lo to infinity to NNTH hi)`
  (Altman, BMJ 1998) with the reason in the footnote. The rate-difference interval itself uses a
  robust (subject-level) variance, never a Poisson one (C3).
- Never draw a naive Nelson-Aalen curve when a terminal event is present. It conditions on being
  alive; F-4 requires Ghosh-Lin and a legend naming the competing risk.
- Never release Wei-Lin-Weissfeld order-specific estimates without the consistency test. It is a
  table row of its own, not a sentence somewhere else.
- Never leave a reference cell blank. `1.0 (reference)` and `Reference` in T-3, `1.0 [Reference]` and
  `NA` in T-4.
- Never report the friendlier of two estimators. Both go in, with the reason they differ.
- Never print a raw column name or a raw model coefficient name on a reader-facing surface.
- Never treat the confidence-interval separator, the P-value style, the thousands separator or the
  minus sign as a correctness rule. They are journal-family habits and they are rendering options.

## When this is the wrong tool

- **Two mutually exclusive event TYPES compete for the same follow-up** - cardiovascular death versus
  non-cardiovascular death, progression versus death before progression. That is about event *types*,
  not event *counts*. Use `competing-risks`. The two are orthogonal and they stack: a recurrent
  process with a terminal event is the overlap, and that is what `--terminal-event joint_frailty` and
  the Ghosh-Lin figure are for.
- **The states are a fixed, clinically named set** and you care about the transitions between them.
  Use `multistate`. The boundary rule: a fixed number of states with clinical meaning is a multistate
  model; an event that can repeat without limit where only the count and rate matter is this module.
- **A single event whose hazard ratio changes over follow-up.** Use `survival-nonph`.
- **A point exposure compared against the same person's other time.** Use `self-controlled`.
- **The exposure is continuous and you want the shape of the dose-response.** Use `rcs-analysis`.
- **Almost nobody had a second event.** The module will run and the Limitations draft will say so,
  but a recurrent-event analysis of a cohort where 3 people out of 4000 had a recurrence adds nothing
  a time-to-first analysis did not already give you. Look at F-8 first.

## Reference files

Read these when the situation calls for them, not up front.

| Situation | File |
|---|---|
| Choosing an estimator, and what each one's estimate actually means | `references/estimator-choice.md` |
| Death or another event ends the recurrent process; what the three branches assume; why the figure changes | `references/terminal-events.md` |
| An RE-* guardrail triggered and you want the trigger, severity and required action | `references/qc-rules.md` |
| You need the exact table skeletons, figure grammar or Methods/Results wording | `references/reporting-templates.md` |
| Console output looks like an error but might just be third-party package chatter | `references/troubleshooting.md` |

## Known limitations

- **Andersen-Gill and LWYY share an estimating equation.** `--estimator ag` and `--estimator lwyy`
  return the same point estimate and the same robust standard error; what differs is the reading
  (intensity of a counting process versus a marginal rate), and therefore the name the estimate is
  given, the semantics paragraph in the Methods, and whether `--prior-event-covariate` is available.
  This is not a defect of the implementation - it is what the two models are - but a user expecting
  two different numbers should know it before running both.
- **The per-event-order PWP fits use delayed entry; the published anchor uses study entry.** The
  module's default is the Prentice-Williams-Peterson total-time model as the method papers specify
  it: a subject is at risk for their k-th event only after their (k-1)-th. The `survival` package's
  own regression test, where this module's C-1c anchor numbers are stated, puts every subject in a
  stratum at risk from time zero. Both are in the engine (`stratum_entry`), the anchor is pinned
  through the second, and the shipped default is pinned on the property the anchor exists to test -
  that the total-time and gap-time scales must not return the same number.
- **The Ghosh-Lin interval is a bootstrap.** The analytic variance of that estimator is not
  implemented here; `--mcf-boot` sets the replicate count (default 200, `0` disables the band) and
  the figure legend says which it is. The point estimate is closed-form.
- **The joint frailty standard errors come from the inverse Hessian.** `frailtypack` prints the
  `varHIH` variant instead, which differs in the fourth decimal place on the PACK's worked example.
- **No subgroup or effect-modification analysis.** The exemplar convention (F-7) is two independent
  subgroup forests, one for first events and one for total, and building them needs an interaction
  machinery this module does not carry. Use `assoc-workflow` for the subgroup panel and bring the
  effect estimates back.
- **The negative binomial route ignores event times entirely.** It uses each participant's total
  count and total observation time. That is what makes it robust and what makes it unable to express
  an effect that changes over follow-up; the Limitations draft says so on every negative binomial run.
- **Exactly one exposure contrast per run.** A factor with more than two levels extends T-3 sideways
  and gets one model row per level, but the Wei-Lin-Weissfeld by-order table is built for a single
  contrast and warns which one it took.
- **The forest figure's bold block headers need `ggtext`.** Without it the indentation alone carries
  the block structure; nothing else changes and no number moves.

## Citations

Verified PMIDs from the exemplar pack: 38581389 (Circulation 2024, EMPACT-MI - the dual-block table,
the Wei-Lin-Weissfeld by-order figure and the event-account sentence); 40803836 (BMJ 2025, ADHD
target-trial emulation - the "follow-up was not censored" sentence and the first-versus-recurrent
forest); 37099283 (JAMA Cardiol 2023, DELIVER total heart-failure events - LWYY and joint frailty
reported together, and the Ghosh-Lin figure legend); 40924421 (JAMA Netw Open 2025, LAAO in dialysis
- the joint frailty table and its footnote); 37552480 (JAMA Netw Open 2023, self-harm in autistic
adults - the Andersen-Gill semantics paragraph and the prior-event time-varying covariate); 39477370
(BMJ 2024, SGLT-2 inhibitors and recurrent nephrolithiasis - the seven-row count table and the
rate-difference/NNT arithmetic); 37286215 (BMJ 2023, MMR at 6 months - the Nelson-Aalen figure legend
and the censoring-at-death statement); 42153327 and 42148875 (Am J Respir Crit Care Med 2026 -
the annualised-rate tables and the negative binomial overdispersion sentence); 41996111 (JAMA Netw
Open 2026, hurricanes and cardiopulmonary health - Andersen-Gill in an environmental cohort);
36790815 (Am J Epidemiol 2023 - the terminal-event methods discussion). Non-PubMed: Therneau TM,
`survival` package 3.8, `tests/bladder.R` and `tests/bladder.Rout.save` - the Andersen-Gill,
Wei-Lin-Weissfeld and Prentice-Williams-Peterson numbers this module's smoke test reproduces, and the
`?bladder` help page that documents the wide-to-long transform mistake; Rondeau V et al.,
`frailtypack`, for the joint frailty model; Lawless JF and Nadeau C (1995) for the mean cumulative
function's robust variance; Ghosh D and Lin DY (2000) for the cumulative mean in the presence of a
terminal event.
