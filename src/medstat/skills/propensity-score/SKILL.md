---
name: propensity-score
description: >
  Run a full propensity-score workup for a binary exposure/treatment against one outcome:
  1:1 nearest-neighbour matching on the logit of the propensity score with a correctly-scaled
  caliper (Austin 2011), inverse probability of treatment weighting (IPTW), and overlap
  weighting (ATO), run side by side and reported alongside unadjusted and multivariable-
  regression-adjusted reference rows (Elze 2017's "PS is not always better than covariate
  adjustment" argument). Produces a pre-method-choice overlap/positivity diagnostic, a
  cobalt-based covariate-balance table (standardized mean difference, variance ratio,
  Kolmogorov-Smirnov - never a P value on the matched/weighted sample), a combined Love plot,
  a weight-distribution/effective-sample-size figure, a multi-method forest plot, caliper and
  (on request) trimming sensitivity tables, a PS-01..PS-LONELY QC guardrail report that catches
  the field's own documented failure modes (wrong caliper scale, cobalt's non-standardized
  defaults, P-value balance testing, a silently-collapsing closed-form variance, un-normalized
  survey weights blowing up the PS model), and Methods/Results drafts with every number filled
  in. Use this whenever someone has a BINARY exposure/treatment (drug vs no drug, exposed vs
  unexposed, surgery vs medical management) and one outcome and wants to control for confounding
  by indication / treatment-selection bias through propensity-score methods rather than plain
  covariate adjustment alone - especially when they say "propensity score matching", "PSM",
  "IPTW", "inverse probability weighting", "overlap weighting", "balance the two groups",
  "reduce confounding by indication", or want a Love plot / SMD table / ATT-ATE-ATO estimand.
  Trigger words: propensity score, propensity score matching, PSM, inverse probability of
  treatment weighting, IPTW, overlap weighting, ATO weighting, 倾向评分, 倾向评分匹配, 倾向性评分,
  逆概率加权, 重叠权重法, 交叠加权, caliper, 卡钳值, standardized mean difference, SMD, 标准化均数差,
  Love plot, covariate balance, 协变量平衡, common support, positivity, 共同支撑域, confounding by
  indication, 适应症混杂, treatment selection bias, ATT ATE ATO, average treatment effect, target
  trial emulation propensity, matched cohort, 1:1 matching, nearest neighbor matching. Also reach
  for this before running a bare multivariable regression as the ONLY confounding-control strategy
  when the exposure is binary and the paper's reviewers will expect balance diagnostics - the
  quartile/spline shape questions belong to other modules (see "When this is the wrong tool"
  below), but "does treatment A differ from treatment B after controlling for who got which" is
  this module's job.
license: MIT
---

# Matching, IPTW, and overlap weighting, run side by side - not three separate ad hoc scripts

A binary treatment and one outcome sounds like "run logistic regression with covariates." What a
paper actually needs by 2023+ convention (`references/reporting-templates.md`'s applied-paper
survey) is at least two propensity-score methods run side by side, a balance table that proves
the adjustment actually worked, a Love plot, and reference rows showing the answer does not
depend entirely on which method was picked. Building this by hand is how a paper ends up with a
caliper silently applied on the wrong scale (a documented 6.2x error, `references/
troubleshooting.md` sec 1), a Love plot built from `cobalt`'s un-standardized defaults (a
documented 2.6x error, sec 2), a post-match balance table that reports a P value that says
nothing about balance (sec 3), or a variance estimate from a package whose closed-form SE
silently collapses by five orders of magnitude on exactly the kind of covariate matrix a
real dataset produces (sec 6). Every one of those is a real, independently re-derived defect;
this module's engine is built specifically so none of them is possible to produce by accident.

Method basis: `research/phase2/P2-propensity-score.md` (this module's own spec - 15 methodology
papers + 9 applied papers with verified PMIDs, and 13 local re-run experiments on
`MatchIt::lalonde`) plus the shared `_shared/` layer's `effect_table.R` (the tidy result schema),
`forest.R` (the multi-method forest renderer), `render_md.R`/`report_engine.R` (table/prose
primitives), and `survey_design.R` (complex-survey design discipline).

## The one thing to internalise

**Three methods estimate three different things, not three attempts at the same number.**
Matching approximates the ATT on the matched subset; IPTW-ATT/SMRW targets the ATT on everyone;
IPTW-ATE targets the whole-population average effect; overlap weighting targets the population
with clinical equipoise (ATO). On this module's own reference dataset, the same PS model produces
point estimates of 224.68 (IPTW-ATE), 1242.20 (overlap), and 1770.60 (matching) - a 7.9x spread
that is a genuine feature of comparing different estimands, not evidence that the analysis is
unstable. `--estimand` is a required field with no default specifically because it decides which
row of `tables/*_effects_by_method.csv` a paper's Abstract should quote - that is a research
question, not a statistical one, and this engine refuses to guess it
(`MS_MISSING_ESTIMAND`).

## Workflow

### Step 1 - Decide estimand, role, and the PS-model covariate list before looking at the outcome

- **`--estimand ATT|ATE|ATO`** (required, no default). ATT -> matching / IPTW-ATT is the natural
  primary method; ATE -> IPTW-ATE; ATO -> overlap weighting. Declaring one estimand while another
  method is actually treated as primary is flagged high-severity and blocks the draft
  (`PS-PAIR`).
- **`--role primary|sensitivity`** (required). Drug-epidemiology papers usually run PS as the
  primary analysis (matching or weighting is Table 2); NHANES-style papers usually run a weighted
  regression as primary and PS matching as a *robustness check* on that regression
  (`references/reporting-templates.md`'s applied-paper table has both patterns, verified PMIDs).
  This field records which one this run is.
- **`--confounders a,b,c`** (required, >= 1): variables that affect the outcome. Also declare
  **`--outcome-only`** (affects outcome, not exposure - include, reduces variance) and
  **`--exposure-only`** (affects exposure, not outcome - excluded by default, increases variance
  only). **`--mediators`** is QC-only: a variable in both `--mediators` and `--confounders`/
  `--outcome-only` is a hard error (`MS_INVALID_PS_COVARIATE`) - a mediator must never enter a PS
  model (Brookhart 2006, PMID 16624967). This module does not do automatic covariate selection
  for the PS model (no stepwise/LASSO) - Brookhart's own warning is that treating a PS model like
  a predictive model is exactly the mistake to avoid.

### Step 2 - Run the engine

```bash
Rscript scripts/run_ps.R \
  --data cohort.csv --treatment sglt2i --outcome mace --model cox --time futime \
  --estimand ATO --role primary \
  --confounders age,sex,race,egfr,htn,dm,bmi \
  --weights WTMEC8YR --svy-strata SDMVSTRA --svy-psu SDMVPSU --id SEQN \
  --outdir out/
```

**Via MCP (when the `medstat` server is connected):** call `medstat_run(module="propensity-score", args={"data": "cohort.csv", "treatment": "sglt2i", "outcome": "mace", "model": "cox", "time": "futime", "estimand": "ATO", "role": "primary", "confounders": "age,sex,race,egfr,htn,dm,bmi", "weights": "WTMEC8YR", "svy-strata": "SDMVSTRA", "svy-psu": "SDMVPSU", "id": "SEQN", "outdir": "out/"})` with the same flags as keys (drop the leading `--`; `true` for bare switches). The returned manifest lists artifacts, triggered QC rules, `engine_warnings` and the effect table; use `medstat_read(path)` for any file. The Rscript command above remains valid without MCP.

Or drive it from a `spec.yaml`'s `propensity_score:` block (see this file's own header comment
for why `--spec` uses this module's own reader, not `_shared/scripts/spec.R`, and
`references/troubleshooting.md` sec 10 for the full reasoning):

```bash
Rscript scripts/run_ps.R --spec spec.yaml
```

`Rscript scripts/run_ps.R --help` lists every option. The ones that matter most beyond
`--data`/`--treatment`/`--outcome`/`--model`/`--estimand`/`--role`/`--confounders`:

| Option | Use it when |
|---|---|
| `--methods psm,iptw,overlap` | default is all three; narrow it if the paper only wants one or two |
| `--caliper N` `--ratio N` `--replace true\|false` | overriding the default 0.2 SD(logit PS), 1:1, no replacement (Austin 2011) |
| `--stabilize true\|false` | stabilised IPTW weights (ATE only) |
| `--trim RULE` | `crump\|symmetric\|sturmer\|percentile` - triggers ALL FOUR rules as a sensitivity table; extreme weights are handled by overlap weighting by DEFAULT, not by trimming (sec 5.2) |
| `--weights --svy-strata --svy-psu --id` | complex survey data; the DEFAULT method set under a declared survey design is weighting only (`iptw,overlap`) - matching can silently empty a PSU-stratum cell in a way weighting cannot (sec 8.3). Explicit `--methods psm,...` opts back in; `--id` is then needed to re-audit the matched subset for lonely PSUs (`PS-LONELY`) |
| `--regression-covars a,b,c` | covariates for the regression-adjusted reference row (default = `--confounders`) |
| `--smd-threshold` `--smd-acceptable` | balance verdict cut-points (default 0.1 / 0.25, Austin 2009) |
| `--exposure-was-continuous` | flags a note pointing to `rcs-analysis` instead |
| `--force` | proceed past a blocked draft after reading `qc/*_qc.md` |
| `--treated-level VALUE` | pin which value of `--treatment` counts as "treated" (default: `sort(unique(x))[2]`, i.e. plain 0/1 treats 1 as treated) - always reported by `PS-TRTLVL`, and warns when the treated arm is larger than the control arm |
| `--labels 'a=Label a;b=Label b'` / `--labels-file PATH` | reader-facing display names for covariates/outcome; every `.csv`/`.json` still keeps the raw column name. Now also reaches the Love plot y-axis and the balance table's markdown render (`.csv` unaffected) |
| `--treated-label TEXT --control-label TEXT` | clean arm names for the drafted prose (e.g. `--treated-label 'SGLT2 inhibitor' --control-label 'sulfonylurea'`). Without these, the treated/control level is still never printed bare - it is always qualified by the exposure variable's own (labelled) name, e.g. `sglt2i = 1` |
| `--alpha A` | significance level; also changes the CI width and every "95% CI" label to match (including the Cox row, both plain and survey-weighted) |

This module's deliverables are **English-only** by its own spec (sec 10) - `--lang cn`/`both`
prints a console note rather than drafting a Chinese summary (unlike `assoc-workflow`).

### Step 3 - Read the overlap diagnostic before trusting any method

`figures/*_ps_overlap.png` and `tables/*_overlap_summary.csv` are produced BEFORE any method is
fit, not as an afterthought (`PS-06`). Coverage < 80% blocks IPTW-ATE from being treated as
primary; 80-95% recommends overlap weighting instead. A low-overlap dataset is not fixed by
switching methods - it means the treated and untreated groups may not be comparable on the
measured covariates at all (Hashimoto & Yasunaga 2025, PMID 40697798).

### Step 4 - Read the QC report before the draft

`qc/*_qc.md` runs PS-01 through PS-LONELY (`references/qc-rules.md` has the full table and the
evidence behind each one). A blocked draft is not a bug - a method with max\|SMD\| > 0.25 is
excluded from primary-analysis eligibility by default (still reported, just not silently treated
as the headline number), matching this module's own reproduction of the reference dataset's
finding that BOTH matching (0.253) and IPTW-ATE (0.274) fail that 0.25 ceiling while overlap
weighting achieves near-exact balance. Fix the underlying issue, or re-run with `--force` once
that is a deliberate decision (recorded in `provenance/`).

### Step 5 - Read Table 1 and the Love plot alongside the effect table, never a bare number

`tables/*_baseline_characteristics.md` is the reader-facing Table 1: before and after adjustment,
human-readable characteristics, treatment/control summaries as `mean (SD)` or `n (%)`, SMD, and
the matched or weighted total for each adjusted sample. Supply `--labels` for every variable that
should be named; when a label is absent, reader-facing prose/figures/tables use a generic phrase
rather than a raw column name. Expanded factors use the parent label plus a readable level (for
example, `Race: Black`, never `race_black`).

The full cobalt diagnostic export (SMD, variance ratio, and Kolmogorov-Smirnov statistic by
covariate and method) is retained as `qc/*_balance_diagnostics.{csv,md}`. It is supplementary/QC
material, not the default paper table, and it never contains post-adjustment P values. The PS
itself is excluded from every balance row and from any max\|SMD\| summary. `figures/*_love_plot.png`
puts unadjusted and every fitted method on one plot with a 0.1 reference line.

### Step 6 - Read `tables/*_effects_by_method.csv` for the target-population caveat, not just the numbers

Matching, IPTW, and overlap weighting estimate effects in different target populations. The module
states this caveat once in Methods and once in the effect-table note; Results, robustness prose,
and figure legends report the estimates directly. Never quote "PSM found X but IPTW found Y, so
the effect is not robust" without first checking whether the two methods were even targeting the
same estimand.

## What gets produced

| File | Contents |
|---|---|
| `figures/*_ps_overlap.{png,pdf}` | mirrored treated/control PS histogram, common-support band shaded (produced before any method is chosen) |
| `figures/*_love_plot.{png,pdf}` | unadjusted + every fitted method, one plot, 0.1 reference line |
| `figures/*_forest_methods.{png,pdf}` | unadjusted + regression-adjusted + PSM + IPTW + overlap, one multi-method forest plot |
| `figures/*_weight_distribution.{png,pdf}` | IPTW/overlap weight histograms by group, with Kish effective sample size annotated |
| `tables/*_overlap_summary.{csv,md}` | PS range per group, common-support region, coverage %, extreme-PS counts |
| `tables/*_baseline_characteristics.md` | reader-facing Table 1: treatment/control mean (SD) or n (%), SMD, and matched/weighted totals before and after adjustment |
| `qc/*_balance_diagnostics.{csv,md}` | supplementary long cobalt diagnostic export: covariate x method x (SMD, variance ratio, KS), no P values |
| `tables/*_effects_by_method.{csv,md}` | unadjusted / regression-adjusted / PSM / IPTW / overlap weighting, each with its own N, variance method, and notes |
| `tables/*_caliper_sensitivity.{csv,md}` | caliper in {0.1, 0.2, 0.3, 0.5} SD(logit PS) - on by default whenever `psm` runs |
| `tables/*_trim_sensitivity.{csv,md}` | only when `--trim` is given: all four trimming rules, retained N/%, re-estimated effect |
| `draft/*_draft.md` | Methods / Results / robustness paragraph / figure legend; withheld with an explanation if QC blocked it |
| `qc/*_qc.{md,csv}` | PS-01..PS-LONELY, grouped by severity, blocking rules called out |
| `provenance/*_spec_used.yaml`, `provenance/*_session_info.txt` | a replayable spec for this module's own `--spec` reader, standardisation/weight-normalisation record, `--force` audit trail |
| `*_results.json` | machine-readable key numbers |

## Hard rules

Each corresponds to a real, independently-verified defect (`references/troubleshooting.md` has
the numbers behind every one).

- Never fit matching without `distance="glm", link="linear.logit"` - the package's own default
  link silently applies the caliper on the wrong scale (6.2x error, reference dataset).
- Never call `cobalt::bal.tab()`/`love.plot()` with default arguments - `binary="std",
  s.d.denom="pooled"` always, explicitly (2.6x balance-value error otherwise, and a flipped
  pass/fail verdict on the reference dataset).
- Never judge post-match/post-weight balance with a P value - SMD, variance ratio, and KS only.
- Never report the PS model's c-statistic/AUC as evidence the PS model is "good" - it says
  nothing about whether an important confounder was omitted (Austin 2009).
- Never use naive (non-robust) variance for a matched or weighted estimate - cluster-robust by
  matched pair for matching; HC0 (or `svyglm`/`svycoxph` under a declared survey design) for
  weighting. Not a configurable switch.
- Never default a matched Cox model to `strata(subclass)` - that estimates the conditional
  within-pair HR, a different estimand from the marginal ATT-consistent HR
  (`cluster=subclass, robust=TRUE`), 21.5% different on the reference dataset.
- Never use trimming as the default answer to extreme IPTW weights - overlap weighting is
  (four trimming rules gave four different answers spanning 6.9x on the reference dataset, and
  discarded 25-57% of the sample; Sturmer 2010's own wording is that a trimmed estimate "does
  not correspond to a causal parameter").
- Never pass a raw survey-scale sampling weight into the PS model - normalise to mean 1 first
  (an un-normalised weight can make the PS model fail to converge and silently disable the
  caliper).
- Never pick a "winning" method by effect size or P value - balance quality (or the declared
  estimand's natural pairing) only.
- Never default to matching under a declared complex survey design - the default method set there
  is weighting only; matching is still available with an explicit `--methods` that includes
  `psm`, and is then re-audited for lonely PSUs before being reported.
- Never silently drop a high-severity QC finding to produce a draft - withhold it, or require an
  explicit, recorded `--force`.

## When this is the wrong tool

- **The exposure is continuous**, not binary - propensity-score methods need a binary
  treatment/exposure. A continuous exposure dichotomised for this purpose is usually better
  served by `rcs-analysis`'s dose-response shape (this module's own `--exposure-was-continuous`
  flag exists to point there).
- **Two binary exposures interacting**, not one exposure's effect - that is
  `interaction-analysis` (RERI/AP/synergy index), a different statistical object even though both
  modules deal with binary exposures.
- **The question is "how much of the effect runs through an intermediate variable"**, not
  confounding control - that is `causal-mediation`; putting a candidate mediator into this
  module's `--confounders` is exactly the mistake `MS_INVALID_PS_COVARIATE` exists to catch.
- **A progressive Model 1/2/3 adjustment table with quartiles/subgroups/an 11-item sensitivity
  menu** for a single exposure is the actual deliverable - that is `assoc-workflow`; this module
  can be run as ONE ITEM on that module's sensitivity menu (the applied-paper survey in
  `references/reporting-templates.md` shows exactly that NHANES-style pattern), not as a
  replacement for it.
- **Table 1 baseline characteristics** with no matching/weighting involved yet - `baseline-table`
  (this module hands its matched/weighted data to that module for the "before vs after" Table 1
  rather than reimplementing descriptive-table rendering).

## Known limitations

- `--aipw` (augmented IPTW / doubly robust estimation) is described in the source spec as an
  optional, off-by-default feature and is not implemented in this version - the default
  three-method-plus-two-reference-row table already answers what a paper needs.
  `references/troubleshooting.md` sec 14 has the routing this module would use if implemented.
- `--spec` is handled by this module's OWN light YAML reader
  (`run_ps.R::read_ps_spec_args()`), not `_shared/scripts/spec.R`, because that shared reader's
  `known_top` whitelist does not yet recognise a `propensity_score:` block
  (`references/troubleshooting.md` sec 10). It understands exactly the fields
  `research/phase2/P2-propensity-score.md` sec 14.1 defines and the common top-level fields other
  modules' spec files already use, so the same project `spec.yaml` can carry both.
- `baseline-table`'s SMD convention (`tableone::ExtractSmd()`, pooled denominator, recomputed
  within each sample) and this module's (`cobalt`, pooled denominator, fixed at the
  UNADJUSTED sample) agree closely but not identically on the reference dataset (0.3% apart on
  `age` post-match) - this is a cross-module open issue recorded in the source spec (sec 14.6,
  item 1), not something this module can resolve unilaterally since it involves
  `baseline-table`'s own SMD code.
- Matching's variance under a declared complex survey design (the `PSM` row when `--weights
  --svy-strata --svy-psu` are all given and `psm` is explicitly requested) is computed from a
  design with the matched units as a subpopulation (domain) of the design built on all sampled
  rows (strata and primary sampling units of every sampled row included), but
  matched-pair membership is **not** additionally layered on as a further clustering level on top
  of that design - a disclosed simplification relative to the theoretically complete "pair nested
  inside design" variance. The row's own `notes` column and the Methods draft say so explicitly
  whenever this path runs.
- Survey-weighted rows (IPTW, overlap, PSM, trimming and caliper sensitivity) treat their
  analysis rows - complete cases, matched units, units kept after trimming - as a **subpopulation
  of the design built once on all sampled rows**, never as a design rebuilt on the surviving rows
  (which drops every PSU that lost all its analysis rows from the variance; WP-D1). Point
  estimates, n, events and the design df rule are unchanged; the SE/CI/P change only where rows
  actually emptied a PSU. Variance remains the design-based linearised one
  (`svyglm`/`svycoxph`); Austin, Jembere & Chiu (2018) also studied bootstrap variance, which this
  module does not offer. See `references/troubleshooting.md` sec 15.

## Reference files

Read these when the situation calls for them rather than up front.

| Situation | File |
|---|---|
| Need the exact Methods/Results wording for each artefact, verbatim | `references/reporting-templates.md` |
| A QC rule triggered and you want the full rationale, or you're deciding severity/blocking | `references/qc-rules.md` |
| Something looks wrong, a number looks off, or you want the evidence behind a hard rule | `references/troubleshooting.md` |
