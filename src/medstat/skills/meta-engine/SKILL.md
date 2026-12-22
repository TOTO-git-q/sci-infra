---
name: meta-engine
description: >
  Pool aggregate study-level data into a single summary effect, run the full heterogeneity/
  sensitivity/small-study-effects workup, and draft the Methods/Results/legend text with the
  numbers already filled in: pairwise meta-analysis of two-arm studies (binary 2x2 tables ->
  RR/OR/RD via Mantel-Haenszel/inverse-variance/Peto/GLMM; continuous means -> MD/SMD/ROM;
  or already-extracted effect sizes with CIs -> HR/IRR/RR/OR/MD/SMD), and single-arm pooling of
  proportions/prevalences/event rates via a random-intercept logistic model (GLMM), the
  method the field's own 2019-2022 literature identifies as correcting the Freeman-Tukey
  double-arcsine transform's well-documented back-transformation instability. Produces a
  journal-style forest plot, a contour-enhanced funnel plot, leave-one-out and tau-squared/
  Hartung-Knapp/common-effect sensitivity tables, subgroup and meta-regression analyses,
  trim-and-fill (sensitivity-only, never presented as a corrected estimate), a rare-event Peto
  add-on, and an ME-01..ME-23 QC guardrail report. Use this whenever someone has one row per
  study (not one row per participant) and wants to combine studies' own reported effect sizes or
  event counts into ONE pooled number - not a dose-response curve across exposure categories
  (that is `dose-response-meta`), not a network of >=3 interventions, and not a single cohort's
  own regression model. Trigger words: meta-analysis, meta分析, 荟萃分析, 系统评价, forest plot,
  森林图, pooled effect, 合并效应量, pooled OR/RR/HR/MD/SMD, random-effects model, 随机效应模型,
  fixed-effect/common-effect model, 固定效应模型, heterogeneity I2, 异质性检验, tau-squared,
  τ², prediction interval, 预测区间, funnel plot, 漏斗图, publication bias, 发表偏倚, Egger's
  test, Egger检验, trim-and-fill, 剪补法, leave-one-out sensitivity, 逐一剔除, subgroup
  meta-analysis, 亚组meta分析, meta-regression, meta回归, single-arm meta-analysis, 单臂meta分析,
  pooled prevalence, 合并患病率, pooled proportion, 合并率, Freeman-Tukey double arcsine,
  Freeman-Tukey双反正弦, GLMM proportion meta-analysis, Mantel-Haenszel, Peto odds ratio, Peto法.
  Also reach for this before hand-averaging several studies' reported effect sizes, before
  reporting a Freeman-Tukey-transformed pooled proportion without a sensitivity check against
  GLMM, and before running only ONE publication-bias test without checking whether the field's
  other eight tests agree. NOT for a dose-response curve across exposure categories within
  pooled studies (`dose-response-meta`), NOT for >=3-intervention network meta-analysis, NOT for
  diagnostic-accuracy (sensitivity/specificity) meta-analysis, and NOT for a single cohort's own
  Model 1/2/3 regression (`assoc-workflow`) or restricted-cubic-spline curve (`rcs-analysis`).
license: MIT
---

# Pooling aggregate study-level data into one summary effect

A pile of papers each reporting their own effect size is not yet a meta-analysis. What a
journal expects is one pooled random-effects estimate, its full heterogeneity picture (Q, tau²,
I², a prediction interval), a pre-specified sensitivity workup, and -- if enough studies
contribute -- a pre-specified small-study-effects assessment. Getting any one of these from
`meta` 8.5.0 takes one line of code; getting the numbers a reader will actually trust takes
knowing which of the package's own defaults are not current field convention (three of them
silently are not -- see "The three defaults this module never trusts" below).

Method basis: `research/phase2/P2-meta-engine.md` (this module's own spec: 8 consensus rulings
each backed by a PMID-verified citation, 22 silent package-behaviour pitfalls reproduced on this
machine with `meta` 8.5.0 / R 4.6.0, and 5 hand-constructed edge-case datasets carried verbatim
into `tests/run_smoke_test.R`). Engine: `meta` 8.5.0 (`metabin`/`metacont`/`metagen`/`metaprop`/
`forest`/`funnel`/`metabias`/`trimfill`/`metainf`/`metacum`/`metareg`), `lme4` for the GLMM
branch, `metafor` as `meta`'s own transitive dependency (used here only for one cross-check
number, never for a primary estimate). Shares the `_shared/` layer's `effect_table.R`/
`forest.R`/`report_engine.R`/`render_md.R`.

## The three defaults this module never trusts

`meta` 8.5.0's own defaults are not silently wrong, but they are not what the field currently
reports either, and switching between them changes numbers that end up in an abstract:

1. **`method.predict` defaults to `"V"`, not the Cochrane/RevMan `"HTS"` formula** -- on one
   worked dataset the two give a 95% prediction interval of (0.6157, 1.2245) vs (0.6051, 1.2460).
   This module hard-codes `"HTS"`; `--pi-method HTS|V|HK|S|KR` overrides it for a sensitivity
   check, but `HTS` is what the drafted Results quotes by default.
2. **`prediction` defaults to `FALSE`** -- no prediction interval is reported at all unless asked
   for. This module turns it on whenever k >= 5 (Cochrane Handbook's own "five or more" rule);
   below that it prints a fixed sentence explaining why, never a blank. `--no-prediction`
   suppresses it entirely regardless of k, for the rare case a reviewer explicitly asked for its
   removal.
3. **`MH.exact` defaults to `FALSE`**, i.e. the package adds a 0.5 continuity correction to the
   Mantel-Haenszel *common-effect* estimate even though MH does not mathematically need one. On a
   sparse dataset this moves the odds ratio from 0.4729 (no correction) to 0.5019 (corrected) --
   6% apart, silently. This module defaults `MH.exact = TRUE`; `--zero-cell add-half` recovers
   the RevMan-style corrected number as an explicit, documented choice.

Every method parameter this module's fitting calls use is passed explicitly, every time --
`meta`'s `settings.meta()` is a session-global mutator (one call changes every later,
unrelated fit in the same R session) and is never called anywhere in this module.

## The one thing to internalise about single-arm (proportion) pooling

**Do not default to the Freeman-Tukey double-arcsine transform (PFT).** It is still the default
in a lot of published work and some textbooks, but the field's own methodology literature
(Schwarzer 2019, PMID 30945438; Röver & Friede 2022, PMID 35837800 -- abstract: "issues of
monotonicity and invertibility that make this transform unsuitable") has identified a specific,
reproducible problem: PFT's back-transformation step requires substituting a sample size, and
*which* n you substitute changes the reported pooled proportion by more than 3-fold on real
data, from the same fitted model. This module's default is **logit + GLMM** (random-intercept
logistic regression, Stijnen 2010, PMID 20827667), which needs no continuity correction and no
back-transformation choice. `--prop-transform pft` remains available and always carries a forced
footnote explaining the n-dependence when used (never silently).

## Workflow

### Step 1 -- Decide the input shape and the effect measure

| `--input` | One row per study needs | Allowed `--measure` |
|---|---|---|
| `binary-2x2` | `event_e, n_e, event_c, n_c` | `RR` \| `OR` \| `RD` |
| `continuous` | `n_e, mean_e, sd_e, n_c, mean_c, sd_c` | `MD` \| `SMD` \| `ROM` |
| `generic` | `effect, ci_low, ci_high` (or `te, se_te`) | `RR` \| `OR` \| `HR` \| `IRR` \| `MD` \| `SMD` |
| `single-arm` | `events, n` | `PROP` |

`--measure` has **no default** -- RR vs OR is a methodological choice (RCT convention vs the only
option a case-control design supports), not a formatting preference; omitting it is
`MS_MISSING_MEASURE`, not a silently-picked default. `--design` must be `pairwise` (first three
rows) or `single-arm` (last row); `single-arm` data run with `--design pairwise` (or vice versa)
is a hard, labelled `MS_INVALID_DESIGN`, not a best-effort attempt.

The `generic` branch is the one most observational meta-analyses actually need: studies that
report only an already-computed HR/OR and its 95% CI. The engine derives the standard error
itself from the CI (`ME-R2` -- never accept a hand-filled SE) and flags (not drops) any study
whose CI is asymmetric on the log scale by more than 0.01 (`ME-17`), which usually means the
original paper used an exact method rather than a symmetric Wald interval and is worth checking
against the source. The derivation assumes the table's CIs are 95% intervals; if they are not, say so
with `--ci-level-input 0.99` (or 0.90, ...) - each standard error is then `(upper - lower) / (2 * qnorm(1 -
(1 - level) / 2))`. This is the level of the INPUT intervals and is separate from `--level`, the level
of the pooled output intervals. A non-95 input level raises `ME-23` so the draft's reader is told which
conversion was used; mixed-level tables cannot be repaired by one flag. The flag is refused for
non-generic inputs, which carry no input CI.

### Step 2 -- Labels are mandatory, not decoration

`--outcome-label` has no default (`MS_MISSING_LABEL`). Every other reader-facing noun --
`--group-e`/`--group-c` (Table 1 columns, forest/funnel legends), `--covariate-labels
'col=Label'` for any `--subgroup`/`--metareg` column -- is resolved through the same label map
the first time it is needed in a table, figure or draft sentence; a column with no supplied
label throws `MS_MISSING_LABEL` rather than falling back to the raw CSV column name. This is a
hard rule, not a style preference: a raw column name reaching a figure legend or a Results
sentence is treated as a build defect, and the smoke test checks for it directly.

### Step 3 -- Run the engine

```
Rscript scripts/run_meta.R \
  --data studies.csv --design pairwise --input binary-2x2 --measure RR \
  --event-e event_e --n-e n_e --event-c event_c --n-c n_c \
  --outcome-label "All-cause mortality" --group-e "Intervention" --group-c "Control" \
  --subgroup region --covariate-labels "region=WHO region" \
  --outdir out/
```

**Via MCP (when the `medstat` server is connected):** call `medstat_run(module="meta-engine", args={"data": "studies.csv", "design": "pairwise", "input": "binary-2x2", "measure": "RR", "event-e": "event_e", "n-e": "n_e", "event-c": "event_c", "n-c": "n_c", "outcome-label": "All-cause mortality", "group-e": "Intervention", "group-c": "Control", "subgroup": "region", "covariate-labels": "region=WHO region", "outdir": "out/"})` with the same flags as keys (drop the leading `--`; `true` for bare switches). The returned manifest lists artifacts, triggered QC rules, `engine_warnings` and the effect table; use `medstat_read(path)` for any file. The Rscript command above remains valid without MCP.

Single-arm (proportion) pooling:

```
Rscript scripts/run_meta.R \
  --data prevalence_studies.csv --design single-arm --input single-arm --measure PROP \
  --events events --n n --outcome-label "Post-operative complication rate" \
  --outdir out/
```

`--spec spec.yaml` is accepted instead of the flags above (a top-level `meta_engine:` block --
see `run_meta.R --help` for the field list and the file's own header comment for why this is a
module-local YAML reader rather than `_shared/scripts/spec.R`, which currently only models a
single individual-level dataset with one exposure/outcome, not an aggregate extraction table).

### Step 4 -- Read `qc/warnings.md` before the draft

The run's last three console lines are the suite's standard collapse: how many of the 23 rules
triggered and how many block, the codes with their severities, and the two files to open first.
A HIGH-severity trigger is named on its own line. Do not stop at the `[ok]` progress lines.

Every run produces all 23 ME-xx codes, PASS or triggered, with severity. Only two ever withhold
the draft outright (`ME-20`, a results.json/draft mismatch; `ME-21`, the primary fit failed to
converge) -- everything else still produces numbers, with a caveat sentence inserted where the
field's own methodology literature says a caveat belongs (small k, small-study-effect tests that
disagree with each other, a subgroup under the AHRQ minimum, etc.). This module never refuses to
compute a number just because the data are thin; it computes the number and says, in the same
sentence, why it should be read cautiously.

### Step 5 -- Read `qc/sensitivity.md` before quoting a single number

The Results draft's headline sentence is always the pre-specified random-effects, REML,
Wald-CI, MH-common-effect-paired-alongside estimate. Every alternative -- Paule-Mandel tau²,
DerSimonian-Laird tau², Hartung-Knapp CI, the common-effect estimate, Peto (if the event rate is
below 1%), trim-and-fill -- is fit and tabulated, never silently substituted for the primary
number. The Hartung-Knapp row is always in that sensitivity table; `--hk` promotes it to the
primary reported CI instead (default off -- the Wald CI stays primary either way).
`figures/sensitivity_overview.png` puts all of these on one forest-style plot for a
fast visual gut-check.

## What gets produced

`figures/`: `forest_main` (or `forest_singlearm`). `funnel_contour`, `forest_loo` and
`sensitivity_overview` are pairwise only -- **never produced for single-arm** (no funnel/bias
assessment is defined for a single-group synthesis, see below; a leave-one-out table is still
produced for single-arm in `tables/leave_one_out`, but its figure and the sensitivity-overview
comparison, which compares alternative POOLING METHODS across a two-arm contrast, are not).
Conditionally: `forest_subgroup`, `funnel_trimfill`, `bubble_<covariate>`.
`tables/`: `study_characteristics`, `summary_estimates`, `leave_one_out`, `effect_table.csv`
(the suite's canonical 20-column schema), and conditionally `subgroup`, `metaregression`,
`prop_transform_sensitivity` (single-arm only), `cumulative` (`--cumulative`, off by default).
`draft/`: `methods.md`, `results.md`, `legends.md` -- every number in these three files traces
back to `results.json`, the single machine-readable source of truth for every number this
module reports anywhere.
`qc/`: `warnings.md` (all 23 codes), `bias_test_all.md` (all nine small-study-effects tests,
for audit -- only the one pre-specified test is ever quoted in prose), `small_study_effects`,
`sensitivity`, `rare_event_sensitivity`, `input_checks.md`, `cross_check.md` (the `meta`-vs-
`metafor` I-squared comparison, see below). These technical diagnostic grids are deliberately
kept out of the primary reader table set.
`provenance/`: the actual method parameters read back off the fitted object (not copied from the
CLI flags), `model_spec_hash`, R/package versions.

The `subgroup` table's default (matching `--subgroup`'s own default) fits a **separate tau²
within each subgroup** -- the field's more common assumption when the subgroups are genuinely
different populations. `--tau-common` instead pools all subgroups into one shared tau² before
testing between-subgroup heterogeneity (Q_b), which is a different, less commonly appropriate
assumption and is recorded as such in the subgroup table's footnote when used.

## Hard rules this module follows (and will refuse to break)

- Random-effects is always the primary reported model, regardless of how low I² is (the
  "I² < 50% -> use fixed effect" rule is treated as an out-of-date convention, per this suite's
  own third-party-skill audit).
- I² is always the Cochran's-Q-based definition `meta` computes, never mixed in the same
  document with `metafor`'s tau²-based I² (the two differ, e.g. 92.117% vs 92.221% on a public
  13-study dataset) -- the `metafor` number is recorded in `qc/cross_check.md` for audit only.
  `metareg()$R2` is used exactly as the package returns it (already a percentage) -- multiplying
  by 100 is a documented pitfall this module never commits.
- Trim-and-fill is fit by default (reviewers expect to see it) but its adjusted estimate is
  confined to the sensitivity table and a caveat sentence, never presented as "the corrected
  effect" -- the same real dataset gives trim-and-fill 0.7102, Copas 0.4911, and limit
  meta-analysis 0.5326 against an unadjusted 0.4894, none of which is "the truth".
  `--adjust limit,copas` (opt-in, needs the `metasens` package) adds the other two lines to the
  same sensitivity table for comparison.
- Publication-bias tests never run below k=10 studies (the funnel plot is still drawn, described
  as descriptive-only); above k=10, only the one measure-appropriate, pre-specified test
  (Harbord for binary-2x2 OR/RR input only, Egger otherwise -- including every generic input) is ever quoted in the Results draft.
- Single-arm (proportion) pools never get a funnel plot or a bias test, requested or not -- the
  standard error of a logit-transformed proportion is a deterministic function of p and n, so
  Egger's test on a rate pool detects that mathematical relationship, not selective reporting (a
  worked 12-study example gives P = 1.2e-7 from pure math, no bias present).
- `meta::forest()` is always called with `filename=`/`units="in"`/`dpi=` and never with a fixed
  `width=`/`height=` -- a fixed width silently *crops labels* on this package/version rather than
  erroring, which is worse than the crash a too-small pixel width produces on other inputs.
- P values are always suite-formatted (`P < 0.001`, `P > 0.99`) -- never `P = 0.000` or
  `P = <0.001`.

## When this is the wrong tool

- A dose-response curve across exposure categories (linear trend, RCS, per-unit RR) pooled
  across studies -> `dose-response-meta`.
- Three or more interventions being compared jointly (network meta-analysis) -> a different
  module (see `research/phase2/audit3p-network-meta.md`); this module refuses with
  `MS_INVALID_DESIGN` if it detects >= 3 arms.
- Diagnostic-accuracy (sensitivity/specificity, bivariate) pooling -> a different module.
- A single cohort's own Model 1/2/3 regression on individual-participant data -> `assoc-workflow`;
  a single cohort's own dose-response shape -> `rcs-analysis`. This module never sees individual
  participants, only one row per study.
- Evidence certainty grading (GRADE), PROSPERO protocols, literature search/screening, or a
  PRISMA flow diagram -- out of scope by design (see `research/phase2/P2-meta-engine.md` sec 1.3);
  the Methods draft leaves an explicit, honest `{rob_tool}` placeholder when no `--rob-column` is
  supplied, rather than fabricating a risk-of-bias assessment this module never performed.

## Reference files

- `references/qc-guardrails.md` -- all 23 ME-xx codes, what triggers each, and the exact message.
- `references/templates.md` -- the Methods/Results/legend sentence templates and the
  fixed refusal/limitation sentences, verbatim.
- `references/citations.md` -- every PMID/DOI this module's Methods text, QC messages and
  SKILL.md claims trace to, copied from `research/phase2/P2-meta-engine.md` with no new
  citations added independently (that report's own §0.5 records five PMIDs its author first
  wrote from memory and later found to be wrong on re-verification -- the lesson recorded there
  is "never write a PMID from memory", and this module's references file only ever copies
  PMIDs the report itself already verified against PubMed).

## Known, documented deviations from the module's own spec

1. **`research/phase2/P2-meta-engine.md` sec 13.7's smoke-test assertion "Q = 9.946052897" for
   the Fleiss1993bin + `--pool-method mh --tau2 dl` fit does not reproduce** on this machine
   (`meta` 8.5.0, R 4.6.0) -- the reproducible value under the spec's OWN sec 3.2 ruling ("keep
   `Q.Cochrane` at the package default `TRUE`, no cost to doing so") is `9.9460559832`, which
   matches sec 3.2's own separately-quoted TRUE-branch figure ("9.946056") to the precision given
   there. Fitting the identical data with `tau2="reml"` or `tau2="pm"` instead gives
   `9.9460528969`, which DOES match sec 13.7's literal number to 1e-8 -- this looks like sec
   13.7's Q figure was transcribed from a different tau2 configuration than the one named in its
   own bullet point, not a defect in this module. `tests/run_smoke_test.R` asserts the
   reproducible `tau2=dl` number, not sec 13.7's literal one, and documents this discrepancy
   inline.
2. On the constructed `PROP_ALL100` dataset (4 single-arm studies, all at 100%), the spec's own
   prose (sec 6.4) describes the divergent GLMM fit as giving "p = 1"; on this machine it returns
   `pval.random = NA` instead (the standard error explodes to ~43000 on the logit scale, making
   the z-statistic numerically indistinguishable from the package's own "not estimable" case).
   The spec's own sec 6.4 already flags this fit's point estimate as optimizer-dependent and
   forbids asserting it in a smoke test; this module extends that same treatment to the p-value.
   The boundary-degeneracy behaviour that actually drives `ME-13` and the Results draft's fixed
   sentence (CI width spanning the full 0-1 range) reproduces exactly and is what the smoke test
   asserts.
3. **`--group-e`/`--group-c` are required for `--input binary-2x2`/`continuous` but genuinely
   optional for `--input generic`** -- an already-extracted HR/OR/etc table has no arms of its
   own to name. Passing neither drops the "for X versus Y" clause from the Methods/legend text
   rather than hard-stopping.
4. **`--n` is an optional sample-size column for `--input generic`** (P2 sec 2.1 does not name
   one for this branch): if present it fills `effect_table.csv`'s `n_unweighted`; if absent that
   column is left `NA` rather than fabricated, and the Results draft's headline sentence drops
   its "N participants" clause instead of printing a literal "NA participants".
5. **Peto's method and the GLMM are fitted on the odds-ratio scale regardless of `--measure`**
   (`meta` 8.5.0's `metabin(method="Peto"/"GLMM")` errors for any `sm=` other than `"OR"`). Both
   the rare-event add-on (event rate < 1%) and Table 8's GLMM row are always odds ratios; their
   table rows and prose are labelled "Peto odds ratio"/"GLMM odds ratio" explicitly, and Table 8
   carries a footnote noting the scale mismatch whenever the primary `--measure` is not itself OR.
6. **The events-per-1000 absolute-effect number (`--measure OR` only) first converts the pooled
   odds ratio to an implied risk ratio at the observed control-group risk**
   (`RR = OR / (1 - p0*(1-OR))`) before applying the standard `ARR = p0*(1-RR)` conversion;
   treating OR and RR as interchangeable in that formula overstates the absolute benefit whenever
   the outcome is not rare. `--measure RR` uses the standard formula directly; the absolute-effect
   row is not offered for RD (already an absolute-scale measure) or any continuous measure.
7. **`--adjust copas` reports `metasens::copas()`'s own single "Adjusted estimate"**
   (`$TE.adjust`/`$lower.adjust`/`$upper.adjust`, the gamma=0 boundary of the package's own
   selection-strength grid, matching what `summary(copas(fit))` itself labels "Adjusted
   estimate") -- not the full multi-row selection-probability sensitivity table `copas()` also
   returns internally, which is available on request but not part of this module's own
   deliverables.
8. **ME-20's number self-consistency check (P2 sec 13.5) scans `draft/*_results.md` only**, not
   every table, figure or the Methods/legends drafts. That file carries the run's headline
   numerical narrative (every number a reader is likely to quote directly); widening the scan to
   every artefact this module produces was judged to add scan surface without commensurate
   protection against the actual failure mode (a drafted SENTENCE asserting a number nothing else
   in the run computed), and is left as a documented, deliberate scope choice rather than an
   unstated gap.

9. **PRISMA-style selection evidence and rich study descriptors are not inferred from an
   extracted study-level table.** The input contract does not contain screening decisions,
   country/setting, population, intervention details, follow-up, or adjusted-study fields.
   These routinely reported elements in the exemplar papers (PMIDs 37655061, 38863057,
   37197570, 36472634) remain outside this pooling module unless the extraction schema is
   explicitly expanded and the supplied data support them.