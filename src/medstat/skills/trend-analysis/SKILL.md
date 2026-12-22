---
name: trend-analysis
description: >
  Analyze how a population-level measure has changed over consecutive cross-sectional survey
  cycles - NHANES-style 2-year cycles, e-Stat/NHNS annual rounds, or any repeated cross-sectional
  design. Use this whenever the question is about a SECULAR TREND over calendar time: "has obesity
  prevalence gone up", "when did the trend change direction", "what was the annual percent change",
  "is BMI rising faster now than it used to", joinpoint regression, annual percent change (APC),
  average annual percent change (AAPC), age-standardized trend, secular trend, temporal trend,
  人群时间趋势, 长期趋势, 分段回归, 断点回归, 年度变化百分比, 年龄标准化患病率. Produces the weighted
  trend-test triplet (linear + polynomial + omnibus), an age-standardized cycle-level estimate
  table, joinpoint segmentation with a dual-formula AAPC, the trend figure, and Methods/Results/
  figure-legend drafts with the numbers already filled in. This is NOT for a single cross-section's
  exposure-outcome relationship (see assoc-workflow) and NOT for how a curve's SHAPE looks across a
  continuous exposure within one cycle (see rcs-analysis) - it is specifically for change across
  calendar time.
license: MIT
---

# Population-level temporal trend, done the way papers expect

A repeated cross-sectional survey (NHANES's 2-year cycles are the working example throughout, but
the engine is not NHANES-specific) answers one question that a single cross-section cannot: is the
population itself changing over calendar time, and if so, when and how fast. That question has a
standard three-part shape in the literature - a trend test, an age-standardized point-estimate
series, and a joinpoint/APC decomposition - and each part has a well-documented way to get it
wrong that does not throw an error. This skill runs all three from one command and keeps the
numbers in the figure, the tables, and the drafted text mutually consistent.

Method basis: `research/phase2/P0-trend-analysis.md` (this skill's own scoping report, cited
throughout as S1-S9), which validated every claim below against real R sessions - not just cited
literature - before this skill was written: three trend-test encodings run head to head on
synthetic data, a constructed zero-true-change scenario that quantifies exactly how much of an
unstandardized rate change is age-structure drift, `segmented`'s documented failure modes on too
few cycles, and a source-code read of `segmented::aapc()` that explains why its confidence interval
disagrees with the textbook NCI/Clegg formula.

## The one thing to internalize

**A single "P for trend" number is not the whole answer, and reporting only it is the most common
way this analysis goes wrong.** A linear trend test asks "is there a straight line," which can be
null (P = 0.85) at the exact same time an omnibus test across cycles is extremely significant
(P = 1.6x10^-19) - S1.2 constructs this on purpose, using a symmetric rise-then-fall pattern whose
net linear slope is exactly zero. If a paper reports only the linear P value here, it says "no
trend," which is the opposite of what happened. The engine therefore always reports the linear
term, the omnibus test, and a flag when they disagree - and when they disagree, the joinpoint
segmentation is where the real story is.

## Workflow

### Step 1 - Decide what "cycle" means for this dataset, before running anything

The engine needs (a) a column identifying which cycle each row belongs to, and (b) a mid-year for
each cycle so cycles can sit on a numeric time axis. For NHANES-style codes (`"2015-2016"`) the
mid-year is inferred automatically; anything else needs `--cycle-years "code=year,..."`.

**The 2017-March 2020 pre-pandemic file is not a standard 2-year cycle**, and its 2019-March 2020
component must never be analyzed on its own or trended against 2017-2018 as a separate point (NCHS
is explicit about this - see `references/troubleshooting.md`). The engine enforces this by calling
the shared `_shared/scripts/survey_design.R`'s `nchs_cycle_span()`/`build_design()` guard on every
cycle code present, **even when the analysis has no `--weights` at all** - this is not an
opt-in check.

### Step 2 - Run the engine

```bash
Rscript scripts/run_trend.R --data nhanes_pooled.csv --outcome obese --outcome-type binary \
  --cycle-var cycle --covars age,male --weights WTMEC2YR --svy-strata SDMVSTRA --svy-psu SDMVPSU \
  --age-var age --outdir out/
```

**Via MCP (when the `medstat` server is connected):** call `medstat_run(module="trend-analysis", args={"data": "nhanes_pooled.csv", "outcome": "obese", "outcome-type": "binary", "cycle-var": "cycle", "covars": "age,male", "weights": "WTMEC2YR", "svy-strata": "SDMVSTRA", "svy-psu": "SDMVPSU", "age-var": "age", "outdir": "out/"})` with the same flags as keys (drop the leading `--`; `true` for bare switches). The returned manifest lists artifacts, triggered QC rules, `engine_warnings` and the effect table; use `medstat_read(path)` for any file. The Rscript command above remains valid without MCP.

`Rscript scripts/run_trend.R --help` lists every option. The ones that matter most:

| Option | Use it when |
|---|---|
| `--outcome-type continuous\|binary` | almost always leave this to auto-detection; set it explicitly for a 0/1-coded continuous score |
| `--weights W --svy-strata S --svy-psu P` | NHANES and other complex-survey data; omit all three for an unweighted/SRS analysis (still fully supported, see below) |
| `--cycle-weight-map "1999-2000=2,2001-2002=2"` | the two earliest NHANES cycles, which NCHS does not span-merge automatically (S2.1's `build_design()` guard will name exactly which codes need this) |
| `--age-var NAME` | turns on age standardization (direct method, 2000 U.S. standard population, 19 groups); omit it to report crude weighted estimates only, with that limitation stated in the draft |
| `--joinpoint auto\|yes\|no` | `auto` (default) attempts segmentation only with >=4 cycles, per S3.2/S7's pitfall #1 |
| `--joinpoint-kmax N` | override the default breakpoint ceiling, which is otherwise chosen so every segment keeps >=2 residual degrees of freedom |
| `--aapc-se clegg\|muggeo` | which AAPC variance formula is *primary* in the drafted prose (default `clegg`, the NCI convention); **both are always computed and tabulated**, never only one |
| `--strata-var NAME` | a side-by-side (patchwork) figure split by, e.g., sex; each panel gets its own crude/standardized series AND its own independent joinpoint run (`*_joinpoint_segments_by_<strata-var>.csv`), on a shared y-axis for direct comparison. No formal between-stratum test is run (see Step 4) |
| `--outcome-label TEXT` / `--covar-labels a=A,b=B` | human-readable names for prose/titles/axes when the column names themselves (e.g. `male`, `obese`) are not what you want printed; purely cosmetic, changes nothing that is computed |
| `--lang en\|cn\|both` | language of the drafted prose (default English) |

Read `out/<prefix>_draft.md` first. It holds the Methods, Results, and figure legend with every
number substituted from the fitted model. Do not retype numbers into prose; re-run if anything
changes.

### Step 3 - Read the three-part output honestly

**The trend-test triplet.** Report the linear coefficient (direction + magnitude), the omnibus
test (any difference at all, without presupposing shape), and - if `discordant` is flagged in
`_results.json` - say so explicitly rather than defaulting to whichever number looks more
publishable. Family is hardcoded (quasibinomial for a binary outcome, gaussian for continuous) per
S1.3's finding that it does not change the design-based point estimate or SE, only avoids a noisy
warning; it is not exposed as an option on purpose.

**The age-standardized table.** Age standardization is not optional decoration - S2.2 constructs a
scenario with a *literally zero* true underlying change and shows the unstandardized rate still
moves by 3.15 percentage points, 71% of which is pure sampling-age-structure drift. If `--age-var`
is omitted, the draft says so in Methods; do not present a crude series as if it were standardized.
If the data do not span the full 19 standard age groups (e.g., an adults-only sample), the engine
renormalizes the standard-population weights to the groups present and flags `renormalized = TRUE`
in the table - report that footnote, since a renormalized standardization is not comparable to one
against the full 2000 U.S. population.

**Joinpoint and the dual AAPC.** The engine will refuse to fit a breakpoint count that would leave
a segment with fewer than 2 residual degrees of freedom (S3.2's four-point example: `segmented()`
does not error, it silently hands back a point estimate with a `NaN` confidence interval). More
importantly: **the AAPC's confidence interval always comes out two ways**, because the conventional
NCI/Clegg (2009) formula and `segmented::aapc()`'s own formula make different, both-published,
mutually-critiqued assumptions about whether the breakpoint location's uncertainty should be
propagated (S3.3 - a source-code read of `segmented:::aapc` plus a 400-simulation head-to-head
found the two CIs can differ in width by more than 2x, and neither hits nominal 95% coverage
exactly). Report both, name which formula each one is, and do not present either as *the* official
number unless it was computed by NCI's own Joinpoint Regression Program (S3.1 - a separate,
license-gated Windows tool this skill does not wrap).

### Step 4 - Sensitivity and the reviewer's checklist

Before calling the analysis done:
- Confirm the joinpoint segment count would survive being re-selected: BIC selection is the
  default and the only one this engine uses for Kmax > 2, because `selgmented(type="score"/
  "davies")` either errors outright or silently returns `NA` breakpoint positions past two
  candidate breakpoints (S3.2) - not a defect in this engine, a documented limitation of
  `segmented` 2.2.1 itself.
- If multiple subgroups are each getting their own joinpoint run (via `--strata-var` or repeated
  calls), remember that more subgroups mechanically raises the chance one of them shows a spurious
  breakpoint by luck; route the P values through this suite's shared `p_adjust.R` component if that
  matters for the claim being made (S7 pitfall #5).
- Never state a data-derived breakpoint year to more precision than the cycle spacing supports.
- Read `out/qc/<prefix>_qc.md` before copying any number into prose. It runs TR-01 through TR-16
  over what this particular run produced and says, rule by rule, whether it fired and what to do
  about it (see the QC section below).

## Complex survey data (NHANES and similar)

`--weights`/`--svy-strata`/`--svy-psu` route the trend test and the age standardization through the
same `survey`-package design object, built once via the shared `_shared/scripts/survey_design.R`
(`build_design()`), which also bakes in the span-proportional cycle-merge coefficients automatically
whenever `--cycle-var` is supplied - there is no code path that lets a pooled multi-cycle weight go
in unmerged. Omitting all three weight-related flags analyzes the data unweighted (an `ids = ~1`
simple-random-sample design), which is fully supported for non-NHANES repeated cross-sections; the
2017-March 2020 cycle-naming guard still applies either way (S7 pitfall #3).

**Joinpoint itself never sees individual-level survey weights.** No weighted/design-based extension
of segmented regression exists in `segmented` 2.2.1 (S3 found none), so - matching how the NCI
Joinpoint software is normally driven in practice - the joinpoint step operates on the per-cycle
summary series (the age-standardized, or crude, point estimate and its standard error), using
inverse-variance weighting on the log scale for a rate/proportion outcome (giving a genuine percent-
change/APC interpretation) or the raw scale with a warning if any estimate is non-positive.

## e-Stat / NHNS and other aggregate-only sources

If the only available data is already a table of per-year point estimates (no individual-level
rows to build a survey design from - the normal situation for Japan's NHNS, see S8), skip
`build_design()`/`weighted_trend_test()`/`age_standardize_table()` entirely and hand
`run_joinpoint()` the published estimate/SE series directly (`source("trend_core.R")` and call it
from a short script; there is no CLI flag for this path because the input shape is fundamentally
different, not a variant of the microdata path). S8.3's conclusion applies: cross-national
comparisons of this kind are a *side-by-side presentation of two independently standardized
national trends*, not a single pooled model - the two countries' standard populations are not the
same table, and (per S8.2) individual-level NHNS microdata requires a separate, non-automatable
Japanese government data-access application this skill cannot obtain for you.

## What gets produced

| File | Contents |
|---|---|
| `*_draft.md` | Methods / Results / figure legend, numbers filled in (English by default; `--lang cn/both`) |
| `*_trend.png` / `.pdf` | the main trend figure: cycle-level points + confidence intervals at `1 - alpha`, joinpoint segments overlaid, breakpoints marked |
| `*_trend_stratified.png` | side-by-side (patchwork) panels when `--strata-var` is given, shared y-axis, each panel's own joinpoint fit if applicable |
| `*_joinpoint_segments_by_<strata-var>.csv` | per-stratum-level joinpoint segments, when `--strata-var` is given and at least one level had an estimable joinpoint |
| `*_age_std_table.csv` | per-cycle N, crude and age-standardized estimate + CI (level set by `--alpha`) |
| `*_joinpoint_segments.csv` | segment / year range / APC (CI) / P (pooled series) |
| `*_joinpoint_breakpoints.csv` | breakpoint year(s) with confidence intervals at `1 - alpha` where estimable; the selected level is passed to `stats::confint(..., level = 1 - alpha)` for both the finite-interval check and the reported bounds |
| `*_aapc.csv` | the AAPC, both variance formulas, side by side |
| `*_effect_table.csv` / `.md` | the same numbers in this suite's canonical `effect_table.R` schema, for anyone downstream who wants to combine this with other modules' output |
| `*_results.json` | every estimate, machine-readable |
| `qc/*_qc.md` | the TR-01..TR-16 guardrail report, grouped by severity; every rule states why it did or did not fire, and a fired rule states what to do |
| `qc/*_qc.csv` | the same 16 rows machine-readable: `id,severity,triggered,blocking,metric,threshold,message,suggested_action` |
| `session_info.txt` | provenance |

## QC guardrail report (TR-01 .. TR-16)

Every run also writes `qc/<prefix>_qc.md` and `qc/<prefix>_qc.csv`. The full per-rule table, with
the source behind each one, is `references/qc-rules.md`; the scope statement is:

**These 16 rules are this module's own already-documented risks turned into mechanical checks -
nothing more.** Each one traces to a Hard rule above, a passage in `references/method-notes.md` /
`references/troubleshooting.md` / `references/reporting-templates.md`, or a reproduced finding in
`tests/audit-findings.md` or `acceptance/reports/trend-analysis-acceptance.md`. They cover: the
linear-vs-omnibus discordance (TR-01), crude-vs-standardized reporting (TR-02, TR-03), joinpoint
identifiability and stability (TR-04 the silent `NaN` confidence interval, TR-05 a joinpoint the
data do not localize to a cycle, TR-06 `segmented`'s "outdistanced" instability, TR-16 the real
6-cycle floor), the dual-AAPC and scale rules (TR-07, TR-08), two regression guards over
previously-fixed engine defects (TR-09 segment CI-vs-P, TR-10 one complete-case set), and four
input/reporting traps (TR-11 a 1/2-coded binary auto-typed continuous, TR-12 a silently ignored
flag, TR-13 per-stratum joinpoint multiplicity, TR-14 a guessed merge span on an unevenly spaced
series, and TR-15 a rendered-contract regression guard for the repaired Chinese draft).

**Nothing blocks.** Unlike `assoc-workflow`/`competing-risks`, this module has no `--force` flag
and the QC report never withholds or alters an output - it is purely additive, so `blocking` is
always `FALSE` and `severity` is the only ranking. What to do when a rule fires:

1. Read the rule's own **What to do** line in `qc/<prefix>_qc.md` first; it names the fix.
2. **TR-09 or TR-10 firing is an engine bug, not a data condition.** Both guard defects that were
   found, fixed and regression-tested (`tests/audit-resolution.md` M1/M5). Stop and investigate
   rather than reconciling the numbers by hand.
3. **TR-05, TR-06 and TR-16 name limitations that are still open**, so they will fire on
   data that is perfectly fine - the action is a disclosure in the manuscript, not a re-run. See
   Known limitations below.
4. Everything else (TR-01, TR-02, TR-03, TR-08, TR-13, TR-14) is a real property of this analysis
   that has to reach the Methods or the Limitations paragraph, or a re-run with a different flag
   (TR-11, TR-12).

## When this is the wrong tool

- **A single cross-section's exposure-outcome relationship** (e.g., "does BMI predict mortality in
  the current NHANES cycle") - that is `assoc-workflow`, not a trend over calendar time.
- **How a curve bends across a continuous exposure within one cycle** (dose-response shape,
  threshold, U-shape) - that is `rcs-analysis`. This skill's x-axis is always calendar time.
- **Whether an association's *strength* has changed over cycles** (a cycle x exposure interaction
  term) - that is a planned `--period-interaction` mode of `assoc-workflow`, not this skill.
- **True age-period-cohort decomposition** ("how much of the trend is a birth-cohort effect versus
  a period effect") - age, period, and cohort are perfectly collinear (`cohort = period - age`), so
  no method can honestly hand back three separate numbers; see `references/method-notes.md` for
  what *can* be reported (net drift + two curvature tests) if that question comes up.
- **Wanting a number that matches NCI's own Joinpoint Regression Program exactly** - this engine's
  R-side approximation is a documented, imperfect stand-in (S3.1/S3.3); if bit-for-bit agreement
  with the national statistical agency's number is the goal, that requires the actual `jpCommand.exe`
  tool (Windows-only, requires signing NCI's Transfer Agreement) which this skill does not wrap.

## Reference files

| Situation | File |
|---|---|
| Need the exact Methods / Results / figure-legend / table wording | `references/reporting-templates.md` |
| Deciding age-standardization details, the AAPC formula dispute, APC decomposition limits | `references/method-notes.md` |
| A QC rule triggered and you want its full rationale and source | `references/qc-rules.md` |
| Something broke, a number looks wrong, or a joinpoint result looks unstable | `references/troubleshooting.md` |

## Hard rules

- Never report a linear "P for trend" as the whole trend result without also giving the omnibus
  test; when they disagree, say so and point at the joinpoint segmentation.
- Never compare unstandardized rates across cycles as if they were standardized; if `--age-var` was
  not supplied, the draft must say the estimates are crude, not silently omit the caveat.
- Never publish a joinpoint breakpoint whose confidence interval could not be estimated (`NaN`) as
  if it were a clean point estimate.
- Never report an AAPC confidence interval without naming which variance formula produced it, and
  never report only one of the two when both were computed.
- Never treat the 2019-March 2020 component of the NHANES pre-pandemic file as its own cycle, on
  its own or in a trend series, regardless of whether the analysis is weighted.
- Never claim a data-derived breakpoint year with more decimal precision than the cycle spacing
  supports.
- Never let the figure, the tables, and the drafted text come from differently specified models
  (different covariate sets, different age-standardization choices, different complete-case sets).

## Known limitations

Every item below is either a method-level boundary this skill's own scoping report established, or
a defect that was found, reproduced and written down but not yet fixed. Nothing here is a guess
about what might be wrong; each line names where the evidence lives. Consult
`tests/audit-findings.md`, `tests/audit-resolution.md` (item-by-item disposition) and
`acceptance/reports/trend-analysis-acceptance.md` before extending scope, rather than assuming an
absent feature is an oversight.

### Method boundaries (by design, not fixable here)

- **This is not NCI's Joinpoint Regression Program.** The R-side segmented approximation is a
  documented, imperfect stand-in (S3.1/S3.3); bit-for-bit agreement with a national statistical
  agency's published number requires `jpCommand.exe` (Windows-only, NCI Transfer Agreement), which
  this skill does not wrap.
- **Neither AAPC confidence interval hits nominal coverage.** S3.3's 400-simulation head-to-head:
  `segmented::aapc()` achieves 88.0% (narrower, mildly anti-conservative), the Clegg formula 100.0%
  (wider, conservative). That is why both are always reported and neither is presented as *the*
  number (`references/method-notes.md`).
- **Joinpoint never sees individual-level survey weights.** No design-based segmented regression
  exists in `segmented` 2.2.1 (S3), so the joinpoint step runs on the per-cycle summary series
  (estimate + SE), inverse-variance weighted - matching how the NCI software is normally driven.
- **The age-standardized variance treats the standard-population weights as known constants.**
  `Var = w' V w`, where `V` is the full design-based covariance matrix of the age-group estimates
  (`svyby(..., covmat = TRUE)`), the same quantity `survey::svystandardize()` and SUDAAN DIRECT
  compute; age groups share PSUs, so the off-diagonal terms are kept (an earlier diagonal-only
  `sum_a w_a^2 Var(rate_a)` understated the SE). The standardized CI is Wald on the t scale with
  design degrees of freedom; each crude per-cycle prevalence CI is Korn-Graubard
  (`svyciprop(method = "beta")`, NCHS Data Presentation Standards), and a crude per-cycle mean
  uses t on design df.
- **Breakpoint-count selection is BIC only.** `selgmented(type="score"/"davies")` either errors or
  silently returns `NA` breakpoint positions past two candidate breakpoints in `segmented` 2.2.1
  (S3.2) - a package limitation this engine avoids rather than a choice it prefers.
- **No age-period-cohort decomposition, no between-stratum test, no CLI for the aggregate-only
  path.** APC is unidentifiable by construction (`cohort = period - age`, S4.2); `--strata-var`
  produces descriptive panels with independent per-panel joinpoint fits and no formal test that
  the trends differ; the e-Stat/NHNS aggregate route is driven by calling `run_joinpoint()` from a
  short script because its input shape is fundamentally different.

### Open defects (documented, reproduced, not yet fixed)

Each of these has a QC rule pointing at it where one is possible, so a run tells you when it
applies rather than leaving you to remember.

- **Joinpoint confidence intervals never reach the drafted prose.** `results_en()` prints the
  joinpoint years only, so a CI spanning nearly four cycles reads as a precise year
  (`tests/audit-findings.md` M9; acceptance F15, whose reference run had a joinpoint "at 2015.5"
  with a 2011.62-2019.38 interval). Take the interval from `*_joinpoint_breakpoints.csv` by hand.
  **QC: TR-05.**
- **`segmented`'s instability warning reaches the console only.** The "Breakpoint estimate(s)
  outdistanced ..." warning is not written into `_results.json` or the draft
  (`tests/audit-findings.md` MINOR 9). **QC: TR-06.**
- **The Chinese and English drafts use the same inferential contract.** Both label the omnibus test
  with `k-1` degrees of freedom, report Clegg and Muggeo AAPC intervals, derive the confidence level
  from `--alpha`, and put the `--aapc-se` choice first. `tests/run_smoke_test.R` keeps the former
  failure as a mutation-style regression case; TR-15 now fires only if the rendered contract
  regresses. **QC: TR-15.**
- **The joinpoint floor is 6 cycles, not the 4 stated in Step 2 and in `--help`.**
  `kmax_feasible = floor((n_cycles - 4) / 2)` is 0 below 6 cycles, so a 4- or 5-cycle run reports
  "0 joinpoints" as a design constraint, not as a finding (`tests/audit-findings.md` MINOR 2;
  `references/troubleshooting.md` states the 6-cycle floor correctly). **QC: TR-16.**
- **Methods points at an age-standardization weights table the engine does not write.** The
  sentence "The age-standardization weights are given in the accompanying table" is emitted
  whenever standardization runs, but no such file is produced (acceptance F13). Either supply the
  weights as a supplementary table by hand or delete the sentence.
- **The joinpoint CSVs carry raw float precision.** `*_joinpoint_breakpoints.csv` writes years such
  as `2003.83776012779` against a 2-year cycle spacing, and APC/P at 15 significant figures -
  a breach of Hard rule 6 in the delivered CSV even though the prose rounds to 1 decimal
  (acceptance F14). Round before putting any of it in a table.
- **`_results.json` is not "every estimate".** The segment and breakpoint tables are absent from it
  entirely; read the CSVs for those (`tests/audit-findings.md` MINOR 3).
- **Figure ticks are bare calendar years, not cycle labels**, so a reader cannot map a point back to
  a named NHANES cycle without the table (`tests/audit-findings.md` MINOR 4; all four exemplar
  papers label ticks by cycle).
- **Two input-handling traps.** `read.csv(check.names = TRUE)` silently rewrites a column named
  `"obese rate"` to `obese.rate` and then reports it as missing, and `.rds` input takes a different
  code path (MINOR 7); the injected internal columns `.ms_cycle_idx`, `.ms_cycle_poly`,
  `.ms_cycle_factor`, `.ms_age_group` are hardcoded rather than uniquified and would overwrite
  same-named user columns (MINOR 8).
- **Chinese output is locale-independent.** The Chinese draft strings and section headings in
  `trend_report.R` and `run_trend.R` use ASCII Unicode escapes, then the writer emits UTF-8 bytes.
  `trend_plot.R` still has one non-ASCII quotation in a comment; it is not an executable/output
  string (`tests/audit-findings.md` MINOR 12 records the pre-fix state).
