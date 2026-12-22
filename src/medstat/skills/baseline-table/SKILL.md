---
name: baseline-table
description: >
  Generate a publication-ready Table 1 (baseline characteristics table) for an epidemiology,
  clinical cohort, RCT, or health-checkup paper - the descriptive table comparing groups (or
  describing one cohort) before any modeling happens. Use this whenever someone needs to compare
  baseline characteristics between groups, describe a cohort's demographics, build a "Table 1",
  基线特征表, 人口学特征表, compute standardized mean differences (SMD) for balance checking after
  propensity-score matching/weighting, or tabulate NHANES-style complex-survey data with proper
  weighted percentages and unweighted sample sizes. Also reach for it when someone is about to run
  chi-square/t-tests variable-by-variable by hand, when a draft reports group-comparison P values
  for a randomized trial's baseline table (CONSORT says not to), or when a reviewer asks for SMD
  instead of P values after matching/weighting. Routes each variable's descriptive statistic and
  test through skewness-based normality assessment and the standard chi-square/Fisher decision
  tree, wraps gtsummary + tableone (does not reinvent SMD/chi-square/Fisher), and produces the
  three-line table (markdown + optional docx), a per-variable test log, SMD table, missing-data
  table, and a drafted Methods paragraph with every number already filled in. Two opt-in routes
  extend it: a paired / pre-post table (--paired-by/--time-var or --paired-wide: paired t,
  Wilcoxon signed-rank with a Hodges-Lehmann difference, McNemar, Bowker) and a P for trend across
  ordered groups (--trend-test: Cochran-Armitage, Jonckheere-Terpstra, linear-by-linear). Trigger
  words (EN/CN): paired t test, signed-rank, McNemar, pre-post comparison, before-after, P for
  trend, Cochran-Armitage, Jonckheere, 配对t检验, 符号秩检验, McNemar, 前后对比, 自身前后, 趋势检验.
license: MIT
---

# Table 1, the way a paper actually needs it

A Table 1 looks simple and is the single most common place a manuscript gets flagged by a
statistical reviewer. The failure modes are all quiet: a skewed variable reported as mean(SD), a
2x2 table run through chi-square with an expected count of 2, a randomized trial's Table 1 padded
with P values CONSORT explicitly calls "superfluous and can mislead" (Item 15), an NHANES table
whose header N is the weighted population total instead of the sample size, three groups fed to a
package whose SMD function only supports two. None of these crash anything. They just make the
table wrong in a way a reviewer catches and a reader might not.

This skill exists to make the boring decisions - which descriptive statistic, which test, which
SMD formula, which header N - the same way every time, using the same routing rules a careful
statistician would apply by hand, then hands the numbers straight to `gtsummary`/`tableone` rather
than re-implementing them.

Method basis: `research/phase2/P0-baseline-table.md` (skewness-based normality routing evidence,
SMD formula/threshold provenance, the NHANES unweighted-n/weighted-% convention, the 845-library
`table-1-generator` postmortem this design deliberately avoids repeating), plus the shared
`var_typing.R` decision tree used identically by `assoc-workflow`.

## The one thing to internalise

**This module does not compute a single statistic itself.** `classify_variable()` (shared,
`var_typing.R`) decides what each variable IS and whether it is skewed; `recommend_test()` (same
file) decides which test that implies; this skill's own code does nothing but translate that
decision into the `type=`/`statistic=`/`test=` arguments `gtsummary::tbl_summary()`/
`tbl_svysummary()` need explicitly - because gtsummary's zero-configuration default silently
routes *every* continuous variable to Wilcoxon regardless of distribution (confirmed on this
machine, gtsummary 2.5.1: `add_p()` with no arguments never picks `t.test`). Skipping the explicit
routing step is the single most common way this kind of table quietly contradicts its own stated
Methods.

## Workflow

### Step 1 - Decide what needs deciding before running anything

- **Which variables are actually categorical codes wearing numeric clothing?** `sex` coded 0/1,
  `stage` coded 1-4 - these must go in `--factor-vars`. Type detection never guesses this from a
  low unique-value count (a genuinely continuous variable with few observed values in a small
  sample would be misclassified); it only ever infers `binary` from *exactly two* distinct values.
- **Is this an RCT?** If yes, pass `--rct`. It hides the P-value column, forces SMD on, and cites
  CONSORT in the footnote. Reporting P values for baseline balance in a randomized trial is not a
  style preference - CONSORT 2010 Item 15 and a cross-sectional audit of 765 oncology RCTs (25%
  still doing it) are both about exactly this.
- **Is this a complex survey design** (NHANES or similar)? If yes, `--weights` (plus the required
  `--svy-strata`/`--svy-psu`) switches the whole table to the weighted/design-based path -
  weighted means and percentages, design-based tests, and an unweighted N in the column header
  (NHANES house convention - see "Complex survey data" below for why this needs an explicit
  override).
- **Do binary variables need to collapse to one displayed level?** ("Male, n (%)" instead of
  showing both Male and Female rows - the common AMA/NEJM/Lancet convention.) `--dichotomize` turns
  this on; it is off by default because picking which level to hide on data this tool has not seen
  is a real correctness risk, not a cosmetic default. When it is on, the routing note in
  `<prefix>_test_log.csv` records exactly which level was shown for every dichotomized variable.

### Step 2 - Run the engine

```bash
Rscript scripts/run_table1.R --data cohort.csv --strata group_var \
  --vars age,sex,bmi,bili,stage --factor-vars sex,stage --smd \
  --journal jama --docx --outdir out/
```

**Via MCP (when the `medstat` server is connected):** call `medstat_run(module="baseline-table", args={"data": "cohort.csv", "strata": "group_var", "vars": "age,sex,bmi,bili,stage", "factor-vars": "sex,stage", "smd": true, "journal": "jama", "docx": true, "outdir": "out/"})` with the same flags as keys (drop the leading `--`; `true` for bare switches). The returned manifest lists artifacts, triggered QC rules, `engine_warnings` and the effect table; use `medstat_read(path)` for any file. The Rscript command above remains valid without MCP.

`Rscript scripts/run_table1.R --help` lists every option. The ones that matter most:

| Option | Use it when |
|---|---|
| `--vars a,b,c` | omit it to use every remaining column as an analysis variable |
| `--factor-vars a,b` | a numeric-coded column is actually categorical (never auto-detected) |
| `--exact-vars a,b` | force Fisher's exact test regardless of the expected-cell-count check |
| `--labels 'age=Age, years;bili=Total bilirubin, mg/dL'` | reader-facing row labels (and the `--strata` column's label in the title and Methods). Anything without an entry here is printed as the raw CSV column name - which is what QC rule BT-16 counts |
| `--labels-file PATH` | the same thing from a CSV with columns `variable,label`; mutually exclusive with `--labels` |
| `--level-labels 'sex:m=Male,f=Female;stage:1=I,2=II'` | reader-facing *level* text, per variable. Side effect worth knowing: it also retypes that column categorical/binary (it becomes a factor), so a column given level labels no longer needs `--factor-vars` |
| `--weight-label TEXT` | how the `--weights` column is named in the drafted Methods (default "the survey's sampling weights"); the raw column name (`WTMEC2YR`) is never substituted in |
| `--smd` / `--no-smd` | default: on automatically once `--strata` gives >=2 groups |
| `--p-adjust bonferroni\|BH` | add a multiplicity-adjusted P column alongside the raw one (off by default; never replaces the raw P) |
| `--rct` | hide the P column, force SMD, cite CONSORT (see Step 1) |
| `--dichotomize` | collapse binary variables to a single displayed level |
| `--weights --svy-strata --svy-psu` | NHANES and other complex survey data |
| `--cycle-var NAME` | pooling multiple NHANES cycles (see `survey_design.md`) |
| `--design-audit` | also write a full `audit_design()` report (lonely PSU, cycle combination, ...) |
| `--journal generic\|ama\|jama\|nejm\|lancet` | P-value format, CI separator, header labels |
| `--overall` | add an Overall column alongside the per-group columns |
| `--docx` | also write the gt-based three-line `.docx`; markdown is always written |
| `--trend-test` | add a `P for trend` column after the ordinary P for ordered groups (needs `--strata` with >= 3 levels and `--strata-order`); see "Ordered-group trend" below |
| `--strata-order a,b,c` | the declared order of the `--strata` levels as displayed (after `--level-labels`); positions are the trend scores 1..k. Mandatory with `--trend-test`, refused without it; it also orders the table columns. A level containing a comma cannot be listed |
| `--paired-by ID --time-var T [--time-levels pre,post]` | paired / pre-post route, long format: one row per participant per time point; `--time-levels` names the two points (first = pre; default: the two observed values) |
| `--paired-wide 'a_pre=a_post;b_pre=b_post'` | paired / pre-post route, wide format: one `pre=post` column pair per variable (a single pair may be written `pre_col,post_col`); mutually exclusive with `--paired-by`; the row label key (`--labels`) is the pre column name |
| `--time-labels Pre,Post` | column headers of the paired table (default: the `--time-levels` values; `Pre`/`Post` for the wide format) |
| `--force` | paired route only: run despite the blocking rule BT-24 (fewer than 10 complete pairs); the QC report records the override. No effect elsewhere |

Read `out/<prefix>_table1.md` first, then `out/<prefix>_methods_snippet.md` for the Methods
paragraph with every number already substituted. Do not retype a number from the console into
prose - if anything about the data or options changes, re-run.

### Step 3 - Read `<prefix>_test_log.csv` before trusting the P column

Every row records, per variable: the type `classify_variable()` assigned, the descriptive
statistic that implies, which test `recommend_test()` recommended, the actual gtsummary test alias
used, the R call signature, and the expected minimum cell count that drove the chi-square/Fisher
choice. This is the audit trail a reviewer's "how did you decide mean(SD) vs median(IQR) here"
question gets answered from, and it is also exactly what feeds the drafted Methods paragraph - so
if a number in the table looks off, this file is where to look, not the table itself.

### Step 4 - Read `<prefix>_qc.md` before the table leaves the machine

Every run writes a QC guardrail report, `BT-01` through `BT-23`, and the console prints the
triggered ids. **On the independent-groups route nothing here withholds output** - there is no
`--force` flag and no draft to withhold; the table is always written, and the report is what tells
you which of the documented Table 1 failure modes this particular run is exposed to. Two opt-in
routes add rules of their own: `BT-24`/`BT-25` on the paired route (BT-24 BLOCKS unless `--force`,
see "Paired / pre-post route") and `BT-26` on a `--trend-test` run (advisory, see "Ordered-group
trend").

The four kinds of rule in the family:

- **Invariant guards over the engine's own hard rules** (`BT-01` CONSORT P suppression, `BT-02`
  statistic/test coupling, `BT-03` chi-square below expected count 5, `BT-10` a weighted
  population total in a survey table body, `BT-13` the SMD footnote's threshold and provenance,
  `BT-23` `P = 0.000`). These should never fire; if one does, the table on disk contradicts a
  rule this module is built on, and the fix is in the engine, not in the manuscript.
- **Caller-side decisions the engine is forbidden to make on its own** - `BT-05` (a 1-4 numeric
  code being summarised as continuous, because guessing types from a low unique-value count is a
  NEVER), `BT-12` (an NHANES-shaped weight column present but `--weights` omitted), `BT-15`
  (which level `--dichotomize` chose), `BT-16` (rows still labelled with the raw CSV column name),
  `BT-09` (3+ groups with no multiplicity adjustment).
- **Disclosures a reviewer will ask for** - `BT-04` (no design-based exact test exists, so a
  sparse survey table keeps the Rao-Scott F), `BT-06` (skewness routed a variable normal while
  Shapiro-Wilk disagrees - expected behaviour, but have the numbers ready), `BT-08` (P < 0.001
  next to a negligible SMD at large n), `BT-11` (rows excluded for a missing strata value),
  `BT-07` (an ordered/trend test had no gtsummary alias and fell back to chi-square, losing the
  ordering), `BT-14` (a multi-level categorical row's SMD is a different statistic from a
  continuous row's, read against the same 0.1 threshold), `BT-17` (everything here assumes
  independent groups), `BT-18` (per-variable denominators differ once anything is missing).
- **Known open defects this module cannot fix in place** - `BT-19` (an all-missing column renders
  `0 (NA%)` and invented `FALSE`/`TRUE` levels), `BT-20` (a strata level literally named
  `Overall` collides with `--overall` and overwrites the real Overall column), `BT-21` (under a
  survey design the Overall header omits the "unweighted" qualifier the group headers carry),
  `BT-22` (`--rct` silently overriding an explicit `--no-smd`). A QC row is the only runtime
  warning these get.

Every rule's provenance - which hard rule, which documented reviewer error, which still-open
audit finding - is one row per rule in `references/qc-rules.md`. If a rule looks wrong, that
file, not this one, is where the argument is.

## What gets produced

| File | Contents |
|---|---|
| `*_table1.md` | the three-line table, markdown pipe-table form (always written) |
| `*_table1.docx` | the same table, gt-based three-line `.docx` (`--docx`) |
| `*_table1_data.csv` | tidy long-form export (one row per variable/level; see `references/baseline-table-schema.md`) |
| `*_test_log.csv` | per-variable routing decision + the actual test/R call used (Step 3) |
| `*_smd.csv` | full `tableone::ExtractSmd()` output - pairwise-average + all pairwise values at 3+ groups |
| `*_missing.csv` | per-variable missing n/%, plus weighted % under a survey design |
| `*_methods_snippet.md` | drafted Methods paragraph (EN, +CN with `--lang cn\|both`) |
| `*_footnote.md` | the table's footnote text on its own (for pasting into a manuscript table) |
| `*_qc.md` | the BT-01..BT-23 guardrail report (Step 4; always written) |
| `*_qc.csv` | the same rules as `id,severity,triggered,blocking,message`, for a pipeline that gates on them |
| `*_design_audit.md` / `.json` | full `audit_design()` report (`--design-audit`, survey runs only) |
| `session_info.txt` | R/package versions, for the reproducibility record |

## Paired / pre-post route (`--paired-by` / `--paired-wide`)

A pre/post table has no comparison groups - every participant is both "groups" - so this route
builds its own one-row-per-variable table instead of running the independent-groups machinery:

```bash
Rscript scripts/run_table1.R --data visits.csv --paired-by id --time-var visit --time-levels pre,post \
  --vars sbp,crp,smoker,grade --factor-vars grade --labels 'sbp=Systolic BP, mmHg;crp=CRP, mg/L' --outdir out/
Rscript scripts/run_table1.R --data wide.csv --paired-wide 'sbp_pre=sbp_post;hr_pre=hr_post' --outdir out/
```

MCP: `medstat_run(module="baseline-table", args={"data": "visits.csv", "paired-by": "id", "time-var": "visit", "time-levels": "pre,post", "outdir": "out/"})`.

The table is `Characteristic | n pairs | Pre | Post | Difference (95% CI) | P | Test`. The summary
statistic and the test are decided together, so they cannot disagree:

| Variable | Summary | Test | Difference (post minus pre) |
|---|---|---|---|
| continuous, paired differences with `|skewness| <= 1` and >= 20 pairs | mean (SD) | paired t test | mean difference, t interval |
| continuous, skewed differences (or < 20 pairs) | median (Q1, Q3) | Wilcoxon signed-rank (normal approximation, continuity correction) | Hodges-Lehmann median difference and its interval |
| binary (two observed levels) | n (%) of the level named in the row | McNemar's chi-square (continuity-corrected); exact binomial when either discordant count is < 10 | percentage-point difference of the proportion, Wald interval from the discordant pairs |
| categorical, > 2 levels | n (%) per level | Bowker's test of symmetry | none defined |

Only complete pairs enter a variable's row (the `n pairs` column; the Pre and Post summaries are
computed on those pairs too). Not available here, by design: `--strata`, `--smd`, `--rct`,
`--overall`, `--dichotomize`, `--p-adjust`, `--exact-vars` (refused with `MS_INVALID_PARAMETER`) and any
survey design (`MS_NOT_IMPLEMENTED` - the run never silently falls back to unweighted). The
Methods draft is English only on this route. The test log (`<prefix>_test_log.csv`) carries every
estimate, interval, statistic and P to full precision, the number of ids and of complete pairs
per variable, and the R call of the test actually used.

Paired QC rules (their own family; BT-01..BT-23 are independent-group rules and do not apply):

- `BT-24` (blocking): fewer than 10 complete pairs for a variable. The run writes `<prefix>_qc.md/.csv`
  and stops with `MS_QC_BLOCKED`; `--force` runs anyway and the QC report records the override.
- `BT-25` (warning): more than 10% of the participants lack a complete pair for a variable
  (a missing value on either side, or a participant without one of the two time points).

## Ordered-group trend (`--trend-test`)

When `--strata` has three or more ORDERED levels (exposure quartiles, dose groups, severity grades),
`--trend-test --strata-order a,b,c` adds a `P for trend` column after the ordinary P (never
replacing it). The declared order gives the scores 1..k and also orders the table columns.

| Variable | Trend test | Notes |
|---|---|---|
| binary | Cochran-Armitage (`stats::prop.trend.test`, scores 1..k) | the same chi-square whichever level is "the event" |
| continuous | Jonckheere-Terpstra (normal approximation, Hollander-Wolfe tie correction) | rank-based whatever the summary statistic |
| categorical, > 2 levels | linear-by-linear association, `M2 = (N - 1) r^2` on 1 df | the category scores are the POSITIONS of the levels in the displayed order; meaningful only for an ordinal scale (rule BT-26 says so for nominal variables) |
| any, under a survey design | design-based Wald test of the group score in `svyglm` (binary: quasibinomial; continuous: gaussian; categorical: gaussian on the level-position score) | stated in the footnote |

Every statistic is computed in base R, so the P is the same on any platform; when DescTools,
clinfun or coin happen to be installed they re-compute it as an independent cross-check
(`trend_xcheck` / `trend_xcheck_ok` in the test log). A table with several variables carries no
multiplicity adjustment on the trend column. `BT-26` (advisory) fires when a nominal categorical
variable got a positional-score test, when a trend P could not be computed (marked `NC`), when a
reference package disagrees, and when a variable is significant on the ordinary P but not on the
trend P - that pattern is non-monotone and must not be described as a trend or dose-response.

## Complex survey data (NHANES and similar)

Passing `--weights`/`--svy-strata`/`--svy-psu` builds the design through `survey_design.R`'s
`build_design()` (never a raw `svydesign()` call in this skill's own code) and switches every cell
in the table to the weighted estimate. Three things follow automatically, because leaving any one
of them to the caller is exactly how this class of table goes wrong:

- **The column header shows the *unweighted* analytic sample size**, not `tbl_svysummary()`'s
  default (the weighted population total - a NHANES race-by-sex table's default header reads
  something like "N = 399,468" for a stratum with 158 actual respondents). This is the NHANES house
  convention (unweighted n, weighted %) and it is applied unconditionally under `--weights`, not
  left as an opt-in.
- **Tests are design-based**: `svy.t.test`/`svy.wilcox.test`/`svy.kruskal.test`/`svy.chisq.test`
  (Rao-Scott second-order F, the `survey` package default and the one this suite standardises on -
  the same underlying 2x4 table gave P values from 0.009 to 0.045 across six `statistic=` choices in
  the source report's benchmark, so this is not a detail to leave to whichever default a caller's R
  session happens to have). For a 3+-group continuous comparison there is no design-based
  ANOVA-equivalent alias in gtsummary's survey test roster; this skill wires in
  `survey::regTermTest(svyglm(...), method="Wald")` as a custom test function for that one cell,
  following gtsummary's own documented custom-function mechanism rather than skipping the test.
- **SMD is still computed via `tableone::svyCreateTableOne()`**, the same backend as the unweighted
  path, so a 2-group and a 3+-group survey table do not silently switch SMD engines partway through
  a project.

There is no design-based Fisher's exact equivalent (survey inference is asymptotic by
construction); sparse categorical variables under a survey design still use the Rao-Scott F test,
with the unweighted expected-cell-count noted in the test log so the caveat is not lost, only
inapplicable.

## When this is the wrong tool

- **The table's job is an effect estimate with a CI** (an adjusted odds ratio, a hazard ratio, a
  dose-response curve) rather than a group-comparison descriptive table - that is `assoc-workflow`
  or `rcs-analysis`'s job; this skill produces `EFFECT_TABLE_SCHEMA`-shaped output for neither (see
  `skills/_shared/docs/effect_table_schema.md`'s note on why the two table shapes do not merge).
- **Repeated-measures comparisons beyond two time points, or paired data under a complex survey
  design** (RM-ANOVA, Friedman, Cochran's Q, mixed models) - the paired route here is exactly two
  time points (paired t, signed-rank, McNemar, Bowker) and refuses a survey design with
  `MS_NOT_IMPLEMENTED`; use `longitudinal-change` for more time points.
- **A trend across TIME rather than across ordered baseline groups** - `--trend-test` tests a
  baseline characteristic across ordered groups of `--strata`; temporal trends are
  `trend-analysis`. An ordinal row variable in an ordinary (unordered) comparison still falls back
  to chi-square/Fisher, as `BT-07` records.
- **Propensity-score-matched pair identifiers need to be respected** (a matched-pairs SMD/balance
  table) - this module's SMD path assumes independent groups; a matched design needs its SMD
  computed on the matched set with matching-aware variance, which is a different (though related)
  computation this module does not attempt.

## Hard rules

These exist because each corresponds to a documented, repeated defect (see
`research/phase2/P0-baseline-table.md` section 6, "Table 1 common errors and reviewer criticism").

- Never report P values for baseline balance in a randomized trial (`--rct` suppresses them; do
  not override this by hand-editing the output to add them back).
- Never let a variable's summary statistic and its test disagree (median[IQR] must pair with a
  rank-based test, mean(SD) with a parametric one) - this is why type/statistic/test are always
  passed to gtsummary together, from the same `classify_variable()`/`recommend_test()` call, never
  three independent decisions.
- Never use `unique_count <= 5` (or any similar heuristic) to guess that a numeric column is
  categorical - `--factor-vars` is how the caller declares that, always.
- Never rely on Shapiro-Wilk/Kolmogorov-Smirnov significance to route normality at the sample
  sizes a Table 1 usually has (n > ~300 makes these tests reject visibly-normal data as a
  mechanical consequence of statistical power, not a real finding) - skewness (`|skewness| > 1`) is
  the routing criterion; Shapiro/Q-Q correlation are reported for reference only.
- Never compute SMD for 3+ groups with a tool that only supports 2 (gtsummary's own
  `add_difference(~"smd")` errors above 2 groups) - `tableone` is used uniformly for SMD regardless
  of group count.
- Never build a `svydesign()` on pre-filtered data - `build_design()` always receives the full
  data; every subgroup/complete-case domain goes through `safe_domain()`'s `subset()`, which is the
  only construction that keeps small-stratum variance estimation from crashing outright.
- Never show a survey table's default (weighted-population-total) header N without overriding it
  to the unweighted analytic sample size.
- Never write `P = 0.000`; the shared renderer emits `< 0.001`/`<.001` (style-dependent).

Seven of the eight now have a machine check that runs on every table and reports into
`<prefix>_qc.md`: rule 1 -> `BT-01`, rule 2 -> `BT-02`, rule 3 -> `BT-05` (which flags the
undeclared numeric code rather than guessing at it), rule 4 -> `BT-06`, rule 6 -> `BT-11`, rule 7
-> `BT-10` (the table-body half of the same unweighted-n convention), rule 8 -> `BT-23`. Rule 5
has no check of its own - `tableone` is the only SMD backend this module can call - but `BT-13`
and `BT-14` police what the resulting SMD column is allowed to claim about itself. A triggered
guard means the file on disk contradicts the rule, not that the rule moved.

## Reference files

| Situation | File |
|---|---|
| Exact wording for Methods/footnote across general-cohort, survey, RCT, and PSM-balance scenarios | `references/reporting-templates.md` |
| The BASELINE_TABLE_SCHEMA tidy export, and why it is a different shape from EFFECT_TABLE_SCHEMA | `references/baseline-table-schema.md` |
| SMD formulas, the R-package comparison matrix, and every gtsummary/tableone quirk this build hit and worked around | `references/method-notes.md` |
| A QC rule triggered and you want to know where the rule comes from, or why nothing blocks | `references/qc-rules.md` |
| Something broke, or a number in the table looks wrong | `references/troubleshooting.md` |

## Known limitations

What this module is deliberately NOT for is stated in the routing description in the frontmatter above (the scope-boundary sentences). Known gaps, deferred items, and the disposition of every audited defect are tracked in this module's adversarial audit records (`tests/audit-findings.md` + item-by-item `tests/audit-resolution.md`) and the suite acceptance record (`acceptance/reports/baseline-table-acceptance.md`) -- consult those before extending scope rather than assuming an absent feature is an oversight.

The audited defects those records leave OPEN (`m2` the `Overall` column-name collision, `m3` the
survey Overall header's missing "unweighted" qualifier, `m4` an all-missing column's `0 (NA%)`
cells, `m5` `--rct` silently overriding `--no-smd`, `m8` the two different SMD statistics under
one threshold) are not silent any more even though they are still unfixed: each one now has a
runtime warning in `<prefix>_qc.md` (`BT-20`, `BT-21`, `BT-19`, `BT-22`, `BT-14` respectively).
`m6` -- naming the `--strata` column inside `--vars` raising a raw gtsummary error instead of a
typed `MS_*` one -- is the one open defect with no QC row, because the run dies before a report
could be written.

