---
name: sample-size
description: >
  Calculate the sample size or number of events needed for a study, dispatched by design: two
  independent means or proportions, paired means or McNemar-paired proportions, one-way ANOVA,
  correlation, chi-square (goodness-of-fit or association), two-group survival/log-rank (Schoenfeld
  events), non-inferiority or superiority (mean or proportion), diagnostic accuracy precision
  (sensitivity/specificity/AUC), or a prediction model's development/external-validation sample
  size (Riley et al. criteria), two-sample equivalence (two one-sided tests, TOST) for means or
  proportions, a cluster-randomised trial (design effect, ICC, fixed number of clusters),
  repeated measures with baseline adjustment (Frison-Pocock ANCOVA), or survival non-inferiority
  on the hazard ratio. Every original design is wired to a verified engine (pwr, gsDesign,
  TrialSize, presize, pmsampsize/pmvalsampsize) cross-validated against R base functions, an
  authoritative package, or the source package's own documented worked example - never a
  hand-rederived closed-form formula - except the three presize-backed diagnostic-accuracy designs
  (diagnostic_sens/spec/auc), which were verified only by inspecting the package's own printed
  output/internals, not an independent second source (see references/formulas.md). The six
  later designs use a verified package where one computes the quantity (TOSTER, gsDesign, pwr,
  TrialSize) and otherwise a documented closed form that every run cross-checks by an independent
  route and the smoke test reproduces against a published worked example. Use this
  whenever someone needs "how many participants do I need", "sample size calculation", "power
  analysis", "样本量计算", "效能分析", "检验效能", "样本量估算", a grant/protocol/IRB sample-size
  justification paragraph, an a priori power analysis before a trial or observational study, the
  number of events needed for a Cox/log-rank comparison, or a "Sample Size Calculation" subsection
  of a Methods section. Trigger words: sample size, power analysis, power calculation, statistical
  power, number of events, log-rank sample size, Schoenfeld formula, non-inferiority margin sample
  size, McNemar sample size, EPV, events per variable, minimum sample size for a prediction model,
  pmsampsize, diagnostic accuracy sample size, sensitivity/specificity precision, 检验效能, 效应量,
  非劣效样本量, 优效性检验, 配对样本量, 预测模型最小样本量, 诊断准确性样本量, equivalence, TOST,
  two one-sided tests, 等效性, 等效性检验样本量, cluster randomised, cluster-randomized trial,
  整群随机, 整群随机试验样本量, design effect, 设计效应, ICC, intracluster correlation, repeated
  measures sample size, 重复测量样本量, ANCOVA sample size, Frison Pocock, non-inferiority
  survival, hazard ratio non-inferiority margin, 非劣效 生存. Also reach for this
  before quoting a bare rule-of-thumb sample size (10 events per variable, "n=30 per group")
  without a design-specific justification, and before hand-computing a log-rank event count with a
  formula copied from a blog post or an LLM's on-the-fly derivation - the log-rank formula is
  exactly the one every audited third-party tool got wrong (see "The one thing to internalise"
  below). NOT for post-hoc/observed power on a completed study's own effect estimate (a discredited
  practice - Hoenig & Heisey 2001; this module structurally cannot do this, it only ever solves for
  N given a pre-specified alpha/power), NOT for a minimum detectable effect (MDE) at a fixed,
  already-decided N - the CLI has no --solve mode, it only ever solves for N (see "When this is the
  wrong tool" below), NOT for adaptive/group-sequential re-estimation of a trial already underway (a
  different, much more specialised problem), and NOT for choosing WHICH statistical test or design
  to use in the first place (that is a study-design question this module assumes has already been
  answered).
license: MIT
---

# One dispatcher, twenty-four designs, every number cross-checked

A sample-size question sounds like "plug numbers into a formula." What actually goes wrong in
practice is which formula: `research/phase2/audit3p-sample-size.md` audited eight third-party
sample-size skills/calculators and found that three independent codebases each hand-wrote the
two-group log-rank (Schoenfeld) event-count formula, and each independently dropped the same
allocation factor - a plain `(z+z)^2/(ln HR)^2` where the correct form is `4 x (z+z)^2/(ln HR)^2`.
All three landed within a few percent of each other (25-50% of the true answer) because they are
not three independent errors - they are the same training-data-level formula confusion recurring
three times. Two more candidates had zero executable code behind a fully-documented CLI. This
module's answer is structural, not just "be more careful": **every design here calls a verified
external engine - never a formula this module derived itself.** See `references/formulas.md` for
the full audit trail, including the exact wrong number (49 events) three independent tools
produced for the same case where the right answer is 196.

## The one thing to internalise

**If a verified package exists for a design, this module calls it. It never re-derives a closed
form** (the six later designs below are the documented, cross-checked exception where no package
computes the quantity: cluster inflation, the Frison-Pocock variance factor, the proportion
equivalence power). Concretely: `pwr` for the standard equality designs (cross-validated here against R base
`power.t.test()`/`power.prop.test()`), `gsDesign::nEvents()` for survival log-rank (an
FDA-submission-grade package, and the audit's own chosen referee for adjudicating the x4 bug),
`TrialSize` for non-inferiority/superiority and McNemar (the actual companion package to Chow,
Shao & Wang's *Sample Size Calculations in Clinical Research* textbook - every call this module
makes reproduces that package's own documented `example()` output exactly), `presize` for
diagnostic-accuracy precision (Wilson-score CI width), and `pmsampsize`/`pmvalsampsize` for
prediction-model development/validation (Riley et al.'s own reference implementation, the audit's
own highest-quality find). The only original code in this module is glue: effect-size derivation
from raw-scale inputs (Cohen's d/h/f/w, all textbook definitions), dropout inflation
(`n / (1 - dropout)`, ordinary arithmetic), and a binary search over an ALREADY-VALIDATED power
function for unequal allocation ratios (never a new formula for N itself). `tests/run_smoke_test.R`
reproduces the audit's own reference numbers (196 events for HR=0.67; 59 for the McNemar textbook
example; 1556/312 and 7644 for the two pmsampsize/pmvalsampsize calls the audit itself ran) as
regression assertions, not just "did it exit 0".

## Workflow

### Step 1 - Pick the design

`Rscript scripts/run_samplesize.R --help` lists all 24 `--design` values with their required
flags. If you are not sure which one matches your study, match on the comparison being made:

| Comparison | `--design` |
|---|---|
| Two independent group means | `mean_2sample` |
| Before/after or matched-pair means | `mean_paired` |
| One sample mean vs. a fixed reference value | `mean_1sample` |
| Two group means, testing non-inferiority or superiority against a margin | `mean_2sample_ni` |
| Two independent group proportions/rates | `prop_2sample` |
| One sample proportion vs. a fixed reference value | `prop_1sample` |
| Two group proportions, non-inferiority or superiority against a margin | `prop_2sample_ni` |
| Before/after or matched-pair binary outcome (McNemar) | `prop_paired_mcnemar` |
| 3+ independent group means | `anova` |
| A single Pearson correlation | `correlation` |
| Observed vs. an expected categorical distribution | `chisq_gof` |
| Association in an r x c contingency table | `chisq_assoc` |
| Two-group time-to-event comparison (log-rank / Cox HR) | `survival_logrank` |
| Sensitivity, specificity, or AUC precision of a diagnostic test | `diagnostic_sens` / `diagnostic_spec` / `diagnostic_auc` |
| Developing a new prediction model (binary/continuous/time-to-event outcome) | `prediction_model` |
| Externally validating an existing prediction model | `prediction_model_validation` |
| Two group means must be shown EQUIVALENT within a symmetric margin (TOST) | `mean_2sample_equiv` |
| Two group proportions must be shown EQUIVALENT within a symmetric margin (TOST) | `prop_2sample_equiv` |
| Cluster-randomised trial, continuous outcome (design effect, ICC, cluster size or fixed clusters) | `cluster_mean` |
| Cluster-randomised trial, binary outcome | `cluster_prop` |
| Mean of k repeated follow-ups, adjusted for baseline (group x time, ANCOVA, Frison-Pocock) | `repeated_measures` |
| Non-inferiority on the hazard ratio (time-to-event, margin on the HR scale) | `survival_ni` |

### Step 2 - Run it

```bash
Rscript scripts/run_samplesize.R --design mean_2sample \
  --mean1 0 --mean2 0.5 --sd 1 --alpha 0.05 --power 0.8 --dropout 0.1 \
  --outdir out/
```

**Via MCP (when the `medstat` server is connected):** call `medstat_run(module="sample-size", args={"design": "mean_2sample", "mean1": "0", "mean2": "0.5", "sd": "1", "alpha": "0.05", "power": "0.8", "dropout": "0.1", "outdir": "out/"})` with the same flags as keys (drop the leading `--`; `true` for bare switches). The returned manifest lists artifacts, triggered QC rules, `engine_warnings` and the effect table; use `medstat_read(path)` for any file. The Rscript command above remains valid without MCP.

```bash
Rscript scripts/run_samplesize.R --design survival_logrank \
  --hr 0.67 --alpha 0.05 --power 0.8 --event-prob 0.4 --outdir out/
```

```bash
Rscript scripts/run_samplesize.R --design prediction_model \
  --pm-args 'type=b;parameters=30;cstatistic=0.78;prevalence=0.20' --outdir out/
```

For manuscript-ready reader-facing wording, add optional clinical context with either `--labels 'outcome=...;group1=...;group2=...;assumption_source=...;target_difference_rationale=...'` or the explicit overrides `--outcome-label`, `--group1-label`, `--group2-label`, `--assumption-source`, and `--target-difference-rationale`. Labels appear in the Methods draft and the Markdown calculation table; missing labels use generic phrases such as "the outcome" and "group 1", never a raw data-variable name. The source and rationale fields document the clinical basis for the key assumption when supplied.

Flags that apply across most designs: `--alpha` (default 0.05), `--power` (default 0.8), `--sided two|one` (default two; ignored where the design is structurally one-sided, e.g. non-inferiority), `--ratio` (group-2:group-1 allocation, default 1), `--dropout` (computes a recruitment target from the analyzable N; the uninflated count is always `n1`/`n2`/`n_total` in `tables/*_sample_size.csv`, while the separate `n1_recruit`/`n2_recruit`/`n_total_recruit` columns hold the inflated recruitment targets), and `--scenarios` (writes a conservative/base/optimistic planning-sensitivity table under `qc/` by varying `--power` +-0.05; alpha/power designs only; it is not part of the manuscript table bundle). `--outdir`/`--prefix` control output location and filenames.

### Step 2b - The six later designs (equivalence, cluster, repeated measures, survival non-inferiority)

```bash
# TOST equivalence of two means, symmetric margin +-0.5 SD, true difference 0.1 SD, 90% power
Rscript scripts/run_samplesize.R --design mean_2sample_equiv --delta 0.5 --sd 1 --true-diff 0.1 \
  --power 0.9 --margin-rationale "half the smallest effect the reference trial could detect" --outdir out/
# cluster-randomised, two proportions, 20 clusters per arm available, ICC 0.005 (solve for cluster size)
Rscript scripts/run_samplesize.R --design cluster_prop --p1 0.5 --p2 0.4 --icc 0.005 --n-clusters 20 --outdir out/
# repeated measures: mean of 4 follow-ups adjusted for baseline, within-subject correlation 0.6
Rscript scripts/run_samplesize.R --design repeated_measures --diff 0.5 --sd 1 --rho 0.6 --n-post 4 --outdir out/
# survival non-inferiority: HR margin 1.3, true HR 1, one-sided 0.025
Rscript scripts/run_samplesize.R --design survival_ni --margin 1.3 --hr 1 --alpha 0.025 --event-prob 0.5 \
  --margin-rationale "preserves half the control-arm benefit from the historical trial" --outdir out/
```

MCP: `medstat_run(module="sample-size", args={"design": "survival_ni", "margin": "1.3", "alpha": "0.025", "event-prob": "0.5", "margin-rationale": "...", "outdir": "out/"})`.

| Design | Required flags | What `--alpha` means | Engine and cross-check |
|---|---|---|---|
| `mean_2sample_equiv` | `--delta` (symmetric margin; `--margin` is an alias), `--sd`, `--margin-rationale`; optional `--true-diff` (default 0), `--ratio` | the ONE-sided level of each of the two tests (0.05 = a 90% CI inside the margin) | `TOSTER::power_t_TOST` when installed, else an exact numerical TOST power; both are computed when TOSTER is present and must agree within 1 per group |
| `prop_2sample_equiv` | `--p1 --p2 --delta --margin-rationale`; optional `--ratio` | the ONE-sided level of each test | exact normal-approximation TOST power with the unpooled Wald variance of `prop_2sample_ni`; bracketed by `TrialSize` (one-sided lower bound, textbook equivalence upper bound) |
| `cluster_mean` / `cluster_prop` | the matching two-sample flags (`--mean1 --mean2 --sd` / `--p1 --p2`), `--icc`, and EXACTLY ONE of `--cluster-size M` (solve for clusters per arm, rounded UP) or `--n-clusters K` (clusters per arm available; solve for the smallest whole cluster size; `--ratio 1` only); optional `--cv-cluster` | as in the two-sample design (`--sided`) | the two-sample engine (`pwr`) times the design effect `1 + ((cv^2 + 1) m - 1) ICC`; fixed-cluster size `m = n_I (1 - ICC) / (k - n_I (cv^2 + 1) ICC)`, infeasible (refused) when `k <= n_I (cv^2 + 1) ICC` |
| `repeated_measures` | `--diff` (between-arm difference in the mean of the follow-ups), `--sd`, `--rho`; optional `--n-post` (default 1), `--n-baseline` (default 1; 0 = no baseline covariate) | two-sided level by default (`--sided one`) | Frison-Pocock variance factor `lambda = (1 + (k-1) rho)/k - t rho^2 / (1 + (t-1) rho)`; cross-checked against a generalised-least-squares computation (must agree to 1e-8) and a t-test |
| `survival_ni` | `--margin` (HR margin, e.g. 1.3), `--margin-rationale`; optional `--hr` (assumed true HR, default 1), `--event-prob`, `--ratio` | the ONE-sided level (0.025 conventional; SS-07 flags more) | `gsDesign::nEvents(hr, hr0 = margin)`; cross-checked against `(z_a + z_b)^2 (1 + r)^2 / (r (log HR - log margin)^2)`. HR = test / control, lower is better; `--hr` must lie below `--margin` |

Rules specific to these designs: (1) `--margin-rationale` is mandatory for the equivalence and survival NI designs - a run without it is refused with `MS_INVALID_PARAMETER` and writes no table; the sentence appears in the Methods draft and the table. (2) An assumed true difference on or beyond the margin is refused (it lies inside H0). (3) The equivalence designs spend the full `1 - power` on the margin nearest the assumed true difference (the other margin's miss probability is negligible) - this is the exact TOST power; the textbook Chow-Shao-Wang formula spends `beta/2` regardless and is conservative for a non-zero true difference (`prop_2sample_equiv` records it as `n1_textbook_formula`). (4) Cluster `--dropout` inflates individuals within clusters only; cluster-level attrition is not modelled. (5) `repeated_measures` assumes one common correlation among all measurements, complete data, and a constant effect over the follow-ups; unequal spacing, dropout and unstructured covariance need simulation.

### Step 3 - Read the guardrail notes, then the Methods draft

`qc/<prefix>_qc.md` runs SS-01 through SS-07 (the six later designs add SS-08 equivalence: non-zero assumed true difference; SS-09 cluster: fewer than 4 clusters per arm; SS-10 cluster: ICC of exactly 0; SS-11 repeated measures: assumed correlation above 0.8) - all advisory, none of them block output (there is
no fitted model or draft-withholding decision to make here, unlike `assoc-workflow`'s AW rules;
this is a much smaller, all-informational checklist). The two worth reading even when nothing
"triggers": SS-01 (no `--dropout` given - the reported N is analysable participants, not a
recruitment target) and SS-04 (`survival_logrank` without `--event-prob` - only `events` was
computed, not a total N; the rule also applies to `survival_ni`). `draft/<prefix>_methods.md` has a ready-to-paste Methods sentence with
every number filled in from the actual run (never retype a number by hand from the console output -
if an assumption changes, re-run).

## What gets produced

| File | Contents |
|---|---|
| `tables/<prefix>_sample_size.csv` | machine/audit output with calculated N, events, effect-size values, recruitment targets, and engine fields (the later designs append their own columns: margin, ICC, cluster counts, variance factor, ...) |
| `tables/<prefix>_sample_size.md` | publication-ready labelled assumption matrix: primary outcome, comparison, target difference, key assumptions, alpha, power, analyzable N, attrition, and planned enrollment; no engine or machine-schema fields |
| `tables/<prefix>_criteria_detail.{csv,md}` | pmsampsize/pmvalsampsize designs only: the full Riley-criteria breakdown (which of the 3-4 criteria is binding) |
| `qc/<prefix>_scenarios.{csv,md}` | conservative/base/optimistic planning sensitivity artifact (only with `--scenarios`, only for alpha/power designs; not a manuscript table) |
| `draft/<prefix>_methods.md` | a ready-to-paste Methods sentence, English only (see `references/reporting-templates.md` for the exact shape per design) |
| `qc/<prefix>_qc.{md,csv}` | SS-01..SS-07 (+ SS-08..SS-11 for the later designs), all advisory (SS-07: NI/superiority design, also `survival_ni`, with one-sided alpha > 0.025) |
| `provenance/<prefix>_command_used.txt`, `provenance/session_info.txt`, `provenance/<prefix>_table_provenance.txt` | the exact command line used, R session info, and calculation-engine/audit provenance kept out of reader-facing tables |
| `<prefix>_results.json` | machine-readable key numbers, for downstream text/QA |

## Hard rules

- Never hand-derive a closed-form sample-size formula for a new design. Find a verified R package
  first (CRAN, cross-validated against an independent source or the package's own documented
  example); wrap it. `references/formulas.md` records exactly what was cross-validated and how for
  every engine currently wired in.
- Never report a survival total N without disclosing the assumed event probability that produced
  it (`--event-prob`) - if it was not given, report events only, never a fabricated or silently
  defaulted total.
- Never let `--dropout` inflate `events` for a survival design - only the number of participants to
  enroll changes with attrition; the number of events a log-rank test needs does not.
- Never solve for "observed"/post-hoc power from a fixed N and an already-completed study's own
  effect estimate (Hoenig & Heisey 2001, "The Abuse of Power") - this module has no such mode by
  design, not just by convention; it only ever solves for N given a pre-specified alpha and power.
- Never present a non-inferiority/superiority design's significance test as two-sided - it is
  structurally one-sided (`Ho: difference <= margin`), regardless of what `--sided` was used
  elsewhere in the same session. The difference is SIGNED and group 1 is the test arm:
  `Ho: p1 - p2 <= margin` (`mu1 - mu2` for means), so a non-inferiority margin is negative and a
  superiority margin positive; an assumed true difference below the margin is refused. `--alpha` is
  the one-sided level for these designs (0.025 is conventional; SS-07 flags anything larger).
- Never run an equivalence or non-inferiority sample size without a stated margin rationale: the
  margin is the scientific heart of the design, so `--margin-rationale` is mandatory for
  `mean_2sample_equiv`, `prop_2sample_equiv` and `survival_ni`.
- Never size a cluster-randomised trial as if individuals were independent: `cluster_mean` /
  `cluster_prop` always multiply by the design effect, report clusters per arm rounded UP, and
  refuse a fixed number of clusters that no cluster size can rescue (`k <= n_I x ICC`).
- Never silently pick a Cohen's-convention effect size (small/medium/large) without disclosing it -
  SS-02 flags this whenever an engine's only input was a bare standardized-effect number (`anova`
  with `--f` and no `--means`/`--sd`; `chisq_assoc`, which always takes `--w` directly).

## When this is the wrong tool

- **The question is about the shape of a dose-response curve**, not how many participants to
  recruit - that is `rcs-analysis`.
- **You already have data and want the observed association's effect estimate/CI/P value** - that
  is `assoc-workflow` (or a plain regression); this module runs BEFORE data collection.
- **Post-hoc/"observed" power on a study that already ran** - a discredited practice this module
  will not compute (see "Hard rules" above); if you need to critique an underpowered completed
  study, report its CI width or minimum detectable effect (MDE) at the achieved N instead of a
  retrospective power number - see the MDE bullet immediately below for how to get that number.
- **A minimum detectable effect (MDE) for a fixed, already-decided N** - this module only ever
  solves for N given a pre-specified alpha and power; there is no `--solve mde` (or `--solve
  power`) mode. Every `pwr`-backed design here (`mean_2sample`, `mean_paired`, `mean_1sample`,
  `prop_2sample`, `prop_1sample`, `anova`, `correlation`, `chisq_gof`, `chisq_assoc`) is solvable
  for the effect size directly with the underlying package, e.g. `pwr::pwr.t.test(n = 64, power =
  0.8, sig.level = 0.05, type = "two.sample")` (leave `d` unset) returns the smallest detectable
  Cohen's d at that N - the same verified function this module calls, just with a different
  argument left blank. This is the honest way to answer "what could this N actually detect", and a
  future extension could wire it into the CLI as `--solve`; today it has to be run directly in R.
- **Adaptive or group-sequential re-estimation mid-trial** - a substantially different problem
  (interim boundaries, alpha-spending) that `gsDesign` itself can address at a much fuller level
  than this module's single `gsDesign::nEvents()` call; this module only covers fixed, single-look designs.
- **Kappa/ICC agreement sample size**, **accrual/follow-up-window-based survival design**, or
  **equivalence on a ratio scale (relative risk, geometric-mean ratio)** - see
  `references/formulas.md`'s "designs this module does NOT cover" section; these have a verified
  package available (mostly the same `TrialSize` package already wrapped here) but are not yet
  wired into the CLI. Stepped-wedge and crossover cluster designs, and unequal-cluster-size
  designs beyond the coefficient-of-variation inflation, are likewise not covered.

## Reference files

| Situation | File |
|---|---|
| Which engine backs a design, what it was cross-validated against, and the exact numbers | `references/formulas.md` |
| The exact Methods-sentence shape for each design, to adapt by hand for a specific journal | `references/reporting-templates.md` |
| The statistical rulings and published worked examples behind the six later designs | `references/formulas.md` (section "Designs added in WP-N4") |

## Known limitations

What this module is deliberately NOT for is stated in the routing description in the frontmatter
above and in "When this is the wrong tool": no `--solve mde`/`--solve power` mode (every design
only solves for N given a pre-specified alpha and power), no post-hoc/observed power, no
adaptive/group-sequential re-estimation, and no Kappa/ICC agreement sample
size, ratio-scale equivalence, or accrual/follow-up-window-based survival design wired into the CLI yet (a verified
package exists for most of these - see `references/formulas.md`'s "designs this module does NOT
cover" section). The three presize-backed diagnostic-accuracy designs
(`diagnostic_sens`/`diagnostic_spec`/`diagnostic_auc`) were verified only by inspecting the
package's own printed output/internals, not an independent second source, unlike every other
design here (also `references/formulas.md`). The suite acceptance record
(`acceptance/reports/sample-size-acceptance.md`) tracks the disposition of every audited item --
consult it before extending scope rather than assuming an absent feature is an oversight.
