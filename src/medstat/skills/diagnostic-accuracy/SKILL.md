---
name: diagnostic-accuracy
description: >
  Analyse a single diagnostic-accuracy study: one index test (a continuous score or a binary
  result) evaluated against one binary reference standard, in per-subject data (one row per
  participant). Produces sensitivity/specificity/PPV/NPV/accuracy with exact (Clopper-Pearson)
  confidence intervals, likelihood ratios and diagnostic odds ratio with log-normal CIs, ROC/AUC
  with DeLong confidence intervals and paired DeLong comparison between two index tests, a
  multi-cutoff table, a predictive-value-by-prevalence projection table, and - when a
  data-driven (Youden / closest-to-(0,1)) cut-off is used instead of a pre-specified one - the
  mandatory bootstrap interval for the cut-off itself plus leave-one-out (or bootstrap) internal
  validation, so the optimism of that cut-off is measured rather than asserted. Ships a STARD
  2015 checklist (BMJ Table 1, transcribed verbatim), a participant-flow diagram and accounting table, and
  Methods/Results/figure-legend drafts with the numbers filled in from one fitted object. Use
  this whenever the question is "how good is this test at detecting this condition" - sensitivity,
  specificity, PPV, NPV, ROC curve, AUC, Youden index, cut-off/cutpoint selection, likelihood
  ratio, diagnostic odds ratio, STARD 2015, diagnostic test accuracy, 诊断准确性, 灵敏度, 特异度,
  阳性预测值, 阴性预测值, ROC曲线, 曲线下面积, 约登指数, 最佳截断值, 似然比, 诊断比值比, 诊断试验评价.
  NOT for multi-reader/multi-modality (MRMC) designs, diagnostic test accuracy meta-analysis
  (studies-as-rows, TP/FP/FN/TN per study), model calibration/Brier score/decision curve analysis
  (see cpm-pipeline), QUADAS-2 risk-of-bias assessment, or per-lesion/per-image clustered data.
license: MIT
---

# Diagnostic accuracy, done the way STARD 2015 expects

A diagnostic-accuracy study answers one question - how well does this index test find this
target condition - and the honest version of that answer has more moving parts than a single
"sensitivity 91%, specificity 85%" headline. Precision must accompany every estimate (STARD 24).
A cut-off chosen by looking at the same data it is then evaluated on is optimistically biased,
and that bias has to be measured, not waved away with a caveat sentence. Two packages
(`pROC`/`epiR`) disagree about what "Youden index" even means on the same numbers. This skill
exists because getting all of that right by hand, every time, is where diagnostic-accuracy papers
actually go wrong.

Method basis: STARD 2015 (Bossuyt et al., BMJ 2015;351:h5527, PMID 26511519) for the reporting
structure; `pROC` (Robin et al., BMC Bioinformatics 2011;12:77, PMID 21414208) for ROC/AUC/DeLong;
Youden (Cancer 1950;3:32, PMID 15405679) for the index this module always computes as
sensitivity + specificity - 1 itself, never read off a package's own "youden" return value; and
the data-driven cut-off bias literature (Royston/Altman/Sauerbrei 2006, PMID 16217841; Leeflang
et al. 2008, PMID 18258670; Perkins & Schisterman 2006, PMID 16410346) for why a Youden cut-off
is never reported alone. Full citation list, with each PMID's exact role, in
`references/citations.md`.

## The one thing to internalise

**A pre-specified cut-off and a data-driven cut-off are two different analyses that must never be
presented as if they were the same kind of number.** STARD 2015 item 12a requires "distinguishing
pre-specified from exploratory" for exactly this reason. When the cut-off is *chosen* on the same
data its accuracy is then reported on (maximising the Youden index, say), the sensitivity and
specificity at that cut-off are optimistically biased - this module's own worked example (aSAH,
threshold selected by Youden) shows the cut-off's own bootstrap interval spanning 0.115 to 0.485
around a point estimate of 0.205, a width 1.8 times the point estimate. Reporting a
Clopper-Pearson interval on Se/Sp at a data-driven cut-off, with no acknowledgment that the
cut-off itself was selected from the same data, is the single most common way a diagnostic-
accuracy paper overstates its own test.

This is why `--cutpoint youden`/`closest.topleft` always triggers three things together
(never fewer): a bootstrap confidence interval for the cut-off itself (not just for Se/Sp at a
fixed cut-off), leave-one-out (or bootstrap) internal validation, and a fixed caveat sentence
citing the bias literature. Miss any one of the three and the module refuses to write
`draft/` (DA-12, high severity) unless `--allow-optimistic-cutpoint` is passed explicitly - and
that override is recorded in `provenance/`, not silently taken.

## Workflow

### Step 1 - Decide the cut-off strategy before running anything

- **A pre-specified cut-off exists** (a manufacturer's threshold, a prior publication, a clinical
  guideline): use `--cutpoint VALUE --cutpoint-source prespecified|published|guideline`. This is
  the module's primary-analysis path and needs nothing extra.
- **No cut-off exists yet and one must be derived from this dataset**: use
  `--cutpoint youden` or `--cutpoint closest.topleft`. Expect (and keep) the extra optimism-
  accounting output this triggers - it is not optional decoration, it is the finding.
- **Both a Youden and a closest-to-(0,1) cut-off are worth comparing**: the module always computes
  both criteria regardless of which one is requested and flags it (DA-10, medium severity) when
  they disagree, per Perkins & Schisterman 2006 (PMID 16410346).

### Step 2 - Run the engine

One command produces the contingency table, the accuracy table, the multi-cutoff table, the
predictive-value projection, the AUC (and comparison), figures, the STARD checklist, the QC
report, and Methods/Results/legend drafts:

```bash
Rscript scripts/run_diagacc.R \
  --data cohort.csv --score s100b --score-label "S100B (ug/L)" \
  --reference outcome --positive-class Poor --direction higher-is-positive \
  --cutpoint 0.205 --cutpoint-source prespecified \
  --cutpoints 0.10,0.15,0.20,0.25,0.30,0.40,0.50 \
  --compare-score ndka --compare-score-label "NDKA (umol/L)" \
  --labels labels.csv --seed 20260814 --outdir out/
```

**Via MCP (when the `medstat` server is connected):** call `medstat_run(module="diagnostic-accuracy", args={"data": "cohort.csv", "score": "s100b", "score-label": "S100B (ug/L)", "reference": "outcome", "positive-class": "Poor", "direction": "higher-is-positive", "cutpoint": "0.205", "cutpoint-source": "prespecified", "cutpoints": "0.10,0.15,0.20,0.25,0.30,0.40,0.50", "compare-score": "ndka", "compare-score-label": "NDKA (umol/L)", "labels": "labels.csv", "seed": "20260814", "outdir": "out/"})` with the same flags as keys (drop the leading `--`; `true` for bare switches). The returned manifest lists artifacts, triggered QC rules, `engine_warnings` and the effect table; use `medstat_read(path)` for any file. The Rscript command above remains valid without MCP.

`Rscript scripts/run_diagacc.R --help` lists every option. The ones that matter most:

| Option | Use it when |
|---|---|
| `--positive-class` / `--direction` | always required, no default (see "silent direction flip" below) |
| `--cutpoint VALUE --cutpoint-source ...` | a pre-specified/published/guideline cut-off |
| `--cutpoint youden\|closest.topleft` | deriving a cut-off from this dataset (see Step 1) |
| `--cutpoints a,b,c` | the classic "Se/Sp at several named thresholds" table; independent of `--cutpoint` |
| `--compare-score NAME` (repeatable) | a second (or third...) index test measured in the same participants |
| `--pauc lo,hi --pauc-focus specificity\|sensitivity` | partial AUC over a clinically relevant region |
| `--internal-validation loo\|bootstrap\|none` | for a data-driven cut-off; `none` needs `--allow-optimistic-cutpoint` |
| `--labels PATH` | required to generate `draft/`; see "labels.csv" below |
| `--subgroup NAME` (repeatable) | per-level Se/Sp table (STARD 17 variability analysis) |
| `--indeterminate-value TEXT --indeterminate exclude\|positive\|negative` | STARD 15 handling |
| `--seed N` | required whenever any bootstrap path runs (cut-off CI, LOO/bootstrap validation, partial AUC) |

Read `out/draft/results.md` and `out/draft/methods.md` first - the numbers there come from
`out/results.json`, the single fitted-results object every table, figure and sentence traces
back to. Do not retype a number by hand; re-run instead.

### Step 3 - `labels.csv`: required for `draft/`, not optional politeness

Raw column names (`s100b`, `outcome`, `Poor`) are exactly the kind of unexplained abbreviation a
reviewer flags. `--labels labels.csv` maps every raw key (score column, reference column, and
both reference-standard levels) to a human-readable phrase:

```csv
key,label
s100b,"S100B (ug/L)"
ndka,"NDKA (umol/L)"
outcome,"6-month neurological outcome"
Poor,"poor outcome (GOS 1-3)"
Good,"good outcome (GOS 4-5)"
```

Without a complete mapping, `draft/` is not generated at all (DA-05, high severity) - figures and
tables still render (with the raw names as a visible fallback), but no Methods/Results/legend
text is written, because a leaked column name in reader-facing prose is judged FAIL-level, not a
style nit. `--score-label`/`--compare-score-label` are inline shorthands for one row each of
`labels.csv` when a full mapping file is overkill.

### Step 4 - Read the QC report before trusting the draft

`out/qc/warnings.md` groups every fired `DA-01`..`DA-23` rule by severity. High-severity rows
block `draft/` generation unless explicitly overridden (only `DA-12`, via
`--allow-optimistic-cutpoint`, has an override path - and the row still appears in the report and
in `provenance/` even when overridden, so the record of what happened is never erased). The two
rules worth understanding up front:

- **DA-06** (declared direction disagrees with the data-driven direction): `--direction` has no
  default on purpose. `pROC`'s own `direction="auto"` silently mirrors any AUC below 0.5 up above
  0.5, which quietly erases the finding that a marker points the wrong way. This module fits
  `direction="auto"` only as a side check, never as a reported number, and flags a disagreement.
- **DA-09** (Youden J outside [0,1]): a canary for a real, reproducible `pROC` trap -
  `coords(..., ret="youden")` returns sensitivity+specificity (a 1-2 scale value), not the Youden
  index J = sensitivity+specificity-1. This module never reads that return value for J; it always
  computes J itself. If this ever fires, something upstream changed.

## Common failure modes this module exists to prevent

- **"AUC 0.73 (95% CI 0.02-0.05)"** - a real, reproducible `pROC` trap: after fitting a partial-AUC
  `roc` object, `auc(r)` silently returns the *full* AUC while `ci.auc(r)` (with default
  `reuse.auc=TRUE`) returns the *partial* AUC's interval - two different quantities glued into one
  sentence, with no error or warning. This module builds full-AUC and partial-AUC analyses as two
  structurally separate `roc` objects and never lets one borrow the other's point estimate or CI.
- **A Youden cut-off's Clopper-Pearson interval, presented as if it were the whole story** - it
  answers "how uncertain is Se/Sp at *this* cut-off", not "how uncertain is the cut-off itself".
  See "the one thing to internalise" above.
- **Forgetting `paired=TRUE`** on a two-test AUC comparison - `pROC` only warns, then computes an
  unpaired test anyway. In this module's own worked example (two negatively correlated markers),
  the unpaired P value came out *smaller* (0.120 vs the correct paired 0.164) - the intuitive
  "unpaired is just less powerful" assumption does not hold under negative covariance. This module
  always passes `paired=TRUE` explicitly and asserts the two tests' complete-case sample sets are
  identical first (refusing outright, `MS_INVALID_PAIRED_SET`, rather than silently comparing
  different subsets).
- **"Sensitivity/specificity are fixed properties of the test, so they transfer to any
  population"** - STARD 2015 explicitly rejects this, and it is empirically false (specificity
  measurably drops as prevalence rises, PMID 23798453). This module only ever projects PPV/NPV
  across a prevalence grid; it never projects Se/Sp.

## What gets produced

| File | Contents |
|---|---|
| `results.json` | every number, machine-readable; the single source everything else traces to |
| `tables/contingency_2x2.{csv,md}` | STARD 23 cross-tabulation at the primary cut-off |
| `tables/accuracy_primary.{csv,md}` | Se/Sp/PPV/NPV/accuracy/LR+/LR-/DOR/J with CIs (STARD 24) |
| `tables/lr_continuity_corrected.{csv,md}` | conditional: 0.5-corrected LR+/LR-/DOR sensitivity analysis, whenever a 2x2 cell is zero (DA-08/DA-11) |
| `tables/cutpoint_table.{csv,md}` | multi-cutoff table (`--cutpoints`), primary row flagged |
| `tables/pv_by_prevalence.{csv,md}` | PPV/NPV projected across a prevalence grid |
| `tables/auc_summary.{csv,md}` / `auc_comparison.{csv,md}` | AUC(s) with DeLong CI; paired comparison |
| `tables/cutpoint_optimism.{csv,md}` | apparent vs internally-validated Se/Sp/J, cut-off bootstrap CI |
| `tables/participant_flow.{csv,md}` | STARD 19 flow accounting, with its 4 balance identities checked |
| `tables/indeterminate_sensitivity.{csv,md}`, `subgroup_accuracy.{csv,md}` | conditional |
| `figures/roc_curve.{png,pdf}` | ROC + sensitivity CI band + chance diagonal + cut-off marker |
| `figures/roc_comparison.{png,pdf}`, `pauc_region.{png,pdf}` | conditional |
| `figures/score_distribution.{png,pdf}` | index-test distribution by reference-standard group |
| `figures/participant_flow.{png,pdf}` | STARD 19 participant-flow diagram, sourced from the same accounting object as the flow table |
| `draft/methods.md`, `results.md`, `figure_legends.md` | numbers filled in from `results.json` |
| `draft/stard_checklist.md` | all 30 STARD 2015 items (34 rows, counting the four a/b sub-items); 8 auto-filled, 26 explicit `[TO BE COMPLETED BY AUTHORS: ...]` placeholders (never guessed) |
| `qc/warnings.md`, `qc/consistency.md` | DA-01..DA-23 findings; cross-artefact number checks |
| `provenance/session_info.txt`, `spec_used.yaml` | R/package versions, seed, every parameter and override |

## When this is the wrong tool

- **Multiple readers or modalities interpreting the same cases** - a fixed-reader DeLong test
  answers a narrower question than an MRMC design needs; do not substitute one for the other.
- **Combining several published studies' 2x2 tables** - this is diagnostic-test-accuracy
  meta-analysis (bivariate/Reitsma-model territory), a different input shape (one row per study,
  not per subject) and a different statistical object entirely.
- **Model calibration, Brier score, decision-curve analysis, or a risk-prediction model in
  general** - see `cpm-pipeline`. ROC/AUC only requires a rank-ordering score; calibration
  requires a genuine [0,1] probability, and conflating the two is a documented failure mode of
  generic "diagnostic model" templates.
- **QUADAS-2 / QUADAS-C risk-of-bias assessment** - a systematic-review tool for judging someone
  else's study, not this study's own analysis.
- **Per-lesion or per-image data with more than one row per participant** - clustering inflates
  apparent precision; this module assumes one row per participant and flags (DA-04) a repeated id.

## Reference files

| Situation | File |
|---|---|
| Full citation list with each PMID's exact role in this module | `references/citations.md` |
| The 30-item STARD 2015 checklist, transcribed verbatim from BMJ Table 1 | `references/stard-2015-checklist.md` |
| Known gaps, judgment calls, and things flagged for the orchestrator | `references/open-issues.md` |

## Known limitations

- **Baseline/participant-characteristics table is not generated.** The module accepts the index
  test and binary reference-standard fields, but no declared participant descriptors to tabulate.
  Four exemplar papers routinely report baseline characteristics (PMIDs 34252128, 36915043,
  37308980, 39332390). A future interface should accept named baseline variables or hand off to
  `baseline-table`; the current module must not guess which input columns are clinical covariates.

## Hard rules

These exist because each corresponds to a real, reproducible defect this module's own build
process found while testing against `pROC`.

- Never read `coords(..., ret="youden")` as the Youden index; it is sensitivity+specificity, not
  sensitivity+specificity-1. This module always computes J itself.
- Never mix a full-AUC point estimate with a partial-AUC confidence interval (or vice versa); they
  must come from two independently-built `roc` objects.
- Never run a paired AUC comparison without first asserting the two tests share an identical
  complete-case sample; never fall back to an unpaired test when they do not.
- Never use `direction="auto"` to produce a reported AUC; direction must be declared.
- Never report a data-driven cut-off's Se/Sp interval without also reporting the bootstrap
  interval for the cut-off itself and an internal-validation estimate.
- Never let a raw column name reach `draft/`, a figure title, an axis label, or a legend.
- Never print `P = 0.000`, `P = <0.001`, or `P = 1.000`; use `P < 0.001` / `P > 0.99`.
- Never guess a STARD checklist item the engine has no data for; use the explicit
  `[TO BE COMPLETED BY AUTHORS: ...]` placeholder.
