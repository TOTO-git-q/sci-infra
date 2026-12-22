---
name: mendelian-randomization
description: >
  Run a two-sample summary-data Mendelian randomization (MR) analysis: the four standard
  estimators (inverse-variance weighted, MR-Egger, weighted median, weighted mode), a
  heterogeneity/pleiotropy/directionality diagnostics table (Cochran's Q, the MR-Egger
  intercept test, per-instrument F-statistics, a Steiger directionality test), the three
  instrumental-variable assumption statements with this run's own evidence attached, the four
  fixed MR figures (scatter, forest, funnel, leave-one-out), and a STROBE-MR-informed
  Methods/Results draft. Use this whenever someone has genetic-instrument summary statistics
  (a SNP-exposure and SNP-outcome association table, or GWAS summary stats to harmonize into
  one) and wants a causal-effect estimate that is robust to some instruments being invalid --
  not a single naive IVW number with no sensitivity analysis. Trigger words: Mendelian
  randomization, MR, 孟德尔随机化, two-sample MR, 两样本孟德尔随机化, instrumental variable
  analysis genetic, IVW, inverse-variance weighted, MR-Egger, weighted median estimator,
  weighted mode, Cochran's Q heterogeneity MR, Steiger directionality test, 工具变量分析,
  F统计量 弱工具变量, STROBE-MR, horizontal pleiotropy, 水平多效性, causal inference genetic
  instruments, GWAS summary statistics causal effect. Also reach for this before reporting a
  bare IVW beta/OR with no MR-Egger/weighted-median/weighted-mode sensitivity analysis and no
  heterogeneity or pleiotropy test next to it -- that is exactly the pattern this module exists
  to replace. NOT for querying OpenGWAS/IEU or any other online GWAS database live (local-data
  mode only, see "What this module does not do" below), NOT for one-sample MR (individual-level
  data with a single cohort providing both instrument-exposure and instrument-outcome
  associations -- a different design), and NOT for MR-PRESSO/contamination-mixture pleiotropy
  detection (out of scope; see below).
license: MIT
---

# Two-sample MR: four estimators, diagnostics, four figures, one shared instrument set

A genetic-instrument table and a causal-effect question sound like "run IVW." What a
STROBE-MR-aligned paper actually expects is four coordinated estimators built from exactly the
same harmonised instrument set (IVW, MR-Egger, weighted median, weighted mode), a diagnostics
table that tests the assumptions those estimators lean on (instrument strength, heterogeneity,
directional pleiotropy, causal direction), the three IV-assumption statements stated with real
numbers rather than as textbook boilerplate, and four figures (scatter/forest/funnel/leave-one-
out) that let a reader see whether a single instrument is driving the result. Reporting a bare
IVW number with no sensitivity analysis is the pattern reviewers now routinely reject.

Method basis: `research/phase2/audit3p-mendelian-randomization.md` (this module's own selection
audit -- a from-scratch R engine, "wrap" verdict on a third-party Python candidate whose IVW/
MR-Egger math was cross-validated against CRAN `MendelianRandomization` 0.10.0 and whose other
four defects this module's `scripts/mr_core.R` independently fixes; see that file's own header
comment for exactly which defect each function replaces) plus the shared `_shared/` layer's
`effect_table.R` (the tidy result schema the pooled and per-SNP tables share), `forest.R` (the
SNP-level forest renderer), and `report_engine.R` (the prose primitives).

## The one thing to internalise

**A weak-instrument result (mean F below 10) is not a caveat to add a sentence about -- it
invalidates comparing the IVW estimate to anything.** In this module's design (two independent
samples providing the instrument-exposure and instrument-outcome associations), weak-instrument
bias in the IVW estimate is toward the null, and gets worse the more the two GWAS samples
overlap (Burgess, Davies & Thompson 2016; see `references/iv-benchmarks.md`) -- it is the
**one-sample** design (both associations from a single cohort, which this module does not
implement) whose weak-instrument bias runs toward the confounded observational estimate instead.
This is why MR-01 (see below) is the one guardrail rule that withholds the draft by default
rather than just noting the F-statistic in a table: a null-biased weak-instrument estimate can
look like a real, precise null finding rather than the artefact it is. `--force` exists for a
deliberate decision to proceed anyway (e.g. reporting the weak result as a negative/inconclusive
finding), not for skipping past the warning.

(A round-2 acceptance review caught this section stating the bias direction backwards --
attributed to Burgess & Thompson 2011, which does not make this claim at all. The correct
one-sample-vs-two-sample distinction is Burgess, Davies & Thompson 2016, *Genetic Epidemiology*
40(7):597-608, doi:10.1002/gepi.21998.)

## What this module does not do

- **No live database query.** Every number comes from an instrument table (or an
  exposure/outcome file pair) supplied on disk. There is no OpenGWAS/IEU credential flow, no
  network call, and no fallback that silently queries one -- this is a firm scope boundary, not
  a missing feature (`references/troubleshooting.md` has the full rationale from the module's
  own selection audit).
- **No MR-PRESSO / contamination-mixture pleiotropy detection.** Both require either a GitHub
  package with no CRAN release and no version pin, or (contamination mixture) a method this
  module's own audit found a real third-party skill had mislabeled (calling `mr_raps`, a
  majority-valid-instruments method, "contamination mixture", a minority-valid-instruments
  method, in the same code block) -- neither is a "wrap a validated engine" situation. Use the
  MR-Egger intercept test and Cochran's Q here as the pleiotropy/heterogeneity evidence this
  module does produce; route to a dedicated review of `TwoSampleMR`/`MR-PRESSO` if contamination
  mixture is specifically needed, and re-verify every function call against current upstream
  documentation before trusting it (do not copy example code unread).
- **No one-sample MR.** This module assumes two independent samples provided the
  instrument-exposure and instrument-outcome associations (the standard two-sample summary-data
  design). One-sample MR (both associations from the same individual-level cohort) has different
  weak-instrument bias behaviour and is not what `mr_core.R`'s formulas assume.

## Workflow

### Step 1 - Get the instrument table into one of the two accepted shapes

- **Already harmonised** (one row per SNP, one effect allele, both arms' beta/SE on that
  allele): `--instruments FILE.csv`. Column names are matched flexibly (case-/separator-
  insensitive; `snp`/`SNP`/`rsid`, `beta_exposure`/`beta.exposure`/`BETA_exp`, etc. -- see
  `scripts/mr_core.R`'s `MR_COLUMN_ALIASES` for the full alias table). This is the mode to use
  when the instrument table came from a paper's supplementary table or a prior `TwoSampleMR`
  session someone already ran and exported.
- **Two separate single-trait extracts**: `--exposure-data FILE.csv --outcome-data FILE.csv`,
  each with its own `effect_allele`/`other_allele`. This run harmonises them itself (join on
  SNP, align the outcome beta onto the exposure's effect allele, flip sign where alleles are
  swapped, and drop SNPs with mismatched alleles or an unresolvable palindromic strand) and
  writes the harmonisation log so every dropped SNP is accounted for by name and reason.

### Step 2 - Run the engine

```bash
Rscript scripts/run_mr.R \
  --instruments instruments.csv \
  --exposure-name "Body mass index" --outcome-name "Coronary artery disease" \
  --effect-scale OR --n-exposure 700000 --n-outcome 180000 \
  --outdir out/
```

**Via MCP (when the `medstat` server is connected):** call `medstat_run(module="mendelian-randomization", args={"instruments": "instruments.csv", "exposure-name": "Body mass index", "outcome-name": "Coronary artery disease", "effect-scale": "OR", "n-exposure": "700000", "n-outcome": "180000", "outdir": "out/"})` with the same flags as keys (drop the leading `--`; `true` for bare switches). The returned manifest lists artifacts, triggered QC rules, `engine_warnings` and the effect table; use `medstat_read(path)` for any file. The Rscript command above remains valid without MCP.

`Rscript scripts/run_mr.R --help` lists every option. The ones that matter most beyond the
required `--instruments` (or `--exposure-data`/`--outcome-data`):

| Option | Use it when |
|---|---|
| `--exposure-name` / `--outcome-name` | always, for reader-facing tables/figures/draft text |
| `--effect-scale beta\|OR` | `OR` when the outcome GWAS beta is a log-odds ratio (exponentiates the pooled table, forest figure, and leave-one-out figure consistently; the scatter/funnel figures always stay on the natural fitting scale, the field's own convention) |
| `--n-exposure N --n-outcome N` | the two GWAS sample sizes -- give both to get a real Steiger directionality test; omit either and the module states plainly why it did not compute one, rather than fabricating a result (this is the exact defect `research/phase2/audit3p-mendelian-randomization.md` sec 2.1.7 found in a third-party candidate) |
| `--mode-phi N` | widen (>1) or narrow (<1) the weighted mode's adaptive bandwidth if the default Silverman's-rule choice looks over/under-smoothed on the funnel plot |
| `--nboot N` | bootstrap draws behind the weighted median/mode standard errors (default 1000) |
| `--f-threshold N` | the weak-instrument F cutoff MR-01 uses (default 10, the field's own convention) |
| `--force` | proceed past MR-01 (mean F < threshold) after reading `qc/*_qc.md` |
| `--lang en\|cn\|both` | `en` (default) is the English draft alone; `cn`/`both` both append a compact, numerically-real Chinese summary after the same full English draft (they are currently identical -- there is no Chinese-only mode) |

### Step 3 - Read the QC report before the draft

`qc/<prefix>_qc.md` runs MR-01 through MR-06 -- a small, MR-specific guardrail set (not
assoc-workflow's 17-rule AW-* system; a different analysis object with different failure modes).
Only MR-01 (weak instruments) withholds the draft by default. A blocked draft is not a bug -- it
means the field's own primary invalidating condition was detected. Fix the underlying issue
(better instruments, or accept and report the limitation), or re-run with `--force` once that is
a deliberate decision (recorded in `provenance/`).

### Step 4 - Read all four estimators, not just IVW

IVW is the primary analysis, but it assumes every instrument is valid (or that invalid
instruments' pleiotropic effects average to zero -- the "balanced pleiotropy" assumption).
MR-Egger, the weighted median, and the weighted mode are each robust to a *different* pattern of
instrument invalidity (see `references/reporting-templates.md` for the exact assumption each one
relies on). Four estimators agreeing in direction is much stronger evidence than IVW alone;
`draft/*_draft.md`'s Results section states explicitly how many of the estimable sensitivity
estimators agreed with IVW in direction, never just reporting IVW's own P-value as if it settled
the question.

### Step 5 - Read the diagnostics table (Table 2) alongside the estimates, not instead of them

Cochran's Q (heterogeneity across instrument-specific estimates), the MR-Egger intercept
(directional pleiotropy), and the Steiger test (causal direction) are not decoration -- each one
is the empirical check for one of the three IV assumptions stated at the top of the draft. A
significant Q does not by itself say which instruments are invalid; a significant Egger
intercept says the IVW point estimate is probably biased and the Egger slope should be weighted
more heavily in interpretation, at the cost of its much wider confidence interval.

## What gets produced

| File | Contents |
|---|---|
| `tables/<prefix>_mr_results.{csv,md}` | Table 1: IVW/MR-Egger/weighted median/weighted mode, one row each, `effect_table.R`'s canonical schema |
| `tables/<prefix>_diagnostics.{csv,md}` | Table 2: F-statistics, Cochran's Q, MR-Egger intercept, Steiger test |
| `tables/<prefix>_instrument_strength.csv` | per-SNP F-statistic and weak-instrument flag |
| `tables/<prefix>_harmonised_instruments.csv` | per-SNP Wald ratio, its SE, and its F-statistic (the numbers behind the forest/funnel figures) |
| `tables/<prefix>_leave_one_out.csv` | IVW re-fit with each SNP excluded in turn |
| `tables/<prefix>_harmonisation_log.csv` | only with `--exposure-data`/`--outcome-data`: every SNP's kept/dropped status and reason |
| `figures/<prefix>_scatter.{png,pdf}` | SNP-level (beta_exposure, beta_outcome) scatter with all four fitted lines |
| `figures/<prefix>_forest.{png,pdf}` | per-SNP Wald ratios + IVW pooled estimate (summary diamond) |
| `figures/<prefix>_funnel.{png,pdf}` | Wald ratio vs. precision, with all four pooled estimates as reference lines |
| `figures/<prefix>_leave_one_out.{png,pdf}` | IVW re-fit excluding each SNP in turn |
| `draft/<prefix>_draft.md` | the three IV-assumption statements, Methods, Results (+ Chinese summary with `--lang cn/both`); withheld with an explanation if QC blocked it; `references/reporting-templates.md` has the exact IV-assumption/Methods/STROBE-MR wording basis for every sentence in it |
| `qc/<prefix>_qc.{md,csv}` | MR-01..MR-06 |
| `provenance/<prefix>_run_settings.yaml`, `provenance/session_info.txt` | a human-readable record of this run's settings (not yet a `--spec`-replayable file -- see `references/troubleshooting.md`) |
| `<prefix>_results.json` | machine-readable key numbers, for downstream text/QA |

## Hard rules

These exist because each corresponds to a real defect this module's own selection audit found
in a candidate engine (see `research/phase2/audit3p-mendelian-randomization.md` for the full
evidence behind every one of these, and `scripts/mr_core.R`'s header comment for exactly which
function fixes which defect).

- Never accept an instrument file's own `f_statistic` field, if one is present, as the
  instrument-strength number. Always compute F from `(beta_exposure / se_exposure)^2`.
- Never fit MR-Egger without the Bowden (2015) sign-orientation step (`beta_exposure` forced
  positive, `beta_outcome`'s sign flipped along with it). Skipping it understates the SE by
  roughly half on real data.
- Never bootstrap the weighted median/mode's standard error by perturbing only
  `beta_outcome`. Perturb both `beta_exposure` and `beta_outcome` at every draw.
- Never use a fixed, absolute kernel bandwidth for the weighted mode. Use an adaptive
  (Silverman's-rule) bandwidth scaled to the ratio distribution's own spread, or the mode's
  claimed robustness to outlying instruments silently stops applying at common published effect
  sizes.
- Never report a Steiger directionality result without the two GWAS sample sizes that the
  Fisher r-to-z test actually needs. State plainly that it was not computed instead.
- Never let the scatter, forest, funnel, and leave-one-out figures, or Table 1's pooled
  estimates, be built from a different instrument set than the one that produced the
  diagnostics table -- all four fits and all four figures in one run come from the same `inst`
  data.frame, computed once.
- Never silently drop a high-severity QC finding to produce a draft. Withhold the draft, or
  require an explicit, recorded `--force`.

## When this is the wrong tool

- **Live GWAS-database lookup is actually wanted** (querying OpenGWAS/IEU by trait name rather
  than supplying files already extracted) -- out of scope for this module by design; extract the
  summary statistics into a file first (via IEU's own web interface, `ieugwasr`, or however the
  data was already being obtained), then run this module in local-data mode.
- **One-sample MR** (single cohort, individual-level data) -- a different design with different
  bias behaviour; this module's formulas assume two independent samples.
- **MR-PRESSO / contamination-mixture-style outlier detection specifically** -- out of scope
  (see "What this module does not do" above); this module's own Cochran's Q and MR-Egger
  intercept are the heterogeneity/pleiotropy evidence it produces instead.
- **The exposure-outcome question is observational** (no genetic instruments, just measured
  exposure and outcome in a cohort) -- that is `assoc-workflow`, a different design entirely
  answering a different (associational, not causal-by-instrument) question.
- **Mediation through an intermediate phenotype is the actual target** (two-step/network MR
  decomposing a genetic effect into direct and mediator-routed components) -- this module
  produces the single exposure-to-outcome estimate a two-step design's first or second stage
  would use, but does not itself decompose or combine two stages into a mediation proportion.

## Reference files

Read these when the situation calls for them rather than up front.

| Situation | File |
|---|---|
| Need the exact IV-assumption / Methods / STROBE-MR wording, or which assumption each estimator relies on | `references/reporting-templates.md` |
| Judging an F-statistic, choosing an instrument count, or explaining a weak-instrument finding | `references/iv-benchmarks.md` |
| Something broke, a number looks surprising, or you want the evidence behind a hard rule (including exactly why this module has no live-database mode) | `references/troubleshooting.md` |
## Known limitations

- **No reader-facing GWAS provenance table is produced.** The local input files and current CLI
  supply association estimates and optional sample sizes, but not reliably structured source-GWAS
  consortium, ancestry, dataset identifier, or citation metadata. The module therefore records
  local input paths and run settings in `provenance/` rather than inferring provenance for a
  manuscript table. All five exemplar papers routinely report this context (PMIDs 34774031,
  35844889, 37156934, 36505230, 39341992).

## Open issues

- Add an opt-in reader-facing GWAS provenance artifact only after accepting analyst-supplied,
  structured source-study, ancestry, dataset-identifier, sample-size, and citation metadata;
  do not infer those fields from local filenames or query a live database (PMIDs 34774031,
  35844889, 37156934, 36505230, 39341992).
