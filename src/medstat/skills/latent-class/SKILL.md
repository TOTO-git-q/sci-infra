---
name: latent-class
description: >
  Run a latent-class workup: either a cross-sectional typology (latent class analysis / LCA for
  categorical indicators, latent profile analysis / LPA for continuous indicators) or a
  longitudinal trajectory model (LCGA/GBTM with no within-class random effects, or a growth
  mixture model / GMM with random effects). Produces the field's fixed model-selection table (k x
  AIC/BIC/aBIC/entropy/min class %/min APPA/BLRT), an entropy/APPA/OCC/mismatch class-adequacy
  panel, a class-profile or trajectory figure, a by-class Table 1 that separates class-defining
  indicators (no P-value, Sinha 2021's circularity warning) from external characteristics (normal
  P-value), a class-to-outcome association table with three uncertainty-handling arms side by
  side (modal assignment, posterior-weighted, and the default pseudo-class draws), and a QC
  guardrail report (LC-01..LC-13) that catches the field's most common and most damaging mistakes
  before a reviewer does - selecting k by which.min(BIC) alone when the minimum sits at the tested
  upper bound, using entropy as a model-fit or model-selection criterion (it is a classification-
  uncertainty measure only, and this module's own experiment found the highest-entropy structure
  had the WORST classification accuracy against a known grouping), reporting a bare chi-square
  p-value for the number-of-classes test, and doing "classify-then-analyze" with no correction for
  classification error. Use this whenever someone wants to find SUBGROUPS/SUBTYPES/PHENOTYPES
  within a population from several indicators at once (not a single continuous exposure - that is
  rcs-analysis or assoc-workflow) - identifying latent classes, subtypes, phenotypes, or clusters
  of patients based on a symptom/comorbidity/biomarker profile, or identifying distinct
  longitudinal trajectories/growth patterns over time. Trigger words: latent class analysis, LCA,
  latent profile analysis, LPA, latent class growth analysis, LCGA, group-based trajectory model,
  GBTM, growth mixture model, GMM, class enumeration, number of classes, entropy APPA OCC,
  BIC elbow, bootstrap likelihood ratio test, BLRT, 3-step approach, pseudo-class draws, subtype,
  subphenotype, phenotype, symptom cluster, trajectory class, subgroup identification (data-driven,
  not pre-specified), 潜在类别分析, 潜类别分析, 隐类别分析, 潜在剖面分析, 潜类别增长模型,
  基于组的轨迹模型, 增长混合模型, 亚型识别, 表型聚类, 症状聚类, 轨迹分型, 类别数目选择,
  熵值 APPA, 三步法. Also reach for this before running k-means/hierarchical clustering on
  survey/clinical data and calling it "latent classes" - distance-based clustering has no
  likelihood, no posterior probability, and none of the model-selection/adequacy machinery this
  module runs; if a distance-based method was already used upstream, this module explains why its
  entropy/APPA/OCC panel does not apply and points to a model-based re-run instead. NOT for a
  single continuous exposure meeting a single outcome (use assoc-workflow or rcs-analysis), NOT
  for combining published study estimates (meta-analysis), and NOT for pre-specified subgroups
  defined by one categorical variable someone already has in hand (that is just stratification -
  use assoc-workflow's --subgroups).
license: MIT
---

# One data shape, two model families, one shared adequacy/QC machinery

"Find subtypes in this data" sounds like a clustering problem you can hand to k-means. What a
journal actually expects from a model-based latent-class analysis is a fixed sequence of
artefacts built around a likelihood and a posterior probability that k-means simply does not
have: a k-selection table with no less than five information criteria plus entropy plus minimum
class size, a classification-adequacy panel (APPA/OCC/mismatch), a class-profile or trajectory
figure, a by-class Table 1 that does not commit the circularity of P-testing the variables that
defined the classes, and - if there is an outcome - a class-to-outcome association that accounts
for classification uncertainty rather than treating the modal class label as if it were measured
without error. Doing this by hand from five separate scripts is how a paper ends up selecting k
by `which.min(BIC)` on a curve that never had an interior minimum, picking the highest-entropy
model because "entropy = better" (this module's own re-run of a labelled dataset found the
opposite), and reporting one modal-classification log-OR that is actually anywhere from 25% too
small to 57% too large depending on which class it belongs to. Every one of those is a real,
locally re-measured defect (see `references/troubleshooting.md`); this skill's engine is built
specifically so none of them is possible to produce by accident.

Method basis: `research/phase2/P2-latent-class.md` (8 methods papers + 7 application papers,
PubMed-verified PMIDs, 11 groups of local R experiments across `poLCA`/`mclust`/`lcmm`/`glca`/
`tidyLPA`/`flexmix`) plus the shared `_shared/` layer's `survey_design.R` (route-A complex-survey
handling), `effect_table.R` (the class-to-outcome result schema), `forest.R` (the multi-arm
uncertainty forest plot), and `report_engine.R` (the `lc.*` prose templates).

## The one thing to internalise

**A latent-class model has no ground truth for k, and entropy is not a fitness score.** Every
information criterion this module computes can decrease monotonically all the way to whatever k
you happened to test last (verified twice, on two independent real datasets) - "just take the
minimum" is not always an available option, and the engine detects and flags this rather than
silently reporting a boundary value as if it were an interior optimum. Separately, entropy
measures how cleanly-separated the classes ended up, not how good the model is: fixing k=3 on a
dataset with a KNOWN three-group answer and varying only the covariance structure, the
highest-entropy structure classified people worst (62.8% accuracy) and the lowest-entropy
structure classified them best (86.2%). `k_selected` is therefore always a human decision this
engine requires you to write down (`--k-rationale`, no default), never a `which.min()` call, and
entropy is reported everywhere but used to select nothing.

## Workflow

### Step 1 - Decide the mode; the data shape decides it, not preference

- **One row per person, a set of >=3 indicator columns** -> `--mode cross_sectional`. All-
  categorical/ordinal indicators -> LCA (`poLCA`, the default engine); all-continuous -> LPA
  (`mclust`, scanning up to 6 covariance structures by default - the structure choice moved
  accuracy by 23 points in this module's own worked example, more than any argument about k).
- **Multiple rows per person with a time column** -> `--mode trajectory`. `--random-effects none`
  is LCGA/GBTM (no within-class random variation - a real trajectory-shape assumption, not a
  technicality); `intercept`/`slope`/`quadratic` are growth mixture models (GMM).
- If you already have a single exposure/outcome pair, this is the wrong module - see "when this
  is the wrong tool" below.

### Step 2 - Run the engine

```bash
Rscript scripts/run_lca.R \
  --mode cross_sectional --data d.csv \
  --indicators htn,dm,cvd,copd,arth,depr --indicator-scale binary \
  --k-range 1:6 --k-selected 3 --k-rationale "BIC/aBIC agreed; 4-class solution had a 3% class driven solely by COPD" \
  --missing complete_case \
  --outcome mortstat --outcome-type cox --time permth_exm --model3 age,sex,race \
  --weights WTMEC8YR --svy-strata SDMVSTRA --svy-psu SDMVPSU \
  --outdir out/
```

**Via MCP (when the `medstat` server is connected):** call `medstat_run(module="latent-class", args={"mode": "cross_sectional", "data": "d.csv", "indicators": "htn,dm,cvd,copd,arth,depr", "indicator-scale": "binary", "k-range": "1:6", "k-selected": "3", "k-rationale": "BIC/aBIC agreed; 4-class solution had a 3% class driven solely by COPD", "missing": "complete_case", "outcome": "mortstat", "outcome-type": "cox", "time": "permth_exm", "model3": "age,sex,race", "weights": "WTMEC8YR", "svy-strata": "SDMVSTRA", "svy-psu": "SDMVPSU", "outdir": "out/"})` with the same flags as keys (drop the leading `--`; `true` for bare switches). The returned manifest lists artifacts, triggered QC rules, `engine_warnings` and the effect table; use `medstat_read(path)` for any file. The Rscript command above remains valid without MCP.

```bash
Rscript scripts/run_lca.R \
  --mode trajectory --data d_long.csv \
  --response MMSE --time age --subject ID \
  --k-range 1:6 --k-selected 4 --k-rationale "..." \
  --outdir out/
```

`Rscript scripts/run_lca.R --help` lists every option. `--spec spec.yaml` is supported, but reads
its OWN `indicators:`/`latent_class:` YAML shape directly - **not** through `_shared/scripts/
spec.R`'s `read_spec()`, which hard-requires a single `exposure.var`/`outcome.var` and rejects
this module's keys as unknown (see `references/troubleshooting.md`; this is a recorded upstream
gap, not something patched inside the read-only `_shared` layer).

| Option | Use it when |
|---|---|
| `--k-range LO:HI` `--k-selected K` `--k-rationale TEXT` | always; LO must be 1 (a 1-class baseline is required to judge whether there is any class structure at all); no default k, ever |
| `--missing complete_case\|fiml` | always for cross-sectional; no default (`fiml` only on the poLCA/categorical path - `mclust` is complete-case only) |
| `--structure-scan default\|full\|none` | LPA/trajectory covariance/random-effects search width (default scans 6 LPA structures or all 4 trajectory random-effects settings) |
| `--blrt auto\|always\|never` | LPA defaults ON (cheap); LCA auto-gates off above n*k_max=3000 (BLRT's per-bootstrap cost is roughly linear in k for poLCA) |
| `--maxiter N` `--blrt-maxiter N` | poLCA EM iteration caps (defaults 5000 / 3000). A fit that exhausts the cap (numiter == maxiter) is reported as NOT converged (model-selection table, `qc/<prefix>_conditions.csv`, and `k_selected` refuses it); BLRT replicates that do not converge are counted and excluded from the p-value |
| `--step three_step_pcd\|three_step_modal\|one_step` | class-to-outcome uncertainty handling; default is pseudo-class draws, entropy >= 0.80 can justify modal |
| `--weights --svy-strata --svy-psu` | NHANES/complex survey - fitting is ALWAYS unweighted (no R mixture-model engine accepts non-integer weights), the outcome step and a third prevalence column are weighted. The survey-weighted outcome arm is a subpopulation (domain) of the design built on ALL input rows - rows lost to missing indicators/outcome/covariates stay in the variance structure (references/troubleshooting.md, "Survey subpopulation") |
| `--var-labels 'a=Label a;b=Label b'` / `--var-labels-file PATH` | give raw column names a reader-facing label in every table/figure/draft; the `.csv` files always keep the raw name |
| `--class-labels '1=Label for class 1;2=...'` | give classes a reader-facing name (sec 9.4); value-judgment words (healthy/unhealthy/good/bad/...) are rejected at parse time, not just flagged by LC-10 |
| `--force` | proceed past a blocked draft after reading `qc/*_qc.md` |

Read `out/qc/<prefix>_qc.md` first if the run says a rule triggered, then `out/draft/
<prefix>_draft.md`. Do not retype numbers into prose from the console; if an estimate changes,
re-run.

### Step 3 - Read the QC report before the draft

`qc/<prefix>_qc.md` runs LC-01 through LC-13 (`references/qc-rules.md` has the full table). Four
rule IDs are formally in the blocking set - **LC-02** disqualified k, **LC-06** naive chi-square
class-count p-value, **LC-08** missing survey-weighting statement, **LC-09** a P-value on a
class-defining indicator - but only **LC-02** can actually fire against this engine's own output:
LC-06 scans drafted text for phrasing this module's fixed templates never emit, LC-08 checks for a
sentence this module emits unconditionally whenever a design is declared, and LC-09 checks a
column this module hard-sets to NA. `qc/*_qc.md` marks these three `[satisfied by construction]`
rather than a plain `[pass]` and says so explicitly - they remain in the blocking set as a safety
net against a hand-edited draft/table, not because they can trigger against a normal run. A blocked
draft (LC-02) means a real, previously-measured failure mode was detected - fix the underlying
issue, or re-run with `--force` once you have made a deliberate decision (the override is recorded
in `provenance/`). Note that blocking only withholds the drafted PROSE (`draft/*_draft.md`); the
underlying `tables/*_class_outcome.{csv,md}` and the forest figure are still written in full either
way, for expert review.

### Step 4 - Read the model-selection table for what it actually says

If AIC/BIC/aBIC all hit their minimum at the largest k you tested (LC-01), that is not a "pick the
last one and move on" situation - in **cross-sectional mode** the engine auto-expands `k_max` by 2
once and writes an elbow plot; in **trajectory mode** LC-01 still fires but does not auto-expand or
plot (re-run with a wider `--k-range` instead, see Known limitations below). Either way you still
have to justify `k_selected` from the elbow shape, minimum class size, and interpretability. If BLRT was computed, its p-value is reported with a `<1/(nboot+1)` floor
notation whenever it hits that floor (a common outcome - Sinha 2021's own operational observation
is that BLRT "consistently favours k classes over k-1... to the point of being of limited value").

### Step 5 - Read the by-class Table 1 with the circularity in mind

Block A (the indicators that defined the classes) never carries a P-value - a class-defining
variable differing "significantly" by class is true by construction, not a finding (Sinha 2021).
Block B (everything else) gets normal descriptive P-values/SMDs. Naming the classes should be
based on which Block A indicators diverge most between classes (the table is pre-sorted on this),
never on a value judgment ("healthy" vs "unhealthy" class names are rejected outright).

### Step 6 - Read the class-to-outcome table as several numbers, not one

`tables/*_class_outcome.csv` carries an arm for every class contrast: modal assignment, pseudo-class
draws, a true posterior-probability-weighted fit (case weights = posterior probability, MUST-9), and
- only when a complex survey design was declared - a separately-flagged survey-weighted fit
(`weighted = TRUE`, `design_df` set). These are two different kinds of "weighted" and are never
collapsed into one arm. `--step` controls which UNWEIGHTED arm is flagged `primary` when no survey
design is declared; when a design IS declared, the survey-weighted arm is always primary instead
(MUST-10) and the Methods draft names it explicitly - the others stay in the table for comparison,
never discarded. This module's own experiment found these arms can disagree by 25-57% in log-odds on
the same data at moderate entropy (0.66) - report the primary estimator's number, but do not discard
the rest; a reader should be able to see how much the estimate depends on how classification
uncertainty was handled. `--model1`/`--model2`/`--model3` each produce their own tagged rows
(analysis_id `model1`/`model2`/`model3`, with their adjustment sets disclosed in the table footnote
and the Methods draft) when the corresponding flag is passed; with none of the three given, the sole
fitted tier is tagged `model1` (Crude) rather than `model3`, since it carries no covariates and
"Model 3" means fully adjusted in this suite's convention.

## What gets produced

| File | Contents |
|---|---|
| `tables/<prefix>_model_selection.{csv,md}` | k x {loglik, npar, AIC, BIC, aBIC, CAIC, entropy, min_class_pct, min_APPA, class_sizes, converged, disqualified, notes}; k=1 always present, disqualified/non-converged rows always kept (NA metrics, notes explain why). `BLRT_p`/`BLRT_nboot` columns are added only when BLRT actually ran (`--blrt never`, or LCA's cost-gating, omits them) |
| `tables/<prefix>_model_selection_grid.{csv}` | k x covariance-structure (LPA) or k x random-effects-structure (trajectory) 2-D grid; the main table is this grid's best row per k |
| `tables/<prefix>_class_adequacy.{csv,md}` | per class: APPA, OCC, mismatch (modal vs. model-estimated %), and three prevalence columns (unweighted-modal / unweighted-model-estimated / survey-weighted-modal) |
| `tables/<prefix>_table1_by_class.{csv,md}` | block A (class-defining, no P) + block B (external, P/SMD), block A pre-sorted by between-class divergence |
| `tables/<prefix>_class_outcome.csv` | canonical machine/provenance effect table: all class-membership assignment arms per contrast and fitted model tier |
| `tables/<prefix>_class_outcome.md` | manuscript-facing primary class-to-outcome table: one primary estimate per contrast and model tier, with reader-facing labels only |
| `tables/<prefix>_class_outcome_sensitivity.md` | Supplementary Table S1: non-primary modal, pseudo-class-draw, posterior-probability-weighted, and (when applicable) survey-weighted sensitivity estimates with readable analysis labels |
| `tables/<prefix>_blrt.csv` | bootstrap LRT results when computed, with the `<1/(nboot+1)` floor notation |
| `figures/<prefix>_class_profiles.{png,pdf}` | cross-sectional: the model's own class-conditional quantity - class-conditional response probability (0-1 axis) for the poLCA/LCA path, standardized indicator means for the mclust/LPA path; legend shows each class's n and modal-assignment %. Salsa-effect pairs (LC-07) are NOT auto-highlighted with a shared colour on this figure - see `qc/*_qc.md`'s LC-07 row for the text disclosure when a pair is flagged |
| `figures/<prefix>_trajectories_with_pi.{png,pdf}` `figures/<prefix>_trajectories_overlay.{png,pdf}` `figures/<prefix>_spaghetti_by_class.{png,pdf}` | trajectory mode: mean trajectory by class with 95% confidence bands for the class mean (one panel per class, `lcmm::predictY()`, each class's curve clipped to that class's own observed time range - the bands reflect parameter uncertainty only, NOT within-class individual variability), the same class means overlaid in a single graph (Lennon 2018 step 5's first figure), and a random-subject spaghetti plot |
| `figures/<prefix>_ic_elbow.{png,pdf}` | only when LC-01 triggers (cross-sectional mode) |
| `figures/<prefix>_class_outcome_forest.{png,pdf}` | only when `--outcome` given; `forest.R`'s multi-method preset, one panel per uncertainty-handling arm |
| `draft/<prefix>_draft.md` | Methods / Results, English only (this module's drafted output has no Chinese path - project-wide convention); withheld with an explanation if QC blocked it |
| `qc/<prefix>_qc.{md,csv}` | LC-01..LC-13, severity-grouped, blocking rules called out, every `[pass]`/`[not evaluated]` row states why |
| `qc/<prefix>_engine_crosscheck.md` | always written; states explicitly that no second-engine cross-check was run (see Known limitations) |
| `qc/<prefix>_local_maxima.csv` | trajectory mode only: every gridsearch/extra-start's loglik and convergence flag, plus the best-solution reproducibility rate |
| `provenance/<prefix>_session_info.txt` `provenance/<prefix>_class_relabel.json` `provenance/<prefix>_class_labels.json` `provenance/<prefix>_spec_used.yaml` | R/package versions, the deterministic class-relabeling permutation, class-naming provenance, and the fully-resolved option set this run actually used |

## Hard rules

These exist because each corresponds to a real, previously measured defect (see
`references/troubleshooting.md` for the numbers behind every one of these).

- Never select k with `which.min(BIC)` alone without checking whether that minimum sits at the
  tested k upper bound - it frequently does, and "take the minimum" then answers nothing.
- Never use entropy to select k or to judge model fit - it measures classification separation
  only, and can be INVERSELY related to classification accuracy against a known grouping.
- Never read `mclust`'s raw `$bic`/`$icl` - its sign convention is the opposite of every other
  engine and of the textbook formula; this module recomputes every information criterion from
  `(loglik, npar, n)` so the whole table uses one convention throughout.
- Never report a naive `1-pchisq(2*deltaLL, df)` p-value as the class-count test result - the
  boundary-parameter likelihood ratio is not chi-square distributed; use the bootstrap LRT.
- Never do class-to-outcome inference on modal classification alone without also reporting a
  classification-uncertainty-aware estimate (pseudo-class draws by default) - bias from naive
  3-step classification runs in BOTH directions on the same table, not uniformly toward the null.
- Never P-value-test a class-defining indicator across classes and call it a finding - that
  difference is constructive (Sinha 2021's circularity warning), not discovered.
- Never fake a weighted latent-class fit by rounding survey weights to integers and duplicating
  rows - it moves class prevalence by double-digit percentage points and makes BIC incomparable to
  an unweighted run on the same data (this module's own experiment, `research/phase2/
  P2-latent-class.md` sec 8.1). Route A (unweighted fitting, weighted outcome step) is the only
  supported path, because no R finite-mixture engine accepts non-integer survey weights at all.
- Never let two artefacts disagree about class labels - a class's label in `provenance/
  class_labels.json` must appear verbatim everywhere else it is named (LC-10 catches this; a
  widely-cited BMJ Open methods paper itself did not).

## When this is the wrong tool

- **A single continuous exposure meeting a single outcome** - use `assoc-workflow` (Model 1/2/3,
  quartiles, subgroup forest) or `rcs-analysis` (dose-response shape); this module's input is a
  SET of indicators defining unobserved classes, not one exposure.
- **Someone already ran k-means/hierarchical clustering/ConsensusClusterPlus and wants "the LCA
  adequacy panel" on top of it** - distance-based clustering has no likelihood and no posterior
  probability; entropy/APPA/OCC/the pseudo-class-draws machinery all require a model-based fit.
  This module can explain why the panel does not apply and point to a re-run with `poLCA`/
  `mclust`/`lcmm` instead, but it will not retrofit adequacy statistics onto a k-means result.
- **Pre-specified subgroups from a single categorical variable you already have in hand** (e.g.
  "compare men vs. women") - that is stratification, not latent-class discovery; use
  `assoc-workflow`'s `--subgroups`.
- **Combining published study estimates** - that is meta-analysis, a different statistical object.
- **A trajectory + survival joint model** (`lcmm::Jointlcmm`) - out of scope for this module's v1
  (see `research/phase2/P2-latent-class.md` sec 13.6 open_issue #5); a spec requesting it reports
  `MS_UNSUPPORTED_MODEL`.

## Known limitations

- **Trajectory mode does not support `--outcome`.** Class -> outcome inference, the forest figure,
  and pseudo-class draws are cross-sectional-only in this module version; passing `--outcome` in
  `--mode trajectory` fails fast with `MS_UNSUPPORTED_MODEL` rather than silently being dropped.
  Take the fitted class assignment into a separate cross-sectional analysis instead.
- **LC-01 does not auto-expand `k_max` or produce an IC elbow plot in trajectory mode** (see Step 4
  above) - only in cross-sectional mode.
- **Trajectory mode does not produce a by-class Table 1, a third (survey-weighted) prevalence
  column, or `provenance/class_labels.json`'s label-provenance detail the way cross-sectional mode
  does** - `--class-labels` still names classes in the drafted prose and figures, but the richer
  by-class descriptive table is a cross-sectional-only deliverable in this version.
- **No second-engine cross-check is run.** `qc/*_engine_crosscheck.md` always records this
  explicitly (not run) rather than silently omitting the file; if corroborating the selected
  solution against a second implementation (glca/tidyLPA/flexmix) matters, do it by hand.
- **`tables/fit_indices_full.csv` is not produced.** The model-selection table
  (`tables/*_model_selection.csv`) already carries every information criterion this module computes,
  at full precision; a separate "full" fit-indices file was part of an early spec draft and is not
  implemented.
- **The posterior-probability-weighted arm's standard error is cluster-robust (by subject) only
  when the `sandwich` package is installed** for the glm-family outcome types (cox uses `coxph`'s own
  `cluster=` robust variance unconditionally). Without `sandwich`, the printed SE for that arm falls
  back to the naive model-based SE, which is anti-conservative for the k-rows-per-subject stacked
  fit this arm uses - install `sandwich` for a reliable SE from this arm, or rely on the pseudo-class
  -draws arm's SE instead.
- **`--step one_step` is not implemented** as its own estimator; the primary-arm flag falls back to
  pseudo-class draws as the closest implemented approximation rather than fitting a genuine one-step
  model.
- **A trajectory + survival joint model** (`lcmm::Jointlcmm`) is out of scope, see "When this is the
  wrong tool" below.
- **Trajectory-to-survival reporting is not implemented.** This cross-sectional logistic-outcome route does not produce survival curves; a future trajectory-to-Cox route should add them because they are routinely reported in relevant applications (PMIDs 38635141, 38350866, 38113219).

## Reference files

Read these when the situation calls for them rather than up front.

| Situation | File |
|---|---|
| Need the exact Methods/Results wording, or the class-naming rules/precedents | `references/reporting-templates.md` |
| A QC rule triggered and you want the full rationale, or you're deciding severity/blocking | `references/qc-rules.md` |
| Something broke, a number looks wrong, or you want the evidence behind a hard rule (including engine-level landmines: mclust's sign convention, lcmm's gridsearch() call-construction requirements, an environment-specific mclust segfault under Git-Bash subprocesses) | `references/troubleshooting.md` |
