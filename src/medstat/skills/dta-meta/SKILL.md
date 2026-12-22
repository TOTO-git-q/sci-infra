---
name: dta-meta
description: >
  Meta-analyse the accuracy of ONE index test across studies from per-study 2x2 counts (TP, FP, FN,
  TN): the bivariate random-effects model of Reitsma (pooled sensitivity and specificity with their
  between-study correlation), fitted with mada::reitsma() when mada is installed and ALWAYS cross-checked
  against - or, without mada, fitted as - the exact binomial GLMM of Chu and Cole (lme4::glmer, one row per
  study and measure, correlated random effects); pooled positive and negative likelihood ratios and
  diagnostic odds ratio with simulation intervals; the hierarchical SROC curve implied by the bivariate
  parameters (Harbord equivalence) with the summary point, 95% confidence region and 95% prediction
  region; paired forest plot of sensitivity and specificity; the threshold-effect check (Spearman);
  one-binary-covariate meta-regression on both equations; QC rules DM-01..DM-10; drafted Methods and
  Results. Use this whenever the question is "how accurate is this diagnostic test across the
  published studies". Trigger words: diagnostic accuracy meta-analysis, diagnostic test accuracy
  meta-analysis, DTA meta-analysis, bivariate model, bivariate random-effects, Reitsma model, HSROC,
  hierarchical SROC, SROC, summary ROC, summary receiver operating characteristic, pooled sensitivity,
  pooled specificity, pooled likelihood ratio, pooled diagnostic odds ratio, prediction region, threshold
  effect, Cochrane DTA, mada, 诊断准确性meta分析, 诊断试验meta分析, 双变量模型, 双变量随机效应模型, 汇总ROC,
  汇总受试者工作特征曲线, 合并灵敏度, 合并特异度, 合并似然比, 阈值效应. NOT for a single study's accuracy (use
  diagnostic-accuracy), NOT for pooling an effect size such as an OR or HR across studies (use
  meta-engine), NOT for a dose-response meta-analysis (dose-response-meta), NOT for comparing several
  treatments or tests in a network (network-meta), and NOT for agreement between two raters (agreement).
license: MIT
---

# A diagnostic test has two numbers that move together, so pool them together.

Sensitivity and specificity are two proportions from two different groups of people, and across studies
they are linked: a lower positivity threshold buys sensitivity and costs specificity. Pooling them one
at a time, or pooling the diagnostic odds ratio alone, throws that link away and gives a summary that
no study actually observed. The bivariate random-effects model keeps the pair intact: it estimates a
pooled sensitivity and specificity, their between-study variances and the correlation between them,
and everything else (the SROC curve, the prediction region, the likelihood ratios) follows from those
parameters.

Method basis: Reitsma et al. 2005 (J Clin Epidemiol 58:982) for the bivariate model; Chu and Cole 2006
(J Clin Epidemiol 59:1331) for the exact binomial formulation; Harbord et al. 2007 (Biostatistics
8:239) for the equivalence with the HSROC model of Rutter and Gatsonis 2001 (Stat Med 20:2865); the
Cochrane Handbook for Systematic Reviews of Diagnostic Test Accuracy (Deeks, Bossuyt, Leeflang,
Takwoingi, eds.) as the reporting reference. Every ruling beyond those sources is in
`references/method-notes.md`.

## The things to internalise

1. **The input is per-study 2x2 counts of ONE index test.** Columns `study, tp, fp, fn, tn`; optional
   `year`, `threshold`, and the `--covariate` column. A study with no diseased or no non-diseased
   participants is refused. Several tests or several thresholds from one study are not independent
   rows: pick one per study before running (a multiple-threshold or comparative review needs a
   different model).
2. **Two engines, one answer.** `mada::reitsma()` (REML, normal approximation to the within-study
   variance) is the primary engine when mada is installed; the glmer exact binomial GLMM is always
   fitted as the cross-check and is the primary engine, stated in the Methods, when mada is missing or
   `--engine glmer` is given. The pooled logit sensitivity and specificity must agree within 0.05 (DM-05).
   The two platforms can therefore give slightly different numbers on the same data; the run record
   says which engine produced the reported ones.
3. **Zero cells are not corrected in the model.** The glmer likelihood is exact and takes the raw
   counts. For the per-study display only (forest plot, study table, threshold check), 0.5 is added to
   all four cells of a study that has a zero cell (DM-03). mada adds the same 0.5 internally; that is
   part of its approximation and the Methods says so.
4. **I-squared is the wrong statistic here, and the module says so (DM-07).** Heterogeneity is
   described by the between-study variances, the between-study correlation and the 95% prediction
   region. Nothing in the output is labelled I-squared.
5. **A threshold effect changes what the summary is (DM-02).** Spearman rho between logit sensitivity
   and logit false-positive rate across studies above 0.6 in absolute value flags it. When it fires,
   the SROC curve, not the summary point, is the primary summary, and the drafted Results says so.
6. **The curve is drawn only where there are data.** The HSROC curve covers the observed range of
   false-positive rates and no area under it is reported (DM-10).
7. **Meta-regression is exploratory below ten studies (DM-04).** One binary covariate is added to both
   equations; the output gives the group-specific pooled values, the odds ratio of the covariate in
   each equation with a Wald P, the absolute difference, and the joint Wald test of both coefficients.
8. **Fewer than four studies are refused (DM-01)**, `--force` overrides (not below three), and the
   override is recorded in the QC report.

## Workflow

### Step 1 - One row per study

```
study,year,tp,fp,fn,tn,setting
Smith 2015,2015,86,14,24,176,Hospital
```

### Step 2 - Name the test and the condition (optional but recommended)

`--labels "index_test=Rapid antigen test;target_condition=influenza;setting=Care setting"`. The keys
`index_test` and `target_condition` fill the drafted prose; any other key labels the covariate (DM-08).

### Step 3 - Run it

```bash
Rscript scripts/run_dtameta.R --data studies.csv --outdir dta-output \
  --labels "index_test=Rapid antigen test;target_condition=influenza" --covariate setting --seed 1
```

**Via MCP (when the `medstat` server is connected):** call `medstat_run(module="dta-meta",
args={"data": "studies.csv", "outdir": "dta-output", "labels": "index_test=Rapid antigen
test;target_condition=influenza", "covariate": "setting", "seed": "1"})` with the same flags as keys
(drop the leading `--`; `true` for bare switches such as `force`). The manifest lists artifacts,
triggered QC rules, engine warnings and the effect table; `medstat_read(path)` opens any file.
`Rscript scripts/run_dtameta.R --help` lists every option.

| Flag | Meaning |
|---|---|
| `--data PATH` | CSV or RDS, one row per study |
| `--outdir PATH`, `--prefix NAME` | output directory; file prefix (default `dtameta`) |
| `--engine auto\|glmer\|mada` | default `auto`: mada when installed, else glmer; the other is the cross-check |
| `--covariate NAME` | one binary study-level column, added to both equations |
| `--labels PATH\|'a=Label;b=Label'` | reader-facing labels (`index_test`, `target_condition`, covariate) |
| `--nsim N` | parametric draws for LR and DOR intervals (default 1000) |
| `--alpha A`, `--digits N`, `--seed N` | two-sided alpha (0.05), decimals (2), seed (20250813) |
| `--spec FILE` | replayable YAML (the run writes `provenance/<prefix>_resolved_spec.yml`) |
| `--force` | run despite DM-01 |

### Step 4 - Read the outputs

| Path | Content |
|---|---|
| `tables/<prefix>_pooled.{csv,md}` | pooled sensitivity, specificity (CI and prediction interval), LR+, LR-, DOR |
| `tables/<prefix>_variance_components.{csv,md}` | between-study variances, SDs, correlation; HSROC-equivalent parameters |
| `tables/<prefix>_studies.{csv,md}` | per-study counts, sensitivity, specificity, correction flag |
| `tables/<prefix>_threshold_effect.{csv,md}` | Spearman check (and reported-threshold rows if a `threshold` column exists) |
| `tables/<prefix>_metaregression.{csv,md}` | only with `--covariate` |
| `tables/<prefix>_effect_table.csv` | canonical effect table: pooled rows, per-study rows, meta-regression ORs |
| `figures/<prefix>_sroc.png`, `_forest.png` | SROC with summary point, confidence and prediction regions; paired forest |
| `draft/<prefix>_methods.md`, `_results.md` | prose built from the fitted numbers |
| `qc/<prefix>_qc.{csv,md}`, `_diagnostics.csv` | DM-01..DM-10, engine agreement, convergence |
| `provenance/` | `session_info.txt`, `resolved_spec.yml`, `results.json` |

## QC rules (DM-01..DM-10)

Every rule is evaluated on every run and written to `qc/<prefix>_qc.{csv,md}`. Only DM-01 stops a run.
Full text and sources are in `references/qc-rules.md`.

| Rule | Trigger | Severity | Source |
|---|---|---|---|
| DM-01 | fewer than 4 studies | blocking (`MS_QC_BLOCKED`; `--force` runs, not below 3) | WP-N12 spec; Cochrane DTA Handbook ch. 10 |
| DM-02 | abs(Spearman rho) > 0.6 between logit sensitivity and logit FPR | warning | WP-N12 spec; Deville 2002 |
| DM-03 | any zero cell; 0.5 for display only, never in the glmer fit | warning | Chu and Cole 2006 |
| DM-04 | `--covariate` with fewer than 10 studies (or a group under 3) | warning | Cochrane DTA Handbook; Higgins and Thompson 2004 |
| DM-05 | engines differ by more than 0.05 on a pooled logit | warning | WP-N12 spec |
| DM-06 | non-convergence, singular fit, or abs(correlation) above 0.99 | warning | lme4 documentation |
| DM-07 | always: I-squared is not appropriate for DTA | info | Zhou and Dendukuri 2014 |
| DM-08 | duplicated study names; covariate without a label | warning | suite convention |
| DM-09 | covariate missing for some studies | warning | suite convention |
| DM-10 | SROC drawn over the observed FPR range only; no AUC | info (warning if no curve) | Harbord 2007 |

## Not covered, and where to go

- One study's ROC, cut-point, predictive values: `diagnostic-accuracy`.
- Pooling ORs, HRs, means or proportions with a univariate model: `meta-engine`.
- Comparative accuracy of several tests, multiple thresholds per study, covariates on the shape of the
  curve only, individual-patient-data DTA, imperfect reference standards: not implemented here.
- Publication-bias tests for DTA (Deeks funnel asymmetry): not implemented; do not substitute the
  generic Egger test (it is not valid for DTA).
