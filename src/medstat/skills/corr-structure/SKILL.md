---
name: corr-structure
description: >
  Say how reliable a multi-item scale is and how a set of correlated variables is organised:
  Cronbach's alpha (raw and standardised, with a Feldt or bootstrap interval), McDonald's omega
  total and hierarchical, split-half reliability, corrected item-total correlations and alpha if
  an item is deleted (nothing is ever dropped automatically); a correlation matrix with Fisher
  intervals and a heatmap ordered by hierarchical clustering; a partial-correlation network;
  PCA with Horn's parallel analysis to decide how many components are real, KMO and Bartlett
  gates, an optional exploratory factor analysis, and the common-axis test - one latent axis
  versus several domains - by fit indices (RMSEA, TLI, BIC) with a drafted direction / strength /
  caveat conclusion. Use this for questionnaire or scale validation (internal consistency,
  reverse-scored items, an item that does not belong) and for a panel of continuous biomarkers
  when the question is whether they share one common axis (a single "aging axis", a single
  "inflammation axis") or fall into separate domains. Trigger words: Cronbach alpha,
  Cronbach's alpha, McDonald omega, omega hierarchical, internal consistency, scale reliability,
  split-half reliability, item-total correlation, alpha if item deleted, reverse-scored item,
  scale validation, questionnaire validation, factor analysis, exploratory factor analysis, EFA,
  principal component analysis, PCA, parallel analysis, scree plot, KMO, Bartlett test of
  sphericity, one factor versus several factors, common factor, general factor, correlation
  matrix, correlation heatmap, partial correlation network, 信度, 内部一致性, 量表验证, 问卷信度,
  克朗巴赫系数, 麦克唐纳 omega, 分半信度, 因子分析, 探索性因子分析, 主成分, 主成分分析, 平行分析, 碎石图,
  相关矩阵热图, 偏相关网络, 公共因子, 单一轴还是多个领域. NOT for agreement between raters or
  methods or test-retest ICC (use agreement), NOT for finding subgroups of PEOPLE (use
  latent-class), NOT for confirmatory factor analysis, structural equation models or item
  response theory (not in this suite), NOT for an exposure-outcome association (use
  assoc-workflow), and NOT for a trend across ordered groups (use trend-analysis).
license: MIT
---

# One number for a scale, or one picture for a panel, is a claim about structure; check the structure first.

A single Cronbach's alpha says something only if the items measure one thing. A single "aging
axis" is a claim that the biomarkers move together because of one shared process. Both are
claims about the correlation structure, and both are routinely made without looking at it. This
module computes the reliability coefficients and then tests the structure underneath them - how
many components the data support, whether one common factor is enough - and writes the result
in a form that cannot be read as stronger than it is.

Method basis: Cronbach 1951 (Psychometrika 16:297) and Feldt 1965 / Feldt, Woodruff and Salih
1987 (Appl Psychol Meas 11:93) for alpha and its interval; McDonald, Test Theory (1999) and
Revelle and Zinbarg 2009 (Psychometrika 74:145) for omega total and hierarchical; Horn 1965
(Psychometrika 30:179) and Glorfeld 1995 (Educ Psychol Meas 55:377) for parallel analysis;
Kaiser 1974 and Bartlett 1954 for the factorability gates; Browne and Cudeck 1993 and Raftery
1995 (Sociol Methodol 25:111) for the fit-index and BIC guidance behind the common-axis
verdict; Sijtsma 2009 (Psychometrika 74:107) and Cortina 1993 (J Appl Psychol 78:98) for why
alpha does not establish unidimensionality; Epskamp and Fried 2018 (Psychol Methods 23:617) for
partial-correlation networks. Every ruling this module makes beyond those sources is written
down in `references/method-notes.md`.

## The things to internalise

1. **Alpha is a lower bound that assumes equal loadings, and it says nothing about
   dimensionality.** The drafted Methods states the tau-equivalence assumption and that
   McDonald's omega is the preferred coefficient when items are not tau-equivalent. When
   parallel analysis finds two or more components, rule CS-12 fires: the single alpha mixes
   domains and the Results say it should be reported per domain.
2. **Nothing is ever dropped or reversed automatically.** Items with a corrected item-total
   correlation below 0.30 are flagged (CS-01), an item that correlates negatively with the rest
   is flagged as probably reverse-keyed (CS-05), and the table shows alpha if each item is
   deleted. You decide. Reversal is `--reverse-items a,b`, scored as (max + min) - x, with the
   range declared by `--scale-range lo,hi` or, when it is not, the observed range of the item -
   and the Methods and CS-16 say which.
3. **The number of components is decided by parallel analysis, not by eigenvalue > 1.** Observed
   eigenvalues are compared with the 95th percentile of eigenvalues from simulated normal data
   of the same size (`psych::fa.parallel`). The Kaiser rule is not offered.
4. **The common-axis question has a stated decision rule.** A one-factor model is compared with a
   k-factor model (k = what parallel analysis retained, at least 2) by RMSEA, TLI, BIC and, under
   maximum likelihood, a likelihood-ratio test. `multiple_domains` needs parallel analysis >= 2 AND
   a BIC advantage over 10; `single_axis` needs parallel analysis = 1, the one-factor RMSEA <= 0.08
   and no BIC advantage over 10 for more factors; everything else is `ambiguous` and the text says
   the data do not decide. The drafted conclusion has three parts: direction, strength, caveat.
5. **A shared axis is not a shared cause.** The caveat sentence is part of the output and says
   that one dominant axis of variation in this sample is not evidence of one underlying process.
6. **Factor analysis is gated.** `--efa` with an overall KMO below 0.5 is refused (CS-03,
   `MS_QC_BLOCKED`, only the QC record is written); `--force` overrides and the QC record says
   so. Bartlett's test (CS-06) and the sample size (CS-09) warn.
7. **Intervals and markers are multiplicity-aware.** The heatmap marker `*` means the
   Bonferroni-adjusted interval over all pairs excludes zero; the pair table carries the plain
   interval, the adjusted interval and both P values.
8. **A survey design gives design-based point estimates only.** With `--weights/--svy-strata/
   --svy-psu` the covariance matrix comes from `survey::svyvar`; intervals use the Kish effective
   sample size and are labelled approximate and not design-based (CS-11); the row bootstrap is not
   run. Spearman and pairwise deletion under a design are refused (`MS_NOT_IMPLEMENTED`).
9. **Ordinal items are treated as continuous, and the module says so.** Items with five or fewer
   distinct values trigger CS-08. Polychoric-based ordinal alpha and omega are not computed; run
   `--method spearman` as a sensitivity analysis for the structure route and say Pearson was used
   for the reliability route.

## Workflow

### Step 1 - Declare the item set

`--items q1,q2,...` lists the columns (at least three, numeric). `--items all-numeric` takes every
numeric column that is not a survey design column. Supply `--labels 'q1=Item 1;...'` or a CSV with
`variable,label` columns; an item without a label falls back to a tidied column name and is listed
by CS-15.

### Step 2 - Choose the route

| Question | Flags |
|---|---|
| Is this scale internally consistent? | `--mode reliability` |
| How do these variables inter-relate? | `--mode structure` (add `--efa` for a factor analysis) |
| Both (default) | `--mode both` |

Reverse-keyed items: `--reverse-items q3,q7 --scale-range 1,7`. Missing data: listwise by default
(CS-04 warns when more than 10% of the rows go); `--missing pairwise` is the sensitivity analysis.

### Step 3 - Run it

```bash
Rscript scripts/run_corrstruct.R \
  --data scale.csv --items q1,q2,q3,q4,q5,q6,q7,q8,q9,q10 \
  --reverse-items q3,q7 --scale-range 1,7 \
  --labels "q1=Item 1;q2=Item 2;q3=Item 3 (reverse keyed)" \
  --outdir corr-output --prefix scale

# a biomarker panel: one axis or several domains?
Rscript scripts/run_corrstruct.R --data panel.csv --items all-numeric --mode structure --efa \
  --labels labels.csv --outdir panel-output
```

**Via MCP (when the `medstat` server is connected):** call `medstat_run(module="corr-structure",
args={"data": "panel.csv", "items": "all-numeric", "mode": "structure", "efa": true, "labels":
"labels.csv", "outdir": "panel-output"})` with the same flags as keys (drop the leading `--`;
`true` for bare switches such as `efa` and `force`). The manifest lists artifacts, triggered QC
rules, engine warnings and the effect table; `medstat_read(path)` opens any file. The Rscript
command above remains valid without MCP. `Rscript scripts/run_corrstruct.R --help` lists every
option.

### Step 4 - Read `qc/<prefix>_qc.md` before the draft

CS-01 to CS-17 all report, pass or fail, each with its source. Read CS-12 first when you ran the
reliability route: it tells you whether the alpha means anything.

## Flags

| Flag | Use it when |
|---|---|
| `--data`, `--items`, `--outdir` | always (`--items all-numeric` is accepted) |
| `--mode reliability\|structure\|both` | default `both` |
| `--reverse-items a,b`, `--scale-range lo,hi` | reverse-keyed items; the instrument range for (max + min) - x |
| `--missing listwise\|pairwise` | default `listwise` |
| `--method pearson\|spearman` | correlation type for the structure route (reliability always uses Pearson covariances) |
| `--order hclust\|given` | heatmap and matrix order (default: average linkage on 1 - abs(r)) |
| `--efa`, `--fa-method ml\|minres`, `--rotation oblimin\|varimax`, `--n-factors N` | exploratory factor analysis; the factor count defaults to parallel analysis |
| `--pa-iter N`, `--network-min R` | parallel-analysis draws (default 100); smallest abs(partial r) drawn as an edge (default 0.10) |
| `--alpha-ci feldt\|bootstrap`, `--boot N`, `--omega-groups N` | interval behind the headline alpha; bootstrap resamples for alpha and omega (default 500, 0 = none); group factors for omega (default from parallel analysis) |
| `--weights W --svy-strata S --svy-psu P` | all three or none (`MS_SURVEY_INCOMPLETE` otherwise); `--nest true\|false` |
| `--labels PATH\|'a=A;b=B'` | reader-facing labels |
| `--prefix`, `--alpha`, `--seed`, `--spec FILE` | file prefix (default `corrstruct`), two-sided alpha, seed, replayable YAML |
| `--force` | proceed despite CS-03; recorded in the QC report |

## What gets produced

| File | Contents |
|---|---|
| `tables/<prefix>_reliability.{csv,md}` | alpha (raw, standardised) with Feldt and bootstrap intervals, omega total / hierarchical, mean inter-item r, split-half (mean, worst, best), Guttman lambda 6 |
| `tables/<prefix>_item_stats.{csv,md}` | per item: N, mean, SD, corrected item-total r, alpha if deleted, reversed flag, CS-01 flag |
| `tables/<prefix>_correlation_matrix.{csv,md}`, `_correlation_pairs.csv` | the matrix in heatmap order (2 decimals and significance markers in the markdown); long table with Fisher and Bonferroni intervals and P values |
| `tables/<prefix>_partial_correlations.{csv,md}`, `_partial_pairs.csv` | partial correlations from the inverse correlation matrix; pair table with Holm-adjusted P values |
| `tables/<prefix>_eigenvalues.{csv,md}`, `_pca_loadings.{csv,md}` | eigenvalues with the parallel-analysis threshold and retained flag; unrotated and varimax loadings, communality, domain |
| `tables/<prefix>_factorability.{csv,md}` | overall KMO, per-item MSA, Bartlett's test |
| `tables/<prefix>_efa_loadings.{csv,md}`, `_efa_factor_correlations.csv` | only with `--efa` |
| `tables/<prefix>_fit_comparison.{csv,md}` | one-factor versus k-factor: RMSEA (90% CI), TLI, CFI, SRMR, BIC, chi-square, likelihood-ratio test |
| `tables/<prefix>_effect_table.csv` | alpha and omega rows with their intervals, plus one row per eigenvalue / factor sum of squares (descriptive, no interval), in the shared tidy schema (`effect_type` other, `contrast` names the quantity) |
| `figures/<prefix>_{heatmap,network,scree}.png` | clustered correlation heatmap with markers; partial-correlation network (circle layout, sign colours, domain colours); scree plot with the parallel-analysis threshold |
| `draft/<prefix>_{methods,results}.md` | English drafts with every number read from the fitted results, ending in the direction / strength / caveat conclusion |
| `qc/<prefix>_qc.{csv,md}`, `_diagnostics.csv` | CS-01..CS-17 with severity, action and source; engine, agreement, k, KMO, verdict |
| `provenance/<prefix>_{results.json,resolved_spec.yml,session_info.txt}` | key results, a replayable spec (`--spec`), package versions |

## QC rules

| Rule | Severity | One-line source |
|---|---|---|
| CS-01 Corrected item-total r >= 0.30 for every item | warning | Nunnally and Bernstein 1994 |
| CS-02 Alpha not above 0.95 (redundant items) | warning | Streiner 2003 |
| CS-03 KMO >= 0.50 before an EFA | blocking with `--efa` (`--force`); warning otherwise | Kaiser 1974; WP-N11 spec |
| CS-04 Listwise deletion discards at most 10% of the rows | warning | WP-N11 spec; Little and Rubin 2019 |
| CS-05 No unreversed negatively keyed item | warning | Streiner 2003; psych::alpha documentation |
| CS-06 Bartlett's test rejects an identity matrix | warning | Bartlett 1954 |
| CS-07 Correlation matrix positive definite (else smoothed) | warning | Wothke 1993; psych::cor.smooth |
| CS-08 Enough response categories for Pearson | warning | Flora and Curran 2004 |
| CS-09 Sample size adequate (n >= 100 and n >= 5 per item) | warning | MacCallum et al. 1999 |
| CS-10 No improper (Heywood) factor solution | warning | Bollen 1989 |
| CS-11 Survey route: intervals are not design-based | warning | Lumley 2010; WP-N11 spec |
| CS-12 Item set unidimensional when one alpha is reported | warning | Cortina 1993; Sijtsma 2009 |
| CS-13 No near-duplicate items (abs(r) >= 0.95) | warning | Tabachnick and Fidell 2019 |
| CS-14 Two alpha engines agree (psych::alpha versus covariance formulas) | warning | suite two-engine convention |
| CS-15 Labels cover every item | warning | suite convention |
| CS-16 Reversal rule disclosed | info | WP-N11 spec |
| CS-17 Every requested estimate was produced | warning | suite convention |

Full trigger conditions and required actions: `references/qc-rules.md`.

## Hard rules

- Never drop an item and never reverse one without `--reverse-items`; report what the table shows.
- Never report a single alpha for an item set that parallel analysis splits into domains without
  saying so (CS-12 does; the Results repeat it).
- Never decide the number of components by eigenvalue > 1 or by eye on the scree plot alone.
- Never run an exploratory factor analysis through a KMO below 0.5 without `--force`, and say the
  KMO next to the factors when forced.
- Never call a common axis a common cause.
- Never print a raw column name on a reader-facing surface.
- A missing package is a typed `MS_MISSING_PACKAGE` with no scientific artifact: `psych` is
  required for everything; `GPArotation` is required by the reliability route (omega) and by an
  oblimin EFA, so `--rotation varimax --mode structure` runs without it; `ggplot2` for the
  figures; `survey` for the design route.

## When this is the wrong tool

- **Two or more raters or methods on the same subjects, test-retest.** `agreement` (kappa, ICC,
  Bland-Altman).
- **Subgroups of people from several indicators.** `latent-class` (LCA, LPA, trajectories).
- **An exposure-outcome association, even for a score built from these items.** `assoc-workflow`.
- **Confirmatory factor analysis, SEM, measurement invariance, item response theory.** Not in
  this suite.
- **A graphical-lasso or regularised network, centrality indices.** Not offered; the network
  here is the unregularised partial-correlation graph with a significance filter.
- **A trend of a score across ordered groups.** `trend-analysis`.

## Reference files

| Situation | File |
|---|---|
| A CS-* guardrail triggered and you want the trigger, severity and action | `references/qc-rules.md` |
| You want to know why a default is what it is (clustering distance, Bonferroni marker, parallel-analysis quantile, omega group factors, verdict rule, survey handling) | `references/method-notes.md` |

## Known limitations

- **Pearson / Spearman only.** No polychoric or tetrachoric matrices; ordinal alpha and omega are
  not computed (CS-08 warns).
- **Row bootstrap only for the interval of omega.** A bootstrap with the default 500 resamples
  fits omega each time and takes about a minute for ten items; use `--boot 0` to skip it.
- **Omega with two group factors is weakly identified.** psych fixes the general loadings equal
  and says so; the drafted text reports the group-factor count used.
- **Parallel analysis uses simulated normal data.** It does not resample the observed data, so
  heavily skewed items can retain a spurious extra component.
- **Survey intervals are approximate** (Kish effective n; no design-based interval for a
  correlation); Spearman and pairwise deletion are not available under a design.
- **Complete-case by default.** Use the `missing-data` module to build imputations first if that
  is not acceptable; `--missing pairwise` is a sensitivity analysis, not a repair.
- **Exploratory only.** The factor solution is a description of this sample, not a validated
  measurement model.
