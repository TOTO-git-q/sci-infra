---
name: agreement
description: >
  Measure whether two or more measurements of the same thing coincide, under a design you have to
  declare before the number is computed: Cohen's kappa and weighted kappa with the vcd interval,
  the binary paradox companions (PABAK, prevalence index, bias index, specific agreement) promoted
  automatically when high raw agreement hides a low kappa, Fleiss' kappa with a subject bootstrap
  for three or more raters, an explicitly selected intraclass correlation coefficient in
  Shrout-Fleiss notation, Bland-Altman limits of agreement with confidence intervals for the bias
  AND for each limit plus a clinical-acceptability gate, and outcome-misclassification quantitative
  bias analysis (deterministic, grid, and probabilistic) for a crude binary exposure-outcome table
  via episensr. Use this whenever the question is "do these two ways of measuring the same thing
  give the same answer" - inter-rater or intra-rater agreement, chart review versus an EHR or ICD
  algorithm, two devices or assays measuring the same quantity, test-retest reliability, or "how
  much would our risk ratio move if the outcome were misclassified". Trigger words: agreement,
  inter-rater, interrater, intra-rater, reliability, 一致性, 信度, 评分者间一致性, Cohen kappa,
  kappa 系数, weighted kappa, 加权kappa, quadratic weights, PABAK, prevalence-adjusted
  bias-adjusted kappa, kappa paradox, 高一致性低kappa, Fleiss kappa, 多评分者一致性, percent
  agreement, 观察一致率, ICC, intraclass correlation, 组内相关系数, ICC(2,1), ICC(3,1),
  Shrout-Fleiss, Koo and Li, test-retest, 重测信度, Bland-Altman, 布兰德-奥特曼, limits of
  agreement, 一致性界限, LoA, method comparison, 方法学比较, 仪器比对, bias plot, quantitative
  bias analysis, QBA, 定量偏倚分析, outcome misclassification, 结局错分, sensitivity and
  specificity of outcome ascertainment, probsens, episensr, GRRAS. Also reach for this before
  reporting percent agreement on its own, before quoting a bare "ICC = 0.85" with no model or unit,
  before using a correlation coefficient or a non-significant paired t test as evidence that two
  methods agree, and before declaring two devices interchangeable from a Bland-Altman plot with no
  prespecified acceptable difference - those four are the specific patterns this module exists to
  replace. NOT for diagnostic accuracy against a reference standard (sensitivity, specificity, ROC,
  Youden cut-off: use diagnostic-accuracy), NOT for repeated-measures or clustered Bland-Altman
  (more than one pair per subject - refused by design in v1), NOT for latent-class models of an
  imperfect reference, NOT for exposure misclassification or bias analysis of an adjusted
  regression or survival model, and NOT for deciding whether a measurement is CORRECT - agreement
  is never validity and never accuracy.
license: MIT
---

# Agreement is not accuracy, and an ICC without its form is not a number

Two clinicians can agree perfectly and both be wrong. A chart-review algorithm can match an ICD
code on 92% of patients and still have a Cohen's kappa of 0.16. An ICC of 0.95 can mean
"interchangeable readers" or "the same reader twice" depending on a design choice nobody wrote
down. A Bland-Altman plot with no prespecified acceptable difference can be read as proving
anything the author wants.

This module refuses all four of those moves. Every route makes you declare the design before it
computes anything, states the estimand on every reader-facing surface, and stops rather than
guessing when the declaration is incomplete.

Method basis: `research/phase3/P3-agreement.md` (this module's spec: 15 normative requirements,
AG-01..AG-18 quality-control rules, verbatim English report templates, and 32 PMID/DOI-verified
citations), plus the shared `_shared/` layer's `effect_table.R` (the suite-wide tidy effect schema),
`report_engine.R` (the slot-checked templates behind the mandated wording), and `render_md.R`
(three-line tables).

## The one thing to internalise

**High observed agreement and a low chance-corrected coefficient are not in conflict, and neither
number alone is the answer.** On this module's own worked fixture two sources of pressure-injury
status agree on 92 of 100 patients, and Cohen's kappa is 0.16 - "slight" on the Landis-Koch bands.
Nothing is broken: 95 of the 100 patients are negative on both sources, so chance alone would have
produced 90.5% agreement, and the coefficient is measuring the small amount left over. The right
response is not to switch to PABAK (0.84 here) and call it a corrected kappa - it is to report
observed agreement, kappa, PABAK, the prevalence index (0.90), the bias index (0.00), and both
specific-agreement values together, so the reader can see that the pair disagrees mostly about a
category that is rare. The module does that automatically: when any paradox threshold fires it
emits `AG-07`, promotes the companions from the sensitivity block into the main table, and writes
the paradox paragraph.

## Four routes, one command each

### 1. Categorical agreement - `--analysis kappa`

```
Rscript skills/agreement/scripts/run_agreement.R \
  --analysis kappa --input ratings.csv --format wide --id-col patient_id \
  --rater-cols nursing_review,icd_algorithm --scale nominal \
  --outdir results/agreement --prefix nursing_icd --labels labels.yaml
```

**Via MCP (when the `medstat` server is connected):** call `medstat_run(module="agreement", args={"analysis": "kappa", "input": "ratings.csv", "format": "wide", "id-col": "patient_id", "rater-cols": "nursing_review,icd_algorithm", "scale": "nominal", "outdir": "results/agreement", "prefix": "nursing_icd", "labels": "labels.yaml"})` with the same flags as keys (drop the leading `--`; `true` for bare switches). The returned manifest lists artifacts, triggered QC rules, `engine_warnings` and the effect table; use `medstat_read(path)` for any file. The Rscript command above remains valid without MCP.

- **Two raters** route to Cohen's kappa. The coefficient and its approximate large-sample standard
  error come from `vcd::Kappa`; the interval is the estimate plus or minus the normal quantile times
  that standard error and is **retained without truncation** to [-1, 1] (an out-of-bounds bound
  warns rather than being quietly clipped, because clipping hides how weak the estimate is).
- **`--scale ordinal` requires `--levels`.** The module never infers or alphabetises an ordered
  scale (`AG-04`). Linear weighted kappa is primary; quadratic is produced as a required sensitivity
  companion because it is systematically larger, and both are named in the drafted text so nobody
  can quietly report the bigger one. Weights on a nominal scale are refused.
- **Binary tables** additionally get PABAK, the prevalence index, the bias index (all from
  `epiR::epi.kappa(method = "fleiss")`) and both specific-agreement statistics. The epiR interval
  **never overwrites** the vcd interval: the two engines give materially different intervals for the
  same point estimate, so the engine is part of the estimand and each row names its own.
- **Three or more raters** route to Fleiss' kappa (`irr::kappam.fleiss`) with a **subject** bootstrap
  interval - subjects are the sampling unit, so subjects are what gets resampled. Fleiss is not a
  multi-rater Cohen: the chance models differ, and the drafted text says so.
- `--format wide | long | counts`. Counts input needs one row per declared cell, zeros included, so
  the tabulation is auditable.

### 2. Intraclass correlation - `--analysis icc`

```
Rscript skills/agreement/scripts/run_agreement.R \
  --analysis icc --input scores.csv --id-col patient_id \
  --rater-cols reader_1,reader_2,reader_3 --icc-model auto --same-raters true \
  --rater-population random --icc-definition agreement --icc-unit single \
  --outdir results/agreement --prefix imaging_score --labels labels.yaml
```

The design gate runs **before** the package is called and admits exactly the permitted forms:

| Declared design | Form |
|---|---|
| different raters per subject (`--same-raters false`) | ICC(1,1) / ICC(1,k) |
| same raters, `--rater-population random`, `--icc-definition agreement` | ICC(2,1) / ICC(2,k) |
| same raters, `--rater-population fixed`, `--icc-definition consistency` | ICC(3,1) / ICC(3,k) |
| same raters, `fixed` + `agreement` | refused unless `--icc-fixed-agreement-rationale` is supplied |

Anything absent or contradictory raises `MS_ICC_DESIGN_AMBIGUOUS` (`AG-10`). The engine is
`irr::icc`; `psych::ICC` is a documented constrained fallback used only for an exactly mapped
complete balanced matrix, and the fallback is recorded in the QC report, the Methods draft, and
provenance (`AG-17`). `single` and `average` are **different estimands** - changing the unit changes
the analysis identifier and the estimand hash. Koo and Li bands are printed as descriptive
conventions; when the confidence interval spans two bands the report describes the range rather than
picking one, and `--adequacy-threshold` (your own prespecified criterion) takes precedence over any
band.

### 3. Bland-Altman - `--analysis bland-altman`

```
Rscript skills/agreement/scripts/run_agreement.R \
  --analysis bland-altman --input methods.csv --id-col patient_id \
  --method-a-col device_a --method-b-col device_b --difference b-minus-a \
  --units mmHg --clinical-limit-lower -5 --clinical-limit-upper 5 \
  --outdir results/agreement --prefix device_comparison --labels labels.yaml
```

Exactly **one independent pair per subject**; a repeated identifier is a typed refusal, not a
silently mis-specified variance (`AG-12`). `--difference` has no default: the caller declares the
direction, and every table, axis, and sentence repeats it in words ("Auscultatory reference cuff
minus Oscillometric monitor"). The mean difference **and each limit of agreement** get a
normal-theory confidence interval, plotted as shaded bands.

**The clinical gate**: without both `--clinical-limit-lower` and `--clinical-limit-upper` the
analysis is descriptive, `AG-12` fires, and the words that assert the two methods can be substituted
for one another are blocked in every reader-facing artifact by a release scan. With both limits the
report compares the estimated limits *and their uncertainty* against the acceptable interval and
says "compatible with the prespecified limits" or that it is not - never a universal agreement
claim. Correlation and non-significant paired tests are deliberately not reported: they answer a
different question.

Difference-versus-mean trend, heteroscedasticity, influence, and normality are flagged as
exploratory diagnostics (`AG-13`). Nothing is auto-transformed and no proportional-bias adjustment
is applied, because either would silently change the estimand.

### 4. Outcome-misclassification bias analysis - `--analysis qba`

```
Rscript skills/agreement/scripts/run_agreement.R \
  --analysis qba --input outcome_counts.csv --format counts \
  --exposure-col exposure --outcome-col observed_outcome --count-col n \
  --exposed-level exposed --unexposed-level unexposed \
  --case-level case --noncase-level non-case \
  --mode probabilistic --differential false --validation validation_counts.csv \
  --simulations 10000 --seed 20260822 \
  --outdir results/agreement --prefix outcome_qba --labels labels.yaml
```

Three modes: `deterministic` (one scenario, and **no interval** - a single assumed pair of values
has no uncertainty to summarise, and the module refuses to manufacture one), `grid` (a plausible
range per parameter, reported as a range over assumptions, explicitly not a confidence interval),
and `probabilistic` (`--validation` counts become independent `Beta(TP+1, FN+1)` and
`Beta(TN+1, FP+1)` priors; medians and simulation intervals from `episensr::probsens`).

Parameters are always in the fixed order sensitivity-exposed, sensitivity-unexposed,
specificity-exposed, specificity-unexposed -- `--se-exposed`, `--se-unexposed`, `--sp-exposed`,
`--sp-unexposed` supply the single point value each needs for `deterministic` mode; `grid` mode
takes the range form of the same four instead (`--se-exposed-range lo,hi`,
`--se-unexposed-range lo,hi`, `--sp-exposed-range lo,hi`, `--sp-unexposed-range lo,hi`);
`probabilistic` mode takes neither and derives its priors from `--validation` instead. Each
supplied value is checked to lie in [0, 1] with `Se + Sp > 1` per stratum before the package is
called (`AG-14`). `--continuity-correction` accepts
only `none`: a scenario that would produce a non-positive corrected cell is **withheld and counted**
(`AG-15`), never rescued by adding 0.5. Above a 1% discard rate the run warns; above 20% the
probabilistic narrative is blocked.

Every adjusted value carries the sentence "This is a sensitivity analysis conditional on the stated
assumptions, not an estimate known to be the true effect", and the nondifferential assumption is
stated rather than assumed harmless - a wrong nondifferential correction can move an estimate
further from the truth than no correction at all.

## Labels are mandatory

`--labels` (YAML, JSON, or a two-column CSV) must cover every rater, method, category level,
exposure level, and outcome level that reaches a reader. A missing entry is fatal **before**
computation (`AG-03`), and a release scan re-checks every rendered artifact for leaked column names
and absolute paths before anything is published. Two optional reserved keys, `population` and
`measurement`, fill the estimand sentence; without them a generic fallback is used, never a raw
column name.

One trap worth knowing: YAML 1.1 reads bare `Yes:` and `No:` keys as booleans, and Yes/No is the
most common binary category pair in this field. The module recovers the literal spelling from the
file text, but quoting them (`"Yes": "Pressure injury"`) is clearer.

## Artifacts

For `--prefix study`, under `--outdir`:

```
tables/     study_effects.csv/.md                 the shared 20-column effect schema
            study_agreement_statistics.csv/.md    kappa route
            study_contingency.csv/.md             kappa route, declared order, no transposition
            study_rater_marginals.csv/.md         kappa route
            study_icc.csv/.md                     ICC route
            study_bland_altman.csv/.md            Bland-Altman route
            study_bland_altman_pairs.csv/.md      Bland-Altman route, per-subject
            study_qba_scenarios.csv/.md           QBA route
            study_qba_simulation_summary.csv/.md  QBA probabilistic mode
figures/    study_agreement_heatmap.png/.pdf      counts + row percentages, declared order
            study_bland_altman.png/.pdf           bias, limits, their CIs, zero, clinical limits
            study_qba_sensitivity.png/.pdf        scenarios, observed estimate, simulation interval
report/     study_methods.md, study_results.md    English drafts, numbers filled, table titles and
                                                  figure legends included
qc/         study_warnings.csv/.md                AG-01..AG-18 guardrail report
machine/    study_results.json                    the canonical object every artifact renders from
provenance/ study_spec.yaml, study_session.txt, study_manifest.csv
```

Only the artifacts relevant to the selected route are produced. Everything is written to a staging
directory under `--outdir` and promoted atomically on success; a failed run leaves nothing behind,
not even an empty directory.

## Interpretation notes

- **Name the scheme.** `--interpretation landis-koch` (default), `mchugh`, or `none`. Every label
  carries the caveat that interpretation bands are conventions, not universal clinical thresholds,
  and should be judged against measurement purpose, prevalence, consequences of disagreement, and
  the confidence interval.
- **No P value is printed next to a kappa.** The null hypothesis "kappa = 0" is almost never the
  clinical question, and printing its P value invites the "kappa was not significant" misreading.
  The test statistic remains in `machine/study_results.json`.
- **Read the paradox companions together.** PABAK is always `status = sensitivity`, never `primary`,
  and never appears without Cohen's kappa beside it.
- **An ICC is population-dependent.** It describes how well the measurement separates subjects in
  *this* sample's spread of true values, and does not transfer unchanged to a narrower population.
- **Nothing here is validity or accuracy.** If the question is how well a test detects a condition
  against a defensible reference standard, that is `diagnostic-accuracy`, not this module.

## Known limitations

1. **Repeated-measures and clustered Bland-Altman are refused**, not approximated. More than one
   pair per subject needs a different variance estimator and a separately reviewed estimand.
2. **Missing ratings are fatal** (`--missing fail` is the only accepted value). Silent complete-case
   deletion changes the analysed population without saying so; handle it deliberately upstream.
3. **The ICC route emits no figure.** The spec's artifact contract does not declare one, and this
   module does not emit undeclared artifacts. A reliability scatter plot is on the open-issues list.
4. **Bootstrap intervals for very sparse kappa tables** have not been coverage-validated by
   simulation, so `--ci-method analytic` remains the default even when the analytic bound leaves the
   parameter range (that case warns under `AG-06`).
5. **Correlated sensitivity and specificity draws are not supported.** The probabilistic mode draws
   them independently and says so; a dependence structure needs explicit specification.
6. **QBA is limited to a crude binary 2x2 table.** Exposure misclassification, adjusted regression,
   survival outcomes, non-binary outcomes, and multiple simultaneous error mechanisms belong to a
   broader bias-analysis module.
7. **Package availability differs by R library.** `vcd` (kappa), `irr` (Fleiss and the primary ICC),
   and `episensr` (QBA) are hard requirements for their routes; the module never installs a package
   and never reimplements a package's estimator. See `references/open-issues.md` for the currently
   observed split between the native and containerised libraries. The documented `psych` fallback on
   the ICC route keeps the estimand -- and therefore the estimand hash -- unchanged, but it is a
   different estimator, and the `AG-17` row says so: its point estimate and interval can differ from
   `irr::icc` on the same matrix.

## Citations

The full verified ledger is `references/citations.md` (32 entries, every PMID checked against title,
first author, journal, and year). The load-bearing ones:

- Landis JR, Koch GG. Biometrics 1977. PMID 843571. Interpretation convention.
- Byrt T, Bishop J, Carlin JB. J Clin Epidemiol 1993. PMID 8501467. PABAK, prevalence and bias index.
- Cicchetti DV, Feinstein AR. J Clin Epidemiol 1990. PMID 2189948. Resolving the kappa paradoxes.
- McHugh ML. Biochem Med 2012. PMID 23092060. Clinical interpretation guidance.
- Sim J, Wright CC. Phys Ther 2005. PMID 15733050. Kappa in reliability studies.
- Shrout PE, Fleiss JL. Psychol Bull 1979. PMID 18839484. ICC forms.
- Koo TK, Li MY. J Chiropr Med 2016. PMID 27330520. Selecting and reporting ICCs.
- Kottner J, et al. Int J Nurs Stud 2011. PMID 21514934. GRRAS reporting guideline.
- Bland JM, Altman DG. Lancet 1986. PMID 2868172; Stat Methods Med Res 1999. PMID 10501650.
- Lash TL, et al. Int J Epidemiol 2014. PMID 25080530. Good practices for quantitative bias analysis.
- Fox MP, Lash TL, Greenland S. Int J Epidemiol 2005. PMID 16172102. Probabilistic bias analysis.
- Johnson CY, et al. Epidemiology 2014. PMID 25120106. Wrong nondifferential assumptions.
