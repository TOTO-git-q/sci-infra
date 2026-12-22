---
name: medstat
description: >
  Route a clinical/epidemiological statistics question to the right specialist module in the
  medstat suite (34 modules, each a SKILL.md + validated R engine that produces publication-ready
  tables, figures, and drafted Methods/Results text with one command). Use this FIRST whenever
  someone asks a generic "how do I analyze this" / "which statistical method should I use" /
  "what's the right test" question about clinical, epidemiological, or health-checkup data, before
  reaching for any specific module or writing ad hoc R code. Also use it when someone names a
  study design or a paper's statistical section and it is not obvious yet which module that maps
  to - "写论文的统计部分", "帮我做统计分析", "这个数据该用什么方法", "怎么分析这批数据", "该做哪种模型",
  study-design planning questions, or a request that mixes several candidate methods ("should this
  be a spline or quartiles", "propensity score or just adjust for it", "is this mediation or
  interaction"). This module has NO engine of its own - it does not fit any model, ever - its only
  output is a routing decision (which module, which CLI command, why) plus, when useful, an ordered
  multi-module pipeline recipe. Trigger words: 该用什么统计方法, 选哪个模型, 怎么分析, 统计分析方案,
  study design help, which module, medstat, 套件, which skill do I need, model selection help,
  统计方法选择, 数据该怎么处理. Do NOT use this to actually run an analysis - once the mapping is
  confirmed, invoke the target module directly.
license: MIT
---

# medstat router - map the question to the module, not the other way around

This skill is a **map, not an engine**. It never fits a model, draws a figure, or writes a draft
itself. Its entire job is: read what the user is trying to do, name the ONE (or ordered handful
of) specialist module(s) in `src\medstat\skills\` that actually covers
it, and hand back the exact `Rscript` command to run. All 34 modules produce English-only output
(figures, tables, drafted text) even though this routing conversation may happen in Chinese.

**Before running anything**, confirm the mapping back to the user in one sentence: "This sounds
like a [module] question because [reason] - running `Rscript <module>/scripts/<runner>.R ...`."
If two modules could plausibly apply, name both, say which is primary, and why (see the
disambiguation trees in §2). If unsure of a module's exact flags, run
`Rscript <module>/scripts/<runner>.R --help` first rather than guessing.

---

## 1. Routing table - all 34 modules

| The question sounds like... | -> Module | CLI entry script |
|---|---|---|
| "shape of a dose-response curve", J/U/L-shaped, threshold, inflection point, non-linearity, 限制性立方样条, 拐点 - about to cut a continuous exposure into quartiles instead; `--engine gam` penalised spline second engine (penalised thin-plate regression spline, REML, EDF, 惩罚样条, GAM) | `rcs-analysis` | `scripts/run_rcs.R` |
| Building/auditing an NHANES-style `svydesign` (weights, strata, PSU), cycle pooling, lonely PSU, 复杂抽样设计, 调查权重 | `survey-design` | `scripts/run_survey_audit.R` |
| "Table 1", baseline characteristics table, SMD after PSM/weighting, 基线特征表 | `baseline-table` | `scripts/run_table1.R` |
| A fixed-rule, DESCRIPTIVE look at one continuous outcome's whole DISTRIBUTION with no model: prespecified group comparison on a fixed quantile grid (quantile differences, mean difference, SMD), direct or joint-stratum standardization to an external/frozen target population (mean, 0/1 proportion, distribution), weighted quantiles and CDF values with fixed per-person weights, small-cell suppression, optional stratified bootstrap with pointwise intervals, 分布比较 分位数差 分位网格 直接标准化 联合分层标准化 标准人群 固定权重 加权分位数 | `descriptive-distribution` | `scripts/run_descdist.R` |
| One continuous/categorical exposure -> one outcome, Model 1/2/3, quartile P for trend, subgroup forest + P for interaction, sensitivity menu - "Table 2"; also rate outcomes with person-time (`--offset`, IRR) and clustered binary outcomes (`--cluster`, GLMM/GEE); Cox with delayed entry / left truncation, age as the time scale (`--entry-time`; 左截断, 年龄为时间尺度); non-inferiority / equivalence framing of the Model 3 exposure contrast against a stated margin (`--ni-margin`, `--equivalence-margin`; 非劣效, 等效性, 界值); a binary (0/1) exposure, a categorical exposure with a reference level and optional informative-missing level, or a continuous exposure cut at pre-specified points (`--exposure-type`, `--exposure-ref`, `--exposure-cuts`; 分类暴露, 预设切点) | `assoc-workflow` | `scripts/run_assoc.R` |
| Population-level secular trend over calendar time/survey cycles, joinpoint, APC/AAPC, 人群时间趋势 | `trend-analysis` | `scripts/run_trend.R` |
| How much of an exposure-outcome effect is explained by an intermediate variable, NDE/NIE/CDE, proportion mediated, 中介分析 | `causal-mediation` | `scripts/run_mediation.R` |
| Missing values in an analysis variable, MICE, complete-case vs imputed comparison, 缺失数据 多重插补 | `missing-data` | `scripts/run_mi.R` |
| TWO binary exposures and one outcome, RERI/AP/SI, additive vs multiplicative interaction, 相加/相乘交互作用 | `interaction-analysis` | `scripts/run_interaction.R` |
| Two or more event types competing for the same follow-up time, cause-specific vs Fine-Gray, CIF, 竞争风险 | `competing-risks` | `scripts/run_cmprsk.R` |
| The SAME non-fatal event can happen to one person REPEATEDLY (HF/COPD/asthma hospitalisations, exacerbations, falls, seizures, stone episodes) and the question is the TOTAL event burden, not just time to the first: first + recurrent dual reporting, LWYY, negative binomial annualized rate, Andersen-Gill, PWP, WLW, joint frailty with a terminal event, MCF / Ghosh-Lin, 复发事件, 再发事件, 总事件数 | `recurrent-events` | `scripts/run_recur.R` |
| Composite endpoint whose components are RANKED by clinical importance (death > stroke > readmission > biomarker), win ratio / win odds / net benefit, DOOR probability, days-alive-and-free-of-X, the denominator is a PAIR of participants not person-time, 分层复合终点, 胜率比 | `hierarchical-endpoints` | `scripts/run_hce.R` |
| A hospital-acquired exposure that STARTS AFTER admission (pressure injury, nosocomial infection, delirium) vs in-hospital death/discharge, immortal-time bias, time-dependent Cox, excess length of stay, PAF, 时依暴露 住院获得 | `time-dependent-exposure` | `scripts/run_tde.R` |
| An exposure with a KNOWN DATE and an acute event, where each person serves as their OWN control: vaccine/drug safety risk windows (SCCS, SCRI), acute environmental triggers on event days vs control days (case-crossover), heat waves, air pollution episodes, 自对照病例系列, 病例交叉, 自身对照 | `self-controlled` | `scripts/run_selfctrl.R` |
| An outcome with THREE OR MORE categories: ordered (modified Rankin scale / mRS shift analysis, GOS, NYHA class, severity grades, Likert outcomes -> proportional odds / cumulative logit, Brant / nominal-effect test of the PO assumption, partial proportional odds) or unordered (discharge destination, subtype -> multinomial logistic, relative risk ratios), optionally with complex-survey weights for the ordinal route, plus marginally standardised predicted probabilities with a bootstrap interval, a factor-versus-score trend test, exposure-by-subgroup interaction tests with a forest plot, and E-values, ordinal logistic, 边际标准化预测概率, 趋势检验, 亚组交互检验, E值, 有序logistic, 比例优势模型, 累积logit, 多分类logistic, 无序多分类, mRS 位移分析, Brant 检验 | `ordinal-regression` | `scripts/run_ordinal.R` |
| A skewed continuous outcome (length of stay, hospital days, cost, biomarker level) where the question is the effect on the MEDIAN or the TAILS rather than the mean: quantile regression at tau = 0.5 or a grid (0.1-0.9), Model 1/2/3, bootstrap and cluster-bootstrap CI, survey weights with a PSU-cluster bootstrap, quantile process plot against the OLS mean, test of equal coefficients across tau, predicted quantiles, 分位数回归 中位数回归 住院天数 费用 偏态结局 | `quantile-regression` | `scripts/run_qreg.R` |
| Binary treatment vs one outcome, confounding by indication, PSM/IPTW/overlap weighting, Love plot, 倾向评分 | `propensity-score` | `scripts/run_ps.R` |
| Do two raters / two instruments / repeated measurements AGREE (not "is the test accurate"): Cohen/weighted/Fleiss kappa, PABAK, ICC, Bland-Altman limits of agreement, outcome-misclassification bias analysis, 一致性 kappa 组内相关 Bland-Altman | `agreement` | `scripts/run_agreement.R` |
| Longitudinal observational data, treatment decided/reconsidered at MULTIPLE time points, time-varying confounding affected by prior treatment, target trial emulation, MSM/IPTW, clone-censor-weight, grace period, sequential trials, 目标试验模拟 边际结构模型 | `target-trial` | `scripts/run_tte.R` |
| Building a diagnostic/prognostic clinical prediction model, nomogram, DCA, C-index, calibration, TRIPOD+AI, 列线图 预测模型; also `--compare-nested`: incremental discrimination of added term(s) over a base logistic model (delta AUC with DeLong CI, nested LRT, same rows), 增量判别 AUC增量 | `cpm-pipeline` | `scripts/run_cpm.R` |
| Finding data-driven subgroups/subtypes/phenotypes from several indicators at once, LCA/LPA/LCGA/GMM, 潜在类别分析 | `latent-class` | `scripts/run_lca.R` |
| Cox proportional-hazards assumption violated/in question, Schoenfeld residuals, RMST, landmark, time measured from a landmark or other origin (`--time-origin`; 时间起点), 非比例风险 | `survival-nonph` | `scripts/run_nonph.R` |
| The event is only known to lie BETWEEN two visits (seroconversion, HIV infection, caries, progression on imaging, screening cohorts; interval censoring, Turnbull NPMLE, icenReg semi-parametric PH, Weibull/lognormal AFT, midpoint-imputation sensitivity) OR participants enter late (left truncation, delayed entry, age as the time scale, prevalent cohorts), 区间删失, Turnbull, NPMLE, 左截断, 延迟进入, 年龄作为时间尺度, 筛查队列 | `interval-censored-survival` | `scripts/run_icsurv.R` |
| Same people measured >=2 times over time, "did group A change differently from group B", MMRM/LMM/GEE, GLMM for clustered binary/count outcomes (subject-specific OR/IRR, 广义线性混合模型, glmer), group x time interaction, 纵向分析 | `longitudinal-change` | `scripts/run_longitudinal.R` |
| Pooling a dose-response relationship ACROSS multiple published studies (one row per study per dose group), GL two-stage / Crippa one-stage, 剂量反应meta分析 | `dose-response-meta` | `scripts/run_drmeta.R` |
| "How many participants/events do I need", power analysis, 样本量计算 - any of 24 designs, including two-sample equivalence (TOST, 等效性), cluster-randomised trials (整群随机, design effect, ICC), repeated measures with baseline adjustment (重复测量样本量) and survival non-inferiority on the hazard ratio (非劣效 生存) | `sample-size` | `scripts/run_samplesize.R` |
| Two-sample summary-data Mendelian randomization, SNP-exposure/SNP-outcome instruments, IVW/Egger/weighted median/mode, 孟德尔随机化 | `mendelian-randomization` | `scripts/run_mr.R` |
| Pooling published studies' own effect sizes/event counts into ONE summary number (pairwise meta-analysis, or single-arm prevalence pooling), forest plot, I2, Egger's test, 荟萃分析 | `meta-engine` | `scripts/run_meta.R` |
| "How good is this test", sensitivity/specificity/PPV/NPV, ROC/AUC, Youden cutoff, STARD 2015, 诊断准确性 | `diagnostic-accuracy` | `scripts/run_diagacc.R` |
| A known intervention date on ONE summary time series, Bernal segmented regression, level/slope change, 中断时间序列 | `its-analysis` | `scripts/run_its.R` |
| A policy / programme / system change that hit SOME units and not others and there IS a comparison group: difference-in-differences (DiD, DID), event study with leads and lags, parallel trends / pre-trend test, two-way fixed effects (TWFE), staggered adoption (Callaway-Sant'Anna), placebo tests, wild cluster bootstrap for few clusters, policy evaluation with a control group, 双重差分, 倍差法, 事件研究, 平行趋势, 政策评估 对照组 (NOT synthetic control, regression discontinuity or IV: not implemented) | `did-analysis` | `scripts/run_did.R` |
| Comparing >=3 treatments at once via a network of trials, direct+indirect evidence, P-score/SUCRA, league table, 网状meta分析 | `network-meta` | `scripts/run_nma.R` |
| Diagnostic-test-accuracy (DTA) meta-analysis of ONE index test from per-study 2x2 counts (TP/FP/FN/TN): bivariate random-effects model (Reitsma), pooled sensitivity and specificity with between-study correlation, HSROC/SROC curve with confidence and prediction regions, pooled LR+/LR-/DOR, threshold effect, paired forest, one-covariate meta-regression, diagnostic accuracy meta-analysis, bivariate model, HSROC, SROC, pooled sensitivity, 诊断准确性meta分析, 双变量模型, 汇总ROC, 合并灵敏度 | `dta-meta` | `scripts/run_dtameta.R` |
| Cronbach's alpha / McDonald's omega / internal consistency of a multi-item scale or questionnaire (scale validation, reverse-scored items, alpha if item deleted, split-half), OR how a panel of continuous biomarkers inter-relates: correlation matrix + clustered heatmap, partial-correlation network, PCA with parallel analysis, KMO/Bartlett, EFA, one common latent (aging) axis vs several domains, 信度, 内部一致性, 量表验证, 因子分析, 主成分, 平行分析, 相关矩阵热图, 偏相关网络 | `corr-structure` | `scripts/run_corrstruct.R` |

---

## 2. Disambiguation trees for confusable families

### (a) The "meta" family - four different data shapes, do not conflate them

1. **One row per study, two arms, ONE pairwise comparison** (or single-arm prevalence pooling) ->
   `meta-engine`. This is the default "meta-analysis" reading of a vague request.
2. **One row per study PER DOSE GROUP, a continuous exposure gradient across studies** (e.g.
   "cups of coffee per day" categories, each study contributing several rows) -> `dose-response-meta`.
   The tell: the extraction table has more than 2 rows per study.
3. **Three or more treatments/interventions being compared through a network of trials** (direct
   AND indirect evidence) -> `network-meta`. The tell: more than 2 distinct treatment arms appear
   across the included trials, and the user wants a ranking or a league table.
4. **NOT COVERED by any of the above**: diagnostic-test-accuracy meta-analysis (bivariate
   sensitivity/specificity across studies, HSROC) - see §4 NOT-COVERED list.

If it is ambiguous whether something is "one pooled number" or "a dose-response gradient", ask
whether the exposure varies by ordered category within each study (-> `dose-response-meta`) or is
just exposed-vs-unexposed (-> `meta-engine`).

### (b) The "time" family - four different meanings of "change over time"

1. **A whole POPULATION's measure changes across calendar-time survey cycles, different people
   sampled each cycle** (e.g. NHANES 1999-2000 vs 2017-2018 obesity prevalence) -> `trend-analysis`.
2. **ONE known, exogenous intervention/policy hits a single summary time series** (a law taking
   effect, a system going live, one hospital/region's aggregate counts before/after) ->
   `its-analysis`. The tell: the interruption date is known in advance from the intervention's own
   history, not discovered by inspecting the outcome, and there is one series, not one row per
   person.
3. **The SAME people are measured more than once and the question is whether two or more GROUPS
   changed differently** (trial repeated endpoint, cohort repeated biomarker, pre/post/follow-up)
   -> `longitudinal-change`. The tell: a `--subject id` that repeats across timepoints.
4. **Time is a survival/time-to-event outcome itself** (how long until an event) -> not a "trend"
   question at all: use `assoc-workflow` (Cox model) for the basic exposure-outcome link,
   `survival-nonph` if the Cox PH assumption is in question, or `competing-risks` if more than one
   event type competes for the same follow-up time.
5. **The EXPOSURE itself starts at some point DURING follow-up** (a pressure injury, infection or
   delirium acquired after admission, a device placed on day 3) and the outcome is in-hospital
   death / discharge -> `time-dependent-exposure`. The tell: an exposure-onset TIME column, not a
   baseline 0/1. Treating such an exposure as a baseline variable is immortal-time bias; this
   module exists to show that bias on the same cohort and to report the corrected estimate.

**Self-controlled note for the causal family:** when the exposure has a known onset date and the
question is an ACUTE effect (days to weeks), the strongest design is often to compare each person
with themselves -> `self-controlled` (SCCS / SCRI / case-crossover). The tell: no control group is
needed at all - only cases with event dates and exposure dates. Distinct from `time-dependent-exposure`
(a cohort with between-person comparison) and from `its-analysis` (population-level series).

**Recurrent-event note for the survival family:** when the SAME non-fatal event can happen to one
person repeatedly (rehospitalisation, exacerbation, fall, seizure) and the question is the total
event burden -> `recurrent-events`, which reports first-event AND total-event analyses side by side.
The tell: a count of events per person, or a long file with several rows per id. Distinct from
`competing-risks` (different MUTUALLY EXCLUSIVE event types, each at most once) and from
`longitudinal-change` (repeated MEASUREMENTS, not repeated events). Death during follow-up is not
censoring there - it is a terminal event (joint frailty / Ghosh-Lin inside the module).

**Interval-censored / delayed-entry note for the survival family:** when the event is only known to lie BETWEEN two visits (a negative test at 12 months and a positive one at 18) or participants enter the risk set late (prevalent cohorts, age as the time scale) -> `interval-censored-survival` (Turnbull NPMLE with shaded intervals, icenReg / Weibull models, midpoint imputation shown only as a sensitivity analysis, Cox with delayed entry). The tell: an L/R pair of visit times instead of one event time, or an entry age column. If every time is EXACT (with ordinary right censoring) -> `survival-nonph` or `assoc-workflow` (the module refuses exact-only data and routes there, rule IC-05).

**Composite-endpoint note for the survival family:** if the components of a composite are treated as
equally important (time-to-first-event) -> the ordinary survival modules above; if the components are
RANKED by clinical priority and compared pairwise -> `hierarchical-endpoints` (win ratio family). The
tell: the paper reports wins/losses/ties over all treatment-control pairs, not events per person-time.

Quick test: "different people, same calendar clock" -> `trend-analysis`. "One known policy date,
one series" -> `its-analysis`. "Same people, repeated clock" -> `longitudinal-change`. "Time until
an event" -> the survival modules.

**ITS vs DiD:** a known policy date and a comparison group? Ask whether a comparison group exists. One series with no comparison -> `its-analysis`; treated units AND comparison units observed before and after (a panel of hospitals, regions or wards, one row per unit and period) -> `did-analysis`. The tell: a treated/untreated indicator or a unit-specific adoption date. Staggered adoption (different units start at different times) is a DiD design with its own estimator, not several ITS analyses.

### (c) The "causal" family - four different questions that all sound like "control for X"

1. **A third variable confounds the exposure-outcome link because people were not randomly
   assigned to exposure (confounding by indication)** and the exposure is BINARY -> `propensity-score`
   (matching/IPTW/overlap weighting). If the exposure is continuous, plain covariate adjustment in
   `assoc-workflow` (or `rcs-analysis` for its shape) is the usual route instead.
2. **A variable sits on the causal pathway BETWEEN exposure and outcome and the question is how
   much of the effect it explains** -> `causal-mediation`. Never adjust for a suspected mediator
   inside `assoc-workflow`'s covariate list to "control for" it - that answers a different question
   (direct effect, not total effect) and needs `causal-mediation`'s NDE/NIE decomposition instead.
3. **Genetic variants are used as instruments to estimate a causal effect robust to unmeasured
   confounding** -> `mendelian-randomization`. The tell: SNP-exposure and SNP-outcome summary
   statistics, not individual-level covariates.
4. **The question is whether an exposure's EFFECT differs by/depends on a second exposure or
   modifier (not who selected into which group)** -> `interaction-analysis` (two binary exposures,
   RERI/AP/SI) or `assoc-workflow --subgroups` (one pre-specified categorical modifier, P for
   interaction only, no additive-scale measures). Use `interaction-analysis` specifically when the
   question is about biological/additive-scale synergy between two exposures, not just "does the
   effect differ across a subgroup."

**Longitudinal treatment note for the causal family:** if treatment is decided ONCE at baseline ->
`propensity-score`; if treatment is reconsidered at two or more decision times and time-varying
confounders are affected by prior treatment (ICU daily decisions, repeated prescribing) ->
`target-trial` (MSM-IPTW / clone-censor-weight / sequential trials). The tell: a per-period
treatment column, not a single baseline 0/1. `target-trial` refuses baseline-only exposures and
routes them back to `propensity-score`.

### (d) Prediction vs association

- **"Does X predict/associate with Y, and by how much, adjusted for confounders"** -> `assoc-workflow`
  (or `rcs-analysis` for the exposure's shape). The deliverable is an adjusted effect estimate
  (OR/HR/beta) with a causal or associational interpretation in mind.
- **"Build a model that predicts an individual's risk/diagnosis, and tell me how well it
  discriminates and calibrates"** -> `cpm-pipeline`. The deliverable is a model users apply to a
  NEW individual (nomogram, C-index, calibration, DCA), not an adjusted effect estimate for one
  exposure. If someone asks for "a nomogram" or "predicted probability of Y", it is `cpm-pipeline`
  even if the underlying fit looks like the same kind of regression `assoc-workflow` would run.
- **"Is the exposure's effect on the MEDIAN (or the 90th percentile) different, for a skewed continuous outcome - length of stay, cost, a biomarker?"** -> `quantile-regression`. The tell: the outcome is right-skewed and the reader wants a median or tail difference; if the question is about the MEAN of a roughly symmetric outcome -> `assoc-workflow --model linear`.

### (e) Subtypes/phenotypes

**Finding groups from SEVERAL indicators at once with no single continuous exposure driving it**
(a symptom/comorbidity/biomarker profile, or a set of longitudinal trajectories) -> `latent-class`.
Not k-means/hierarchical clustering relabeled as "latent classes" - `latent-class` is model-based
(likelihood, posterior probability, entropy/APPA/BLRT machinery) and explicitly is not a wrapper
around distance-based clustering. If someone already has ONE pre-specified categorical grouping
variable in hand (not discovered from data), that is just a subgroup - use `assoc-workflow
--subgroups`, not `latent-class`.

---

## 3. Standard multi-module pipelines

### 3.1 The NHANES-style observational paper (quantitative Results section)

```
survey-design   ->  baseline-table  ->  assoc-workflow  ->  rcs-analysis (handoff)
(build+audit        (Table 1, using     (Table 2: Model      (dose-response shape
 svydesign)          the audited         1/2/3 + quartile     figure for the same
                     design)             trend + subgroup     exposure, if the
                                         forest)               paper wants one)
```
Each step re-uses the **survey design fields** the previous step established, not its output
object: audit the `--weights`/`--svy-strata`/`--svy-psu` triple once in `survey-design`, then pass
that same triple to `baseline-table` and `assoc-workflow` - each re-declares the three flags and
rebuilds `svydesign()` from the raw CSV itself; no downstream module accepts the `_design.rds`
file `survey-design` writes (that `.rds` is for your own R code, see `survey-design/SKILL.md`
Step 3). The same exposure/outcome/covariate set typically feeds `rcs-analysis`. If any analysis
variable has missing values worth a sensitivity table, insert `missing-data` between
`survey-design` and `baseline-table`.

### 3.2 The clinical prediction model paper

```
sample-size  ->  cpm-pipeline
(pmsampsize      (single shared model driving nomogram +
 a priori N)      C-index + calibration + DCA + bootstrap
                  internal validation, TRIPOD+AI self-check)
```
Run `sample-size --design prediction_model --pm-args 'type=b;parameters=30;cstatistic=0.78;prevalence=0.2'` (Riley et al. criteria; the valid design name is `prediction_model`, there is no `cpm` design) before data collection or before finalizing
the predictor list, then hand the agreed predictor count into `cpm-pipeline`.

### 3.3 The meta-analysis paper

Search strategy, screening, and data extraction happen OUTSIDE this suite (in a reference manager
/ systematic-review tool, not a medstat module). Once the extraction table exists (one row per
study, or one row per study per dose group):

```
extraction table (external)  ->  meta-engine        (pairwise: one comparison)
                              or  dose-response-meta  (a dose gradient across studies)
                              or  network-meta         (>=3 treatments, direct+indirect evidence)
```
These three are alternatives dispatched by data shape (§2a), not a chained pipeline - pick one
per project, not all three.

### 3.4 The propensity-matched cohort paper

```
baseline-table (unmatched)  ->  propensity-score  ->  baseline-table (matched, SMD only, no P)
```
Run `baseline-table` once before matching (unadjusted comparison) and once after, on the matched/
weighted sample with `--smd` and no P-values (CONSORT/STROBE convention for balance tables).

---

## 4. NOT covered by this suite - nearest alternative

| Not covered | Why | Nearest alternative here |
|---|---|---|
| Kaplan-Meier survival curves with a number-at-risk table, median survival with CI (NR when not reached), survival at 1/3/5 years, log-rank test (Peto-Peto companion), crude Cox HR, event counts / person-time / incidence rates, Kaplan-Meier, log-rank, median survival, number at risk, 生存曲线, 中位生存时间, log-rank 检验, 风险人数表 | `survival-nonph --primary descriptive` | `scripts/run_nonph.R --primary descriptive` |
| Univariate-to-multivariable risk-factor screening table | `assoc-workflow` fits pre-specified Model 1/2/3 covariate sets, not automatic variable screening or a risk-factor selection table | `assoc-workflow` for a pre-specified exposure and adjustment sets; choose covariates on substantive grounds |
| Paired t, signed-rank, McNemar, or other matched-pair test family - NOW COVERED for two time points (配对t检验, 符号秩检验, McNemar, 前后对比, 自身前后) | `baseline-table` has a separate paired / pre-post route: paired t or Wilcoxon signed-rank (Hodges-Lehmann difference) per continuous variable, McNemar (exact binomial below 10 discordant pairs) per binary variable, Bowker for more than two levels; QC BT-24 (fewer than 10 pairs, blocking) and BT-25 | `baseline-table` with `--paired-by ID --time-var T --time-levels pre,post` (long format) or `--paired-wide 'pre_col=post_col;...'` (wide format). Not covered: complex survey designs (refused, MS_NOT_IMPLEMENTED), more than two time points, Friedman / Cochran's Q / repeated-measures ANOVA - use `longitudinal-change` for those |
| Cochran-Armitage or Jonckheere trend test across ordered groups - NOW COVERED (趋势检验, Cochran-Armitage, Jonckheere) | `baseline-table` adds a `P for trend` column next to the ordinary P: Cochran-Armitage (binary), Jonckheere-Terpstra (continuous), linear-by-linear association (categorical, more than two levels), and a design-based Wald test of the group score under a survey design; temporal trends stay with `trend-analysis` | `baseline-table` with `--strata G --trend-test --strata-order a,b,c` (at least 3 ordered levels; the order is mandatory) |
| Ordinal or multinomial logistic regression - NOW COVERED | `assoc-workflow` stays binary-only; three-or-more-category outcomes have their own module | `ordinal-regression` (proportional odds with PO checks and partial PO, multinomial RRR, survey-weighted proportional odds). Not covered inside it: multinomial under complex survey design, random-effects ordinal models, adjacent-category and continuation-ratio models |
| Cronbach's alpha or scale reliability - NOW COVERED | `agreement` evaluates agreement among raters or methods, not internal consistency of questionnaire items; scale reliability has its own module | `corr-structure` (`--mode reliability`: alpha with Feldt or bootstrap interval, McDonald's omega, split-half, item-total statistics). Not covered inside it: ordinal (polychoric) alpha and omega, confirmatory factor analysis, item response theory |
| MRMC (multi-reader, multi-modality) reader studies | Different unit of analysis (reader x case x modality), not in any module's scope | `diagnostic-accuracy` covers single-index-test accuracy only; MRMC needs a dedicated package (e.g. `RJafroc`) outside this suite |
| Diagnostic-test-accuracy (DTA) meta-analysis, bivariate/HSROC across studies - NOW COVERED | Out of scope for both `meta-engine` and `diagnostic-accuracy` | `dta-meta` (bivariate random-effects model via mada::reitsma with the lme4 exact-binomial GLMM as cross-check or fallback, HSROC curve with confidence and prediction regions, pooled LR+/LR-/DOR, threshold-effect check, one-covariate meta-regression). Not covered inside it: comparative accuracy of several tests, multiple thresholds per study, Deeks funnel test, imperfect reference standards |
| Bayesian network meta-analysis (gemtc/rjags/BUGSnet/multinma) | `network-meta` is frequentist-only (netmeta); JAGS not available on this machine | `network-meta` (frequentist P-score/SUCRA) as the closest available answer |
| Individual-participant-data (IPD) meta-analysis | All meta modules here consume aggregate/study-level data only | None in-suite; would need a one-stage mixed-model approach built from scratch |
| Ecological / spatial statistics (disease mapping, spatial autocorrelation, areal regression) | No module models spatial structure | None in-suite |
| One-sample Mendelian randomization (individual-level data, single cohort) | `mendelian-randomization` is two-sample summary-data only | None in-suite; flag as a gap |
| MR-PRESSO / contamination-mixture pleiotropy detection | Explicitly out of scope for `mendelian-randomization` | `mendelian-randomization`'s own MR-Egger intercept + Steiger diagnostics as the closest available answer |
| Live GWAS database queries (OpenGWAS/IEU) | `mendelian-randomization` is local-data mode only | User must pull SNP-exposure/SNP-outcome tables themselves before handoff |
| Sample size for stepped-wedge or cross-over cluster trials, ratio-scale (relative risk / geometric-mean ratio) equivalence, kappa/ICC agreement, or an accrual-window survival design (parallel cluster-randomised, TOST-equivalence on a difference, repeated-measures ANCOVA and survival non-inferiority sizing ARE covered by `sample-size`) | `sample-size` wraps parallel-group, fixed-sample designs only; those layouts need a dedicated variance model | None in-suite for stepped-wedge/cross-over layouts (the `cluster_*` design effect assumes a parallel design and must not be reused for them); for ratio-scale equivalence and kappa/ICC the verified packages to wrap are listed in `sample-size/references/formulas.md` |
| Post-hoc/observed power on a completed study | Structurally excluded by design (a discredited practice - Hoenig & Heisey 2001) | `sample-size` only ever solves for N given pre-specified alpha/power, never the reverse |
| Adaptive/group-sequential re-estimation of a trial already underway | Different, more specialized problem | None in-suite |
| Synthetic control, regression discontinuity, instrumental-variable designs for policy evaluation | `did-analysis` covers difference-in-differences and event studies only (a comparison group with parallel trends); the other quasi-experimental designs are not implemented | `did-analysis` as the nearest answer when a comparison group exists; `its-analysis` for one series |
| Choosing WHICH test/design to use before any data exists (pure study-design consulting with no downstream module) | This router maps questions to modules; it does not replace a statistician's design consult | Use this router's disambiguation trees as a starting point, but treat genuinely novel designs as outside all 34 modules |
| How several biomarkers inter-relate - one common latent/aging axis vs several distinct domains, correlation-matrix heatmap, partial-correlation network, PCA/EFA common-factor test - NOW COVERED | Out of scope for the modules that fit exposure-outcome models | `corr-structure` (`--mode structure`: clustered heatmap, partial-correlation network, PCA with parallel analysis, KMO/Bartlett, EFA, one-factor versus k-factor comparison). Not covered inside it: structural equation models, regularised (graphical lasso) networks |

---

## 5. Operating instructions for the assistant reading this skill

1. **Always confirm the mapping in one sentence before running anything**: name the module, the
   reason, and the exact command. Do not silently invoke a module the user has not seen named.
2. **If two modules could apply**, say both, name the primary one, and give the one-line reason
   from §2 that decides between them (do not just list options and ask the user to pick blind).
3. **Never invent a capability.** Every routing claim in §1 and every "use this whenever..." claim
   traces to that module's own SKILL.md description. If a request does not clearly match any row
   in §1 or any NOT-COVERED row in §4, say so explicitly rather than forcing it into the closest
   module.
4. **When unsure of a module's exact flags**, run `Rscript <module>/scripts/<runner>.R --help`
   first rather than guessing at argument names - every module's runner supports `--help`.
5. **This skill has no engine.** It never calls `Rscript` on its own behalf, never fits a model,
   never produces a figure or table. Its only output is a routing decision (module name(s), CLI
   command, and, when the request spans a pipeline, the ordered recipe from §3).
6. **Bilingual triggers**: the user works in both English and Chinese. Recognize the Chinese
   vocabulary embedded in each module's own trigger-word list (see each module's SKILL.md) as well
   as the English terms in §1 - do not require the user to restate a Chinese question in English
   before routing it.

---

## 6. Labels: what each module accepts

Reader-facing display names (for exposure/outcome/covariate/group columns and their levels,
substituted into drafted Methods/Results/table/figure text) use **five different flag
conventions** across the suite - there is no single shared `--labels` syntax yet. Verified
against each module's own `--help` (2026-09-02); do not guess a module's label flags from another
module's SKILL.md or from this table alone - re-check with `--help` if a run rejects a flag.

| Module | Flag(s) | Syntax example |
|---|---|---|
| `baseline-table` | `--labels`, `--labels-file`, `--level-labels`, `--weight-label` | `--labels 'age=Age, years;bmi=BMI'` \| `--labels-file labels.csv` (CSV columns `variable,label`) \| `--level-labels 'sex:m=Male,f=Female;stage:1=I,2=II'` \| `--weight-label 'NHANES sampling weight'` |
| `assoc-workflow` | `--labels`, `--labels-file` | `--labels 'bmi=Body mass index;htn=Hypertension'` \| `--labels-file labels.csv` (CSV columns `variable,label`) |
| `competing-risks` | `--labels`, `--labels-file`, `--event-labels` | `--labels 'age=Age, years'` \| `--labels-file labels.csv` (CSV columns `variable,label`) \| `--event-labels '1=CVD death,2=Non-CVD death'` labels event CODES, kept deliberately separate from `--labels`'s column labels |
| `recurrent-events` | `--labels` (mandatory - no default), `--outcome-label`, `--outcome-plural`, `--period-label` | `--labels labels.csv` OR `--labels 'a=A;b=B'` - one flag, either a CSV path or an inline `key=value;key=value` string; the inline form also accepts `column:level` keys for per-level labels (module SKILL.md Step 4) \| `--outcome-label 'HF hospitalisation' --outcome-plural 'HF hospitalisations'` |
| `rcs-analysis` | `--exposure-label`, `--outcome-label`, `--covar-labels` | `--exposure-label 'BMI, kg/m2' --outcome-label Hypertension --covar-labels 'Age, years,Sex,Smoking status'` (comma-separated, same order and count as `--covars`) |
| `meta-engine` | `--outcome-label` (mandatory - no default, `MS_MISSING_LABEL`), `--exposure-label`, `--group-e`, `--group-c`, `--covariate-labels`, `--subgroup-level-labels` | `--outcome-label 'All-cause mortality' --group-e Treatment --group-c Placebo --covariate-labels 'age=Mean age,region=Region'` |

When a pipeline in §3 chains two modules, re-supply labels in the downstream module's own dialect
- carrying one module's `--labels` string into another module's command verbatim will not work.
