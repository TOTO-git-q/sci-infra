# Methods 措辞模板 · Reporting templates

`*_methods_snippet.md` 是 `run_survey_audit.R` 自动生成的，数字已经从被审计的 `design`/`audit`
对象里取出来，不需要手填。这份文件是给你**手写**或**核对**同一类句子时用的模板底稿——
逐字来自 `research/phase2/P0-survey-design.md` §8.3，与
`skills/survey-design/scripts/survey_report.R::.sd_methods_paragraphs_en()` 实际产出的段落一一对应。

## 什么时候不能直接抄引擎输出

引擎的段落是"能自动填的都填好了"，但两类内容它永远不知道，需要你自己接上：

1. **暴露/结局/协变量的名字**——`survey-design` 只管设计构造，不知道你接下来要拟合什么模型，
   所以 "restricted to N participants with complete data on **exposure/outcome/covariates**"
   这半句需要你自己把 `{{exposure}}/{{outcome}}/{{covariates}}` 换成真实变量名，引擎只给出
   `n_unweighted`、`domain_desc` 这两个数字。
2. **软件版本声明**——引擎不知道你最终用了哪些 R 包做后续分析，`survey_weighting_statement()`
   给的是通用句（"come from the same weighted model"），完整的软件声明句请用
   `_shared/scripts/report_engine.R` 的 `software_statement(c("survey", ...))`。

## 单周期，仅访谈/体检变量（引擎自动产出，§8.3 原句，仅当 strata 与 PSU 都提供时）

> Analyses incorporated the NHANES {{component}} sample weight ({{weight_var}}), accounting for
> the survey's stratified, multistage probability sampling design (strata: {{svy_strata}};
> primary sampling units: {{svy_psu}}; nest = {{nest}}). Variance estimation used Taylor series
> linearization.

`{{component}}` 由权重列名的 NCHS 命名规范推出（`WTINT*` -> interview，`WTMEC*` ->
examination (MEC)，`WTSAF*` -> fasting subsample，...），逻辑复刻自
`_shared/scripts/survey_design.R::weight_advisor()` 的 `label_weight()`，但这里只用于生成
Methods 短语，不参与权重推荐决策。只有 `wv` 匹配 NCHS 已知前缀（`WTINT*`/`WTMEC*`/`WTSAF*`/
`WTSOG*`/`WTDRD1`/`WTDR2D`/`WTPH*`）才会写成"NHANES ..."；其它 `WT*` 列名（比如 KNHANES 的
`wt_tot`）一律写成通用的"sampling weight"，不猜测数据来源。

**`--svy-strata`/`--svy-psu` 没有同时提供时，这句话不会这样写。** 引擎只描述实际拿到的设计要素
（比如只有 strata 时写"using the stratification variable (...) for variance estimation"），绝
不会先说"accounting for the survey's stratified, multistage ... design"再在括号里承认
"not supplied"——早期版本这样写过，是自相矛盾的编造，已经修掉（见
`tests/audit-resolution.md` GAP-1）。同理，段末"All estimates incorporate the complex survey
design (sampling weights, strata, and primary sampling units) ..."这句通用收尾句只在 strata
与 PSU 都提供时才会出现；否则引擎写一句只提权重、明确说明缺了什么设计信息的等效句子。

## 跨 N 个 2 年周期合并

> Data from the {{cycle_list}} NHANES cycles were combined (N = {{N}} cycles). The
> {{component}} sample weight for each cycle was multiplied by its NCHS combining-cycles
> coefficient ({{coef_list}}) to construct the pooled analytic weight, following NCHS
> combining-cycles guidance rather than averaging the raw per-cycle weights.

`{{coef_list}}` 对 N 个标准 2 年周期永远是 `1/N`（`cycle_merge_coefficients()` 的
`span_i / sum(span)` 公式退化到这个特例）；不要在文字里省略这句话直接写"weights were
combined"——审稿人（PLOS Biology 2025 社论，PMID 40338847）明确批评过这种"够用但经不起追问"的
写法，见 `research/phase2/P0-survey-design.md` §8.2 的两个反例。

## 命中 2017-March 2020 特例

> Because the 2017-March 2020 cycle represents 3.2 years of data collection interrupted by the
> COVID-19 pandemic, cycle-specific weights were rescaled before pooling with the
> {{prior_cycle}} cycle: {{coefficient_detail}}. Coefficients follow NCHS guidance (Akinbami et
> al., Vital Health Stat 2(190), 2022; PMID 35593699). The 2017-2018 and 2019-March 2020
> components of the pre-pandemic file were not analyzed or compared separately, consistent with
> NCHS guidance that the 2019-March 2020 portion does not represent a defined population on its
> own.

**这句话里"没有分开分析/比较 2017-2018 与 2019-March2020"不是可选修饰，是硬性合规声明。**
如果你的分析确实把 `2019-2020` 当独立周期传给了 `--cycle-var`，`build_design()` 在构造阶段就会
直接 `stop()`（`MS_CYCLE_FORBIDDEN_SPLIT`），根本不会跑到这一步生成文字——这份模板只会在合法
用法下出现。

## 亚组 / 域分析

> Subgroup analyses were conducted using the subset() method on the full survey design object
> (domain: {{domain_desc}}) rather than by restricting the underlying dataset, so that the
> stratum and PSU structure of excluded observations was preserved for variance estimation.
> Design degrees of freedom were recomputed for this domain (df = {{design_df}}).

`{{design_df}}` 必须是 `degf(subset(design, ...))` 的结果，不能沿用全样本的 df——
`audit_design()` 已经强制了这一点（`design_df` 字段永远对当前传入的 `design` 对象重算），
所以这句里的数字保证不会是全样本值。

`{{domain_desc}}` 的来源：给了 `--domain-label` 就直接用它；没给的话，`--complete-vars`
会用 `--var-labels`（缺项时退化成把列名下划线换成空格）自动拼一句"complete data on ...";
一个裸的 `--domain EXPR`（没有 `--domain-label`）不会把 R 表达式原样印进这句话，而是写
"the analytic subgroup" 加一条 `<!-- TODO -->` 注释标出原始表达式，等你自己补一句人话
描述——绝不直接暴露 `complete.cases(...)`/裸表达式这类代码字面量给审稿人看。

## 内部 QC 诊断不进 Methods

`implied_population_total`（隐含总体量对 `--known-pop-total` 的核对）和 `weight_advisor()`
交叉核对这两段，不出现在 `## Methods (English)` 里——即便审计整体 PASS 也一样。
`run_survey_audit.R` 把它们放进草稿末尾单独的 `## Design QC notes (not for the manuscript)`
小节。这是分析者自查用的，不是投稿正文——如果这里的发现值得披露，自己另外写一句人话放进
Methods/Limitations，不要整段照抄。

## 多重插补 × 复杂抽样

> Missing data were multiply imputed (M = {{n_imputations}} imputed datasets). The survey
> design was reconstructed within each imputed dataset (svydesign() applied to each member of
> an imputationList) rather than averaged or stacked beforehand; estimates from models fit
> within each design should be pooled across imputations using Rubin's rules (MIcombine()).

## Lonely PSU 披露句（引擎在检出时自动追加）

> At least one stratum in this design/domain contained a single primary sampling unit after
> weighting ({{lonely_n}} stratum/strata). Sensitivity of the standard error of the estimated
> population total (svytotal(~1), a design-only probe, not any analysis estimate) to the five
> documented survey.lonely.psu settings (fail/remove/adjust/average/certainty), crossed with
> survey.adjust.domain.lonely, is reported in {{prefix}}_lonely_psu_sensitivity.csv (SE ratio
> {{se_ratio}}x across settings for this population-total probe); this analysis used
> survey.lonely.psu = 'adjust' unless stated otherwise. Re-run this sensitivity check on the
> actual analysis variable(s) before citing a specific ratio for those estimates.

这句话不是可有可无的免责声明——`research/phase2/P0-survey-design.md` §2.2 的实测显示不同
`lonely.psu` 设置下 `svymean(~bmi)`（一个真实分析变量）算出的 SE 能差到 3 倍（0.175694 到
0.538028）。只要 `lonely_psu_count > 0`，这句话就必须出现在投稿的 Methods 里，附上 SE 比值和
CSV 引用，而不是挑一个"能跑通"的设置就假装没这回事。**但引擎草稿里那个 SE 比值算的是
`svytotal(~1)`（一个常数的加权总体估计，仅作探针用，不是任何分析变量），波动幅度经常明显偏离
上面这个约 3 倍的真实变量参照（实测过 5-14 倍）——句子本身已经点名这是"population-total
probe"，不要在改写时把这个限定语删掉，也不要把这个数字当成你自己结局变量的精度来引用。

## 中文对应版

`survey_report.R::.sd_methods_paragraphs_cn()` 产出对应的中文段落，句式结构和上面英文模板一一
对应（不是逐字翻译，遵循中文流行病学论文自己的措辞习惯，与 `rcs-analysis` 的
`methods_cn()`/`results_cn()` 是同一处理原则——见 `_shared/docs/report_engine.md`"内省"一节的
说明：中文稿不走模板槽位，是专门手写的函数）。默认草稿语言是英文，中文/双语要显式传
`--lang cn` 或 `--lang both`。
