# 报告与措辞模板（RCS）

> 这是 `rcs-analysis` skill 的"确切措辞"参考书。SKILL.md 讲**该怎么做**，这份文件给**该怎么写**。
>
> 使用前提：`scripts/run_rcs.R` 已经跑完，`out/<prefix>_draft.md` 和 `out/<prefix>_results.json` 已经存在。
> 引擎生成的草稿已经把数字填好了；这份文件的作用是（a）给引擎没覆盖的段落（亚组、摘要、讨论）提供成句模板，
> （b）在你手改草稿时守住措辞底线，（c）告诉你每个占位符的数字该去哪个字段取，**不要手抄**。
>
> 素材来源：11 篇 2019–2025 高影响实证论文（PMID 见 §6 与 §8）、Discacciati et al. IJE 2025;54(4):dyaf088
> (PMID 40527479)、以及中文圈 EmpowerStats/Zstats 流水线的实际产物格式。凡标注「未核实」的条目，
> 转述时请保留该标记。

---

## 目录

- [0. 先读这三条](#0-先读这三条)
- [1. 占位符约定](#1-占位符约定)
- [2. Methods 段模板](#2-methods-段模板)
  - [2.1 六个必写要素](#21-六个必写要素审稿人逐条对照)
  - [2.2 Cox 版（默认）](#22-cox-版默认)
  - [2.3 Logistic 版](#23-logistic-版)
  - [2.4 Linear 版](#24-linear-版)
  - [2.5 追加段：Poisson / 复杂抽样 / 亚组 / 敏感性分析](#25-追加段poisson--复杂抽样--亚组--敏感性分析)
  - [2.6 占位符逐条填写说明](#26-占位符逐条填写说明methods)
- [3. Results 段模板](#3-results-段模板)
  - [3.1 三段式骨架](#31-三段式骨架)
  - [3.2 非线性阳性 · U 形](#32-非线性阳性--u-形)
  - [3.3 非线性阳性 · L 形 / 饱和](#33-非线性阳性--l-形--饱和)
  - [3.4 非线性阳性 · J 形 / 反 J 形](#34-非线性阳性--j-形--反-j-形)
  - [3.5 非线性阴性](#35-非线性阴性)
  - [3.6 亚组 / 分层曲线](#36-亚组--分层曲线)
  - [3.7 阈值不显著的降调句](#37-阈值不显著的降调句必备)
  - [3.8 RCS 与阈值分析结论不一致时的解释段](#38-rcs-与阈值分析结论不一致时的解释段)
  - [3.9 摘要（Abstract）句与三条禁令](#39-摘要abstract句与三条禁令)
- [4. 图注模板](#4-图注模板)
  - [4.1 八要素自检清单](#41-八要素自检清单)
  - [4.2 单曲线完整型](#42-单曲线完整型)
  - [4.3 分层 / 亚组曲线](#43-分层--亚组曲线)
  - [4.4 亚组森林图](#44-亚组森林图)
  - [4.5 补充材料图：绝对风险 / 结点敏感性](#45-补充材料图绝对风险--结点敏感性)
- [5. 阈值效应表模板](#5-阈值效应表模板)
  - [5.1 skill 实际输出的列结构](#51-skill-实际输出的列结构threshold_table)
  - [5.2 排成三线表的推荐版式](#52-排成三线表的推荐版式)
  - [5.3 文献中的三种变体](#53-文献中的三种变体)
  - [5.4 表注模板](#54-表注模板)
  - [5.5 行标签同义词对照（反向解析用）](#55-行标签同义词对照反向解析用)
- [6. 形状词汇表](#6-形状词汇表)
- [7. 效应量措辞规则](#7-效应量措辞规则)
- [8. 禁止清单：10 个真实文献错误](#8-禁止清单10-个真实文献错误)
- [9. 这些数字从哪里来](#9-这些数字从哪里来)

---

## 0. 先读这三条

1. **数字不许手抄。** 每个 `[ ]` 占位符在 `_results.json` 里都有对应字段（映射见 §9）。
   估计值一变就重跑 `run_rcs.R`，不要在 Word 里改数字。
2. **中英不是互译。** 英文段是投稿正文，中文段是中文期刊正文 / 组会自检稿。两边各自成句，
   句式不同是正常的（中文圈的"阈值效应分析"话术在英文里对应 threshold effect analysis，
   但中文习惯把拐点写进结论，英文期刊不允许——见 §3.7）。
3. **引擎已经写好的别重写。** `_draft.md` 的 `## Methods (English)` / `## Results (English)` /
   `## Figure legend (English)` / `## 方法（中文）` / `## 结果（中文）` 五节是从拟合对象生成的，
   方向词、百分比、结点数与百分位都不会自相矛盾。这份文件覆盖的是引擎**没有**生成的部分：
   亚组段、摘要句、讨论段、表注、以及需要人工判断的降调措辞。

---

## 1. 占位符约定

| 占位符 | 含义 | 例 |
|---|---|---|
| `[EXPOSURE]` | 暴露变量的**论文用名**（不是列名） | serum vitamin C；BMI；TyG index |
| `[OUTCOME]` | 结局的论文用名 | all-cause mortality；hypertension |
| `[UNIT]` | 暴露的单位 | mg/dL；kg/m² |
| `[N_KNOTS]` | 结点数 | 4 |
| `[KNOT_PCT]` | 结点百分位列表（个数必须 = `[N_KNOTS]`） | 5th, 35th, 65th, and 95th |
| `[KNOT_VALUES]` | 结点在原始刻度上的取值 | 19.2, 23.4, 27.1, 34.8 |
| `[REF]` | 参考值数值 | 24.5 |
| `[REF_BASIS]` | 参考值的选择依据 | the median；the guideline threshold of 25 kg/m² |
| `[COVARS]` | **逐条列出**的调整变量 | age, sex, race, education, smoking |
| `[K]` | 拐点（inflection point）数值 | 8.97 |
| `[K_CI]` | 拐点的 95% CI | 8.41 to 9.62 |
| `[EFF]` | 效应量缩写：HR / OR / RR / β | HR |
| `[EFFW]` | 效应量全称 | hazard ratio |
| `[STRATIFIER]` | 分层变量 | sex；diabetes status |
| `[SW]` | 软件与版本 | R 4.6.0 |

- 方括号里的内容**全部要替换**，包括中括号本身。交稿前全文搜 `[` 确认没有残留。
- 数值格式规范见 §7.4。

---

## 2. Methods 段模板

### 2.1 六个必写要素（审稿人逐条对照）

| # | 要素 | 缺了会被问 | 引擎是否自动写 |
|---|---|---|---|
| 1 | 结点数 **+** 百分位位置 **+** 依据（Harrell / AIC） | "How many knots and where? Justify." | 是。`.knot_sentence()` 保证数量与百分位同源，不会矛盾 |
| 2 | 参考值 + 数值 + 为什么选它 + "CI 在参考点宽度为 0 是构造性结果" | "Why is the CI so narrow in the middle?" | 是（依据文字来自 `--ref-basis`，默认 the median，**你应该改成真实依据**） |
| 3 | 协变量逐条列出（禁止 adjusted for confounders） | 必问 | 是 |
| 4 | 两个 P 值各自检验什么（Wald vs LRT）+ 各自 df | "P for non-linearity was significant, so what is the threshold?" | 是 |
| 5 | 结点数敏感性分析 | "Were results sensitive to the number of knots?" | 是（跑了 `--sensitivity` 才写） |
| 6 | 软件 + 版本 + 包名 | 必问 | 是 |

Cox 另加第 7 条：**PH 假定检验**（引擎在 PH 检验可算时自动写入）。
复杂抽样另加第 8 条：**加权声明**（引擎在 `--weights` 存在时自动写入）。

### 2.2 Cox 版（默认）

**【EN】**

> Restricted cubic splines (RCS) were used to model the dose–response relationship between [EXPOSURE] and [OUTCOME] flexibly within a multivariable Cox proportional hazards regression model. Splines were fitted with [N_KNOTS] knots placed at the [KNOT_PCT] percentiles of the [EXPOSURE] distribution (corresponding to [KNOT_VALUES] [UNIT]), following Harrell's recommendations. The number and location of knots were pre-specified and were not selected on the basis of model fit to the outcome. [REF_BASIS] of [EXPOSURE] ([REF] [UNIT]) was set as the reference value, at which the hazard ratio equals 1.00 and the confidence interval has zero width by construction. Models were adjusted for [COVARS].
>
> Two P values are reported. P-overall comes from a joint Wald test of all [N_KNOTS-1] spline terms ([N_KNOTS-1] degrees of freedom) and tests whether any association is present. P-non-linearity comes from a likelihood ratio test comparing the spline model with the corresponding model containing only the linear term ([N_KNOTS-2] degrees of freedom) and tests departure from linearity; it does not test for the existence of a threshold and does not locate one.
>
> Robustness to the spline specification was examined by refitting the model with 3, 4, and 5 knots and comparing the resulting curves and Akaike information criterion values. The proportional hazards assumption was assessed with scaled Schoenfeld residuals (global P = [X]); the full model estimated [X] parameters from [X] events ([X] per parameter).
>
> Curves are displayed between the 1st and 99th percentiles of [EXPOSURE] ([LO] to [HI] [UNIT]); estimates outside this range rely on the linearity constraint imposed on the spline tails and are not interpreted. Analyses were performed in [SW] using the Hmisc, survival and ggplot2 packages; a two-sided P < 0.05 was considered statistically significant.

**【CN】**

> 采用限制性立方样条（restricted cubic spline，RCS）拟合 [EXPOSURE] 与 [OUTCOME] 的剂量-反应关系，
> 节点数取 [N_KNOTS]，位置为 [EXPOSURE] 分布的第 [KNOT_PCT] 百分位数（对应取值 [KNOT_VALUES] [UNIT]），
> 节点数与位置均为**事前指定**，未依据结局数据选取。以 [EXPOSURE] = [REF] [UNIT]（[REF_BASIS]）为参照值，
> 在该点处风险比恒为 1.00 且置信区间宽度为 0（构造性结果）。模型校正 [COVARS]。
> 同时报告两个 P 值：P-overall（全部 [N_KNOTS-1] 个样条项的联合 Wald 检验，df = [N_KNOTS-1]）与
> P-non-linearity（似然比检验，比较样条模型与仅含线性项的模型，df = [N_KNOTS-2]）。
> 后者检验的是**是否偏离线性**，它不检验阈值是否存在，也不定位拐点。
> 以 3、4、5 个节点重复拟合作为敏感性分析，比较曲线形状与 AIC。
> 采用 Schoenfeld 残差检验比例风险假定（整体 P = [X]）。曲线绘制范围截至第 1~99 百分位数（[LO]~[HI]）。
> 统计分析使用 [SW]。双侧 P < 0.05 为差异有统计学意义。

**阈值分析追加段（`--threshold` 触发时才写）**

> **【EN】** Because the association departed from linearity, a threshold analysis was performed. The inflection point was located by a recursive algorithm that scanned candidate turning points between the 10th and 90th percentiles of [EXPOSURE] and selected the value maximizing the model log-likelihood. A two-piecewise Cox proportional hazards model was then fitted on either side of the inflection point, and a log-likelihood ratio test compared this model with the corresponding single-line model. Because the cut-point was estimated from the data, the existence of a change in slope was additionally assessed with the Davies test, which accounts for the unidentified cut-point under the null hypothesis. A 95% confidence interval for the inflection point was obtained from [1000 bootstrap resamples / the segmented-regression fit (Muggeo's method)].
>
> **【CN】** 当提示非线性时，进一步拟合两段式回归模型，拐点由递归算法在第 10~90 百分位数区间内搜索
> 对数似然最大值确定，并用对数似然比检验比较两段式模型与单一线性模型；因切点由数据估计得到，
> 另报告 Davies 检验与拐点的 95% 置信区间。

> 措辞说明：`recursive algorithm ... maximizing the model log-likelihood` 一句同时覆盖了文献里
> "recursive method"（P1 PMID 41013587、P4 PMID 39893287）与 "maximum likelihood method"
> （P2 PMID 38402393）两种叫法，避免被质疑算法不明。**不要**只写 "a recursive method was used" 就完事。

### 2.3 Logistic 版

把 2.2 的模型句和效应词整体替换：

| Cox 版 | Logistic 版 |
|---|---|
| multivariable Cox proportional hazards regression model | multivariable logistic regression model |
| the hazard ratio equals 1.00 | the odds ratio equals 1.00 |
| two-piecewise Cox proportional hazards model | **segmented logistic regression model** |
| Schoenfeld residuals 那句 | 删掉，换成多重共线性 VIF 句（见下） |
| events per parameter | cases per parameter |

**追加句（logistic 常配）**

> Multicollinearity among covariates was assessed using variance inflation factors, with all values below 5.0.

> 注意：文献里大量把 logistic 的两段式写成 "two-piecewise linear regression model"（P4 PMID 39893287
> 即如此）。这是 EmpowerStats 输出模板的历史遗留。**严格写法是 segmented logistic regression**；
> 表题里写 two-piecewise 可以，Methods 里必须说清楚拟合的是 logistic。

### 2.4 Linear 版

> **【EN】** Multivariable linear regression models with restricted cubic spline terms were used to model the association between [EXPOSURE] and [CONTINUOUS OUTCOME], with results expressed as β coefficients and 95% confidence intervals. Splines were fitted with [N_KNOTS] knots placed at the [KNOT_PCT] percentiles of the [EXPOSURE] distribution (corresponding to [KNOT_VALUES] [UNIT]). [REF_BASIS] of [EXPOSURE] ([REF] [UNIT]) was set as the reference value, at which the mean difference equals 0 and the confidence interval has zero width by construction. … When non-linearity was detected, a two-piecewise linear regression model and a log-likelihood ratio test were used to evaluate the threshold effect, with the inflection point ascertained through a recursive method.

**Linear 版三处必须手改**（引擎当前对连续结局的措辞不完全贴切，交稿前逐条核）：

1. 参考点处的值是 **0**，不是 1.00。引擎草稿会写 "at which the mean difference equals 1.00"，**改成 0**。
2. 图注里会出现 "beta = 1.00, horizontal dashed line"，**改成 "β = 0"**。
3. Results 草稿里的 "the lowest risk was observed at …" 对连续结局不成立，
   **改成 "the lowest predicted [OUTCOME] was observed at …"**。

**【CN】** 中文版把"风险比"换成"回归系数 β"，"风险最低点"换成"[OUTCOME] 预测值最低点"，其余同 2.2。

### 2.5 追加段：Poisson / 复杂抽样 / 亚组 / 敏感性分析

**Poisson / 率结局**

> Rate ratios were estimated from a Poisson regression model with [log person-time] as offset; the reference value was [REF] [UNIT], at which the rate ratio equals 1.00.

**复杂抽样（NHANES 等）——引擎在 `--weights` 存在时自动写入，措辞逐字如下**

> **【EN】** All estimates, including the spline curve, incorporate the complex survey design (sampling weights, strata and primary sampling units), so that the figure and the regression tables come from the same weighted model.
>
> 加权时 P-non-linearity 的说明句会自动换成：
> "a joint Wald test of the non-linear spline terms (a likelihood ratio test is not available under the weighted/robust variance estimator)"。
> **不要**把它改回 likelihood ratio test——加权下没有真正的似然。
>
> **【CN】** 所有估计（含样条曲线）均纳入复杂抽样设计（抽样权重、分层与初级抽样单元），
> 以保证图与回归表来自同一个加权模型。加权条件下无法使用似然比检验，
> 非线性检验改用样条非线性项的联合 Wald 检验。

**亚组 / 分层曲线（引擎不产出，必须手写）**

> **【EN】** Subgroup analyses were conducted by [STRATIFIER]. Stratum-specific spline curves were derived from a single model using [STRATIFIER] as a stratifier, with a common reference value ([REF] [UNIT]) in all strata. Interaction was formally tested with a likelihood ratio test comparing models with and without the [EXPOSURE] × [STRATIFIER] interaction terms (P-interaction). Covariates were the same as in the main model, except for the stratifying variable itself, which was not adjusted for within its own subgroup analysis.
>
> **【CN】** 按 [STRATIFIER] 进行亚组分析。各层曲线来自**同一个模型**（以 [STRATIFIER] 作为分层变量），
> 各层使用**相同的参照值**（[REF] [UNIT]）。交互作用采用似然比检验（比较含与不含
> [EXPOSURE] × [STRATIFIER] 交互项的模型）得到 P-interaction。协变量与主模型一致，
> 但分层变量本身在其自身的亚组分析中不作为协变量校正。

> 这段的两句黄金句（照抄 P7 BMJ PMID 31748235 与 P4 PMID 39893287）：
> `Both curves arise from a single restricted cubic spline analysis using [STRATIFIER] as a stratifier.`
> `…except for the variable used in each specific subgroup analysis, which was not adjusted for in its own analysis.`
> 少了前一句，分层曲线的"形状不同"就不能称为不同（各自单独拟合是两个模型，不可比）。

**敏感性分析清单句（放 Methods 末或补充材料）**

> Sensitivity analyses comprised: (i) refitting with 3, 4, and 5 knots (Supplementary Figure S1, Supplementary Table S1); (ii) alternative reference values ([X] and [Y]); (iii) exclusion of the most extreme 1% of [EXPOSURE] values; [(iv) unweighted models, for survey data]. Conclusions were unchanged.

### 2.6 占位符逐条填写说明（Methods）

| 占位符 | 从哪里取 | 常见错法 |
|---|---|---|
| `[N_KNOTS]` / `[KNOT_PCT]` / `[KNOT_VALUES]` | `_results.json` 的 `n_knots` / `knot_percentiles` / `knot_values`，**三者必须同源** | 写 "five knots (at the 5th, 35th, 65th and 95th percentiles)"——4 个百分位配 five knots（P3 BMJ Open PMID 40398946 的真实错误） |
| `[REF]` | `reference_value` | 用包默认值（`plotRCS` 默认 `ref.value="k1"` = 第 5 百分位）却在 Methods 写"中位数" |
| `[REF_BASIS]` | 你自己决定，用 `--ref-basis` 传进去 | 默认 the median 直接交稿，等于没解释为什么 |
| `[COVARS]` | `--covars` 原样 | 写 "adjusted for potential confounders" |
| `[N_KNOTS-1]` / `[N_KNOTS-2]` | 自己算，或看 `p_overall_df` | df 写错，或两个 P 的 df 写成一样 |
| `[LO]` / `[HI]` | `plot_range`（1st/99th 百分位） | 不写截断范围，尾部上翘被当成发现 |
| 每参数事件数 | `diagnostics.events_per_parameter` | <15 还硬上 5 个结点，且不写进 Limitations |
| `[SW]` | `session_info.txt` | 写 rms 却实际跑的 glm |

---

## 3. Results 段模板

### 3.1 三段式骨架

RCS 那一小节固定三句，顺序不可换：

1. **形状句** — P-overall + P-non-linearity + 形状词 + 指向图。
2. **拐点句** — 拐点值 + 单位 + 95% CI + LRT 的 P + 指向表。
3. **两段效应句** — 拐点两侧各自的效应量 + 95% CI + P（+ effect difference）。

自检：形状词必须与两段斜率**方向一致**（§6）。这是审稿人最爱抓的内部矛盾。

### 3.2 非线性阳性 · U 形

**【EN】**

> In the fully adjusted model, the restricted cubic spline analysis showed a significant overall association between [EXPOSURE] and [OUTCOME] (P-overall < 0.001) that departed significantly from linearity (P-non-linearity = [0.00X]), describing a U-shaped dose–response relationship (Figure [N]); the lowest risk was observed at [EXPOSURE] of approximately [NADIR] [UNIT].
>
> Threshold analysis identified an inflection point at [EXPOSURE] = [K] [UNIT] (95% CI [K_CI]; P for log-likelihood ratio test < 0.001; Table [N]). Below the inflection point, each 1-[UNIT] increment in [EXPOSURE] was associated with a [X]% lower risk of [OUTCOME] ([EFF] [0.XX], 95% CI [0.XX–0.XX]; P = [0.0XX]), whereas above it each 1-[UNIT] increment was associated with a [Y]% higher risk ([EFF] [1.XX], 95% CI [1.XX–1.XX]; P < 0.001). The difference in slope on either side of the inflection point was statistically significant (ratio [0.XX], 95% CI [0.XX–0.XX]; P < 0.001).

**【CN】**

> 调整全部协变量后，[EXPOSURE] 与 [OUTCOME] 呈非线性关联（P-overall < 0.001，P-non-linearity = [0.00X]），
> 曲线呈 **U 形**，风险最低点约在 [EXPOSURE] = [NADIR] [UNIT]（图 [N]）。两段式回归提示拐点位于
> [EXPOSURE] = [K] [UNIT]（95%CI [K_CI]，对数似然比检验 P < 0.001；表 [N]）。拐点以下每增加 1 个 [UNIT]，
> [OUTCOME] 风险降低 [X]%（[EFF] [0.XX]，95%CI [0.XX~0.XX]，P = [0.0XX]）；拐点以上每增加 1 个 [UNIT]，
> 风险升高 [Y]%（[EFF] [1.XX]，95%CI [1.XX~1.XX]，P < 0.001）。

**若样条最低点与两段式拐点不一致**（引擎在两者相差 >5% 取值范围时自动加这句，照抄即可）：

> The lowest point of the spline curve ([NADIR]) and the inflection point of the two-piecewise model ([K]) are different quantities: the former is the minimum of a smooth curve, the latter the point at which two straight lines meet. Their divergence reflects the curvature of the association rather than a contradiction.

### 3.3 非线性阳性 · L 形 / 饱和

**【EN】**

> The adjusted spline curve described a non-linear L-shaped association (P-non-linearity < 0.01), with the [odds / hazard] of [OUTCOME] rising steeply up to an inflection point of [K] [UNIT] and plateauing thereafter. Below the threshold, each 1-[UNIT] increase was associated with an [EFF] of [2.27] (95% CI [2.14–2.40]; P < 0.001); above it, the association was no longer statistically significant ([EFF] [1.01], 95% CI [0.98–1.03]; P = [0.57]), indicating a saturation effect.

**【CN】**

> 调整全部协变量后曲线呈 **L 形（饱和效应）**（P-non-linearity < 0.01）：拐点 [K] [UNIT] 以下，
> [EXPOSURE] 每增加 1 个 [UNIT]，[OUTCOME] 的比值比为 [2.27]（95%CI [2.14~2.40]，P < 0.001）；
> 拐点以上二者无显著关联（[EFF] [1.01]，95%CI [0.98~1.03]，P = [0.57]），提示存在**平台期 / 饱和效应**。

> 判定自检：L 形 = 一段显著、另一段不显著且斜率趋近 0。若两段都显著且同向，那不是 L 形，
> 是"斜率变缓的单调关系"，只能写 "the association attenuated above [K]"。

### 3.4 非线性阳性 · J 形 / 反 J 形

**【EN — J 形】**

> The association was J-shaped (P-non-linearity = [0.00X]): [EXPOSURE] below approximately [K] [UNIT] was not associated with [OUTCOME] ([EFF] [1.0X], 95% CI [0.9X–1.1X]), whereas above this level risk increased steeply (each 1-[UNIT] increment: [EFF] [1.XX], 95% CI [1.XX–1.XX]; P < 0.001).

**【EN — 反 J 形 / inverse J】**

> The association was inverse J-shaped: risk declined steeply across the lower range of [EXPOSURE] and levelled off — with a modest rebound at the upper extreme — above approximately [K] [UNIT].

**【CN】**

> 曲线呈 **J 形 / 反 J 形**（P-non-linearity = [0.00X]）：[EXPOSURE] 低于约 [K] [UNIT] 时与 [OUTCOME]
> 无显著关联，高于该水平后风险陡增（每增加 1 个 [UNIT]，[EFF] [1.XX]，95%CI [1.XX~1.XX]，P < 0.001）。

> J 形与 U 形的区别不是"像不像字母"，是**低端那一段是否显著下降**。低端平坦 → J；低端显著下降 → U。
> 见 §6 的判定条件。

### 3.5 非线性阴性

**【EN】**

> In the fully adjusted model there was a significant overall association between [EXPOSURE] and [OUTCOME] (P-overall < 0.001), with **no statistical evidence of departure from linearity** (P-non-linearity = [0.41]); the spline curve was approximately monotonic across the observed range (Figure [N]). The spline model and the corresponding figure are retained as the primary presentation of the association; for a single summary estimate, the interquartile-range contrast is reported ([EFF] [1.XX], 95% CI [1.XX–1.XX], comparing the 75th with the 25th percentile of [EXPOSURE]).

**【CN】**

> 调整全部协变量后，[EXPOSURE] 与 [OUTCOME] 存在显著的总体关联（P-overall < 0.001）；
> **未观察到偏离线性的统计学证据**（P-non-linearity = [0.41]），样条曲线在观测范围内近似单调（图 [N]）。
> 主分析仍以样条模型与曲线呈现；若需单一效应量，报告四分位间距对比
> （[EFF] [1.XX]，95%CI [1.XX~1.XX]，第 75 百分位 vs 第 25 百分位）。

> **绝对不能写**"呈线性关联 / the association was linear"。未拒绝零假设 ≠ 接受零假设，
> 事件数少时非线性检验功效很低。这是中文圈最普遍的一条错误。
> 也**不能**因为 P ≥ 0.05 就把样条模型换成线性模型再报单个 OR——那是 data-dependent model selection，
> 会让后续所有 CI 与 P 失去名义覆盖率（Grambsch & O'Brien, Stat Med 1991, PMID 2068422：
> 线性预检验使 I 类错误上升约 50%）。

### 3.6 亚组 / 分层曲线

**【EN — 形状本身不同（最强的亚组结论，Circulation 范式）】**

> Stratified spline analyses showed that the shape of the [EXPOSURE]–[OUTCOME] association differed by [STRATIFIER] (P-interaction = [0.0XX]). Among participants [without X], the association was U-shaped, with the lowest risk at [EXPOSURE] of [range] (P-non-linearity = [0.011]). Among participants [with X], risk increased approximately linearly with [EXPOSURE] (P-non-linearity = [0.85]) and was lowest at [EXPOSURE] < [value]. In the remaining subgroups no significant interaction was observed (all P-interaction > 0.05), supporting the robustness of the overall association.

**【EN — 只是效应大小不同（森林图版）】**

> Subgroup analyses stratified by [LIST] yielded consistent estimates, and no significant interaction was detected except for [SUBGROUP] (P-interaction = [0.0XX]; Figure [N]). The association was directionally consistent in all strata.

**【CN】**

> 分层分析显示 [EXPOSURE] 与 [OUTCOME] 关联的**形状**随 [STRATIFIER] 而异（P-interaction = [0.0XX]）：
> 在 [X 阴性] 人群中呈 U 形（P-non-linearity = [0.011]），最低风险位于 [range]；
> 在 [X 阳性] 人群中风险随 [EXPOSURE] 近似线性上升（P-non-linearity = [0.85]）。
> 其余亚组未见显著交互（P-interaction 均 > 0.05）。

**亚组段的四条硬要求**

1. 必配 `P-interaction`（LRT 或交互项）。没有它，"形状不同"只是眼睛看出来的。
2. 分层曲线必须来自**单一模型 + stratifier**，且图注要明说。
3. 各层用**同一个参考值**，否则曲线不可比。
4. 事件数 < 100 的层**不解读形状**，只报效应量；并在图或表里给出各层 n / 事件数。

### 3.7 阈值不显著的降调句（必备）

LRT 或 Davies 检验 P ≥ 0.05 时，引擎会自动把 "Threshold analysis identified" 换成
"Exploratory threshold analysis suggested a potential"，并追加下面这段。**不要删。**

**【EN】**

> Exploratory threshold analysis suggested a potential inflection point at [EXPOSURE] = [K] [UNIT] (95% CI [K_CI]), below which the association appeared more pronounced ([EFF] [X.XX], 95% CI [X.XX–X.XX]); however, the likelihood ratio test comparing the two-piecewise and single-line models did not reach conventional statistical significance (P = [0.074]). This inflection point should therefore be regarded as preliminary and hypothesis-generating, and requires external validation before any clinical application.

**Davies 检验推翻 LRT 时（LRT 显著但 Davies 不显著），引擎追加：**

> The Davies test, which accounts for the fact that the cut-point was estimated from the data, did not support the existence of a change in slope (P = [0.13]); the threshold result is therefore reported as exploratory.

**【CN】**

> 探索性阈值分析提示 [EXPOSURE] 可能存在拐点 [K] [UNIT]（95%CI [K_CI]），但对数似然比检验未达到
> 统计学显著性（P = [0.074]）。因此该拐点**仅作为探索性、产生假设的结果**，需外部验证后方可考虑临床应用，
> **不得写入摘要结论，也不作为临床切点推荐**。

### 3.8 RCS 与阈值分析结论不一致时的解释段

RCS 说线性（P-non-linearity ≥ 0.05）而阈值分析仍报了拐点时必须加。改写自 P9（BMC Womens Health 2025,
PMID 41257791）的原文：

**【EN】**

> It is important to acknowledge the apparent discordance between our restricted cubic spline analysis and the threshold analysis. The RCS analysis indicated an overall approximately linear relationship (P-non-linearity = [0.410]), whereas the threshold analysis suggested a potential inflection point at [K], which did not reach conventional statistical significance (P = [0.074]). The two analytical approaches examine different aspects of the relationship: RCS analysis tests for smooth, continuous non-linear patterns across the entire range of observed values, whereas threshold analysis specifically examines whether distinct linear relationships exist above and below a certain inflection point.

**【CN】**

> 需要说明 RCS 分析与阈值效应分析结果的表观不一致：RCS 提示总体近似线性（P-non-linearity = [0.410]），
> 而阈值分析提示可能存在拐点 [K]（未达统计学显著性，P = [0.074]）。两种方法检验的是关系的不同侧面——
> RCS 检验的是全取值范围上**平滑连续的非线性模式**，阈值分析检验的是**拐点两侧是否存在不同的线性关系**。

### 3.9 摘要（Abstract）句与三条禁令

**阳性、阈值显著时可写：**

> A U-shaped association was observed between [EXPOSURE] and [OUTCOME] (P for non-linearity < 0.001), with an inflection point at [K] [UNIT] (95% CI [K_CI]).

**阴性时可写：**

> [EXPOSURE] was associated with [OUTCOME] (P-overall < 0.001); no statistical evidence of departure from linearity was found (P for non-linearity = [0.41]).

**三条禁令：**

1. 阈值检验（LRT 或 Davies）不显著 → **拐点数值不得出现在摘要**，更不得写成 "the optimal cut-off was [K]"。
2. 摘要里不得出现单个 spline 系数或其 exp()。
3. 摘要里的方向词必须与效应量一致（§7.1）。

---

## 4. 图注模板

### 4.1 八要素自检清单

| # | 要素 | 引擎 `legend_en()` 是否自动写 |
|---|---|---|
| 1 | 实线 = 点估计，阴影 = 95% CI | 是 |
| 2 | 结点数与百分位位置（+ 原始刻度取值） | 是 |
| 3 | 参考值 + [EFF] = 1.00 水平虚线 + **"CI 在参考点宽度为 0 是构造性结果"** | 是 |
| 4 | 拐点垂线与数值（做了阈值分析时） | 是（红色竖虚线） |
| 5 | 暴露分布直方图（overlay 写 against the secondary y-axis，stacked 写 in the lower panel） | 是 |
| 6 | y 轴对数刻度（相对效应量时） | 是 |
| 7 | **逐条列出**的调整变量 +（NHANES）加权声明 | 是 |
| 8 | P-overall 与 P-non-linearity | 是 |
| 附 | x 轴截断范围（1st–99th 百分位）+ 缩写表 | 是 |
| 分层图额外 | "单一模型 + stratifier + 共同参考值" | 否，手写 |
| log 暴露额外 | "x 轴为对数刻度，刻度标签为原始单位" | 否，手写 |

### 4.2 单曲线完整型

**【EN】**（引擎输出的成品即此结构，下面是模板版）

> **Figure [N]. Multivariable-adjusted restricted cubic spline curve for the association between [EXPOSURE] and [OUTCOME].**
> The solid line represents the adjusted [EFFW] and the shaded area the corresponding 95% confidence interval. Restricted cubic splines with [N_KNOTS] knots placed at the [KNOT_PCT] percentiles of the [EXPOSURE] distribution (corresponding to [KNOT_VALUES]) were used. [REF] was set as the reference value ([EFF] = 1.00, horizontal dashed line), at which the confidence interval has zero width by construction; the vertical dashed line marks the reference value and the short tick marks on the lower axis mark the knot positions. The red vertical dashed line marks the inflection point identified in the threshold analysis ([K]). The distribution of [EXPOSURE] in the study population is shown as a histogram against the secondary y-axis. The y-axis is on a logarithmic scale. The x-axis is truncated at the 1st and 99th percentiles ([LO] to [HI]). Models were adjusted for [COVARS]. Estimates are weighted to account for the complex survey design. P-overall < 0.001; P-non-linearity = [0.00X]. Abbreviations: CI, confidence interval; HR, hazard ratio.

**【CN】**

> **图 [N]. [EXPOSURE] 与 [OUTCOME] 关联的多因素校正限制性立方样条曲线。**
> 实线为校正后的 [EFFW]，阴影为对应的 95% 置信区间。样条节点数 [N_KNOTS]，位于 [EXPOSURE] 分布的
> 第 [KNOT_PCT] 百分位数（对应取值 [KNOT_VALUES]）。以 [EXPOSURE] = [REF] 为参照值
> （水平虚线 [EFF] = 1.00），该点处置信区间宽度为 0 系构造性结果；竖虚线标示参照值，
> 横轴上的短刻度线标示节点位置；红色竖虚线为阈值分析识别的拐点（[K]）。
> 直方图（右侧副坐标轴）为 [EXPOSURE] 在研究人群中的分布。纵轴为对数刻度。
> 横轴截断于第 1~99 百分位数（[LO]~[HI]）。模型校正 [COVARS]。估计值已纳入复杂抽样设计权重。
> P-overall < 0.001；P-non-linearity = [0.00X]。缩写：CI，置信区间；HR，风险比。

### 4.3 分层 / 亚组曲线

**【EN】**

> **Figure [N]. Multivariable-adjusted restricted cubic spline curves for the association between [EXPOSURE] and [OUTCOME], stratified by [STRATIFIER].**
> The solid lines represent the adjusted [EFF] and the shaded areas the corresponding 95% confidence intervals. **Both curves arise from a single restricted cubic spline analysis using [STRATIFIER] as a stratifier, and the reference value ([REF] [UNIT]) was identical in both subgroups**, at which the [EFF] is 1.00 by construction. The distribution of [EXPOSURE] in each subgroup is displayed below the x-axis. Models were adjusted for [COVARS]. Numbers of participants and events were [n1]/[e1] in [subgroup A] and [n2]/[e2] in [subgroup B]. P-non-linearity = [X] for [subgroup A] and [X] for [subgroup B]; P for interaction = [X].

**【CN】**

> **图 [N]. 按 [STRATIFIER] 分层的 [EXPOSURE] 与 [OUTCOME] 关联的限制性立方样条曲线。**
> 实线为校正后的 [EFF]，阴影为 95% 置信区间。**两条曲线来自同一个限制性立方样条模型
> （以 [STRATIFIER] 作为分层变量），两层使用相同的参照值（[REF] [UNIT]）**，该点处 [EFF] 恒为 1.00。
> 各层暴露分布见横轴下方。模型校正 [COVARS]。各层例数/事件数分别为 [n1]/[e1] 与 [n2]/[e2]。
> [subgroup A] 的 P-non-linearity = [X]，[subgroup B] 为 [X]；交互作用 P = [X]。

### 4.4 亚组森林图

**【EN】**

> **Figure [N]. Subgroup analysis of the association between [EXPOSURE] and [OUTCOME].**
> Results are expressed as multivariable-adjusted [EFF] with 95% confidence intervals, controlling for [COVARS], **except for the variable used in each specific subgroup analysis, which was not adjusted for in its own analysis**. [Estimates are weighted to account for the complex survey design.] [EXPOSURE] was dichotomised at the inflection point identified in the threshold analysis ([K] [UNIT]). P for interaction was obtained from a likelihood ratio test comparing models with and without the corresponding interaction terms.

**【CN】**

> **图 [N]. [EXPOSURE] 与 [OUTCOME] 关联的亚组分析。**
> 结果为多因素校正后的 [EFF] 及 95% 置信区间，校正变量包括 [COVARS]，
> **但各亚组分析中不校正该亚组自身的分层变量**。[结果已按抽样设计加权。]
> [EXPOSURE] 按阈值分析识别的拐点（[K] [UNIT]）二分。
> 交互作用 P 值来自含与不含交互项模型的似然比检验。

> "RCS → 拐点 → 用拐点二分做亚组"是一条完整逻辑链（P2 PMID 38402393 的做法）。
> 若用的是这条链，Methods 与图注都要说清楚切点来自本研究的阈值分析，而不是既有指南。

### 4.5 补充材料图：绝对风险 / 结点敏感性

**绝对风险图（`*_absolute.png`）**

> **Supplementary Figure S[N]. Model-predicted [absolute risk of [OUTCOME] at [T] years / probability of [OUTCOME]] as a function of [EXPOSURE].**
> The solid line represents the predicted [probability / cumulative incidence] and the shaded area the 95% confidence interval. Covariates were fixed at the mean value for continuous variables and the modal category for categorical variables (conditional prediction). **No reference value is required for predicted probabilities**, and the confidence band therefore has non-zero width across the whole range. Models were adjusted for [COVARS].

> 相对效应图与绝对效应图**成对出现**。ratio 曲线回答"与参照相比"，绝对风险曲线回答"对一个人意味着什么"。
> 注意引擎给的是 conditional 预测（协变量固定在均值/众数）；若要 marginal（人群标准化），
> 引擎不产出，需另做 g-computation 并在图注写明。

**结点敏感性图（`*_knot_sensitivity.png` + `.csv`）**

> **Supplementary Figure S[N]. Sensitivity of the exposure–response curve to the number of knots.**
> Curves were estimated with 3, 4, and 5 knots at Harrell's recommended percentiles, all with the same reference value ([REF]) and the same covariate set. Akaike information criterion values were [A3], [A4], and [A5], respectively. The shapes were qualitatively identical, indicating that the conclusions were not driven by the spline specification.

> 若三条曲线形状**不一致**，把最后一句改成：
> "The shape of the association was sensitive to the number of knots and is therefore interpreted with caution."
> 并在正文相应降调。

---

## 5. 阈值效应表模板

### 5.1 skill 实际输出的列结构（`threshold_table()`）

`out/<prefix>_threshold_table.csv` 有 **3 列**：`Term`、`Estimate`、`P_value`；共 **8 行**，顺序固定：

| 行 | `Term` 的字面内容 | `Estimate` | `P_value` |
|---|---|---|---|
| 1 | `Fitting by standard linear model: [EXPOSURE], per 1-unit increment` | `x.xxx (x.xxx to x.xxx)` | `x.xxx` 或 `<0.001` |
| 2 | `Fitting by two-piecewise model` | 空 | 空 |
| 3 | `  Inflection point (K)` | `[K] (95% CI [K_CI])`，未估出时为 `[K] (95% CI not estimated)` | 空 |
| 4 | `  [EXPOSURE] < K, per 1-unit increment` | `x.xxx (x.xxx to x.xxx)` | `x.xxx` |
| 5 | `  [EXPOSURE] >= K, per 1-unit increment` | `x.xxx (x.xxx to x.xxx)` | `x.xxx` |
| 6 | `  Effect ratio (slope2 / slope1)`；linear 模型时为 `  Effect difference (slope2 - slope1)` | `x.xxx (x.xxx to x.xxx)` | `x.xxx` |
| 7 | `P for log-likelihood ratio test` | 空 | `x.xxx` |
| 8 | `P for Davies test (cut-point-adjusted)` | 空 | `x.xxx` 或 `NA` |

要点：

- 第 1 行给的是"若强行当成一条直线"的效应量，作用是让读者直接看到两段式带来的信息增量。**不要删**。
- 第 3 行的拐点与第 4/5 行的分段标签由**同一个变量**渲染，不会出现 PMC11541712 那种
  "拐点 11.678 但分段行写 WWI < 1.359"的模板错位。
- 第 6 行在 ratio 模型（cox / logistic / poisson）下是**斜率之比**，在 linear 下是**斜率之差**——
  行标签自动切换，别把两者混称。
- 第 8 行是本 skill 相对文献的净增益：文献里的 `P for log-likelihood ratio test` 是朴素 LRT，
  **没有对"切点是从数据里搜出来的"做校正**；Davies 检验才是为这个场景设计的检验。
- 数值全部保留 3 位小数。拐点按暴露量纲取整（跨度 >500 取整数、>50 保留 1 位、>5 保留 2 位、否则 3 位），
  不会出现"9.104 为一个粗糙指数"式的虚高精度。

### 5.2 排成三线表的推荐版式

> **Table [N]. Threshold effect analysis of [EXPOSURE] on [OUTCOME].**
>
> | | [EFF] (95% CI) | P value |
> |---|---|---|
> | **Fitting by standard linear model** | | |
> | [EXPOSURE], per 1-[UNIT] increment | x.xxx (x.xxx to x.xxx) | <0.001 |
> | **Fitting by two-piecewise [Cox / logistic / linear] model** | | |
> | Inflection point (K) | [K] [UNIT] (95% CI [K_CI]) | — |
> | [EXPOSURE] < K, per 1-[UNIT] increment | x.xxx (x.xxx to x.xxx) | <0.001 |
> | [EXPOSURE] ≥ K, per 1-[UNIT] increment | x.xxx (x.xxx to x.xxx) | 0.135 |
> | Effect ratio (slope₂ / slope₁) | x.xxx (x.xxx to x.xxx) | <0.001 |
> | P for log-likelihood ratio test | | **<0.001** |
> | P for Davies test (cut-point-adjusted) | | 0.031 |

### 5.3 文献中的三种变体

投给不同期刊时，审稿人/同行熟悉的版式不同。三种都合法，选一种**全文一致**即可。

**变体 A — P9 版（最规范，BMC Womens Health 2025, PMID 41257791, Table 4）**

```
Table X. Threshold effect analysis of [EXPOSURE] on [OUTCOME]

                                          OR (95% CI)              P
Fitting by standard linear model
  [EXPOSURE]                              2.285 (1.655-3.148)      <0.001
Fitting by two-piecewise linear model
  Inflection point                        -0.076
  [EXPOSURE] < -0.076                     4.365 (2.002-9.863)      <0.001
  [EXPOSURE] > -0.076                     1.528 (0.865-2.640)      0.135
  P for likelihood ratio test                                      0.074
```

特点：有"标准线性模型"对照行，但**没有** effect difference 行，**没有**拐点 CI。
skill 的输出 = 变体 A + effect ratio 行 + 拐点 CI + Davies 行。

**变体 B — P4 含 Effect difference 版（Sci Rep 2025, PMID 39893287, Table 3）**

```
Table 3. The results of two-piecewise linear regression model between [EXPOSURE] and [OUTCOME]

Exposure                          Adjusted OR (95% CI)      P-value
Threshold value = 1.37
  [EXPOSURE] < 1.37               2.27 (2.14, 2.40)         <0.01
  [EXPOSURE] > 1.37               1.01 (0.98, 1.03)          0.57
  Effect difference               0.44 (0.42, 0.48)         <0.01
  P for log likelihood ratio test                            <0.01
```

特点：把拐点写进小标题 `Threshold value = K`；有 `Effect difference` 行（logistic 下实为斜率之比，
命名不严谨但通行）；**没有**标准线性模型对照行；CI 用逗号分隔。

**变体 C — P3 多结局并排版（BMJ Open 2025, PMID 40398946, Table 3）**

```
Table 3. Threshold effect analysis of [EXPOSURE] on all-cause and CVD mortality

                                    HR (95% CI)
All-cause mortality
  Total                             1.089 (1.013-1.171)
  Inflection point                  8.97
  [EXPOSURE] <8.97                  0.791 (0.662-0.945)
  [EXPOSURE] >8.97                  1.372 (1.208-1.559)
  P for log-likelihood ratio        <0.001
CVD mortality
  Continuous                        1.195 (1.027-1.390)
  Inflection point                  8.81
  [EXPOSURE] <8.81                  0.811 (0.542-1.212)
  [EXPOSURE] >8.81                  1.567 (1.311-1.877)
  P for log-likelihood ratio        <0.001
```

特点：多个结局纵向堆叠成块；标准线性模型行叫 `Total` 或 `Continuous`；
只给效应量不给逐行 P（显著性由粗体 + 脚注 "Bold values indicated significance" 表达）。
**多结局时用这一版**：一个结局跑一次 `run_rcs.R`，把各自的 `_threshold_table.csv` 拼起来。

### 5.4 表注模板

**【EN】**

> Models were adjusted for [COVARS]. [All estimates are weighted to account for the complex, multistage survey design of NHANES.] The inflection point was identified by a recursive algorithm scanning candidate turning points between the 10th and 90th percentiles of [EXPOSURE] and selecting the value maximizing the model log-likelihood; its 95% confidence interval was obtained [from 1000 bootstrap resamples / from the segmented-regression fit]. The log-likelihood ratio test compares the two-piecewise model with the single-line model; P < 0.05 indicates that the two-piecewise model fits the data significantly better. **Because the cut-point was estimated from the same data, the log-likelihood ratio test is anti-conservative; the Davies test P value is additionally reported, which accounts for the unidentified cut-point under the null hypothesis.** Abbreviations: CI, confidence interval; [EFF], [EFFW].

**【CN】**

> 模型校正 [COVARS]。[结果已按 NHANES 复杂多阶段抽样设计加权。] 拐点由递归算法在 [EXPOSURE] 的
> 第 10~90 百分位数区间内搜索对数似然最大值确定，其 95% 置信区间由
> [1000 次 bootstrap 重抽样 / segmented 拟合] 获得。对数似然比检验比较两段式模型与单一线性模型，
> P < 0.05 表示两段式模型拟合显著更优。**由于切点由同一份数据估计得到，朴素对数似然比检验偏于宽松，
> 故同时报告 Davies 检验 P 值（该检验考虑了零假设下切点不可识别的问题）。**
> 缩写：CI，置信区间；[EFF]，[EFFW]。

### 5.5 行标签同义词对照（反向解析用）

用户常粘贴 EmpowerStats / Zstats 的三线表来问"这个 P 是什么意思"。识别下列 token 并映射到本 skill 的字段：

| 概念 | 常见英文写法 | 常见中文写法 | 本 skill 的字段 |
|---|---|---|---|
| 单段模型 | `Model I` / `Model 1` / `Fitting model by standard linear regression` / `Fitting by the standard linear model` / `Total` / `Continuous` | 模型 I、线性回归模型、标准线性模型 | 表第 1 行（**不在** `_results.json` 里） |
| 两段模型 | `Model II` / `Model 2` / `Fitting model by two-piecewise linear regression` | 模型 II、两段式回归模型、分段线性模型 | 表第 2 行 |
| 拐点 | `Inflection point` / `Turning point (K)` / `Breakpoint` / `Threshold value` | 拐点、转折点、阈值 | `threshold.cut` |
| 拐点前 | `< K` / `≤K` / `Effect 1` / `Slope 1` | 拐点前、第一段 | `threshold.slope1` |
| 拐点后 | `> K` / `≥K` / `Effect 2` / `Slope 2` | 拐点后、第二段 | `threshold.slope2` |
| 两段差/比 | `Effect difference` / `Effect 2 − Effect 1` | 效应差 | `threshold.effect_difference` |
| 模型比较 | `P for log likelihood ratio test` / `Log likelihood ratio` / `LRT P` | 对数似然比检验 P 值 | `threshold.lrt_p` |
| （文献几乎从不给） | `Davies test` | Davies 检验 | `threshold.davies_p` |

---

## 6. 形状词汇表

引擎的 `classify_shape()` 从**拟合值**推断形状，并把依据写进 `_results.json` 的 `shape_evidence`
（含极值位置、位于内部还是边界、两段半斜率）。下表左列是引擎的判定规则（照实描述，便于你核对标签对不对），
右列是可直接引用的文献例句。

| `shape` 字段原值 | 引擎判定条件 | 复核要点 | 文献逐字例句 |
|---|---|---|---|
| `linear` | `P-non-linearity ≥ α` 或不可估计。再按拟合曲线的 OLS 斜率标注 `linear (positive)` / `linear (inverse)` | **不要**据此写"关联是线性的"，写"未发现偏离线性的证据" | "The restricted cubic spline analysis **did not reveal non-linear associations**, as all P-values for non-linearity were >.05."（P6 EHJ 2025, PMID 40249367） |
| `U-shaped` | 最低点落在曲线内部（15–85 百分位区间），**且**两端相对最低点的抬升均 > 20% 全幅、其中较小者 > 15% 全幅 | 两段斜率必须**一负一正**且各自显著 | "There was a **U-shaped association** between BRI and all-cause mortality…"（P5 JAMA Netw Open 2024, PMID 38837158）；"adjusted smoothed plots depicted **U-shaped associations** … (P for non-linear < 0.001)"（P2 PMID 38402393） |
| `U-shaped (shallow)` | 有内部最低点但抬升幅度未达 U 形阈值 | 谨慎用词，写 "a shallow U-shaped pattern" 或 "non-linear, with a minimum around [X]" | 无文献直接对应，**属引擎自定标签** |
| `inverted U-shaped` | 最高点在内部，且两端相对最高点的下降均 > 20% 全幅 | 两段斜率一正一负 | "an **inverted U shaped relation** was found in patients with ACS, with a **paradoxical decline** in mortality at peak troponin levels >70×ULN"（P7 BMJ 2019, PMID 31748235） |
| `J-shaped` | 单调、后半段斜率绝对值 > 前半段的 2.5 倍，整体上升 | 低端那一段应**不显著**（若低端显著下降，那是 U 形） | "**J-shaped associations** of SHR with in-hospital cardiac death"（Yang J, Diabetes Care 2022, PMID 35045167） |
| `inverse J-shaped` | 同上但整体下降 | — | "the **inverse J-shaped curve** was more clearly shown by the spline model"（Hanai K, Diabetes Care 2023, PMID 36399781） |
| `L-shaped (saturation)` | 单调上升、后半段斜率绝对值 < 前半段的 0.35 倍 | 拐点后那一段应**不显著**且斜率趋近 0 | "The analysis revealed a **non-linear L-shaped curve** … Above this threshold (CMI > 1.37), the association **plateaued**"（P4 Sci Rep 2025, PMID 39893287） |
| `inverse L-shaped (saturation)` | 单调下降、后半段明显变平 | — | "There was an **L-shaped association** … The risk decreased rapidly as 25(OH)D increased until 20 ng/mL and then **leveled off**."（Sha T, JAMA Netw Open 2023, PMID 37647062） |
| `monotonic increasing (non-linear)` / `monotonic decreasing (non-linear)` | 非线性显著、单调，既不明显变平也不明显变陡 | 不是好写的形状词。正文改写为 "the association was non-linear but monotonic, with the slope [attenuating / steepening] across the range" | — |
| saturation effect（叫法，非独立标签） | = L 形的另一种说法，强调"再增加也没用" | 与 L 形同义，全文选一种叫法 | "there was a **saturation effect** where physical exercise volume reached the two inflection points"（You Y, Front Aging Neurosci 2023, PMID 37424629） |

**通用规则**

1. `P-non-linearity ≥ 0.05` → 一律不谈形状。
2. `P-non-linearity < 0.05` 只允许你谈形状；它**不**证明存在阈值，也**不**定位拐点。
3. 形状词必须与两段斜率方向自洽：U 形 = 一负一正；L 形 = 一显著一不显著。
   P4 的 L 形对应 `2.27 → 1.01 (ns)`，P2 的 U 形对应 `0.58 → 1.35`，两者自洽——
   这是审稿人最爱抓的内部矛盾点。
4. 两端 CI 宽到无法支持形状判断时，不要贴形状标签。
5. 引擎给的标签是**一个声明**，不是事实。核对 `shape_evidence` 与图，不一致就自己改。

---

## 7. 效应量措辞规则

### 7.1 HR<1 与 HR>1 的百分比说法

固定换算（引擎的 `pct_phrase()` 就是这么算的，方向由估计值决定，不由作者决定）：

```
ratio < 1  ->  (1 - ratio) x 100 %  "lower"
ratio > 1  ->  (ratio - 1) x 100 %  "higher"
```

| 估计值 | 正确 | 错误 |
|---|---|---|
| HR 0.58 | a 42% lower hazard (HR 0.58, 95% CI 0.38–0.90) | decreased by 58% |
| HR 1.35 | a 35% **higher** hazard (HR 1.35, 95% CI 1.17–1.55) | decreased by 35% ← P2（PMID 38402393）的真实错误 |
| OR 2.27 | the **odds** increased by 127% (OR 2.27) | the risk increased by 127%（OR 不是风险） |
| OR 1.01 (ns) | no significant association (OR 1.01, 95% CI 0.98–1.03; P = 0.57) | increased by 1% |
| β −2.20 | a decrease of 2.20 years (β −2.20, 95% CI −2.53 to −1.87) | 用百分比说 β |

三条派生规则：

- **logistic 说 odds，不说 risk。** 引擎的 Results 草稿对 logistic 也写 "risk of [OUTCOME]"，
  交稿前把 logistic 段的 risk 改成 odds。
- **不显著的段不给百分比。** 把 OR 1.01 写成 "increased by 1%" 是在给噪声赋意义。
- **β 不换算百分比**，除非结局本身是百分数或做过 log 变换（后者要写 "a [X]% difference in [OUTCOME]"
  并说明是几何均数比）。

### 7.2 per-unit vs per-SD vs per-IQR

| 写法 | 什么时候用 | 必须同时报什么 | 出处 |
|---|---|---|---|
| **per 1-[UNIT]** | 两段式回归的两段斜率（拐点两侧各一条直线，per-unit 才有意义） | 单位 | 阈值表固定用法 |
| **per IQR**（Q3 vs Q1） | 非线性显著但审稿人仍要"一个效应量"时的**首选**；曲线单调时才合法 | Q1 与 Q3 的具体取值 | Harrell（datamethods 论坛）："If you are certain the relationship is monotonic you can use the inter-quartile-range hazard ratio to supplement the graph." |
| **per SD** | 不推荐 | SD 的数值 | Harrell 同帖："I don't like using SDs in general."（跨研究不可比，SD 随人群变） |
| **若干临床点位 vs 参照值** | 非线性时最诚实的报法 | 每个点位的取值 + 参照值 | IJE 2025 p.3 的示范 |

引擎产出：`_point_contrasts.csv` / `_results.json` 的 `point_contrasts` 默认给
P10、P25、P75、P90 相对参照值的对比，**加一行 IQR 对比**（`comparison` 字段以 `IQR contrast:` 开头）。
`--contrast-at a,b,c` 可换成临床点位。

> **对样条模型报"每增加 1 单位 HR = x.xx"是错的**，除非已确认关系单调且近似线性。
> 非线性下这个数字不存在——曲线的斜率随 x 变化。

### 7.3 "with respect to the reference value" 的必要性

RCS 出来的每一个 OR/HR 都是**两点之间的对比**，脱离参照值就没有含义。论文范式（IJE 2025 p.3 逐字）：

> "For example, an NT-proBNP level of 1000 pg/ml was associated with a three-fold increase in the odds of HHF **with respect to the reference value** [OR: 3.11 (95% CI: 2.65–3.67)]."

模板：

> **【EN】** Compared with the reference value of [REF] [UNIT], [EXPOSURE] of [X] [UNIT] (the [P]th percentile) was associated with an [EFFW] of [X.XX] (95% CI [X.XX–X.XX]).
>
> **【CN】** 与参照值 [REF] [UNIT] 相比，[EXPOSURE] 为 [X] [UNIT]（第 [P] 百分位）时的 [EFFW] 为
> [X.XX]（95%CI [X.XX~X.XX]）。

三点提醒：

- 引擎草稿里这句会渲染成 `Compared with the reference value, P10 (19.2) corresponded to hazard ratio of 0.82…`。
  `P10 (19.2)` 是机器标签，**手改成** `an exposure level of 19.2 (the 10th percentile)`。
- 参照值只把整条 log 效应曲线**垂直平移**，形状、拐点、最低点位置完全不受影响
  （Austin PC, Stat Methods Med Res 2025, PMID 39431319）。所以**绝不能**为了制造显著而挑参照值。
- 参照点处 CI 宽度为 0 是构造性人工产物，不是"该点估计特别精确"。图注必须说明（§4.1 要素 3）。

### 7.4 数字格式规范

| 项 | 规范 | 说明 |
|---|---|---|
| P 值 | `P < 0.001` 或 `P = 0.032`（3 位小数） | **禁止** `P = 0.000`；**禁止** `P = <0.001`（等号与小于号不能同时出现） |
| P 值命名 | 全文（含图注、表注、摘要）统一为 `P-overall` / `P-non-linearity` | 别在正文写 `P for nonlinear`、图上写 `P-nonlinear`、表里写 `P for non-linearity` |
| 效应量 | 2 位小数（HR/OR）；阈值表 3 位小数 | 全文一致 |
| CI 分隔 | 可能出现负数时用 ` to `（`−2.53 to −1.87`）；恒正时可用连接号 `2.14–2.40` | 一篇里只用一种 |
| 负号 | U+2212（`−`），不用 hyphen | 排版规范 |
| 拐点 | 按暴露的**测量精度**取整 | `9.104` 给一个粗糙指数是虚高精度（P2 PMID 38402393） |
| 百分位序数 | `5th, 35th, 65th, and 95th`（含 Oxford comma） | 引擎的 `.ordinal()` + `.oxford()` 已保证 |

---

## 8. 禁止清单：10 个真实文献错误

每条都来自已发表论文，不是假想。

| # | 错误 | 出处 | 正确写法 |
|---|---|---|---|
| 1 | **结点数与百分位数不匹配**："five knots (at the 5th, 35th, 65th and 95th percentiles)"——4 个百分位配 five knots | P3, BMJ Open 2025, PMID 40398946 | 数量与位置从同一处渲染：`4 knots at the 5th, 35th, 65th, and 95th percentiles`；5 结点是 `5th, 27.5th, 50th, 72.5th, 95th`。交稿前数一遍百分位个数 |
| 2 | **方向词与效应量矛盾**："the risk … decreased by 42% (HR: 0.58 …) and by 35% (HR: 1.35 …)" | P2, Cardiovasc Diabetol 2024, PMID 38402393 | `each 1-unit increment above the inflection point was associated with a 35% **higher** hazard (HR 1.35, 95% CI 1.17–1.55)`。百分比由估计值反算（§7.1） |
| 3 | **`P = 0.000`** | `plotRCS` 默认 `pvalue.digits = 3` 的常见事故 | `P < 0.001`。同样禁止 `P = <0.001` |
| 4 | **P 值命名全文混用**（`P for nonlinear` / `P-nonlinear` / `P for non-linearity`） | 普遍 | 选一种。注意：本 skill 的图内标注写 `P-nonlinear`、图注文字写 `P-non-linearity`，**投稿前统一** |
| 5 | **只写 "3 nodes" 不给位置**，且把 knot 写成 node | P4, Sci Rep 2025, PMID 39893287 | 统一用 knot；必须给百分位，3 结点默认 `10th, 50th, and 90th` |
| 6 | **`P-nonlinear > 0.05` 写成"呈线性关联"** | 中文圈普遍 | `no statistical evidence of departure from linearity was found (P = 0.41)`；并在讨论里提检验功效 |
| 7 | **RCS 说线性、阈值分析却报拐点，且不解释** | P9, PMID 41257791（该文自己补了解释段，做得对） | 加 §3.8 的不一致解释段 + §3.7 的降调句 |
| 8 | **拐点不给置信区间**（11 篇 corpus 无一例外） | 普遍缺陷 | 引擎默认给（segmented 法或 `--boot`）。拐点**永远与 CI 同行呈现**；CI 跨越大半个取值范围时明写"拐点位置不精确" |
| 9 | **拐点数值精度虚高**（`9.104`、`11.678`） | P2 PMID 38402393；PMC11541712 | 按测量精度取整。BMI 类保留 1 位即可 |
| 10 | **拐点数值与分段标签来自不同变量**：拐点写 11.678，分段行却写 `WWI < 1.359`（把上一行标准模型的 OR 误填成切点） | PMC11541712 Table 3（真实发表事故） | 用同一个变量渲染两处。本 skill 的 `threshold_table()` 已保证；手改表格时不要破坏这一点 |

**另外五条（同类，来自图注与亚组）**

11. **图注不列调整变量**（写 "adjusted for confounders"）→ 逐条列出。
12. **亚组曲线各自单独拟合却当成"形状不同"** → 必须单一模型 + stratifier + `P-interaction`（P7 / P8 范式）。
13. **NHANES 分析忘了声明加权** → 表注/图注写 `The results are weighted based on the survey design.`
14. **图上手填 P 值**（`ggrcs(Pvalue=...)` 允许这么做）→ 禁止；P 一律从模型对象提取。
15. **报告或 exp() 单个 spline 系数** → 永远不要。IJE 2025 的示例里 `sp1(x)` 的 P = 0.827，
    而同一模型的整体关联 P < 0.0001、OR 达 3.11——读系数表会得到与真相相反的结论。

---

## 9. 这些数字从哪里来

### 9.1 输出文件清单（`--prefix` 默认 `rcs`）

| 文件 | 里面有什么 |
|---|---|
| `<prefix>_draft.md` | Methods / Results / Figure legend（英）+ 方法 / 结果（中）+ 三张表的纯文本版 |
| `<prefix>_results.json` | 所有估计值，机器可读（见 §9.2） |
| `<prefix>_threshold_table.csv` | 阈值效应表（§5.1 的 8 行 3 列） |
| `<prefix>_point_contrasts.csv` | 点位对比 + IQR 对比 |
| `<prefix>_curve_data.csv` | 曲线的逐点估计（换工具重画用） |
| `<prefix>_knot_sensitivity.csv` / `.png` | 各结点数的 AIC / 两个 P 值 / 结点位置 + 叠加曲线图 |
| `<prefix>_absolute_data.csv` / `_absolute.png` | 绝对风险 / 预测概率 |
| `<prefix>_loglik_profile.csv` | 候选切点的对数似然剖面（画拐点搜索过程用） |
| `<prefix>_model_summary.txt`、`session_info.txt` | 溯源；软件版本从这里抄 |

`_draft.md` 的小节标题固定为：
`## Methods (English)` / `## Results (English)` / `## Figure legend (English)` /
`## 方法（中文）` / `## 结果（中文）` / `## Point contrasts` / `## Threshold effect analysis` /
`## Knot sensitivity`。

### 9.2 占位符 → `_results.json` 字段映射

| 模板占位符 | JSON 字段 | 备注 |
|---|---|---|
| `[EXPOSURE]` / `[OUTCOME]` | `exposure` / `outcome` | 存的是**列名**，论文里要换成正式名称 |
| 模型类型 | `model` | `cox` / `logistic` / `linear` / `poisson` |
| 样本量、事件数、剔除数 | `n` / `n_events` / `n_dropped` | `n_dropped` = 因缺失被剔除的行数，写进 Methods |
| `[N_KNOTS]` | `n_knots` | |
| `[KNOT_PCT]` | `knot_percentiles` | 自动结点时是 Harrell 的**名义**百分位（不是重算的经验值） |
| `[KNOT_VALUES]` | `knot_values` | 原始刻度取值 |
| `[REF]` | `reference_value` | |
| 加权声明 | `survey_weighted` | 为 true 时图注/表注必须写加权句 |
| `P-overall` | `p_overall`（df 见 `p_overall_df`） | |
| `P-non-linearity` | `p_nonlinear_reported` | 等于 `p_nonlinear_lrt`；LRT 不可用时回落到 `p_nonlinear_wald`。**两者都在 JSON 里，别取错** |
| AIC | `aic` | 结点敏感性表里另有各结点数的 AIC |
| 形状词 | `shape`（依据见 `shape_evidence`） | 是一个**声明**，要核对 |
| `[NADIR]` / 最高点 | `nadir` / `peak` | 未取整；正文里按测量精度取整 |
| `[LO]` / `[HI]` | `plot_range` | 1st / 99th 百分位 |
| 每参数事件数、PH 检验 P | `diagnostics.events_per_parameter`、`diagnostics.ph_global_p` | 另有 `n_parameters`、`epp_ok`、`skewness`、`tail_ratio`、`ph_spline_p` |
| `[K]` / `[K_CI]` | `threshold.cut` / `threshold.cut_ci` | `cut_ci` 为 `null` 表示未估出 |
| 两段斜率 | `threshold.slope1` / `slope2`（各为 `[est, lo, hi]` 三元组）+ `slope1_p` / `slope2_p` | ratio 模型下已经取过 exp |
| 效应差 / 比 | `threshold.effect_difference` + `effect_difference_p` | |
| LRT / Davies | `threshold.lrt_p` / `threshold.davies_p` | |
| 点位效应量 | `point_contrasts[]`：`comparison` / `estimate` / `lower` / `upper` / `p_value` | 含 `IQR contrast:` 那一行 |

### 9.3 JSON 里**没有**、必须另找的数字

- **"Fitting by standard linear model" 那一行的效应量**（阈值表第 1 行）→ 只在 `<prefix>_threshold_table.csv`。
- **拐点 CI 的来源**（bootstrap 还是 segmented）→ JSON 不记。看控制台日志，或看 `_draft.md` 的 Methods 措辞
  （"from [N] bootstrap resamples" vs "from the segmented-regression fit (Muggeo's method)"）。
- **软件与包版本** → `session_info.txt`。
- **各结点数的 AIC 与两个 P** → `<prefix>_knot_sensitivity.csv`。
- **P-interaction、亚组各层 n / 事件数、亚组曲线** → 引擎不产出，需自己跑分层模型
  （SKILL.md 指向 `interactionRCS`）。
- **摘要句、讨论段、Limitations** → 全部手写。

### 9.4 已知的草稿瑕疵（交稿前逐条核）

引擎生成的文本有几处需要人工修正，都不影响数字，只影响措辞：

| # | 现象 | 触发条件 | 怎么改 |
|---|---|---|---|
| 1 | 图注里出现 `P-overall = <0.001` | P < 0.001 时 | 改成 `P-overall < 0.001`（等号与小于号不能并存，§7.4） |
| 2 | 图注 / Methods 里出现 `beta = 1.00` 或 "the mean difference equals 1.00" | `--model linear` | 线性模型的参照点处是 **0**，不是 1.00 |
| 3 | Results 里对 logistic 写 "a [X]% higher **risk**" | `--model logistic` | 改成 `odds` |
| 4 | Results 里对连续结局写 "the lowest **risk** was observed at…" | `--model linear` | 改成 `the lowest predicted [OUTCOME]` |
| 5 | 点位对比句渲染成 `Compared with the reference value, P10 (19.2) corresponded to…` | 总是 | 改成 `an exposure level of 19.2 (the 10th percentile)` |
| 6 | 句中出现 "describing a monotonic increasing (non-linear) dose-response relationship" | `shape` 为 `monotonic increasing/decreasing (non-linear)` | 改写为 §6 表里给的说法 |
| 7 | 中文 Results 段缺失 | 同上（`shape` 为两个 `monotonic …` 标签之一时中文段生成会中断） | 用 §3 的中文模板手写；或换 3 结点重跑看形状是否稳定 |
| 8 | 图内标注写 `P-nonlinear`，图注文字写 `P-non-linearity` | 总是 | 统一（§8 第 4 条） |

---

## 附：本文件引用的实证论文（PMID 速查）

| 简称 | 期刊 / 年 | PMID | 本文件用它做什么 |
|---|---|---|---|
| P1 VitC-PhenoAge | Eur J Med Res 2025 | 41013587 | recursive method 措辞；线性回归版三段式 |
| P2 TyG-CMS | Cardiovasc Diabetol 2024 | 38402393 | U 形；maximum likelihood 措辞；**方向词错误反例**；拐点精度虚高反例 |
| P3 TyG-CKM | BMJ Open 2025 | 40398946 | 多结局阈值表版式；**结点数 / 百分位不匹配反例** |
| P4 CMI-HTN | Sci Rep 2025 | 39893287 | L 形；Effect difference 表；亚组森林图图注 |
| P5 BRI-Mortality | JAMA Netw Open 2024 | 38837158 | U 形措辞；极简图注 |
| P6 SBPV-UKB | Eur Heart J 2025 | 40249367 | 阴性非线性的标准写法；显式参考值 |
| P7 Troponin | BMJ 2019 | 31748235 | 倒 U 形；**分层曲线图注黄金句** |
| P8 ASPREE-HS | Circulation 2025 | 41122849 | 按亚组分别报形状 |
| P9 AIP-Infertility | BMC Womens Health 2025 | 41257791 | 最规范阈值表；不一致解释段；降调句 |
| P10 PLR-NAFLD | Front Endocrinol 2024 | 39040676 | "highest likelihood by segmented regression" |
| M1 方法学指南 | Int J Epidemiol 2025;54(4):dyaf088 | 40527479 | 报告规范权威依据（Table 2 清单） |
| 支撑 · Hanai K | Diabetes Care 2023 | 36399781 | inverse J-shaped 例句 |
| 支撑 · Yang J | Diabetes Care 2022 | 35045167 | J-shaped 例句 |
| 支撑 · Balintescu A | Diabetes Care 2022 | 34716212 | U-shaped + per-SD 例句 |
| 支撑 · Sha T | JAMA Netw Open 2023 | 37647062 | L-shaped / leveled off 例句 |
| 支撑 · You Y | Front Aging Neurosci 2023 | 37424629 | saturation effect 例句 |
| 方法学 · Austin PC | Stat Methods Med Res 2025 | 39431319 | 参照值只平移曲线不改形状 |
| 方法学 · Grambsch & O'Brien | Stat Med 1991 | 2068422 | 线性预检验抬高 I 类错误约 50% |
| 批评 · Suchak T | PLoS Biol 2025;23(5):e3003152 | 语料未记 PMID（DOI 10.1371/journal.pbio.3003152） | NHANES 套路论文的系统性批评 |

> 表格版式样例 PMC9640919 Table 6 与 PMC11541712 Table 3（含模板复制错误）来自 PMC 全文，
> 语料中**未取得 PMID**，引用时按 PMC 编号标注。
> Harrell 关于 IQR-HR 与 SD 的两句引文出自 datamethods 论坛帖
> （P for non-linearity for restricted cubic spline model），非同行评议出版物，**引用时按论坛帖标注**。
