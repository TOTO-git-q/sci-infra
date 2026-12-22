# 审稿人清单 —— RCS 分析投稿前自查

> 用途：稿件（或分析）自认为做完之后，从这里过一遍。每一条都对应真实文献里反复出现的缺陷或真实审稿意见。
> 用法：§1 是主表（审稿人会怎么说 → 你稿子里应该已经有的那句话 → 那句话该放在哪）；§4 是逐项打勾的终检表；
> §5 用于用户把 EmpowerStats/Zstats 的输出粘过来让你解读；§6 用于你必须劝阻用户时的话术。
>
> 引擎侧的所有函数名、参数名、输出文件名均以 `scripts/rcs_core.R` / `rcs_plot.R` / `rcs_report.R` / `run_rcs.R` 的实际实现为准。
> 大多数预防句 `Rscript scripts/run_rcs.R` 已经自动写进 `<prefix>_draft.md`；表里标注了「引擎已自动出」的那些，只需核对，不需要重写。

---

## 目录

- [1. 主表：24 条审稿意见 → 预防句 → 放哪儿](#1-主表24-条审稿意见--预防句--放哪儿)
- [2. 九大陷阱与对策](#2-九大陷阱与对策)
- [3. 中文圈惯例 vs 国际规范：18 条差异清单与 skill 立场](#3-中文圈惯例-vs-国际规范18-条差异清单与-skill-立场)
- [4. 投稿前逐项打勾](#4-投稿前逐项打勾)
  - [4.1 Methods 必须出现的 10 项](#41-methods-必须出现的-10-项)
  - [4.2 图注八要素](#42-图注八要素)
  - [4.3 表注必需项](#43-表注必需项)
  - [4.4 全文一致性扫描](#44-全文一致性扫描)
  - [4.5 引擎覆盖不到、必须人工补的 6 件事](#45-引擎覆盖不到必须人工补的-6-件事)
- [5. 用户粘贴 EmpowerStats / Zstats 输出让你解读时](#5-用户粘贴-empowerstats--zstats-输出让你解读时)
- [6. 什么时候应该劝用户别这么做](#6-什么时候应该劝用户别这么做)
- [7. 快速引文卡](#7-快速引文卡)
- [附. 不确定项与来源标注](#附-不确定项与来源标注)

---

## 1. 主表：24 条审稿意见 → 预防句 → 放哪儿

「审稿意见」一列是英文原话风格（来源：`research/06-pitfalls.md` §9 的 R1–R14 语料，以及 `05-reporting-norms.md` §7 的禁止清单反推）。
「预防句」一列可直接抄进稿件，`[ ]` 为占位符。

| # | 审稿意见（典型措辞） | 预防句（可直接抄） | 放在哪 | 引擎 |
|---|---|---|---|---|
| R1 | "How many knots were used and where were they placed? Please justify." | "Restricted cubic splines with 4 knots placed at the 5th, 35th, 65th, and 95th percentiles of the [EXPOSURE] distribution (corresponding to [a, b, c, d]) were used. The number and location of knots were pre-specified following Harrell's recommendations and were not selected on the basis of model fit to the outcome." | Methods | 已自动出（`methods_en()` 的 `.knot_sentence()`，百分位与原始取值同源渲染） |
| R2 | "Were the results sensitive to the number of knots?" | "Robustness to the spline specification was examined by refitting the model with 3, 4, and 5 knots and comparing the resulting curves and Akaike information criterion values (Supplementary Figure S1); the curves were qualitatively identical." | Methods + Supplement | 已自动出（`knot_sensitivity()` → `*_knot_sensitivity.csv/.png`）。**"qualitatively identical" 这句要你自己看图确认**，不一致就改写成 "the shape was sensitive to model specification" |
| R3 | "The P for non-linearity was significant — so what is the threshold?" | "The test for non-linearity evaluates whether the non-linear spline terms jointly differ from zero (df = k−2); it does not test for the existence of a threshold and does not locate one. No clinical cut-off is proposed." | Methods（紧跟两个 P 值的定义句） | 已自动出（`methods_en()` 第二段末尾；中文版在 `methods_cn()`） |
| R4 | "Why is the confidence interval so narrow in the middle of the curve?" | "[REF] was set as the reference value, at which the [HR/OR] equals 1.00 and the confidence interval has zero width by construction." | 图注（也建议在 Methods 重复一次） | 已自动出（`legend_en()` + `methods_en()`） |
| R5 | "The choice of reference value seems arbitrary." | "The reference was pre-specified at [X] on the basis of [guideline / clinical convention]; sensitivity analyses using [Y] and [Z] as reference values did not change the shape of the curve or the intervals in which the association was statistically significant." | Methods + Supplement | 半自动：`--ref` / `--ref-basis` 控制措辞，**替代参考值的敏感性分析要你自己再跑两次 `--ref`**（改参考值只平移曲线，但"哪一段 CI 不跨 1"会变） |
| R6 | "The upturn at the high end is based on very few participants." | "The curve is truncated at the 1st and 99th percentiles of [EXPOSURE] ([a] to [b]); estimates outside this range rely on the linearity constraint imposed on the spline tails and are not interpreted." | 图注 + Limitations | 已自动出（`methods_en()` 末段 + `legend_en()`）。⚠️ 若你改了 `--trunc`，文字里的 "1st and 99th" 是**硬编码**的，数值会跟着变但序数词不会——必须手改 |
| R7 | "You dichotomised the exposure in Table 3 but used splines in Figure 2 — which is it?" | "The continuous spline analysis is the primary analysis; the categorical analysis is presented as a secondary analysis using pre-defined clinical cut-offs, to facilitate comparison with previous studies." | Methods（Statistical analysis 段开头） | 需人工 |
| R8 | "Have you considered fractional polynomials?" | "As a sensitivity analysis we fitted a multivariable fractional polynomial model (closed test procedure); the selected function was [FP1/FP2 …] and the resulting curve was superimposable on the spline curve (Supplementary Figure S2)." 若没做：引 STRATOS TG2 的官方立场——"there is not yet enough evidence on which to base recommendations for the selection of variables and functional forms"（Sauerbrei 2020, PMID 32266321），并强调本研究是 pre-specified + 透明报告 + 敏感性分析 | Methods / Response letter | 需人工（引擎不做 MFP） |
| R9 | "Is the sample size adequate for a non-linear model?" | "The full model estimated [d] parameters from [E] events ([E/d] per parameter), satisfying the recommended minimum of 15 events per parameter." | Methods | 已自动出（`rcs_diagnostics()` → `events_per_parameter` / `epp_ok`；EPP < 15 时 CLI 会打 WARNING，此时**改写成 Limitations 里的坦白句**，不要照抄上句） |
| R10 | "Could the U-shape be due to reverse causation?" | "Reverse causation cannot be excluded: participants with subclinical disease may have low [EXPOSURE] at baseline. We therefore [excluded events in the first 2 years / excluded participants with prevalent disease / examined a negative control outcome], and the shape of the association was unchanged." | Limitations 专段 | 需人工。经典类比：酒精 J 型在常规分析里存在，MR 分析里消失（Kassaw 2024, PMID 38508868，"P nonlinearity ≥ 0.21 for all outcomes"） |
| R11 | "Was the proportional hazards assumption checked?"（Cox + RCS 时几乎必问） | "The proportional hazards assumption was assessed with scaled Schoenfeld residuals for each spline term (global P = [x])." | Methods | 已自动出（`rcs_diagnostics()` 调 `survival::cox.zph()`，写入 `diagnostics.ph_global_p` / `ph_spline_p`；global P < 0.05 时 CLI 打 WARNING） |
| R12 | "How was missing data handled before splining?" | "Multiple imputation by chained equations (m = 20) was performed; **the knot locations were fixed once on the complete-case analysis set and reused in every imputed dataset**, and estimates were combined by Rubin's rules." | Methods | ❌ **引擎不支持插补**：`fit_rcs()` 走 `stats::complete.cases()`，`n_dropped` 记录被删行数。要做 MI 必须自己在外层做，并把 `--knot-values` 显式传进来固定结点 |
| R13 | "Please report the effect size, not just a figure." | "Across the interquartile range of [EXPOSURE] ([Q1] to [Q3]), the [HR/OR] was [x.xx] (95% CI [x.xx–x.xx]); [HR/OR]s at the 10th, 25th, 75th and 90th percentiles versus the referent are given in Table [N]." | Results + 一张点对比表 | 已自动出（`point_contrasts()` → `*_point_contrasts.csv`，默认 P10/P25/P75/P90 + IQR 对比）。⚠️ 非线性显著时**不要**再报 "per 1-unit HR" |
| R14 | "The spline was fitted on the raw, strongly skewed exposure." | "[EXPOSURE] was log-transformed before spline modelling because of its right-skewed distribution; the x-axis is labelled on the original scale." | Methods + 图注 | 需人工（在传给引擎之前变换；`rcs_diagnostics()` 会给 `skewness` 与 `tail_ratio = P99/median` 帮你判断） |
| R15 | "The regression models are survey-weighted but the spline figure appears not to be." | "All estimates, including the spline curve, incorporate the complex survey design (sampling weights, strata and primary sampling units), so that the figure and the regression tables come from the same weighted model." | Methods | 已自动出（传了 `--weights` + `--svy-strata`/`--svy-psu` 时 `methods_en()` 追加该段，`legend_en()` 追加一句加权声明）。⚠️ 但阈值分析那一段**不是**设计基的，见 §4.5 |
| R16 | "The inflection point is reported to three decimals with no confidence interval." | "Threshold analysis identified an inflection point at [EXPOSURE] = [K] (95% CI [K1] to [K2]; P for log-likelihood ratio test [p]; Table [N])." | Results + 阈值表 | 已自动出：`.smart_round()` 按暴露量程自动定小数位；CI 优先 bootstrap（`--boot N`），否则回落 `segmented_breakpoint()`（Muggeo 法），`ci_source` 记录来源。**本领域 11 篇实证论文无一报拐点 CI，这是净加分项** |
| R17 | "You conclude the association is linear because P-non-linearity > 0.05." | "There was no statistical evidence of departure from linearity (P-non-linearity = [x]); given the limited power of this test, this should not be read as evidence that the association is linear." | Results（第一句）+ Limitations | 已自动出（`results_en()` 在 p_nl ≥ alpha 分支里刻意只写 "no statistical evidence of departure from linearity"，不写 "was linear"） |
| R18 | "You call it U-shaped but the two segment slopes are both positive." | 形状词必须与两段斜率一致：U 形 = 一负一正；L 形/饱和 = 一显著一趋近无效；倒 U = 一正一负 | Results | 半自动：`classify_shape()` 从拟合值推断形状并把依据写进 `shape_evidence`（含内部极值位置与前后半段斜率）。**这是一个 claim，必须你亲自比对图与 `_threshold_table.csv` 的两行斜率再采信** |
| R19 | "The abstract presents [K] as a clinical cut-off, but the likelihood ratio test was P = 0.07." | "Exploratory threshold analysis suggested a potential inflection point at [K]; because the likelihood ratio test did not reach conventional statistical significance, this value is preliminary and hypothesis-generating and requires external validation before any clinical application." | Results 末句 + 从 Abstract 删除 | 已自动出（`results_en()` 在 `lrt_p ≥ alpha` 时把开头换成 "Exploratory threshold analysis suggested a potential…" 并追加降调句；中文版同理） |
| R20 | "The paper says five knots but lists four percentiles."（BMJ Open 2025 真实发表过这个错，见 `05-reporting-norms.md` §1.1） | 不写死数字，让计数与百分位从同一个对象渲染 | Methods + 图注 | 已自动出（`.knot_sentence()` 从 `obj$nk` 与 `obj$knot_pct` 同源生成，结构上无法不一致） |
| R21 | "P = 0.000 is not a valid P value." / 全文 `P for nonlinear` 与 `P for non-linearity` 混用 | 统一为 `P < 0.001`；标签全文统一为 `P-overall` / `P-non-linearity`（含图注、表注、摘要） | 全文 | 已自动出（`.pfmt()` / `.pbare()` / `.peq()`；`.peq()` 专门防 "P = <0.001" 这种混合写法） |
| R22 | "Figure 1 says the lowest risk is at 24.8 but Table 2 says the inflection point is 27.1 — which is it?" | "The lowest point of the spline curve ([nadir]) and the inflection point of the two-piecewise model ([K]) are different quantities: the former is the minimum of a smooth curve, the latter the point at which two straight lines meet. Their divergence reflects the curvature of the association rather than a contradiction." | Results | 已自动出（`results_en()` 在 nadir 与 cut 相差 > 5% 量程时自动插入该段） |
| R23 | "The two subgroup curves were fitted separately, so you cannot claim their shapes differ." | "Both curves arise from a single restricted cubic spline analysis using [STRATIFIER] as a stratifier, and the reference value ([REF]) was identical in both subgroups. P for interaction = [x]."（BMJ 2019 l6055 的黄金句式） | 分层图图注 | ❌ 引擎不做分层/交互，见 SKILL.md「When this is the wrong tool」→ `interactionRCS` 包 |
| R24 | "How many exposure–outcome pairs did you examine? Was any multiplicity correction applied?" | "This analysis was pre-specified as a single exposure–outcome hypothesis; [N] exposures were examined in total and P values were [not adjusted / adjusted by the Benjamini–Hochberg procedure]. The NHANES cycles [YYYY–YYYY] were selected because [reason], and all cycles with the required measurements were included." | Methods（"Multiplicity and data-period justification" 小节） | 需人工。这是 PLOS Biol 2025 对 NHANES 套路论文的核心批评（Suchak 2025, DOI 10.1371/journal.pbio.3003152：28 个抑郁-预测因子关联经 FDR 后仅 13 个仍显著） |

---

## 2. 九大陷阱与对策

编号沿用 `research/06-pitfalls.md` §0 的 P1–P9。「引擎」列说明本 skill 做到哪一步、剩下什么要人管。

### P1 · knot 数/位置随手定，且不报告

- **症状**：Methods 只写 "restricted cubic splines were used"；或写了数量不写位置；或 k=4 但从没解释为什么。
- **为什么要命**：拟合对 **knot 数量** 的依赖远大于对位置的依赖（Schuster 2022, PMID 38455295：「generally the fit of a spline model is more dependent on the number of knots than on the knot locations」）。数量没交代，等于没交代模型。
- **对策**：默认 k=4，位置取 Harrell 百分位（`HARRELL_PCT`，k=3→10/50/90，k=4→5/35/65/95，k=5→5/27.5/50/72.5/95）；Methods 写死「数量 + 百分位 + 对应原始取值 + pre-specified，未依赖结局选取」；**强制**跑 3/4/5 结点敏感性分析入附录。
- **引擎**：`rcs_knots()` 硬编码 Harrell 百分位；`knot_sensitivity()` 默认跑 3,4,5（`--sensitivity`，`--no-sensitivity` 关闭）；`.knot_sentence()` 保证数量与百分位不可能打架。
- **必须做敏感性分析的触发条件**（任一命中即跑，别省）：暴露明显偏态（`|skewness| > 1` 或 `tail_ratio = P99/median > 3`，两者 `rcs_diagnostics()` 都给）；主结论依赖形状（声称 J/U/L 型、阈值、平台期）；P-non-linearity 落在 0.01–0.20 灰区；事件数 < 200 或 EPP < 15；审稿人已经问了。
- **反面模式**：在 k=3..7 里按 AIC 挑最小的然后只报那一个。这是 data-driven model selection，后续 CI 与 P 值都不再有名义覆盖率。若非做不可，必须在 Methods 披露"结点数由 AIC 在 3–7 中选出"并把它算作探索性分析。

### P2 · 把 "P for non-linearity" 当成"有没有阈值 / 是不是 U 型"的检验

- **它检验什么**：H0 = 第 2…k−1 个样条项系数同时为 0，df = k−2。仅此而已。
- **它不检验什么**（四条误读，逐条对应正解）：

  | 常见误读 | 实情 |
  |---|---|
  | "P<0.05 → 存在阈值/切点" | 非线性 ≠ 分段常数 ≠ 存在断点。Harrell 的验证条件是：关系在切点处**不连续**且切点之间**平坦**——生物标志物上几乎从不成立 |
  | "P<0.05 → 是 U 型" | 非线性检验对形状不可知（shape-agnostic） |
  | "P>0.05 → 关系是线性的" | 这是"接受零假设"。事件数少时该检验功效很低 |
  | "P 值大小反映非线性强弱" | 大样本下极微弱曲率也会 P<0.001 |

- **更深一层：不要用它做模型选择**。"先检验线性，不显著就退回线性模型" 这套流程会把关联检验的 type I error 抬高约 50%（Grambsch & O'Brien 1991, PMID 2068422：「In the case of quadratic regression, the type I error will be increased by roughly 50 per cent.」）。所以：**无论 P 如何都保留样条模型和曲线图**。
- **引擎**：`fit_rcs()` 同时算 `p_overall`（联合 Wald，df=k−1）与 `p_nonlinear_lrt`（LRT，df=k−2）；加权/robust 下 LRT 不可用，自动回落 `p_nonlinear_wald` 并在 Methods 里说明。`results_en()` 在 p_nl ≥ alpha 时不会写 "was linear"。
- **Wald 会高估**：同一模型（47 events）实测 Wald 非线性 χ²=60.10 vs LR χ²=42.44，差 40%（`research/04-implementation.md` §已验证）。能用 LRT 就用 LRT，引擎已自动优先。

### P3 · 参考值无脑取中位数 / nadir

- **三个机制性事实**：
  1. 参考值只改变曲线的**垂直位置**，不改变形状、单调区间与 nadir（Austin 2025, PMID 39431319：「the choice of reference level will not change the intervals in which the curve was increasing and the intervals in which the curve was decreasing」）。
  2. 参考点处 CI 宽度恒为 0，是构造性人工产物（Discacciati 2025 IJE：「the OR is 1, and the CI has width zero by construction」）。**参考值放哪儿，CI 的"腰"就在哪儿**——放稠密区整条曲线 CI 更窄，放稀疏区整体撑宽，直接影响"哪一段显著"的视觉印象。
  3. 参考值选临床上不可能的值会让整张图失真（Austin 2025 里 creatinine 最小值 0.000226「not clinically plausible for living patients」，改用样本均值）。
- **优先级**：① 指南/临床阈值（BMI 24、SBP 120 mmHg、LDL-C 1.8 mmol/L、HbA1c 5.7%……）——可跨研究比较，且能写"事前指定"；② 整数化的分布锚点（"最接近中位数的整数"）；③ **禁止**用本数据估出的 nadir/最低风险点当参考值生成主图与主效应量。
- **为什么 nadir 最严重**：nadir 是 data-derived optimal point。以它为参考 ⇒ (a) 所有 HR 被系统性推高（参考点被挑成了最低点），(b) CI 未计入 nadir 自身的估计不确定性 ⇒ 过窄，(c) 与 Royston/Altman/Sauerbrei 对 data-derived optimal cutpoint 的批评同源（PMID 16217841：「the use of a data-derived 'optimal' cutpoint leads to serious bias」）。
- **引擎**：`--ref VALUE` + `--ref-basis TEXT`（后者只影响 Methods 措辞）。不传 `--ref` 时默认 `median(obj$x)`。想展示 nadir 就走 `shape$nadir`（写进 `_results.json`），当 post hoc 描述性结果。
- **别忘了做**：换 1–2 个替代参考值重画，确认"哪一段 CI 不跨 1"的结论未变；不变才可以在正文断言某区间显著。

### P4 · 曲线画到样本极端值，还去解读尾部拐弯

- RCS 的定义就是在两个 boundary knots 之外强制线性——这正是它比 unrestricted cubic spline 稳的原因。**但线性尾只是把"乱扭"换成了"直线外推"，斜率仍由靠近边界的少量观测决定。** Arnes 2023（PMID 38455941）逐字：「RCS models are often unreliable in the tails, i.e., before the first boundary knot and after the last.」；「predictions for RCS models are most reliable between the boundary knots」。
- **对策**：主图 x 轴截断到 1st–99th 百分位（严格场景 2.5–97.5；n<1000 用 5–95）；图注写明截断范围与该范围内的 n；叠加直方图/rug 让读者自己判断哪一段可信；Discussion 固定句："Estimates beyond the outer knots rely on the linearity constraint imposed by the restricted cubic spline and on sparse data; they should not be interpreted as evidence of a specific dose–response shape in that range."
- **偏态暴露先变换再上样条**：否则等分位数 knot 全挤在低值端，造成 Arnes 2023 描述的"稀疏区欠拟合 + 稠密区过拟合"双失败。
- **引擎**：`--trunc lo,hi`（默认 `0.01,0.99`），`rcs_curve()` 用它定网格范围并写进 `attr(curve,"trunc_range")` 与 `_results.json` 的 `plot_range`；`plot_rcs_curve()` 只在该范围内画直方图。⚠️ **改了 `--trunc` 记得手改 Methods/图注里硬编码的 "1st and 99th"**（`methods_en()`/`legend_en()` 里是 `.ordinal(1)` / `.ordinal(99)` 写死的）。
- **另外**：不要报告样本范围外的预测值，包括 "HR at the 99.9th percentile" 这类表格行。

### P5 · 直接上 two-piecewise 找拐点并当作结论

- **四层方法学问题**：① 事后选择——拐点从同一份数据搜出来，与 optimal cutpoint 同类；② 拐点的抽样变异几乎从不报告，曲线在拐点附近平坦时似然面几乎是平的，换个 bootstrap 样本能挪很远；③ 递归算法本质是在几十上百个候选切点上跑检验取最优，多重比较未校正，**朴素 LRT 因此是 anti-conservative**（切点在 H0 下不可识别，即 Davies problem）；④ 平滑曲率与分段线性是两个不同的模型族，RCS 显著非线性 ≠ 存在断点。
- **允许做，但必须按规格做**：

  | 要求 | 具体做法 | 引擎 |
  |---|---|---|
  | 定位为探索性 | Methods 写 "exploratory, post hoc"；Abstract 不得出现拐点数值作为临床推荐 | `results_en()` 在 LRT 不显著时自动降调 |
  | 给不确定性 | 报拐点的 95% CI | `--boot 1000` 走 percentile bootstrap；否则自动回落 `segmented_breakpoint()`（Muggeo 法），`thr$ci_source` 记来源 |
  | 用对的检验 | 除朴素 LRT 外报 Davies 检验 | `davies_threshold_test()`：优先 `segmented::davies.test()`；coxph 无该方法时自建 Davies (1987) 上界近似（扫候选切点取最大 \|t\|，加 total-variation 修正），`note` 字段会说明用了哪条路径 |
  | 位置合理性 | 拐点须落在合理分位区间且两侧事件充足（建议每侧 ≥ 50 事件） | `threshold_analysis()` 的 `search` 默认 `c(0.10, 0.90)`，比文献常见的 5–95 更保守；每侧事件数要你自己数 |
  | 精度 | 按变量的临床有效位数取整 | `.smart_round()`：量程 >500→0 位，>50→1 位，>5→2 位，否则 3 位 |
  | 措辞降调 | ✅ "a possible change in slope around X" / "the association appeared to plateau above approximately X"　❌ "the threshold was X" / "X is the optimal cut-off" | — |

- **CI 宽到什么程度就该放弃阈值声明**：若拐点 95% CI 覆盖了暴露 IQR 的大部分，直接不要这个阈值——**宽 CI 本身就是发现**，写出来比藏起来强。
- **nadir ≠ 拐点**：spline 的最低点与两段式的断点是两个 estimand，通常不相等。`results_en()` 会自动加解释段（见 R22），别让读者以为你自相矛盾。

### P6 · RCS / 分类 / FP 混用且不说明

- **定位**：主分析 = 连续 RCS；分类分析只作 secondary（用**事前定义的临床/指南切点**，不用本数据搜出来的最优切点）；有条件时加 MFP 作 sensitivity。
- **给临床合作者/审稿人的一页纸弹药**：Altman & Royston, *The cost of dichotomising continuous variables*, BMJ 2006;332:1080（PMID 16675816）。
- **回应"为什么不用 FP / 不用 P-spline"**：Binder 2013（PMID 23034770）「MFP better recovers simpler functions, whereas splines better recover more complex functions」；且 STRATOS TG2 官方立场是学界尚无定论（Sauerbrei 2020, PMID 32266321）。关键是 **pre-specified + 透明报告 + 敏感性分析**，不是"选对了那个方法"。
- **三选一决策表**：单一暴露的剂量反应曲线 → RCS k=4；多个连续协变量同时定函数形式 → MFP；需要极高灵活度 + 大样本 + local structure → P-spline/`mgcv::gam`；与既往分类分析对齐 → 分类作 secondary；EPP < 10 → 线性（必要时 log 变换后线性）。

### P7 · 事件数不够还上 5 个 knot

- **自由度记账**：k 个 knot 消耗 **k−1** 个自由度。总模型 df（含所有协变量的哑变量与样条项）应 ≤ events/15（生存/二分类）或 n/15（连续结局）。
- **默认映射**（`research/06-pitfalls.md` §7.3）：

  ```
  events < 100        → 不做 RCS，用线性（必要时 log 变换）；Limitations 说明
  100 ≤ events < 200  → k = 3
  200 ≤ events < 1000 → k = 4（默认）
  events ≥ 1000       → k = 4 主分析，k = 5 敏感性分析
  ```

- **注意**：数据探索本身也花 df。在同一份数据上试了 k=3,4,5 再挑一个，实际消耗超过名义值。
- **别把 15 EPP 当铁律**：Riley 2019（PMID 30357870）「This reinforces why rules of thumb (eg, 10 EPP) should be avoided.」；van Smeden 2019（PMID 29966490）「EPV ... is not an appropriate criterion」。15/参数是本 skill 的**警戒线**，不是及格线。
- **小样本下函数形式本身不可靠**：Sauerbrei 2023（PMID 37069621）「one or more IPs [influential points] can drive the functions and models selected」。对策：做一次"剔除暴露最极端 1% 观测"的敏感性分析——尾部那几个点常常决定了曲线末端是上翘还是下弯。
- **引擎**：`rcs_diagnostics()` 输出 `n_parameters` / `events_per_parameter` / `epp_ok`；EPP < 15 时 `run_rcs.R` 打 `WARNING: ... Consider fewer knots; note it in Limitations.`

### P8 · 不引方法学文献，Methods 一句 "we used RCS"

至少引 2 篇。最小组合：**Durrleman & Simon 1989**（原始出处）+ **Harrell RMS**（结点规则）；应用侧再加 **Desquilbet & Mariotti 2010** 或 **Discacciati 2025 IJE**（当代最该引的一篇，附 R/Stata/SAS 三套代码）。完整清单见 §7。

### P9 · 把观测性 J 型曲线当因果剂量反应

- **标准反例**：酒精。常规观测 RCS 显示 J 型，遗传工具变量显示单调上升（Kassaw 2024, PMID 38508868：「In conventional analysis, the association ... was 'J-shaped'. In contrast, MR analyses supported a positive linear association ... with no evidence for curvature (Pnonlinearity ≥ 0.21 for all outcomes).」）。
- **Discussion 必须逐条讨论**：(a) reverse causation（"sick quitter"）、(b) residual confounding、(c) 暴露测量误差（会把线性关系压成看似有平台的曲线）、(d) 选择偏倚。尽量加负对照结局。
- **顺带一提**：非线性 MR 的残差法近年被证明会产生严重偏倚（Hamilton 2024, PMID 38789826；Burgess 2024, PMID 38789825）——如果用户想用 NLMR "证明"非线性是因果的，这条要提醒。

---

## 3. 中文圈惯例 vs 国际规范：18 条差异清单与 skill 立场

> 分级：🔴 方法学上有实质问题，**主动劝阻并给替代方案**；🟡 有争议/需加限定语；🟢 惯例其实没问题，**照做即可**。
> 立场一列写明本 skill 是"照做/劝阻/折中"，以及引擎里对应的开关。

| # | 中文圈惯例 | 国际规范 / 批评 | 级 | skill 立场与做法 |
|---|---|---|---|---|
| 1 | 用 `P-nonlinear` 二分决定"用样条还是线性"，不显著就退回线性报单个 OR | Harrell：「I would give the graph as the estimate of effect」；数据驱动的模型选择使后续推断失效 | 🔴 | **劝阻**。无论 P 如何都保留样条模型与曲线图。唯一允许的单数字概括是"关系单调时的 IQR 效应量"（`point_contrasts()` 的 IQR 行）。把 P-nonlinear 定位成描述性证据，不是决策开关 |
| 2 | 把 `P-nonlinear > 0.05` 写成"呈线性关系" | 未拒绝 ≠ 接受；检验功效问题 | 🔴 | **劝阻**。强制改写为"未观察到偏离线性的统计学证据（P for non-linearity = x）"，并在讨论里提功效。`results_en()`/`results_cn()` 已经这么写了 |
| 3 | 结点数不写理由、一律 4 个 5/35/65/95 | Harrell 建议按样本量调整；且应说明依据 | 🟡 | **折中**。默认 k=4，Methods 自动写出数量+百分位+原始取值+"pre-specified"，并默认跑 3/4/5 敏感性分析入补充材料 |
| 4 | 用 AIC 自动选结点数（`rcssci` 默认）、用 `.ushap/.lshap` 自动判形状 | 数据驱动选模型复杂度，未对选择过程做校正 | 🔴 | **劝阻**。默认先验固定结点数。若用户坚持 AIC 选，必须在 Methods 披露"结点数由 AIC 在 3–7 中选出"并计为探索性分析。引擎的 `classify_shape()` 虽然也自动判形状，但它**只在 P-nonlinear 显著时才谈形状**，并把判定依据写进 `shape_evidence` 供人工复核 |
| 5 | 参考点用包默认（`plotRCS` 的 `ref.value="k1"` = P5） | 参考点应是中位数、临床阈值或指南切点，并在图注写明 | 🔴 | **劝阻**。以 P5 为参考会让曲线整体上抬、右端 CI 极宽——很多"J 形/指数上升"其实是这个默认值造成的视觉假象。引擎默认中位数，`--ref` 显式指定临床值，图注强制输出参考值数值 |
| 6 | RCS 说"不能算拐点"，改用两段式回归给拐点 | 前半句**正确**（样条结点 ≠ 拐点）；后半句问题在于切点从数据里搜出来、朴素 LRT 的零分布不对 | 🔴 | **折中**：保留他们要的表，但 ① 除 LRT 外报 Davies 检验；② 必须报拐点 95% CI；③ 表注注明"切点为数据驱动估计"。三条引擎都已内建 |
| 7 | 拐点报 3–4 位小数（如 `11.678`）当精确临床切点写进摘要 | 断点估计的 CI 通常很宽 | 🔴 | **劝阻**。`.smart_round()` 按量程取整，拐点永远与 CI 同行呈现；CI 跨越大半个取值范围时明写"拐点位置不精确" |
| 8 | LRT P ≥ 0.05 时仍照报拐点 | 无阈值效应证据时报拐点是过度解读 | 🔴 | **折中**：表照出，结论行自动写降调句，且**禁止**入摘要。`--threshold auto`（默认）在 P-nonlinear ≥ alpha 时干脆不跑 |
| 9 | 三分位/四分位分组 + P for trend 与 RCS 并列 | 分类化损失信息、切点任意；但作为次要分析是可接受且期刊常要求的 | 🟢🟡 | **照做**。RCS 定为主分析、分组定为次要；用 median-of-group 赋值算 P for trend 时在 Methods 写清（引擎不做分组分析，需人工） |
| 10 | NHANES 论文的 RCS 部分不加抽样权重，而基线表和主回归加权 | 加权与不加权混用 ⇒ "主分析"和"曲线"不是同一个模型 | 🔴 | **劝阻**。`--weights/--svy-strata/--svy-psu` 走 `survey::svyglm`/`svycoxph`，曲线与表格来自同一加权模型。代价：LRT 不可用，自动回落 Wald 并在 Methods 说明 |
| 11 | 三个调整模型（Model 1/2/3）各自跑 RCS，结点位置随样本量变 | 不同模型间曲线不可比 | 🟡 | **折中**：先定 complete-case 分析集，结点位置一次定死，三个模型共用。引擎内部 `knot_sensitivity()` 复用 `obj$data`（已是 complete-case 子集）；跨调整层级要你用 `--knot-values` 显式锁死 |
| 12 | 图内 P 值可手填（`ggrcs(Pvalue=...)`） | 图表不一致风险 | 🔴 | **劝阻**。引擎无手填入口：`plot_rcs_curve()` 的 `p_overall`/`p_nonlinear` 只能从拟合对象传入 |
| 13 | `P = 0.000` | 应 `P < 0.001` | 🟡 | **照办**。统一走 `.pfmt()`/`.pbare()`/`.peq()` |
| 14 | 单暴露-单结局、不做多重比较校正、随意截取 NHANES 周期 | PLOS Biol 2025 的核心批评 | 🔴 | **劝阻**。报告里自动加一节 "Multiplicity & data-period justification"：为什么选这些周期、是否做 FDR、探索了多少个暴露（引擎不生成，需人工，见 R24） |
| 15 | 大量使用 `plotRCS` | 已于 2023-11-14 从 CRAN 移除，`install.packages("plotRCS")` 会失败 | 🟡 | **不用**。本 skill 走 `Hmisc::rcspline.eval` + 原生 `glm`/`coxph`/`survey` + `ggplot2`，不依赖 `plotRCS`/`ggrcs`/`rcssci` |
| 16 | 形状命名（U/J/L/倒 U/S/饱和） | 描述性命名本身无害，但要有曲线和 CI 支撑 | 🟢🟡 | **照做但加门槛**：① 两端 CI 不能宽到无法支持形状判断；② "U 形"需两侧斜率方向相反且各自显著。`classify_shape()` 内部就是按内部极值 + 前后半段斜率判的，依据存在 `shape_evidence` |
| 17 | 曲线画到暴露的极端值（0–100 百分位） | 尾部稀疏、CI 极宽，视觉上放大"上翘" | 🟡 | **照办**：默认裁到 1st–99th（`--trunc`），图注注明 |
| 18 | 底图直方图 + 双 y 轴 | 国际期刊也接受（rug/density 更常见），且有信息价值 | 🟢 | **照做，且设为默认**。`--layout overlay`（NHANES 家族式，直方图走 `sec_axis`）/ `--layout stacked`（分面，需 patchwork） |

**一句话立场**：中文圈那条流水线（连续入模 → 分位数分组+P for trend → RCS 曲线 → 阈值效应表 → 亚组森林图）**产物清单是对的**，本 skill 一次性把 RCS 图 + 阈值表 + 敏感性分析都给出来；被劝阻的从来不是"你要什么产物"，而是"你怎么得出那个数字、以及你敢把它写多硬"。

---

## 4. 投稿前逐项打勾

### 4.1 Methods 必须出现的 10 项

- [ ] **1. 用了 RCS，且引了 ≥2 篇方法学文献**（见 §7）
- [ ] **2. 结点数 + 具体百分位 + 对应原始取值 + "pre-specified，未依据结局选取"**
- [ ] **3. 参考值 + 选择依据 + "CI zero-width at the referent by construction"**
- [ ] **4. 两个 P 值都报**，并分别说明 H0 与 df（P-overall：全部 k−1 项的联合 Wald，df=k−1；P-non-linearity：LRT 或 Wald，df=k−2），并声明它**不检验也不定位阈值**
- [ ] **5. 曲线横轴截断范围**（百分位 + 原始取值），以及"尾部为线性外推、不作解释"
- [ ] **6. 敏感性分析**：结点数（3/4/5）；参考值；（可选）MFP / P-spline；（建议）剔除极端 1%
- [ ] **7. 事件数 / EPP 与总 df 的核算**
- [ ] **8. 缺失数据处理**，且写明 knot 位置在所有插补集/所有调整模型间固定
- [ ] **9.（Cox）PH 假定检验**；（NHANES）加权声明，并明说曲线与表格来自同一模型
- [ ] **10. 做了阈值分析的话**：拐点搜索算法 + 搜索区间 + 两段式模型类型 + LRT + Davies + 拐点 CI 来源，并写明 "exploratory, post hoc"
- [ ] **11.（送分项）软件、版本、包名具体到函数**：`Analyses were performed with R version 4.x.x ... Restricted cubic spline bases were generated with Hmisc::rcspline.eval(); models were fitted with survival::coxph()/stats::glm() [survey::svycoxph()/svyglm() for weighted analyses]; threshold analysis used the segmented package; figures were produced with ggplot2.`
      —— 别在 Methods 说 `rms` 却实际上跑的是别的东西。`session_info.txt` 里有你实际跑的版本。

对应 Discacciati 2025 IJE 的 **Table 2 checklist**（论文自带，可作为最后一道对照）：
Part 1 = a. 定义结点数与位置（起手 3–4 个并检查稳健性）；b. 用定义好的样条变换拟合，用 AIC/BIC + 视觉比较；c. 输出解释（非线性检验：除第一项外全部样条项的联合 Wald，或比较 linear vs RCS 的 LRT；总体关联检验：含第一项的全部样条项联合 Wald）。
Part 2 = a. 出效应量随协变量变化的图（定义参考值；考虑加直方图或 rug；相对效应量用对数 y 轴）；b. 如相关，再出一张预测值（如事件概率）的图。

### 4.2 图注八要素

主图图注必须同时含下面八条，缺一即扣分（`legend_en()` 全部覆盖，核对即可）：

- [ ] ① **实线 = 点估计，阴影 = 95% CI**
- [ ] ② **结点数与百分位位置**
- [ ] ③ **参考值 + `HR/OR = 1.00` 的水平虚线**，并说明参考点处 CI 宽度为 0 是构造性结果
- [ ] ④ **拐点垂线与数值**（做了阈值分析时；引擎画成红色虚线 `#d1495b`）
- [ ] ⑤ **x 轴下方/次坐标轴的分布图**（直方图 / rug / density），并说明它在哪个轴上
- [ ] ⑥ **相对效应量用对数 y 轴**（引擎在 log 空间作图、刻度标 `exp()`，图注会写 "The y-axis is on a logarithmic scale."）
- [ ] ⑦ **逐条列出全部调整变量**（禁止 "adjusted for confounders"）+（NHANES）加权声明
- [ ] ⑧ **`P-overall` 与 `P-non-linearity`** + 缩写表

分层图另加一句（引擎不生成，人工加）：**"Both curves arise from a single restricted cubic spline analysis using [STRATIFIER] as a stratifier, and the reference value was identical in both subgroups. P for interaction = [x]."**

### 4.3 表注必需项

阈值效应表（`*_threshold_table.csv`，由 `threshold_table()` 生成）的表注必须含：

- [ ] **完整调整变量清单**（与图注一致，逐条列）
- [ ] **模型类型**：two-piecewise linear / segmented logistic / two-piecewise Cox proportional hazards（按结局类型写准，别把 logistic 写成 "two-piecewise linear"）
- [ ] **（NHANES）"All estimates are weighted to account for the complex, multistage survey design."**
- [ ] **拐点是怎么找的**："The inflection point was identified by a recursive algorithm that scanned candidate turning points between the 10th and 90th percentiles of [EXPOSURE] and selected the value maximizing the model log-likelihood."
- [ ] **LRT 在比什么、P<0.05 意味着什么**："The log-likelihood ratio test compares the two-piecewise model with the single-line model; P < 0.05 indicates that the two-piecewise model fits the data significantly better."
- [ ] **切点是数据驱动的**："Because the cut-point was estimated from the same data, the likelihood ratio test is anti-conservative; the Davies test P value, which accounts for the unidentified cut-point under the null, is reported alongside."
- [ ] **拐点 CI 的来源**（bootstrap B 次 / segmented 的 Muggeo 法）
- [ ] **缩写行**

表体的行集合（引擎默认已是最全的并集）：`Fitting by standard linear model` → `Fitting by two-piecewise model` → `Inflection point (K)` +CI → `< K` → `≥ K` → `Effect ratio (slope2/slope1)` 或 `Effect difference`（线性结局） → `P for log-likelihood ratio test` → `P for Davies test`。

### 4.4 全文一致性扫描

投稿前 grep 一遍：

- [ ] 结点数的**数字**与百分位**个数**一致（真实发表过 "five knots (at the 5th, 35th, 65th and 95th percentiles)"）
- [ ] 没有 `P = 0.000`，没有 `P = <0.001`
- [ ] `P-overall` / `P-non-linearity` 的**写法**全文统一（含摘要、图注、表注、补充材料）
- [ ] 每一个 "decreased by X%" 旁边的比值都 < 1，每一个 "increased by X%" 旁边都 > 1（真实发表过 "decreased ... by 35% (HR: 1.35)"）
- [ ] 形状词与两段斜率方向自洽
- [ ] 图里的 P 值 = 表里的 P 值 = 正文的 P 值（都应来自同一次运行的 `_results.json`）
- [ ] 图、表、正文来自**同一模型**（同一套协变量、同一 complete-case 集、加权状态相同）
- [ ] 摘要里没有 LRT/Davies 不显著的拐点
- [ ] 拐点小数位与暴露测量精度匹配

> **不要手抄数字**。`_results.json` 是唯一真值源；任何估计变了就重跑，不要在正文里改数。

### 4.5 引擎覆盖不到、必须人工补的 6 件事

诚实清单——这些 `run_rcs.R` **不做**，别以为跑完就齐了：

1. **多重插补**。`fit_rcs()` 走 `stats::complete.cases()`，删掉的行数记在 `n_dropped`。要做 MI 得在外层做，并用 `--knot-values` 把结点锁死。
2. **分层 / 交互曲线**。引擎只出单条曲线。分层曲线要单一模型 + stratifier + 共同参考值 + `P-interaction`，见 `interactionRCS` 包。
3. **分位数分组 + P for trend**、**亚组森林图**。中文圈期待的"三件套"里这两件引擎不产。
4. **复杂抽样下的阈值分析不是设计基的**。`.fit_piecewise()` / `.fit_single_line()` 只把 `--weights` 当权重传给 `coxph`/`glm`，**不带 strata 与 PSU**；`davies_threshold_test()` 与 `segmented_breakpoint()` 里的基线模型**连权重都不带**。所以：加权数据的曲线与主表是设计基的，**阈值表的标准误不是**。要么在表注坦白这一点，要么在未加权子分析里做阈值分析并说明。
5. **MFP / P-spline 对照**。审稿人问起（R8）要自己跑。
6. **多重性与数据周期的正当性**（R24）。

---

## 5. 用户粘贴 EmpowerStats / Zstats 输出让你解读时

中文圈用户经常直接把平台输出的三线表粘过来问"这个 P 什么意思""怎么写成文字"。先做 token 映射，再做补问。

### 5.1 token → 统一内部结构映射表

内部结构沿用 `threshold_analysis()` 的返回值命名，这样解读完可以直接接上引擎的措辞函数。

| 平台里可能出现的写法 | 内部字段 | 说明 |
|---|---|---|
| `Model I` / `Model 1` / `Fitting model by standard linear regression` / `Fitting by the standard linear model` / `Standard linear model` / 模型 I / 线性回归模型 / 标准线性模型 | `single` + `single_p` | 单段模型的效应量与 P。作用是给出"若强行当线性"的参照 |
| `Model II` / `Model 2` / `Fitting model by two-piecewise linear regression` / `Two-piecewise linear regression model` / 模型 II / 两段式线性回归模型 / 分段线性模型 | —（下面几行的容器行） | 注意结局是二分类时严格应叫 segmented logistic regression，生存时叫 two-piecewise Cox proportional hazards model |
| `Inflection point` / `Inflection point of <var>` / `Turning point (K)` / `Breakpoint` / `Threshold` / `Threshold value` / 拐点 / 转折点 / 阈值 | `cut` | 只有点估计的话，见 §5.2 第 1 条 |
| `< K` / `≤K` / `Effect 1` / `Slope 1` / 拐点前 / 第一段 | `slope1` + `slope1_p` | |
| `> K` / `≥K` / `Effect 2` / `Slope 2` / 拐点后 / 第二段 | `slope2` + `slope2_p` | |
| `Effect 2 − Effect 1` / `Slope 2 − Slope 1` / `Effect difference` / 效应差 | `diff` + `diff_p` | 线性结局是斜率之差，比值尺度（logistic/Cox/Poisson）是斜率之比。引擎的 `threshold_table()` 会按结局类型自动切换行标签为 `Effect difference` 或 `Effect ratio` |
| `P for log likelihood ratio test` / `Log likelihood ratio` / `LRT P` / `P for likelihood test` / 对数似然比检验 | `lrt_p` | **平台给的通常是朴素 LRT，没有对切点搜索做校正** |
| `P for overall` / `P-overall` / 总体关联 | `p_overall` | |
| `P for nonlinear` / `P-nonlinear` / `P for non-linearity` / 非线性 P 值 | `p_nonlinear_reported` | |

### 5.2 解读时必须主动补问 / 补做的事

按重要性排序，前三条是硬的：

1. **拐点的 95% CI 呢？** 平台几乎从不给（本领域 11 篇实证论文无一例外）。没有 CI，那个拐点就只是个点估计。
   → 补做：拿原始数据跑 `Rscript scripts/run_rcs.R ... --threshold yes --boot 1000`，或至少让 `segmented_breakpoint()` 给一个 Muggeo CI。
   → 如果拿不到原始数据：明确告诉用户"这个数字的不确定性未知，不能当临床切点用"。
2. **做 Davies 检验了吗？** 平台的 `P for log likelihood ratio test` 是朴素 LRT，切点是从数据里搜出来的，零分布不对（Davies problem：nuisance parameter not identified under H0），**它偏向于显著**。
   → 补做：`davies_threshold_test()`。Davies P ≥ 0.05 而 LRT P < 0.05 时，`results_en()` 会自动追加一句把结论降级为 exploratory。
3. **加权了吗？** 如果是 NHANES：曲线加权了吗？主回归加权了吗？两者是同一个模型吗？分组和阈值分析呢？
   → 混用是这条流水线最常见的实质缺陷。至少要让用户在 Methods 里明说。
4. **P-nonlinear 是多少？** 如果 ≥ 0.05 却做了阈值分析，需要 P9 式的"两种分析检验不同东西"的解释段（见 §6 的模板 C 与 `05-reporting-norms.md` §4 Step 6）。
5. **结点数与百分位是什么？** 表里通常没有，但正文要写。顺带确认数量与百分位个数一致。
6. **参考值是什么？** 如果曲线是平台默认（有些包默认 P5 而非中位数），右端 CI 会异常宽，"指数上升"可能是假象。
7. **拐点的小数位合理吗？** `9.104`、`11.678` 这种要按暴露的测量精度回退。
8. **分段标签和拐点数值是不是同一个数？** 真实发表过表里拐点写 11.678、分段行却写 "WWI < 1.359"（把上一行标准模型的 OR 误填成切点）的事故（PMC11541712 Table 3）。逐行核一遍。
9. **两段斜率的方向和文字里的形状词一致吗？** U 形 = 一负一正；L 形/饱和 = 一显著一趋近无效。
10. **"decreased by X%" 的方向对不对？** 比值 <1 → `(1−ratio)×100% lower`；>1 → `(ratio−1)×100% higher`。引擎的 `pct_phrase()` 就是干这个的。

### 5.3 把平台输出改写成合规正文的骨架

拿到映射结果后，按 Results 三段式填：
**① 形状句**（P-overall + P-non-linearity + 形状词 + 指向图）→ **② 拐点句**（拐点值 + 单位 + CI + LRT P + Davies P + 指向表）→ **③ 两段效应句**（两段各自的效应量 + 95% CI + P + effect difference/ratio）。
LRT 或 Davies 不显著就整段降调，并从摘要里删掉拐点。逐字模板见 `references/reporting-templates.md`。

---

## 6. 什么时候应该劝用户别这么做

得体的劝阻 = **先承认他的目标是合理的 → 说清代价（带出处）→ 给一个能拿到手的替代物**。不要只说"这样不行"。

### 模板 A · 用户想按 P 值二选一，删掉样条只报线性

> **场景**：「P for nonlinearity = 0.31，那就说明是线性的吧，图和样条模型都删掉，直接报 per-1-unit 的 OR。」

> 「这个 P 只说明**没有检测到**偏离线性的证据，不等于关系就是直线——尤其在事件数不多的时候，这个检验的功效本来就低。更麻烦的是，'先检验线性、不显著就退回线性模型' 这个流程本身会把后续关联检验的 I 类错误抬高约 50%（Grambsch & O'Brien, Stat Med 1991, PMID 2068422），因为模型是看着数据选的，后面所有 CI 和 P 值就不再有名义覆盖率了。
>
> 我建议这样：**曲线图和样条模型都留着**，正文写成 'a significant overall association (P-overall < 0.001) with no statistical evidence of departure from linearity (P-non-linearity = 0.31)'；同时给一个 IQR 效应量作为单数字概括——`_point_contrasts.csv` 里已经算好了 Q3 vs Q1 的 OR 和 CI，这是 Harrell 认可的、关系单调时唯一站得住的单数字写法。这样你想要的那个'一个数'有了，图也保住了，审稿人问起来还有一整套敏感性分析可以给。」

### 模板 B · 用户想用 nadir（最低风险点）当参考值

> **场景**：「参考值就设在曲线最低点吧，这样 HR 都大于 1，看起来更清楚。」

> 「'看起来更清楚' 恰恰是问题所在——**因为参考点被挑成了最低点，所有 HR 都会被系统性推高**，而且 CI 没有计入 nadir 本身的估计不确定性，会偏窄。这跟 data-derived optimal cutpoint 是同一类批评（Royston/Altman/Sauerbrei, Stat Med 2006, PMID 16217841：'the use of a data-derived optimal cutpoint leads to serious bias'）。审稿人只要问一句 'how was the reference value chosen?'，这个图就很难辩护。
>
> 替代方案有两个，都能拿到你想要的效果：
> 1. **用指南/临床阈值当参考值**（比如 BMI 24、SBP 120 mmHg），`--ref 24 --ref-basis "the clinical cut-off"`。曲线形状完全不变——参考值只平移垂直位置，不改变单调区间和最低点（Austin, Stat Methods Med Res 2025, PMID 39431319）——但它变成了一个临床读者已经在问的问题，而且可以跨研究比较。
> 2. **nadir 照样报，但当 post hoc 描述性结果**：'the lowest risk was observed at approximately X'，放 Results，不做参考值。`_results.json` 的 `nadir` 字段就是它。
>
> 另外提醒一句：如果参考值放在数据稀疏区，整条曲线的 CI 会被撑宽，'哪一段显著' 的视觉印象也会变。所以不管选哪个，最好再跑一两个替代参考值确认结论稳定。」

### 模板 C · 用户想把探索性拐点写进摘要

> **场景**：「摘要结论就写 'the optimal cut-off of X was 11.7'，这样审稿人一眼就看到亮点。」

> 「这个拐点目前的证据强度撑不住 'optimal cut-off' 这个词，写进摘要风险很高：
> - LRT 的 P = [x]（[不显著 / 只是勉强显著]），而且这个 LRT 本身是**偏向显著**的——切点是从同一份数据搜出来的，在零假设下切点不可识别，朴素 LRT 的零分布不对。我们额外跑的 Davies 检验 P = [y]，它才是为这个场景设计的检验。
> - 拐点的 95% CI 是 [K1, K2]，[覆盖了暴露 IQR 的大部分 / 相当宽]。也就是说下一份数据很可能给出一个明显不同的数字。这不是我们做得不好，是这类估计的固有性质——文献里的经验是 'in almost every study where this method is applied, another cutpoint will emerge'。
>
> 我建议摘要写成：'Exploratory threshold analysis suggested a potential inflection point at approximately [K]'，正文里给完整的 CI、LRT 和 Davies，末尾加一句 'preliminary and hypothesis-generating, requiring external validation before clinical implementation'。
>
> 这样处理有个实际好处：**主动承认不确定性通常比被审稿人挖出来强**。而且我们报了拐点的置信区间——本领域绝大多数论文都没报——这本身就是可以在 Response letter 里主动提的加分项。真正想要一个能进摘要的硬数字的话，路径是在独立样本或分半样本里复现这个拐点。」

### 模板 D · 用户想在 k=3..7 里按 AIC 挑一个最小的然后只报那一个

> 「按 AIC 挑结点数本身不是罪，罪在**只报被挑中的那一个**：模型选择的不确定性没进到后续的 CI 和 P 值里，它们会偏窄偏小。
>
> 两个走法，选一个：
> 1. **（推荐）先验固定 k=4**，然后把 3/4/5 结点的曲线叠图 + AIC 表放补充材料，正文写 'results were robust to the number of knots'。引擎默认就这么跑，`_knot_sensitivity.csv/.png` 已经在输出目录里了。
> 2. **坚持用 AIC 选**：那就在 Methods 明写 'the number of knots was selected by minimizing the AIC among models with 3 to 7 knots; the final model used k knots at the … percentiles'，并把它算作探索性分析。这种写法文献里有（既给规则又给最终结果，是 AIC 路线里最严谨的写法），但比第 1 条更容易被追问。」

### 模板 E · 用户想把连续暴露切成四分位做主分析

> 「四分位分析可以留着当 secondary——期刊和临床读者都吃这一套，也方便和既往文献对齐。但它不适合当主分析：分类化假设了组内平坦、组界处跳跃，这个假设在大多数生物标志物上比线性假设**更不合理**，而且会损失功效、留下残余混杂（Greenland, Epidemiology 1995, PMID 7548341；Altman & Royston, BMJ 2006, PMID 16675816 —— 后者只有一页，很适合转给临床合作者看）。
>
> 我的建议：**RCS 连续分析作主分析（Figure 1 + Table 2），四分位作次要分析放 Table 3**，切点用指南或既往文献的既定切点、不用本数据搜出来的最优切点。Methods 加一句 'The continuous spline analysis is the primary analysis; the categorical analysis is presented as a secondary analysis using pre-defined clinical cut-offs to facilitate comparison with previous studies.' 这句话正好堵住 'you dichotomised in Table 3 but used splines in Figure 2 — which is it?' 这个必问的审稿意见。」

---

## 7. 快速引文卡

Methods 至少引 2 篇。按用途取。

| 用途 | 文献 |
|---|---|
| RCS 进入医学统计的原始出处（"we used restricted cubic splines" 的标准引文） | Durrleman S, Simon R. *Flexible regression models with cubic splines.* Stat Med 1989;8(5):551-561. PMID 2657958, DOI 10.1002/sim.4780080504 |
| 结点数/位置规则、反对 pre-test、反对分类化 | Harrell FE. *Regression Modeling Strategies*, 2nd ed. Springer 2015（在线 https://hbiostat.org/rmsc/） |
| 应用侧最常被引的 how-to（含 SAS 宏 `%RCS_Reg`；明确 overall 与 non-linear 两个检验） | Desquilbet L, Mariotti F. *Dose-response analyses using restricted cubic spline functions in public health research.* Stat Med 2010;29(9):1037-1057. PMID 20087875, DOI 10.1002/sim.3841 |
| **当代最该引的一篇**（IJE 2025，附 R/Stata/SAS 三套代码 + Table 2 报告清单） | Discacciati A, Palazzolo MG, Park JG, Melloni GEM, Murphy SA, Bellavia A. *Estimating and presenting non-linear associations with restricted cubic splines.* Int J Epidemiol 2025;54(4):dyaf088. PMID 40527479, DOI 10.1093/ije/dyaf088 |
| 面向临床医生的非数学入门 | Gauthier J, Wu QV, Gooley TA. *Cubic splines to model relationships between continuous variables and outcomes: a guide for clinicians.* **Bone Marrow Transplantation** 2020;55(4):675-680. PMID 31576022, DOI 10.1038/s41409-019-0679-x ⚠️ 常被误写成 *J Thromb Haemost*，刊名要写对 |
| "别再做分类剂量反应" 的纲领性文章 | Greenland S. *Dose-response and trend analysis in epidemiology: alternatives to categorical analysis.* Epidemiology 1995;6(4):356-365. PMID 7548341 |
| 给临床审稿人看的一页纸 | Altman DG, Royston P. *The cost of dichotomising continuous variables.* BMJ 2006;332(7549):1080. PMID 16675816 |
| data-derived cutpoint 的偏倚 | Royston P, Altman DG, Sauerbrei W. *Dichotomizing continuous predictors in multiple regression: a bad idea.* Stat Med 2006;25(1):127-141. PMID 16217841 |
| 反对 pre-test linearity 的原始证据（type I error +50%） | Grambsch PM, O'Brien PC. Stat Med 1991;10(5):697-709. PMID 2068422 |
| 样条建模的非数学化讲解（结点数 > 位置） | Schuster NA, Rijnhart JJM, Twisk JWR, Heymans MW. Front Epidemiol 2022;2:975380. PMID 38455295 |
| Cox + RCS 的图示法选择；参考值只平移不改形状 | Austin PC. Stat Methods Med Res 2025;34(2):277-285. PMID 39431319 |
| 断点回归的正确估计与检验 | Muggeo VMR. *Estimating regression models with unknown break-points.* Stat Med 2003;22(19):3055-71. DOI 10.1002/sim.1545 |
| 回应"你为什么不用方法 X"（学界尚无定论） | Sauerbrei W, et al.（STRATOS TG2）Diagn Progn Res 2020;4:3. PMID 32266321 |
| RCS vs FP 的仿真比较 | Binder H, Sauerbrei W, Royston P. Stat Med 2013;32(13):2262-2277. PMID 23034770 |
| 样本量：别迷信 EPP 经验法则 | Riley RD, et al. Stat Med 2019;38(7):1276-1296. PMID 30357870；van Smeden M, et al. Stat Methods Med Res 2019;28(8):2455-2474. PMID 29966490 |
| 尾部不可靠 / 结点选择替代算法 | Arnes JI, Hapfelmeier A, Horsch A, Braaten T. Front Epidemiol 2023;3:1283705. PMID 38455941 |
| 非线性可能是偏倚产物（J 型 vs MR） | Kassaw NA, et al. Int J Epidemiol 2024;53(2):dyae046. PMID 38508868；Hamilton FW, et al. Eur J Epidemiol 2024;39(5):451-465. PMID 38789826；Burgess S. Eur J Epidemiol 2024;39(5):447-449. PMID 38789825 |
| NHANES 套路论文的系统性批评（多重性、周期选择） | Suchak T, et al. PLoS Biol 2025;23(5):e3003152. DOI 10.1371/journal.pbio.3003152 |

---

## 附. 不确定项与来源标注

沿用调研语料里的标注，凡未逐字核对原文的地方保留不确定标记：

- **Discacciati 2025 IJE 与 Austin 2025 SMMR 的引文**经出版商网页抓取取得，未逐字核对 PDF 页码。写正式稿前请复核。
- **Desquilbet & Mariotti 2010 全文有付费墙**，调研只使用了摘要中的逐字表述；其 "5th/95th 边界 knot"、"overall vs non-linear 两个检验" 的细节由二手来源佐证，未取得原文逐字引用。
- **Harrell 的表述**多来自 hbiostat.org 在线版 *RMS* 与 datamethods 论坛回帖（URL 见 `research/06-pitfalls.md` §2.2–2.3），非纸质书页码。
- **EmpowerStats 阈值效应模块的具体递归算法细节**（步长、候选切点集合、是否对切点搜索做校正）官方文档未公开，本清单按"朴素 LRT、未校正"处理。如需确证需联系厂商或读其发表的方法学说明。
- **k 与 df 的对照表**（k−1 个基变量、非线性检验 df = k−2）在 IJE 原文中未列表，是由正文规则推出的【笔者补充】，虽然结论无争议但引用时不要说成"论文 Table 所载"。
- **"每侧 ≥ 50 事件" 的拐点邻域要求**是调研语料给的经验建议，无正式文献支撑，属【笔者补充】性质，写进稿件时不要引成规范。
- **中文圈生态的一手教程**（CSDN `dege857` 的 ggrcs 连载、`weixin_44693403` 的 Zstats 系列、知乎专栏）在调研环境下返回 403/521，只能通过搜索摘要与搜狐转载间接引用。逐字代码模板需用户自行在浏览器打开后粘贴。
- **中华系列期刊是否有成文的 RCS 报告规范**未找到公开文本（yiigle 需订阅），目前只能确认其方法学综述推荐 3–5 个结点。
- **本清单中标注"引擎已自动出"的条目**均已对照 `scripts/` 下四个 R 文件的当前实现核对；若脚本后续改动，以脚本为准。
