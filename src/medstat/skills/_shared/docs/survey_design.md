# survey_design.R —— 复杂抽样设计构造与体检层

`_shared/scripts/survey_design.R` 是全套件唯一的 NHANES 型复杂抽样设计引擎，
被各 skill（如 `rcs-analysis`）以相对路径 `source("../../_shared/scripts/survey_design.R")`
引用。本文档记录 API 用法与每条硬规则在 NCHS 官方文档中的出处；规则本身的完整调研过程见
`research/phase2/P0-survey-design.md`（下称"报告"），本文档只摘录结论与引用。

实测环境：R 4.6.0 (2026-04-24 ucrt) · survey 4.5 · mitools 2.4 · jsonlite 2.0.0（可选，仅
`write_audit_json()` 需要）。

## 目录

- [1. 设计原则（一句话版）](#1-设计原则一句话版)
- [2. API](#2-api)
  - [2.1 build_design()](#21-build_design)
  - [2.2 safe_domain()](#22-safe_domain)
  - [2.3 audit_design()](#23-audit_design)
  - [2.4 weight_advisor()](#24-weight_advisor)
  - [2.5 ms_mi_combine()](#25-ms_mi_combine)
  - [2.6 render_audit_md() / write_audit_json()](#26-render_audit_md--write_audit_json)
  - [2.7 底层辅助函数（internal, `.ms_` 前缀）](#27-底层辅助函数internal-ms_-前缀)
- [3. 每条规则的官方出处](#3-每条规则的官方出处)
- [4. 已知限制与实现细节](#4-已知限制与实现细节)
- [5. 错误码](#5-错误码)
- [6. 给下游 skill 作者的接入建议](#6-给下游-skill-作者的接入建议)

---

## 1. 设计原则（一句话版）

1. **永远先建完整 design，域分析永远用 `subset()`**——`build_design()` 只吃完整 `data`，
   `safe_domain()` 内部永远是 `subset(design, ...)`，没有"先筛数据"的等价参数（故意的设计
   约束）。
2. **周期合并系数自动算，不给"自己传一个数"的机会**——`cycle_var` 一旦给出，
   `build_design()` 内部直接把加权系数乘进去，调用方拿到的 design 对象已经是正确权重，没有
   "忘记除以 N"这个失误的落点。
3. **lonely PSU 不静默处理**——`audit_design()` 检测到域内出现单 PSU 分层时，强制给出 5×2＝10
   格的 SE 敏感性表，不替用户选一个"能跑通"的设置。
4. **MI 的 design 建在插补列表内部**——`build_design()` 接受 `list` / `mitools::imputationList`
   作为 `data`，返回 `svyimputationList`，`safe_domain()`/`audit_design()` 对它一视同仁。
5. **体检报告只报数字与出处，不替用户下最终判断**——PASS/WARN/FAIL 是机械规则触发的标签，
   人工判断仍需读 `note` 字段里的具体依据。

---

## 2. API

### 2.1 `build_design()`

```r
build_design(data, weights, svy_strata = NULL, svy_psu = NULL, svy_nest = TRUE,
             cycle_var = NULL, cycle_weight_map = NULL)
```

| 参数 | 说明 |
|---|---|
| `data` | 完整数据。三选一：`data.frame`；多重插补的 `data.frame` 列表；`mitools::imputationList`。**绝不要传已经过滤/筛选过的数据框**——这正是本模块存在的原因（报告 §2、§6 第 1 条）。 |
| `weights` | 权重列名（字符串）。不确定该用哪个权重变量时先跑 `weight_advisor()`。 |
| `svy_strata` / `svy_psu` | 分层 / PSU 列名。NHANES 数据通常是 `SDMVSTRA` / `SDMVPSU`（报告 §1.4：这是"伪分层/伪 PSU"（Masked Variance Units），不是真实抽样单元，必须逐周期用当期 Demographic 文件配套的这两列，不能跨周期混用）。 |
| `svy_nest` | 默认 `TRUE`。NHANES 的 `SDMVPSU` 编号在不同 `SDMVSTRA` 内重复使用，必须 `nest=TRUE` 才能让 `svydesign()` 正确区分（报告 §1.4）。 |
| `cycle_var` | 若数据是多个 NHANES 周期堆叠而成，传入标识每行所属周期的列名（如 `"2015-2016"`），触发自动合并系数计算（报告 §1.2/1.3）。 |
| `cycle_weight_map` | 命名数值向量，`周期代码 = 跨度年数`，用于覆盖/补充自动识别（见 §3.2）。 |

返回一个 `svydesign`/`svyimputationList` 对象，并挂了以下属性（`attr()`）供
`audit_design()`/`safe_domain()` 读取，**这些属性在 `subset()` 之后依然存在**（已实测验证，
survey 包的 `subset()` 是对输入对象的浅修改，不是重新构造）：

```
ms_provenance         "full"（build_design() 返回的对象永远是这个值）
ms_weight_var         传入的 weights 列名
ms_svy_strata / ms_svy_psu / ms_svy_nest
ms_cycle_info         cycle_merge_coefficients() 的完整返回值，或 NULL
ms_lonely_psu_default "adjust"（本库对 lonely PSU 的默认策略，见 §4.3）
ms_mi / ms_n_imputations
```

示例：

```r
source("../../_shared/scripts/survey_design.R")
des <- build_design(nhanes_df, weights = "WTMEC2YR",
                    svy_strata = "SDMVSTRA", svy_psu = "SDMVPSU")

# 多周期合并（自动算 1/N）：
des4 <- build_design(pooled_df, weights = "WTMEC2YR",
                     svy_strata = "SDMVSTRA", svy_psu = "SDMVPSU",
                     cycle_var = "cycle")  # cycle 列的值如 "2011-2012","2013-2014"

# 命中 2017-March 2020 特殊周期：
des_pp <- build_design(pooled_df, weights = "WTMEC2YR",
                       svy_strata = "SDMVSTRA", svy_psu = "SDMVPSU",
                       cycle_var = "cycle")  # cycle 列的值含 "2015-2016","2017-2020"
                       # 自动识别为 3.2/5.2，见 attr(des_pp, "ms_cycle_info")$hit_2017_2020
```

### 2.2 `safe_domain()`

```r
safe_domain(design, complete_vars = NULL, expr = NULL, label = NULL)
```

从一个（`build_design()` 或其他方式构造的）design 得到一个"域"（子组 / 完整病例集），
内部永远走 `subset(design, ...)`，**从不对 `design$variables` 做行删除**。

| 参数 | 说明 |
|---|---|
| `complete_vars` | 字符向量，域 = 这些列的 `complete.cases()`。 |
| `expr` | 字符串形式的 R 表达式，如 `"age>=18 & sex=='F'"`，在 `design$variables` 环境下求值。 |
| `label` | 可选的人类可读描述，写入 `attr(sub, "ms_domain_desc")`；不给则自动拼接 `complete_vars`/`expr`。 |

两个参数可以同时给（取交集，AND）。`design` 可以是 `survey.design` 或 `svyimputationList`；
后者会**对每个插补集分别独立求值** `complete_vars`/`expr`，各自得到自己的 keep 向量再各自
`subset()`（2026-08-14 修复：早期实现只用第一个插补集判定 keep，把同一个逻辑向量套用到全部
M 份，域内点估计与 SE 都会算错，还会吞掉 `survey:::subset.svyimputationList` 自己"subset
differed between imputations"的告警——现在这个告警在插补集之间真的不同时会正常打印出来，
不是缺陷，是设计意图，见 §4.4）。

`expr` 在 `design$variables` 环境下求值，`enclos` 指向 `safe_domain()` 的调用方（而不是这个
函数自己的内部执行帧）——这意味着 `expr` 里的名字如果不是 `design$variables` 的列，会继续往
调用方自己的变量找（和 R 里普通的非标准求值语义一致），而不会误撞进 `safe_domain()` 内部的
`keep`/`n`/`parts` 这些局部变量名（2026-08-14 修复：早期版本会撞进后者，`expr="keep"` 这种
写法此前会静默返回"保留全部行"而不报任何错误，因为它意外找到了函数自己内部叫 `keep` 的变量）。

返回的对象带有：

```
ms_provenance       "subset_of_full"
ms_domain_desc       label 或自动拼接的描述
ms_domain_n_kept / ms_domain_n_dropped
```

### 2.3 `audit_design()`

```r
audit_design(design, original_data = NULL, known_pop_total = NULL, deff_vars = NULL,
             cycle_scan_var = "SDDSRVYR")
```

产出报告 §7 体检报告的全部字段，返回一个纯 list（不写文件）：

```r
list(
  status = "PASS" | "WARN" | "FAIL",   # 三档汇总：任一字段 FAIL 则整体 FAIL，否则任一 WARN 则整体 WARN
  generated_at = "...",
  n_imputations = 1L,                  # >1 表示传入的是 svyimputationList
  is_mi = FALSE,
  checks = list(                       # 每个字段都是 list(value=..., status=..., note=...)
    weight_var = ..., weight_scale_note = ..., n_unweighted = ..., n_weighted = ...,
    implied_population_total = ..., domain_retention = ...,
    strata_n = ..., psu_n = ..., design_df = ...,
    lonely_psu_count = ..., lonely_psu_strata = ..., adjust_domain_lonely_sensitivity = ...,
    nest_check = ..., deff_table = ..., subset_provenance = ..., mi_order_check = ...,
    cycle_combination = ..., df_source_for_ci = ...
  )
)
```

字段与报告 §7 表格逐条对应；`design` 可以是 `build_design()`/`safe_domain()` 产出的对象，
也可以是外部构造的 `survey.design`（此时 `ms_*` 属性缺失，相关字段会退化为 `WARN`
并说明"无法验证"，而不是假装通过）。

| 参数 | 说明 |
|---|---|
| `design` | 必填。`survey.design` 或 `svyimputationList`。 |
| `original_data` | 可选，传入建 design 之前的原始数据框，用于计算 `domain_retention`（这个 design/域相对原始数据保留了多少行）。 |
| `known_pop_total` | 可选，已知的目标总体规模（如某年龄段的官方人口估计），用于 `implied_population_total` 的 sanity check（报告 §6 第 7/10 条：这是比"点估计看起来正常"更敏锐的诊断信号）。 |
| `deff_vars` | 可选，指定要算 DEFF 的变量名；不给则自动挑选 design 里前 10 个数值型非设计列。 |
| `cycle_scan_var` | 可选，默认 `"SDDSRVYR"`（NHANES 官方的周期号列名）。当 `build_design()` 没收到 `cycle_var`（即视为单周期分析）时，`audit_design()` 会检查 design 里这一列的唯一值个数：>1 就判 `cycle_combination` **FAIL**（而不是像早期版本那样一律 PASS 并附一句"单周期分析，无需合并系数"）——这正是报告 §7 要求的"多周期未传 cycle_var 必须 FAIL"触发器，只有量级能抓到的那种静默失效（点估计不变、`n_weighted` 膨胀成 N 倍）由此被拦下。数据里没有这一列，或传 `cycle_scan_var = NULL`，都会跳过这项检查，回退到旧的"单周期，PASS"结论。 |

`audit_design()` 内部会自己 `on.exit()` 包一层 `options(survey.lonely.psu = attr(design,
"ms_lonely_psu_default") %||% "adjust")`（2026-08-14 起；见 §4.3 更新），所以 `n_weighted`/
`implied_population_total`/`deff_table` 这几个依赖方差计算的字段在**任何调用方会话状态**下
（包括 R 会话从未碰过 `options(survey.lonely.psu=...)`、其默认值是 base R 自己的 `"fail"`
的情况）都会用这个库自己文档化的默认设置去算，而不是碰运气看调用方会话里当前是什么设置——
在真实存在 lonely PSU、且 `survey.lonely.psu` 停留在 R 默认的 `"fail"` 时，这几个字段以前会
因为内部 `tryCatch()` 吞掉报错而悄悄变成 `NA` 却仍标 `PASS`；现在会用这个库的默认设置正常
算出数字，如果换了别的原因仍然算不出来，状态会诚实地标 `WARN` 并说明"这个值目前无法计算"，
不会再用 `PASS` 掩盖一个 `NA`。

示例：

```r
a <- audit_design(des, original_data = nhanes_df, known_pop_total = 245000000)
cat(a$status, "\n")
if (a$status != "PASS") print(render_audit_md(a))
```

### 2.4 `weight_advisor()`

```r
weight_advisor(data, vars, weight_candidates = NULL)
```

给出"最小公分母"权重建议（报告 §1.1）。**实现是经验性的，不是靠变量名猜语义**：对
`vars` 里每个分析变量，在 `weight_candidates`（默认自动识别 `data` 里所有形如 `^WT...` 的列）
中找"非缺失/正值行完全覆盖该变量非缺失行"的权重列，取其中覆盖人群最小（最严格）的一个；
全部变量里要求最严格权重的那个变量，决定整个分析该用哪个权重列——这就是报告 §1.1
"响应人数最少的变量决定权重"规则的直接操作化。

候选权重列的 `component`（interview / mec / fasting_subsample / ogtt_subsample /
dietary_day1 / dietary_day2 / phlebotomy / other_subsample / unclassified）**是按权重变量名
的 NCHS 固定命名规范**（`WTINT*`/`WTMEC*`/`WTSAF*`/`WTDRD1`/`WTDR2D`/`WTPH*`）打的标签，
这个命名规范可靠，因为它是官方固定的，不是本模块推断的（报告 §1.1 原表）。

```r
wa <- weight_advisor(nhanes_df, vars = c("bmi", "ldl", "fasting_glucose"))
print(wa$var_table)          # 每个变量各自的最紧覆盖权重
wa$recommended_weight        # 整体建议：所有变量里要求最严格权重的那个
cat(wa$note)
```

若变量的非缺失行找不到任何权重列完全覆盖，`status` 记为 `WARN`，`var_table` 仍给出"重叠
最多"的权重列作为参考（不拒绝出数字，报告项目原则第 2 条：圈子期待一个数字的地方不输出"拒绝
计算"）。

返回值现在多两个字段（2026-08-14 起）：

- `status`（`"PASS"`/`"WARN"`）——整体建议是否可信；
- `backtest`（data.frame，仅当算出了 `recommended_weight` 时有值）——把最终推荐的权重回代
  到**每一个**分析变量，核对它的观测行里有多少能被这个权重覆盖。

加这两个字段是为了堵两个真实会发生的失效模式：

1. **某个分析变量在这份数据里 0 观测**（合并周期后某变量只在部分周期存在，比如某个检测项目
   从某一年才开始测，早期周期里整列是 `NA`）：`n_observed=0` 时"该变量的非缺失行被权重列
   完全覆盖"这句判断在逻辑上恒真（空集被任何集合覆盖），早期实现会把这种变量的候选权重直接
   当成"最紧覆盖"选中，让一个根本没有数据的变量决定了全分析该用哪个权重。现在 `n_observed=0`
   的变量单独标 `WARN` 并**排除**在"哪个权重最紧"的比较之外，`note` 里会点名是哪个变量被排除。
2. **两个分析变量来自互不重叠的子样本**（比如两个各占 1/3 的独立化学检测子样本）：两个变量
   各自对着自己的权重列都能算出"完全覆盖"，`var_table` 两行都是 `PASS`，但最终按"最紧覆盖"
   规则挑出来的那一个权重，对**另一个**变量的观测行可能完全不覆盖（回代后覆盖行数=0）——
   这正是报告 §1.1 警告的"不要用不兼容子样本的权重硬凑"。现在选出 `recommended_weight` 后会
   自动回代到每个变量做这个核对，一旦发现某个变量被推荐权重完全盖不到，整体 `status` 降级为
   `WARN`，`backtest` 数据框把每个变量的观测行数、被推荐权重覆盖的行数、覆盖率都摆出来，
   `note` 里点名是哪个变量出问题。

### 2.5 `ms_mi_combine()`

```r
ms_mi_combine(results, design = NULL, df.complete = NULL, ...)
```

`mitools::MIcombine()` 的薄包装，堵住 `research/phase2/P1-missing-data.md` §4.3 记录的
`df.complete` 坑：`mitools::MIcombine()` **自己的默认值是 `df.complete = Inf`**——不报错，
只是悄悄算出没有上界的旧 Rubin (1987) df，而不是收缩过的 Barnard-Rubin df；在 `degf()` 只有
十几的典型 NHANES 单域设计上，这会把报出的 df 撑到几百上千，CI 因此系统性偏窄约 10–12%
（数字来自 P1 §4.3 实测，`tests/test_survey_design.R` 用本套件自己的合成数据复现了同一量级）。

`ms_mi_combine()` **拒绝**沿用 mitools 这个静默默认——`df.complete`/`design` 必须至少给一个：

| 参数 | 说明 |
|---|---|
| `results` | 传给 `mitools::MIcombine()` 的第一个参数（每次插补一个模型结果的列表），语义不变。 |
| `design` | 算这些 MI 估计所用的 `survey.design`（含 `safe_domain()` 子集）或 `svyimputationList`——传这个时 `df.complete` 自动取 `survey::degf()`（`svyimputationList` 取第一个插补的 design，插补间共享同一分层/PSU 结构，见 §4.4）。 |
| `df.complete` | 也可以直接传数字，跳过从 `design` 推导；两者至少给一个，都不给会报 `MS_INVALID_PARAMETER` 而不是静默退到 `Inf`。 |
| `...` | 透传给 `mitools::MIcombine()` 的其余参数。 |

```r
des_mi <- build_design(imps, weights = "WTMEC2YR", svy_strata = "SDMVSTRA", svy_psu = "SDMVPSU")
res <- with(des_mi, svymean(~bmi))
mc <- ms_mi_combine(res, design = des_mi)   # df.complete 自动取 degf(des_mi$designs[[1]])
# 等价于且不建议手写的裸调用：
# mitools::MIcombine(res, df.complete = survey::degf(des_mi$designs[[1]]))
```

**已知限制**：这只处理 `MIcombine()` 单个参数估计的 df；`survey::regTermTest()`/多参数联合检验
在 MI 路径下如何取合并 df 没有现成的多元 Barnard-Rubin 公式，P1 §4.4 把这个记为一个未决问题
（open_issue O2：保守取法是"被检验各项 Barnard-Rubin df 的最小值"），本函数不处理这一层，
调用方仍需按 P1 §4.4 自行决定并在 Methods 里声明。

### 2.6 `render_audit_md()` / `write_audit_json()`

`audit_design()` 本身不写文件（纯函数）。两个便捷函数：

```r
render_audit_md(audit)              # 返回 character 向量（markdown 行），自己 writeLines()
write_audit_json(audit, "out.json") # 需要 jsonlite；写文件，返回路径（invisible）
```

未来的 skill CLI（如 `run_survey_audit.R`）预期直接调用这两个函数并落到自己的 `--outdir`。

### 2.7 底层辅助函数（internal, `.ms_` 前缀）

不属于公开 API，但因为可测试性单独拆了出来，供 `tests/` 直接单元测试：

| 函数 | 用途 |
|---|---|
| `.ms_canon_cycle(code)` | 周期代码规范化（大小写/标点/"march"归一）。 |
| `.ms_unique_name(base, nms)` | 生成不与现有列名冲突的内部列名。 |
| `.ms_pop_total(design)` | `svytotal(~1, design)` 在 survey 4.5 上会报 `subscript out of bounds`（见 §4.1），这个函数注入一个唯一命名的全 1 列绕过去。 |
| `.ms_lonely_strata(design)` | 直接从 `design$cluster`/`design$strata`/`weights(design,"sampling")` 里数出"当前只剩 1 个 PSU 的分层"，对 full design 和任意 `subset()` 域都正确（原理见 §4.3）。 |
| `.ms_lonely_sensitivity(design)` | 5×2 敏感性表的实现，内部用 `on.exit()` 保证 `options()` 修改不外泄。 |
| `.ms_psu_reused_across_strata(cluster, strata)` | `nest_check` 的核心判断，接受裸向量而不是 design 对象，方便直接单元测试。 |

---

## 3. 每条规则的官方出处

以下均转引自 `research/phase2/P0-survey-design.md`（下称"报告"），该报告 §1 部分已用
`pypdf` 抽取 NCHS 官方 PDF 全文核对逐句引用；本文档不重复贴长引文，只给出条目 + 出处，
完整原文见报告对应小节。

| 规则 | 出处 | 报告小节 |
|---|---|---|
| 权重变量选择："响应人数最少的变量决定权重"（least common denominator） | *NHANES Analytic Guidelines, 2011-2014 and 2015-2016*, NCHS, 2018-12-14, §3.1.1 (p.24). <https://wwwn.cdc.gov/nchs/data/nhanes/analyticguidelines/11-16-analytic-guidelines.pdf> | §1.1 |
| N 个 2 年周期合并：新权重 = 2 年权重 ÷ N | 同上，§3.1.3 (p.26, Table F) | §1.2 |
| 1999-2002 例外：不能按 2 年权重简单相除，须用官方已给的 4 年权重 | 同上，§3.1.3 | §1.2 |
| 2017-March 2020：2015-2016 权重 × 2/5.2，2017-March2020 权重 × 3.2/5.2 | *NHANES Analytic Guidance and Brief Overview for the 2017-March 2020 Pre-Pandemic Data Files* (NCHS overviewbrief 页面原文引用)；方法学全文 Akinbami LJ et al. *Vital Health Stat 2(190)*. 2022. PMID 35593699. | §1.3 |
| 该周期禁止拆成 2017-2018 / 2019-March2020 两段分析或做趋势比较 | 同上（NCHS 原文："changes have been made to respondent sequence identification numbers and PSU and strata variables have been masked"；"Comparisons ... are not possible and should not be conducted"） | §1.3 |
| `SDMVSTRA`/`SDMVPSU` 是 Masked Variance Units，不是真实抽样单元，须逐周期用配套文件 | 同上 §1，原文见报告 §1.4（引自 `nchs_analytic_guidelines_full.txt` 945-951 行） | §1.4 |
| `nest=TRUE`：PSU 编号在不同 strata 内重复使用，须声明嵌套关系 | 同上 | §1.4 |
| 设计自由度 = PSU 数 − strata 数（不是样本量），且必须按子集重新计算 | 同上 §3.2.3.2 (p.32)；`survey:::degf.survey.design2` 源码逐字对应此公式（报告已用源码核对） | §1.5 |
| df < 8 的比例估计建议送 clearance 审查 | NCHS Data Presentation Standards for Proportions（报告 §1.5 转引） | §1.5 |
| 域分析必须用 `subset()`/`DOMAIN`/`SUBPOPN`，禁止先筛数据再建 design | 同 2011-16 指南 §3.2.3 "Subsetting data"（`nchs_analytic_guidelines_full.txt` 978-990 行） | §2 |
| lonely PSU 五种取值（`fail`/`remove`/`adjust`/`average`/`certainty`）及后果 | `?surveyoptions`（survey 包官方帮助文档）+ 报告 §4 实测量化 | §4 |
| MI 必须"design 建在插补内部"，再用 `MIcombine` 合并 | `mitools`/`survey` 官方支持路径（`svydesign.imputationList`/`with.svyimputationList`），报告 §5 实测量化六种做法 | §5 |
| 不得用 AIC/BIC/普通 logLik 比较 `svyglm`/`svycoxph` | `AIC(svycoxph 对象)` 返回 "No AIC for survey models"；`logLik(svyglm 对象)` 抛警告 "svyglm not fitted by maximum likelihood"（报告 §3.3 实测） | §3.3, §6 第 12 条 |

---

## 4. 已知限制与实现细节

### 4.1 `svytotal(~1, design)` 在 survey 4.5 上会报错

实测（本次开发过程验证，不是报告原有内容）：`survey::svytotal(~1, design)`——公式右侧是
字面量 `1` 而不是数据框里的某一列——在 survey 4.5 上直接报 `Error: subscript out of bounds`，
无论是否存在 lonely PSU、是否是 `subset()` 域。原因未深挖（怀疑是 `~1` 走了与"公式引用真实
列"不同的内部矩阵构造分支），但规避方式很直接：往 `design$variables` 里塞一个唯一命名的全 1
列，再用 `~该列名` 求 `svytotal`。`.ms_pop_total()` 就是这个规避实现，`audit_design()` 的
`n_weighted`/`implied_population_total` 与 `.ms_lonely_sensitivity()` 都通过它取总体量，
**不要在这个文件之外的代码里裸写 `svytotal(~1, ...)`**。

### 4.2 lonely PSU 检测为什么不能靠 `options(survey.lonely.psu="fail")` 试跑

报告 §4 的建议是"在 `fail` 下试跑一次，捕获报错列出具体 stratum"，但本次实测发现这个策略
**对 `subset()` 产生的域会失效**：`subset()` 保留了原始 full design 的 `$fpc$sampsize`
（每行仍标记该 stratum"官方"有 2 个 PSU），即便域内实际只剩 1 个 PSU 有非零权重，
`svytotal()`/`svymean()` 在 `fail` 模式下依然正常返回结果，不报错（这正是 subset() 比
filter-then-rebuild "安全"的机制本身，见报告 §2.3 对 `fpc` 分支的说明）。

因此 `.ms_lonely_strata()` **不依赖报错触发**，而是直接从 `design$cluster` / `design$strata`
/ `weights(design,"sampling")` 三者现算"当前非零权重行里，每个 stratum 实际还剩几个不同的
PSU"，对 full design 和任意 `subset()` 域都给出正确答案（已用 `tests/test_survey_design.R`
的 §5 節单独验证：full design 检出 0 个 lonely stratum，`rare` 域检出 6 个，与报告 §2.2 的
造数场景完全对应）。

### 4.3 `ms_lonely_psu_default = "adjust"`：`build_design()` 只记录，`audit_design()` 会生效

报告 §12.4 的 MUST 规则要求"lonely PSU 默认 adjust 并记录"。`build_design()` 构造 design
对象本身不触发任何方差计算（`svydesign()`/`subset()` 都不需要 lonely-PSU 处理），所以
**没有必要在 `build_design()` 内部修改全局 `options()`**——这样做反而会有副作用泄漏到调用方
后续无关的代码。本库的落地方式是：把 `"adjust"` 写进 `attr(design, "ms_lonely_psu_default")`
作为记录；真正需要计算方差的代码，在自己的作用域内用 `on.exit()` 包一层
`options(survey.lonely.psu = attr(design, "ms_lonely_psu_default") %||% "adjust")`，
与 `rcs-analysis/scripts/rcs_core.R` 现有的写法（第 190-192 行 `options(...); on.exit(...)`）
保持一致。

**`audit_design()` 自己就是"真正需要计算方差的代码"之一**（2026-08-14 明确化，此前这条只说
"记录不生效"，容易让人以为 `audit_design()` 自己也不生效——实际上 `audit_design()` 从一开始
就是那个"真正需要计算方差的代码"，只是早期实现忘了在自己内部套这层 `on.exit()`，导致它的
`n_weighted`/`implied_population_total`/`deff_table` 几个字段悄悄继承了调用方会话当前的
`survey.lonely.psu` 设置——如果调用方从未碰过这个 option，R 的默认值是 `"fail"`，一旦真的
存在 lonely PSU，这几个字段会因为内部 `tryCatch()` 静默吞掉报错变成 `NA`，但状态却仍然标
`PASS`，等于用 `PASS` 掩盖了"这个字段其实没算出来"）。现在 `audit_design()` 内部自己
`on.exit()` 包了这层 `options()`，调用方会话的设置不再影响这几个字段的计算结果；如果调用方
自己还想在库函数之外（比如自己写的 `svyglm()` 拟合代码）保持一致的默认设置，仍然需要自己
按上一段的写法套一层——`audit_design()` 的这层修复只覆盖它自己内部的计算，不会改调用方会话
的全局状态（`on.exit()` 用完即还原）。

### 4.4 `safe_domain()` 在多重插补场景下对每个插补集分别求值

`safe_domain(mi_design, complete_vars = ..., expr = ...)` **对每个插补集分别独立求值**
`complete_vars`/`expr`，各自得到自己的 keep 向量（2026-08-14 修复；此前的实现只用**第一个
插补集**判断哪些行满足条件，然后把同一个逻辑向量套用到所有插补集——这在 `complete_vars`/
`expr` 引用的列本身不是被插补的变量时凑巧看不出问题，但只要引用的列被插补过，各插补集里
该列在不同行上到底缺不缺失是不一样的，用第一个插补集的判定结果覆盖到其余 M-1 份会让点估计
和 SE 都算错，且不同插补集之间"域该保留哪些行"这件事本身也没有唯一答案，需要分别判定）。

修复后的行为和 `survey:::subset.svyimputationList` 自己的设计意图完全对齐：该函数本来就会对
每个插补集分别 `eval()` 传入的 subset 表达式，并在结果不一致时打印
`"subset differed between imputations"` 这条原生告警——早期实现因为往每个插补集塞的是同一个
逻辑向量，这条告警永远不会触发（表面上"安静"，实际上是缺陷把真实的告警信号也一起吞掉了）；
现在这条告警会在插补集之间的域真的不同时正常打印，这是设计意图，不是新引入的噪音。

返回对象的 `ms_domain_n_kept`/`ms_domain_n_dropped` 属性相应地：单个 `survey.design` 上仍是
标量；`svyimputationList` 上是长度 M 的向量（每个插补集各自的保留/丢弃行数），不再折叠成一个
数字——这个数字在插补集之间本来就可能不同，折叠成一个数字会掩盖这个事实。

### 4.5 `weight_advisor()` 是经验匹配，不是 NHANES 变量语义词典

`weight_advisor()` 判断"哪个候选权重列覆盖了某个分析变量的全部非缺失行"，完全基于当前
`data` 里的实际取值模式，不依赖任何硬编码的"某某变量属于哪个 NHANES 子样本"对照表。好处是
不会对不认识的变量名瞎编分类；代价是**如果传入的 `data` 里权重列本身就已经被错误地填充**
（例如某个本该是 0 的子样本权重被错填成了正数），推荐结果会跟着错——这个函数只能核对
"数据内部的一致性"，不能替代读一遍该周期的 NHANES 文档。`weight_candidates` 参数的
`component` 标签（interview/mec/fasting_subsample/...）靠的是权重**列名本身**的 NCHS 固定
命名规范（这个命名规范可靠），不是靠分析变量名去猜。

### 4.6 `audit_design()` 的 FAIL 触发器：`nest_check` 之外，`cycle_combination` 是第二条

`survey::svydesign(..., nest=FALSE, ...)` 在 PSU 编号真的跨 strata 复用时，**自己就会在构造
阶段报错**（"Clusters not nested in strata at top level; you may want nest=TRUE."），不会把
一个"nest=FALSE 但编号有歧义"的 design 对象放出来给 `audit_design()` 检查。所以
`nest_check` 里判断"是否复用"的 `.ms_psu_reused_across_strata()` 分支，在通过
`build_design()`/`svydesign()` 正常构造出的对象上几乎不会走到 FAIL；它存在的意义是给
**并非本库构造、可能是手工拼装 `$cluster`/`$strata` 字段的 design 对象**兜底。
`tests/test_survey_design.R` §4b 直接单元测试了 `.ms_psu_reused_across_strata()` 本身
（不经过 `svydesign()`），保证这条判断逻辑本身是对的。

**2026-08-14 起 `cycle_combination` 是第二条能真正走到 FAIL 的触发器**（见 §2.3 的
`cycle_scan_var` 说明）：多周期数据堆在一起、但 `build_design()` 没收到 `cycle_var` 时，
`audit_design()` 会扫描 `SDDSRVYR`（或调用方指定的列）的唯一值个数，>1 就 FAIL。此前这条
分支不存在，`cycle_combination` 在"没传 `cycle_var`"时无条件 PASS，是全部字段里**唯一一个
只有总体量级才能抓到的静默失效**（点估计不变，`n_weighted` 膨胀成周期数倍）也因此**唯一一个
没有 FAIL 出口**——现在补上了。`nchs_cycle_span()`/`cycle_merge_coefficients()`
（`build_design(cycle_var=)` 内部依赖它们）还有一个更早的拦截点：把 2019-March 2020 这个
预大流行文件的组成部分当成独立的标准 2 年周期传入，会在**构造阶段**直接 `stop()`
（`MS_CYCLE_FORBIDDEN_SPLIT`），比 `audit_design()` 事后审计更早一步挡住这类错误——见 §3
"2017-2020 特殊周期"一节和 §5 错误码表。

`audit_design()` 目前有且只有这两条能走到 FAIL 的路径（`nest_check`、`cycle_combination`）；
报告 §7 列出的其余触发器（命中 2017-Mar2020 特例但未用 3.2/5.2 系数、`subset_provenance`
明确为 false、MI 顺序反了……）目前仍然停留在 WARN/not_checked 档，或者像
2019-March2020 那样在更早的构造阶段就被拦下而根本走不到 `audit_design()`——这不是遗漏，是
"能拦得住的地方尽量往前挪，挪不到构造阶段的留在审计层"这一原则的现状快照，未来如果要继续
补齐审计层本身能识别的 FAIL 触发器，从这份清单挑。

### 4.7 `mitools::MIcombine()` 的 `df.complete` 默认 `Inf`：为什么本文件不能靠 `audit_design()` 自动拦

`research/phase2/P1-missing-data.md` §4.3 发现的坑：`mitools::MIcombine.default()` 的签名是
`df.complete = Inf`，读源码确认——`Inf` 时只算旧 Rubin (1987) df `(m-1)(1+1/r)^2`（**无上界**），
只有 `df.complete` 有限时才走 (Barnard & Rubin, 1999) 收缩公式。`degf()` 在典型 NHANES 单域
设计上通常只有个位数到十几，`MIcombine()` 默认调用会把这个 df 撑到几百甚至几千，CI 因此系统性
偏窄约 10–12%（P1 §4.3 实测量化）；`mice::pool()` 不踩这个坑，是因为它会从 `lm`/`glm` 对象
自动取 `df.residual()` 填 `dfcom`，`mitools::MIcombine()` 没有等价的自动填充。

2026-08-14 实测复现（`tests/test_survey_design.R` §10，用本套件自己的合成 MI 数据）：
`degf(design)=15` 时，`MIcombine()` 默认给出 `df≈446`，CI 比显式传
`df.complete=degf(design)`（`df≈12`）算出的 CI 窄约 9.9%，量级与 P1 §4.3 报告的 10–12% 一致。

**为什么这条不是、也不能是 `audit_design()` 里的一个 PASS/WARN/FAIL 检查项**：`audit_design()`
审计的是一个已经构造好的 `survey.design`/`svyimputationList` 对象本身（分层、PSU、权重、
自由度……），而这个坑发生在**下游**——调用方后续怎么调 `mitools::MIcombine()` 合并 MI 估计——
`audit_design()` 在这一步根本看不到那次 `MIcombine()` 调用，无法事后检查它有没有传
`df.complete`。真正能堵住这个坑的地方只有"调用点本身"，所以处置方式是加一个**替代入口**
`ms_mi_combine()`（§2.5）——它是 `mitools::MIcombine()` 的薄包装，拒绝在 `df.complete`/
`design` 都缺失时静默退到 `Inf`——而不是给 `audit_design()` 加一条检查项。下游 skill 的 MI
路径应该调 `ms_mi_combine()`，不要直接调 `mitools::MIcombine()`。

`design_df` 检查项（§2.3）的 `note` 字段在 `is_mi=TRUE` 时会打印这条提醒并指向
`ms_mi_combine()`，作为审计报告能做到的最大程度提示（提醒读报告的人"MI 场景下这个 df 不是
最终答案"），但它不能替代、也不检查调用方后续有没有真的用对 `df.complete`。

---

## 5. 错误码

统一前缀 `MS_`（对应 rcs-analysis 的 `RCS_`）：

| 错误码 | 触发条件 |
|---|---|
| `MS_MISSING_PACKAGE` | 缺少 `survey`（硬依赖，source 时即检查）或按需的 `mitools`/`jsonlite`。 |
| `MS_INVALID_PARAMETER` | 必填参数缺失/类型不对（如 `build_design()` 没给 `weights`，`safe_domain()` 两个筛选参数都没给）。 |
| `MS_EMPTY_DATA` | 传入的数据框没有行，或插补列表里某一份是空的。 |
| `MS_MISSING_COLUMNS` | 引用的列名在数据里不存在（权重列、分层/PSU 列、`complete_vars`、`weight_advisor` 的 `vars`/`weight_candidates`）。 |
| `MS_CYCLE_SPAN_UNKNOWN` | `cycle_var` 里出现了无法自动判定跨度的周期代码（典型触发者：1999-2000/2001-2002），且没有在 `cycle_weight_map` 里显式给出。 |
| `MS_CYCLE_FORBIDDEN_SPLIT` | 周期代码是"2019-2020"/"2019-March 2020"（任意大小写、空格、march/mar 拼法）——即 2017-March 2020 预大流行文件里晚于 2017-2018 的那部分单独出现，NCHS 明令禁止把它当独立标准周期分析或与 2017-2018 分开做趋势比较（§3 有出处）。在 `cycle_weight_map` 里显式给这个代码一个 span 可以绕过这条检查（和 1999-2000/2001-2002 的转义口一样，都是"默认拦、显式覆盖仍开放"）。 |
| `MS_SVYDESIGN_FAILED` | `survey::svydesign()` 本身报错（如 PSU 编号跨 strata 复用又没设 `nest=TRUE`），原始报错信息会附在后面。 |
| `MS_INVALID_EXPR` | `safe_domain()` 的 `expr` 求值失败，或求值结果不是等长逻辑向量。 |

---

## 6. 给下游 skill 作者的接入建议

1. 需要构造 design 的地方，一律 `source("../../_shared/scripts/survey_design.R")` 后调用
   `build_design()`，不要在 skill 自己的脚本里重新手写 `svydesign()`。
2. 任何"域"（子组/完整病例/年龄段…）一律用 `safe_domain()`，即使只是想做
   `complete.cases()` 也不要在原始数据框上做——这正是报告 §2.4 指出的、
   `rcs-analysis/scripts/rcs_core.R` 现有代码需要迁移过来的模式（该文件目前是自己实现的等价
   逻辑，尚未迁移到这个共享层；迁移不在本次任务范围内）。
3. 需要拟合模型（`svyglm`/`svycoxph`/...）时，仿照 `rcs_core.R` 的写法，在拟合前用
   `on.exit()` 包一层 `options(survey.lonely.psu = attr(design,"ms_lonely_psu_default") %||% "adjust")`，
   而不是依赖全局默认值。
4. skill 自己的 CLI 脚本如果要产出体检报告文件，调用 `audit_design()` 拿到 list，再用
   `render_audit_md()`/`write_audit_json()` 落盘到自己的 `--outdir`，文件命名参照报告 §12.3
   （`<prefix>_design_audit.md` / `.json`）。
5. MI 路径下需要合并多个插补的模型结果（`svymean`/`svyglm`/... 的结果列表）时，一律用
   `ms_mi_combine(results, design = 那个 svyimputationList 或 survey.design)`（§2.5），不要
   直接裸调 `mitools::MIcombine()`——后者的默认 `df.complete = Inf` 会让 CI 系统性偏窄（§4.7，
   P1-missing-data.md §4.3）。
