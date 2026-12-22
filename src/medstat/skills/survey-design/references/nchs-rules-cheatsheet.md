# NCHS 规则速查 · quick-reference

一页纸版的 `research/phase2/P0-survey-design.md` §1-§6；只给结论和数字，出处/原文引用见该报告。
拿不准某条规则时先查这里，再去 P0 报告核对原文，不要凭记忆。

## 1. 权重怎么选（least common denominator）

分析变量里"非缺失人数最少的那一个"决定整个分析用哪个权重列。

| 数据来源 | 权重变量 |
|---|---|
| 仅访谈 | `WTINT2YR` / `WTINTXYR` |
| 含 MEC 体检的任何变量 | `WTMEC2YR` / `WTMECXYR` |
| 空腹血样子样本 | 该周期 fasting subsample 权重（`WTSAF*`） |
| OGTT 子样本 | OGTT 权重 |
| 膳食回顾单日 | `WTDRD1` |
| 膳食回顾两日 | `WTDR2D` |
| 环境化学物子样本 | 对应 subsample 权重 |
| phlebotomy（2021.8-2023.8） | `WTPH2YR` |

选错不报错——`WTMEC` 该用却用了 `WTINT`，隐含总体量能偏 -23% 到 -78%（实测幅度见 P0 报告 §6
第 9 条）。工具：`weight_advisor(data, vars=...)`，CLI 里对应 `--advise-weight-vars`。

## 2. 周期合并系数

- N 个标准 2 年周期：新权重 = 2 年权重 / N（`build_design(..., cycle_var=)` 自动算，不接受手填
  一个数）。
- **例外**：1999-2000、2001-2002 没有官方给的比例系数，必须显式 `cycle_weight_map` 或直接用
  官方已发布的 4 年权重（不传 `cycle_var`）。
- **2017-March 2020 特例**：与 2015-2016 合并时，2015-2016 系数 = 2/5.2，2017-March2020
  系数 = 3.2/5.2。该文件内部**不能**再拆成 2017-2018 / 2019-March2020 两段分析或做趋势比较
  （NCHS 明令禁止，见 §1.3）；本引擎把这条规则做成了构造期硬拦截
  （`MS_CYCLE_FORBIDDEN_SPLIT`），不是审计期才发现。

## 3. SDMVSTRA / SDMVPSU

- 是 Masked Variance Units（伪分层/伪 PSU），不是真实抽样单元；必须逐周期用当期 Demographic
  文件配套的这两列，不能跨周期混用、不能自己重构。
- `nest=TRUE`（默认）：PSU 编号在不同 strata 内部重复使用，必须声明嵌套关系，否则
  `svydesign()` 会直接报错（"Clusters not nested in strata..."）。`--no-nest` 需要显式
  `--nest-reason`。

## 4. 设计自由度

`df = (域内出现过的 PSU 数) - (域内出现过的 strata 数)`，**必须对每个域重新计算**，绝不能沿用
全样本 df，更不能用样本量代替。单个标准 2 年周期的全样本 df 通常是 15（30 PSU - 15
strata）。**df < 8**：NCHS Data Presentation Standards 建议比例估计送 clearance 审查——
`audit_design()` 在这个阈值上给 WARN。

## 5. lonely PSU（一个 stratum 只剩一个 PSU）

`survey.lonely.psu` 有 5 个合法取值（第 5 个 `"certainty"` 官方帮助文档未列出，实测行为等价于
`"remove"`）：

| 取值 | 含义 | 相对保守程度 |
|---|---|---|
| `fail`（包默认） | 报错终止 | 唯一"不给错误数字"的选项 |
| `remove` | 忽略该 lonely PSU 对方差的贡献 | 最不保守，容易假阳性 |
| `certainty` | 数值上与 `remove` 恒等 | 同上 |
| `average` | 用其它 stratum 方差贡献的均值替代 | 居中 |
| `adjust` | 中心点从"该 stratum 均值"改成"总体均值" | 最保守（配合 `adjust.domain.lonely=TRUE` 更保守） |

实测同一份数据上 `svymean(~bmi)` 的 SE 能从 0.175694 摆到 0.538028（约 3 倍）——这是对一个
真实分析变量算的。**本模块的默认值是 `adjust`**（`ms_lonely_psu_default` 属性），但
`audit_design()` 检出 lonely PSU 时永远给出全部 10 格（5 取值 x 2 个 `adjust.domain.lonely`）
的敏感性表，算的是 `svytotal(~1)`（一个常数的加权总体估计，纯粹作为不需要指定分析变量的探针）
而不是任何真实分析变量，波动幅度**不等于**上面这个约 3 倍——同一份合成数据实测过 5-14 倍，
方向也可能相反。草稿 Methods 里引用的 SE 比值就是这个探针统计量，已经在句子里点名说明；如果
你需要报告某个真实分析变量的敏感性数字，要单独对那个变量重跑 `svymean()`。

## 6. 域分析：subset() 是唯一合法路径

绝不能先 `filter()`/`complete.cases()` 数据框再重建 `svydesign()`——安全场景（常见亚组、
整段 strata 移除）看起来完全一样，但恰好把某个 stratum 削减到只剩 1 个 PSU 时，SE 能错
38%-56%，且经常不报错。`build_design()`/`safe_domain()` 组合是唯一入口，CLI 层
`--domain`/`--complete-vars` 没有"先筛数据"的等价参数——这是故意的设计约束。

## 7. 多重插补 × 复杂抽样

design 必须建在**每一份插补数据集内部**（`svydesign()` 施加于 `imputationList` 的每个成员），
再用 `MIcombine()` 按 Rubin 法则合并。顺序反了（先平均插补集/先 stack）SE 可以小 18%、点估计
可以偏 20%，且看起来完全正常（没有 NA、没有报错）。`--mi-object` 是唯一入口，且与 `--data`
互斥。

## 8. 绝不能做的事（NEVER）

- 不得用 `AIC`/`BIC`/普通 `logLik` 比较 `svyglm`/`svycoxph` 模型（`AIC(svycoxph)` 直接返回
  "No AIC for survey models"）。
- 不得用普通 `chisq.test()`/`t.test()` 汇报复杂抽样数据的显著性——用 `svychisq()`。
- 不得把 `svytotal()` 的加权总体估计当作样本量 "n=" 呈现。
- 不得跨周期直接平均原始权重而不除以周期数。
- 不得对 2017-2018 与 2019-March 2020 两部分做任何"趋势"或"年度"对比。
