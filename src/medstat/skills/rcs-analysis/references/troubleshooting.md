# 故障排查 · Troubleshooting

> 这份文件是 `rcs-analysis` skill 的"随手翻"手册：引擎报错了、结果看着不对、图画歪了、跑太慢了，
> 从这里查，不要重新推理。
>
> **本文所有标 `[实测]` 的内容都是 2026-08-13 在本机跑出来的真实输出**，不是回忆或推断。
> 实测环境：Windows 11 Pro / R 4.6.0 (2026-04-24 ucrt) / Hmisc 5.2.6 / survival 3.8.6 /
> ggplot2 4.0.3 / scales 1.4.0 / segmented 2.2.1 / survey 4.5 / patchwork 1.3.2 / jsonlite 2.0.0 /
> rms 8.1.1。测试数据集 `survival::nafld1`（n = 12 588 完整病例，1 018 例死亡）。
> 标 `[笔者补充]` 的是未在本机复现、来自通用 R 知识的建议，照做前请自行验证。
>
> **错误码表是从代码里 grep 出来的，不是背的。** 如果脚本被改过，重新执行一次即可复核：
> ```bash
> grep -n "RCS_[A-Z_]\+" scripts/*.R | grep -v RCS_PALETTE
> ```
> 表格对齐的是 2026-08-13 13:02 版 `rcs_core.R`（含 `RCS_MODEL_DID_NOT_CONVERGE` /
> `RCS_NONFINITE_ESTIMATES` / `RCS_UNSUPPORTED` 三个较晚加入的码）。
> 若上面那条 grep 的输出与本文表格对不上，**以 grep 为准**，并顺手把本文改了。

---

## 目录

- [0. 30 秒分诊表](#0-30-秒分诊表)
- [1. 错误码表（RCS_* 全量）](#1-错误码表rcs_-全量)
  - [1.1 命令行与输入层（run_rcs.R）](#11-命令行与输入层run_rcsr)
  - [1.2 拟合层（rcs_core.R）](#12-拟合层rcs_corer)
  - [1.3 出图层（rcs_plot.R）](#13-出图层rcs_plotr)
  - [1.4 安装脚本（install_dependencies.R）](#14-安装脚本install_dependenciesr)
  - [1.5 哪些错误是致命的、哪些被吞掉了](#15-哪些错误是致命的哪些被吞掉了)
- [2. 非 RCS_ 前缀的报错与警告（来自 R 底层）](#2-非-rcs_-前缀的报错与警告来自-r-底层)
- [3. 环境问题](#3-环境问题)
- [4. 统计结果反常的排查](#4-统计结果反常的排查)
- [5. 出图问题](#5-出图问题)
- [6. 数据问题](#6-数据问题)
- [7. 性能：什么慢、慢多少、怎么调](#7-性能什么慢慢多少怎么调)
- [8. 如何验证引擎给的数是对的（rms 对拍）](#8-如何验证引擎给的数是对的rms-对拍)
- [9. 报障时该收集什么](#9-报障时该收集什么)

---

## 0. 30 秒分诊表

| 症状 | 去哪节 |
|---|---|
| 控制台打了 `RCS_xxx` 然后 `Execution halted` | [§1](#1-错误码表rcs_-全量) |
| 报错里没有 `RCS_` 前缀（`y values must be 0 <= y <= 1`、`only one PSU` 等） | [§2](#2-非-rcs_-前缀的报错与警告来自-r-底层) |
| `there is no package called ...` / `built under R version` / PowerShell 红字 | [§3](#3-环境问题) |
| 曲线中间掐腰、尾部炸开、扭得像蛇、P 显著但线是平的 | [§4](#4-统计结果反常的排查) |
| 拐点 CI 宽得离谱 / Wald 和 LRT 打架 / 加权后 LRT 变 NA | [§4](#4-统计结果反常的排查) |
| PDF 里中文变方块、置信带断成几截、直方图高度不对 | [§5](#5-出图问题) |
| `--covars` 说找不到列，但我明明写对了 | [§6](#6-数据问题) |
| 跑了半小时还没完 | [§7](#7-性能什么慢慢多少怎么调) |
| 数对不对？想拿别的实现验一遍 | [§8](#8-如何验证引擎给的数是对的rms-对拍) |

---

## 1. 错误码表（RCS_* 全量）

所有引擎自己抛的错都带 `RCS_` 前缀，消息里通常已经写了修法。下面按抛出位置分组，
**"消息原文"列是代码里的字面量**（`%d`、`%s` 是 `sprintf` 占位符）。

### 1.1 命令行与输入层（run_rcs.R）

| 错误码 | 消息原文 | 触发条件 | 修复动作 |
|---|---|---|---|
| `RCS_INVALID_PARAMETER` | `missing required argument(s): --xxx` | `--data` / `--exposure` / `--outcome` / `--model` 四个必填项缺任何一个 | 补齐。注意 `cox` 还额外需要 `--time`（那个报的是 `RCS_MISSING_TIME`，见 1.2）。报错前会先把 `--help` 全文打出来，别被刷屏吓到 |
| `RCS_FILE_NOT_FOUND` | `<你给的路径>` | `file.exists(opt$data)` 为假 | 路径写绝对路径。Windows 上路径含空格时整串加引号；PowerShell 里反斜杠不需要转义，但 Git Bash 里要 |
| `RCS_EMPTY_DATA` | `the input file has no rows.` | 文件读进来 0 行 | CSV 只有表头，或分隔符不是逗号（引擎硬走 `utils::read.csv`，不认 `;` 和 `\t`）。分号分隔的欧洲式 CSV 请先转存，或改用 `.rds` 输入 |

`--data` 支持 `.rds`（按后缀名判断，`grepl("\\.rds$", ..., ignore.case=TRUE)`）。
**`.rds` 路径不经过 `read.csv`，所以不会被 `check.names` 改列名** —— 列名带空格/括号时这是最省事的绕法，见 [§6.1](#61-列名被-checknames-改写导致---covars-找不到列)。

### 1.2 拟合层（rcs_core.R）

| 错误码 | 消息原文 | 触发条件 | 修复动作 |
|---|---|---|---|
| `RCS_MISSING_COLUMNS` | `<缺失的列名，逗号分隔>` | `exposure/outcome/time/covars/weights/offset/svy-strata/svy-psu` 里任何一个名字不在 `names(data)` 中 | 九成是 `check.names` 改名（[§6.1](#61-列名被-checknames-改写导致---covars-找不到列)）或大小写写错。`[实测]` `--covars Age`（真列名 `age`）→ `RCS_MISSING_COLUMNS: Age` |
| `RCS_TOO_FEW_ROWS` | `%d complete cases; need at least 50.` | 对所有用到的列做 `complete.cases` 后行数 < 50 | 这不是"数据小"，多半是**某个协变量缺失率极高**把样本吃光了。先看每列缺失率再决定丢协变量还是插补。`[实测]` 40 行输入 → `RCS_TOO_FEW_ROWS: 40 complete cases; need at least 50.` |
| `RCS_NONNUMERIC_EXPOSURE` | `exposure must be numeric and finite.` | `as.numeric(d[[exposure]])` 后存在非有限值 | 暴露列里混了字符（`"<0.1"`、`"NA"`、千分位逗号），被 `as.numeric` 转成 `NA`；或者有 `Inf`（常见于自己算的比值除以 0）。先清洗 |
| `RCS_KNOT_COLLAPSE` | `%d distinct knots requested but the exposure has too many ties to place them (got %d distinct). Use fewer knots or supply --knot-values.` | Harrell 分位数在并列值上塌到同一个数 | 暴露被分箱过、或零膨胀。降 `--knots`，或用 `--knot-values a,b,c` 手动指定。`[实测]` 把 BMI 取整到 10 的倍数后 `--knots 4` → 只剩 3 个不同结点，报此错，且之前先给了 `Exposure has only 8 distinct values` 的 warning |
| `RCS_MISSING_TIME` | `--time is required for a Cox model.` | `--model cox` 但没给 `--time`（普通路径与 survey 路径各有一处） | 补 `--time`。`[实测]` 确认触发 |
| `RCS_INVALID_PARAMETER` | `--family quasipoisson/quasibinomial applies to poisson or logistic models only.` | 对 `cox` / `linear` 用了 `--family quasipoisson` 或 `quasibinomial` | 过度离散只在计数/二分类模型里有意义。线性模型要稳健方差请用 `--robust` |
| `RCS_MISSING_PACKAGE` | `--weights needs the survey package (install.packages('survey')); a bare glm cannot be trusted with sampling weights.` | 给了 `--weights`（**不论有没有 strata/PSU**）但没装 `survey` | `Rscript scripts/install_dependencies.R`，或 `install.packages("survey")`。⚠️ 这条的判据是 `use_survey <- !is.null(weights)` —— **只要有权重列就走 survey 路径**，见 [§6.6](#66-任何---weights-都会走-survey-路径) |
| `RCS_MODEL_DID_NOT_CONVERGE` | `the model failed to converge. Common causes are complete separation, an outcome that is not 0/1, or extreme covariate scaling. Check the outcome coding and consider fewer knots.` | `glm` 家族返回 `converged = FALSE` | 按消息三选一排查。**这个守卫是新加的，之前发散的模型会带着 `Inf (95% CI Inf-Inf)` 一路写进 draft 还退出码 0** |
| `RCS_NONFINITE_ESTIMATES` | `the fit produced non-finite coefficients; results would be meaningless.` | `coef(fit)` 里有 `NA`/`Inf`/`NaN` | 同上。常见于完全分离、共线协变量、或把原始抽样权重喂给裸 glm |
| `RCS_UNSUPPORTED` | `survey has no survfit method for svycoxph, so a design-based absolute-risk curve cannot be produced here. Report the weighted HR curve, and if absolute risk is needed use a design-based direct-standardisation approach (e.g. svyby over predicted risks) or an unweighted sensitivity analysis, stating which.` | 加权 Cox（`--weights` + `--model cox`）又要 `--risk-times` | 按消息办。**这条不致命**（被 `[7/8]` 的 tryCatch 接住），只是没有绝对风险图 |
| `RCS_MISSING_PACKAGE` | `--robust on a <model> model needs the sandwich package (install.packages('sandwich')). Re-run without --robust, or use --weights with --svy-strata/--svy-psu for a design-based variance.` | 对 `logistic/linear/poisson` 用 `--robust` 但没装 `sandwich` | 按消息装包。**注意 `--robust` 对 `cox` 是 `coxph` 自带的，不需要 sandwich**；只有 glm 家族才走 `sandwich::vcovHC(type="HC0")` |
| `RCS_RANK_DEFICIENT` | `some spline terms were dropped by the model fit, usually because the exposure is too sparse between knots. Try fewer knots.` | `match(spline_names, names(coef(fit)))` 出现 `NA`，即模型把某个 `rcs_j` 丢了（共线/秩亏） | 降结点数；或检查暴露是否有一大段完全没有观测（例如"检出限以下全填 0"造成的一堆重复值） |
| `RCS_MISSING_TIMES` | `absolute risk from a Cox model needs --risk-times.` | Cox 模型要画绝对风险图但没给时点 | 加 `--risk-times 5,10`（单位与 `--time` 列一致，天就是天、年就是年）。**这条不致命**，见 [§1.5](#15-哪些错误是致命的哪些被吞掉了) |
| `RCS_THRESHOLD_FAILED` | `no candidate cut-point produced a convergent model.` | 100 个候选切点的两段式模型全部拟合失败（`loglik` 全 `-Inf`） | 事件数太少、或分段后某一侧几乎没有事件。`--threshold no` 跳过，或先降结点/换模型。**这条不致命** |

### 1.3 出图层（rcs_plot.R）

| 错误码 | 消息原文 | 触发条件 | 修复动作 |
|---|---|---|---|
| `RCS_MISSING_PACKAGE` | `layout='stacked' needs the patchwork package; use --layout overlay instead.` | `--layout stacked` 但没装 `patchwork` | 装包，或按消息改 `--layout overlay` |

⚠️ 这一条抛在 `plot_rcs_curve()` 里，而 `run_rcs.R` **没有**给主图加 `tryCatch`。
所以它会在 `[7/8] figures` 阶段直接终止整个流程，**表格、JSON、draft 全都还没写出来**。
选 `--layout stacked` 前先确认 patchwork 装了。

### 1.4 安装脚本（install_dependencies.R）

| 错误码 | 消息原文 | 说明 |
|---|---|---|
| `RCS_PACKAGE_NOT_FOUND` | `could not install required package(s): <names>` | 只有**必需**包装不上才抛。可选包装不上只打 `[--] optional package(s) still missing:` 并继续 |

脚本里的必需/可选划分（照抄自代码，别自己猜）：

| 类别 | 包 | 缺了会怎样 |
|---|---|---|
| 必需 | `Hmisc` | 样条基与结点放置 —— 没有它引擎根本 source 不起来 |
| 必需 | `survival` | Cox 模型 + 内置示例数据集 |
| 必需 | `ggplot2` | 出图 |
| 必需 | `scales` | 坐标轴格式化 |
| 可选 | `segmented` | Davies 检验 + 拐点的模型法 CI。缺了 `davies_threshold_test()` 返回 `p = NA, note = "segmented not installed"`，`segmented_breakpoint()` 返回 `NULL`，阈值表里两行变 `NA` |
| 可选 | `survey` | 复杂抽样设计 |
| 可选 | `jsonlite` | `_results.json`。缺了退化成 `_results.txt`（`str()` 转储，不好机读） |
| 可选 | `patchwork` | `--layout stacked` |
| 可选 | `sandwich` | glm 家族的 `--robust` |
| 可选 | `rms` | 只用于 [§8](#8-如何验证引擎给的数是对的rms-对拍) 的对拍，引擎本身不依赖 |

`[实测]` 本机上述 10 个包全部齐备。

### 1.5 哪些错误是致命的、哪些被吞掉了

`run_rcs.R` 用 `tryCatch` 包了四处，失败只降级不终止：

| 步骤 | 失败时的表现 | 后果 |
|---|---|---|
| `[5/8]` 阈值分析 | `      threshold analysis failed: <消息>` | `thr = NULL`，不出 `_threshold_table.csv` / `_loglik_profile.csv`，draft 里没有阈值段落 |
| `[6/8]` 结点敏感性 | `      sensitivity failed: <消息>` | 不出 `_knot_sensitivity.csv/.png` |
| `[7/8]` 绝对风险图 | `      absolute-risk figure skipped: <消息>` | 不出 `_absolute.png` / `_absolute_data.csv`。`[实测]` Cox 不给 `--risk-times` 时必然走这一支 |
| 主图 PNG/PDF、其余全部 | **无保护，直接终止** | 见下 |

**最阴的一个坑：`knot_sensitivity()` 内部对每个 k 单独 `tryCatch(..., error = function(e) NULL)`，
失败的那个 k 被静默跳过。** 于是 `_knot_sensitivity.csv` 里可能只有 2 行而不是 3 行，
控制台一个字都不说。**核对敏感性表的行数是否等于你要求的结点数**，少了就说明那个 k 拟合失败
（通常是 `RCS_KNOT_COLLAPSE` 或秩亏），必须在正文里交代，不能装作跑过了。

---

## 2. 非 RCS_ 前缀的报错与警告（来自 R 底层）

这些不是引擎抛的，所以消息不友好，但都有确定的成因。

| 你看到的原文 | 成因 | 修复 |
|---|---|---|
| `Error in eval(family$initialize) : y values must be 0 <= y <= 1` `[实测]` | **logistic 的结局不是 0/1**（最常见：SPSS 导出的 1/2 编码） | 重编码成 0/1。见 [§6.2](#62-结局编码非-01) |
| `Error in onestrat(...) : Stratum (1) has only one PSU at stage 1` `[实测]` | survey 设计里某个 strata 只有 1 个 PSU。**引擎现已内建 `options(survey.lonely.psu="adjust")`，正常路径下不该再看到它**；看到就说明你在自己的 R 会话里直接建了 design | 见 [§6.5](#65-复杂抽样lonely-psu) |
| `Warning: glm.fit: fitted probabilities numerically 0 or 1 occurred` `[实测]` | 完全/准完全分离（separation），常见于事件数很少 + 强预测协变量 | 结果的 SE 和 P 值不可信。减协变量、减结点，或换 Firth 惩罚（引擎不支持，要自己上 `logistf`）`[笔者补充]` |
| `Warning: non-integer #successes in a binomial glm!` `[实测]` | 非整数权重进了 `binomial` 家族的 `glm` | **无害**。引擎现在把所有 `--weights` 路由到 `svyglm` + `quasibinomial`，正常路径下不该再出现；自己调 `glm(weights=)` 时仍会看到 |
| `Warning: The returned fit is OK, but not of class 'segmented'. If interested, call explicitly the segmented methods (plot.segmented, confint.segmented,..)` `[实测]` | `segmented::segmented()` 作用在 `coxph` 上时的常规提示 | **无害**。引擎随后就是显式调 `confint.segmented()`，正是它建议的做法 |
| `Warning: package 'Hmisc' was built under R version 4.6.1` `[实测]` | 包的编译版本比当前 R 略新 | **无害**，不用重装。rms/Hmisc/segmented 都会打 |
| `Error in if (max == min) { : missing value where TRUE/FALSE needed` + `In breaks(...) : NaNs produced` | log 变换主轴下的 `sec_axis()` 自动刻度 | 引擎的默认出图路径**不会**触发（它在 log 空间画线性轴）。你手改成 `scale_y_log10()` 才会撞上，见 [§5.1](#51-sec_axis-在-log-轴下报-nan) |

---

## 3. 环境问题

### 3.1 装包

一条命令搞定：

```bash
Rscript scripts/install_dependencies.R
```

它会分别报必需/可选包的缺失情况、自动 `install.packages()`、最后打印所有包的版本和
`R.version.string`。**把这段输出贴进 issue 比"装不上"三个字有用一百倍。**

若 CRAN 镜像没设，脚本自己会设成 `https://cloud.r-project.org`。
中国大陆网络慢时先手动换镜像：

```r
options(repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))
```

### 3.2 `built under R version` 警告是无害的

`[实测]` 本机 R 4.6.0 加载 Hmisc 5.2.6 会打：

```
Warning message:
package 'Hmisc' was built under R version 4.6.1
```

rms / segmented 同理。**这只是说包的二进制是用稍新的 R 编的，不影响结果，不要为它重装 R。**
引擎自己在 `run_rcs.R` 顶部用 `suppressWarnings(suppressPackageStartupMessages({...}))` 包住了
source，所以正常跑不会看到；直接 `source("rcs_core.R")` 调函数时会看到。

### 3.3 PowerShell 写 `.R` 文件必须是 ASCII / 无 BOM

这是本机踩过的坑，写辅助脚本时必犯：

- **`Set-Content -Encoding utf8` 在 Windows PowerShell 5.1 下会加 BOM**（`EF BB BF`）。
  Rscript 读到 BOM 会报 `unexpected input in "﻿"` —— 报错位置指向第 1 行第 1 列，
  但你看文件明明没问题，非常难查。
- 正确写法：

  ```powershell
  [System.IO.File]::WriteAllText($f, $code, [System.Text.ASCIIEncoding]::new())
  ```

  或者干脆用 Claude Code 的 Write 工具写文件（不加 BOM）。
- **`.R` 脚本内需要中文时不要硬写进源码**，走命令行参数（`--x-label`）或单独的 UTF-8 数据文件。

引擎自己的约定 `[实测]`（`file -b` 核对）：

| 文件 | 编码 | 说明 |
|---|---|---|
| `rcs_core.R` | 纯 ASCII | 文件头明写 "ASCII only on purpose: R on Windows with a GBK locale mangles UTF-8 source." |
| `rcs_plot.R` | 纯 ASCII | 同上 |
| `rcs_report.R` | UTF-8，**无 BOM** | 含 `methods_cn()` / `results_cn()` 的中文模板，无法 ASCII 化 |
| `run_rcs.R` | UTF-8，**无 BOM** | draft 里的 `## 方法（中文）` 等标题 |

`run_rcs.R` 用不带 `encoding=` 参数的 `source()` 加载这两个 UTF-8 文件。
在 R ≥ 4.2 的 UCRT 构建上原生编码就是 UTF-8，所以没问题（`[实测]` 本机
`l10n_info()[["UTF-8"]]` 为 `TRUE`，中文模板正常输出）。
若你在老 R 或非 UTF-8 locale 上跑，中文会变乱码 —— 先查：

```r
R.version.string; l10n_info()[["UTF-8"]]
```

`FALSE` 就升级到 R ≥ 4.2 的 UCRT 版，不要试图改脚本编码。

### 3.4 PowerShell 里的红字 `NativeCommandError` 不一定是失败

Rscript 的 warning 和进度信息走 **stderr**，PowerShell 会把 stderr 每一行包成 `ErrorRecord`
渲染成红字，甚至把 `$?` 置为 `$false`，**即使 Rscript 的退出码是 0**。

判断真假失败只看两件事：

1. 控制台最后有没有 `Done. Wrote N files to ...`；
2. `$LASTEXITCODE` 是不是 0（不要看 `$?`）。

不要对 Rscript 做 `2>&1` 重定向，那会让这个问题更糟。

### 3.5 Bash 工具 vs PowerShell 看到的 `.libPaths()` 不同

本机记录在案的坑：**Git Bash 侧调 `Rscript` 解析不到用户库
`C:/Users/<u>/AppData/Local/R/win-library/4.6`，会误报 rms/Hmisc 没装。**

- **在 Windows 上验证 R 包是否存在，请用 PowerShell 跑 `Rscript`**，并先 `print(.libPaths())`。
- 另：用 Bash 的 `Rscript -e '多行单引号脚本'` 会 segfault。**永远写成 `.R` 文件再跑。**

### 3.6 `cairo` 是否可用

```r
capabilities("cairo")   # [实测] 本机 TRUE
```

`run_rcs.R` 里 PDF 那一行硬写了 `device = grDevices::cairo_pdf`，见 [§5.4](#54-cairo_pdf-不可用时的回退)。

---

## 4. 统计结果反常的排查

这一节的原则：**先判断"是不是 bug"，绝大多数情况下不是。**
下面每一条都标了"这是预期行为"还是"这需要改动作"。

### 4.1 置信带在曲线中间掐成一个点 —— 预期行为，构造性

**不是 bug，是参数化的必然结果。** 曲线画的是 `log-ratio(x) = [B(x) − B(ref)]' β`，
在 `x = ref` 处 `L` 行整行为 0，于是 `se = 0`，CI 宽度恰好为 0。
`rcs_core.R` 的注释写得很直白：

> "Because the referent row is subtracted, the CI is exactly zero at the referent —
> that is the construction the IJE paper asks for, not a numerical accident."

**要做的事不是修，是在图注里说明。** 引擎生成的 `legend_en()` 已经包含
"at which the confidence interval has zero width by construction"。
审稿人问 "Why is the confidence interval so narrow in the middle of the curve?" 时，
这句就是标准答复。

派生后果（真正要注意的）：**参考值放在哪，"腰"就在哪。**
参考值放在数据稠密区，整条曲线 CI 更窄；放在稀疏区，整条曲线被撑宽。
这直接影响"哪一段显著"的视觉印象 —— 所以参考值必须事前指定，
并做一次换参考值的敏感性分析确认"哪段不跨 1"的结论没变。

### 4.2 尾部 CI 爆炸 / y 轴被撑到荒谬量级

**成因**：boundary knot 之外是线性外推，斜率由极少数观测决定；不截尾时上限能飙到三位数。
`[已验证，来自实现调研]` 同一份 nafld1 数据，**不截断时 HR 上限到约 1300，截到 p1–p99 后降到约 50，图才可读。**

引擎默认 `--trunc 0.01,0.99`，已经处理了。仍然爆炸时：

| 情况 | 做法 |
|---|---|
| 暴露强右偏（CRP、TG、酒精摄入） | **先 log 变换再放样条**，横轴标回原尺度。变换治的是 *scale*，样条治的是 *shape*，两者可叠加 |
| 尾部仍不可读 | 收紧到 `--trunc 0.025,0.975`；n < 1000 时用 `0.05,0.95` |
| 想保留全范围 | 不行。写进图注的截断范围（引擎自动写）是必须项，不是可选项 |

**不要**用 `scale_y_continuous(limits=)` 去"压"y 轴，那会把超范围的 ribbon 整段丢掉，画出断带
（见 [§5.3](#53-ribbon-被-scale-limits-截成断带)）。

### 4.3 曲线过度扭动（wiggly）

结点太多。`k` 个结点吃 `k−1` 个自由度，超过 5 个买到的是 wiggliness 不是 insight。

排查顺序：

1. 看 `_knot_sensitivity.csv` 的 AIC 列。`[实测]` nafld1 BMI→死亡：
   ```
   n_knots  AIC
   3        15920.9
   4        15907.3
   5        15908.1
   ```
   k=4 与 k=5 只差 0.8，k=5 没买到任何东西 —— 这就是"降到 4"的证据。
2. 看三条曲线在 5th–95th 百分位区间内形状是否**定性一致**。一致才能写
   "Results were robust to the number of knots"。
3. **不要**用 AIC 在 k=3..7 里挑最小的那个然后只报它。那是 data-driven model selection，
   会让后续 CI 偏窄、P 值偏小。默认 k=4，敏感性分析 k=3/5，全都报出来。

事件数与结点数的硬映射（skill 的既定规则）：

```
events < 100        → 不做 RCS，用线性（必要时先 log）；Limitations 说明
100 ≤ events < 200  → k = 3
200 ≤ events < 1000 → k = 4（默认）
events ≥ 1000       → k = 4 主分析，k = 5 敏感性
另：总模型 df（含所有哑变量与样条项）≤ events / 15
```

引擎在 `[3/8] diagnostics` 会自己算 EPP 并在 <15 时打 `WARNING`。**看到那行就该降结点。**

### 4.4 P-overall 显著但曲线看起来是平的

三个都要查，通常是第一个：

1. **大样本效应。** 极微弱的曲率在 n 上万时也会 P<0.001。
   Discacciati 2025 IJE 原话：「small *P*-values might only reflect minimal departures from
   linearity if the sample size is large enough」。看**效应量**而不是 P：
   `_point_contrasts.csv` 里的 IQR contrast 如果 HR 只有 1.03，那就是真的平。
2. **y 轴尺度被尾部撑开。** 曲线本身有起伏，但 y 轴范围从 0.5 到 50，中段自然看着是直线。
   查 `_curve_data.csv` 的 `estimate` 列极差。
3. **P-overall 测的是"有没有关联"（df = k−1），不是"弯不弯"。**
   一条陡峭的直线也会让 P-overall 极显著。看 P-non-linearity（df = k−2）才是问形状。

**"平"不等于"没关联"，"显著"也不等于"值得讲"。** 两个数放一起说：P 值 + IQR contrast。

### 4.5 Wald 与 LRT 结论不一致

**这是已知的、可复现的现象，不是 bug。** 事件数少时 Wald 统计量会显著高估。

`[已验证，实现调研]` 同一个模型（47 events）：

| 检验 | 非线性 χ² | df |
|---|---|---|
| Wald | 60.10 | 2 |
| LR | 42.44 | 2 |

**差了近 40%。**

`[实测]` 事件充足时两者接近但仍不相等（nafld1，1018 events，k=4）：

| 检验 | 非线性 χ² |
|---|---|
| Wald | 94.11 |
| LR | 79.32 |

规则：

- **能用 LRT 就用 LRT。** 引擎已经自动这么做了：`p_nl <- if (is.finite(p_nonlinear_lrt$p)) LRT else Wald`。
- `_results.json` 里两个都存着（`p_nonlinear_wald` / `p_nonlinear_lrt` / `p_nonlinear_reported`），
  **Methods 里必须写清报的是哪一个**。引擎生成的 Methods 会自动分支成
  "a likelihood ratio test comparing the spline model with ..." 或
  "a joint Wald test of the non-linear spline terms (a likelihood ratio test is not available under
  the weighted/robust variance estimator)"。
- P-overall 永远是 Wald（`wald_block()` 算的），因为它要的是"所有 k−1 个样条项联合为 0"，
  在加权/稳健路径下也要能算。

### 4.6 加权后 `p_nonlinear_lrt` 变 NA

**English summary.** Expected behaviour, not a bug. Any of `--weights` (with or without
strata/PSU), an effective `--robust`, or `--family quasipoisson`/`quasibinomial` turns off the
likelihood-ratio test and falls back to a design-based Wald test, because the "likelihood" under
those fits is not a real likelihood and `2*(ll1-ll0)` does not follow a chi-square distribution.
The engine prints this fallback and states it in the drafted Methods - do not delete that
sentence. Two side effects come along for free and are also expected: `aic` becomes `NA`
everywhere a weighted/robust/quasi fit is used (pseudo-likelihood AIC is meaningless, so compare
knot counts by curve shape, not AIC), and the Wald test switches to the survey design's degrees of
freedom, making weighted and unweighted P-values not directly comparable. Caveat: the Wald test
can overstate significance with few events (§4.5), so a weighted non-linearity P-value should be
read as slightly optimistic, not as a plain substitute for the LRT.

**预期行为。** 代码里的判据是：

```r
lrt_ok <- !has_wt && !robust_applied && !use_survey && !quasi
```

也就是说，下面任何一种情况都会让 LRT 关掉、回退到 Wald：

- 给了 `--weights`（**不论有没有 strata/PSU**，见 [§6.6](#66-任何---weights-都会走-survey-路径)）
- `--robust` 且真的生效了（Cox 自带，或 glm 装了 sandwich）
- `--family quasipoisson` / `quasibinomial`

同一路径下的另外两个连带后果，别当成 bug：

- **`aic` 变 `NA`**（`aic = if (use_survey) NA_real_ else AIC(fit)`）。伪似然下的 AIC 没有意义，
  所以 `_knot_sensitivity.csv` 的 AIC 列在加权分析里整列是 `NA` —— **结点数只能靠曲线形状比较，
  不能靠 AIC**。
- **Wald 检验改用设计自由度**：`ddf <- survey::degf(des)`，`wald_block()` 拿它做参考分布
  （而不是直接查 χ²）。所以同一批系数在加权与非加权下的 P 值不可直接对比，
  加权那侧因为设计 df 有限而更保守一点。

理由：这些情形下"似然"不是真似然，`2*(ll1 − ll0)` 不服从 χ²。

`[实测]` NHANES 式设计（weights + strata + psu，logistic）：
```
p_overall = 5.81e-11   p_nl_lrt = NA   p_nl_wald = 5.29e-09
```

**注意这里有个不对称：Wald 在少事件时会高估显著性**（§4.5）。
所以加权分析的非线性 P 值应当被理解为**偏乐观**，Discussion 里值得提一句。
引擎生成的 Methods 已经把"LRT 不可用"这句写进去了，不要手动删掉。

### 4.7 拐点 CI 极宽

**English summary.** A very wide (or unestimable) inflection-point CI is a finding, not a bug -
it means the likelihood surface is nearly flat near the cut-point, so a different bootstrap sample
could put the inflection point somewhere else entirely. The CI's source is reported alongside the
number: `bootstrap` (from `--boot N` with >=20 successful resamples), `segmented` (Muggeo's
model-based CI, used when bootstrap was not requested or fell short of 20 successes), or `none`
(printed as `inflection point X (CI not estimable)`, when `segmented` itself fails to return an
interval). When you see a wide CI or `not estimable`: treat the cut-point as exploratory/
hypothesis-generating, do not put it in the abstract or use it as a clinical cut-off, and soften
the prose ("a possible change in slope around X" rather than "the threshold was X") - the engine
already inserts this softening automatically when the LRT is non-significant, so do not delete
that sentence. Also note `--boot 10`-style small bootstrap counts silently fall back to
`segmented` (the threshold is 20 successful resamples) with no console flag that this happened.

**这是结论，不是 bug。**

`[实测]` nafld1（n=12 588，1018 events，U 型很干净）：
```
inflection point 24.93 (segmented 95% CI 23.88 to 26.04)
```
CI 只有 ±1 个 BMI 单位 —— 这算窄的，因为曲率强、样本大。

如果你拿到的 CI 覆盖了暴露 IQR 的大半，那说明**似然面在拐点附近几乎是平的**，
换个 bootstrap 样本拐点能挪很远。此时：

- 拐点是 exploratory / hypothesis-generating，**不进摘要、不当临床切点**；
- 正文措辞降调："a possible change in slope around X" / "the association appeared to plateau above
  approximately X"，而不是 "the threshold was X"；
- 引擎在 LRT 不显著时会自动加上那段
  "should be regarded as preliminary and hypothesis-generating" 的话，**不要删**。

CI 的来源在 `_results.json` 的 `threshold.cut_ci` 与控制台文字里标着：

| `ci_source` | 何时出现 | 控制台原文 |
|---|---|---|
| `bootstrap` | `--boot N` 且**成功的重抽样 ≥ 20 次** | `inflection point X (bootstrap 95% CI a to b)` |
| `segmented` | 没做 bootstrap，或成功次数 < 20，回退到 Muggeo 法 | `inflection point X (segmented 95% CI a to b)` |
| `none` | segmented 也失败 | `inflection point X (CI not estimable)` |

⚠️ **`--boot 10` 这种小数目会静默回退到 segmented**（阈值是 20），
控制台只显示 `segmented 95% CI`，不会告诉你 bootstrap 被丢弃了。要 bootstrap CI 就给足次数，
见 [§7](#7-性能什么慢慢多少怎么调) 的耗时。

### 4.8 样条 nadir 与两段式拐点对不上

**两个不同的估计量，本来就该不一样。** 前者是光滑曲线的最小值，后者是两条直线的交点。

`[实测]` nafld1：`shape$nadir`（曲线最低点）与 `thr$cut = 24.93` 差了几个单位。
引擎在两者相差超过暴露极差 5% 时会自动往 Results 里插一段解释：

> "The lowest point of the spline curve (…) and the inflection point of the two-piecewise model (…)
> are different quantities: the former is the minimum of a smooth curve, the latter the point at
> which two straight lines meet. Their divergence reflects the curvature of the association rather
> than a contradiction."

**留着这句。** 否则审稿人会在同一段里看到两个"转折点"，认为论文自相矛盾。

### 4.9 shape 标签跟图看着不一样

`classify_shape()` 是从拟合值里推的（阈值写死在代码里：内区间取 15–85 百分位、
极值深度需 > 0.15×span、半斜率比 0.35 / 2.5 分别判 flatten / steepen），
不是万无一失。**标签是一个 claim，必须人工核对。**

核对方法：把 `_results.json` 的 `shape` 和 `shape_evidence` 拿出来，对照

1. 图；
2. `_threshold_table.csv` 的两段斜率符号。

规则（SKILL.md 的硬规则，这里只是重复以便随手查）：

- **U 型**：两段斜率一负一正。
- **L 型 / 饱和**：一段显著、另一段趋平到无效。
- 词和斜率打架 → **词错了**，改词，不要改数据。

特例：`p_nonlinear` 为 `NA`（例如 `--knots 2`，此时 `nk > 2` 不成立，Wald 也算不了）
会走 `is.na(p_nonlinear)` 分支，直接返回 `shape = "linear"`。**这不是"检验通过了线性"，
是根本没检验。** `--knots 2` 的 RCS 就是普通线性项，别用。

---

## 5. 出图问题

### 5.1 `sec_axis` 在 log 轴下报 NaN

**引擎的默认路径不会撞上这个 —— 它是被刻意绕开的。** `rcs_plot.R` 文件头写明：

> "ratio curves are drawn as log(estimate) on a LINEAR axis whose breaks are labelled with exp(),
> rather than with `scale_y_continuous(trans = "log")`. Both look identical, but the transformed
> axis makes `sec_axis()` evaluate log() of the secondary mapping, which returns NaN and aborts the plot."

你**手改**成 `scale_y_log10()` / `trans="log"` 再叠直方图副轴，就会拿到这个完全不知所云的报错：

```
Error in if (max == min) { : missing value where TRUE/FALSE needed
In addition: Warning message: In breaks(...) : NaNs produced
```

原因：副轴继承主轴的变换，坐标轴扩展产生的**负计数**取 `log()` → `NaN`。

`[已验证，实现调研]` 对拍结果：

| 写法 | 结果 |
|---|---|
| `sec_axis(f, name="n")`（自动刻度） | **FAIL** |
| `sec_axis(f, name="n", breaks=seq(0,400,100))` | **ok** |

两条出路，二选一：

1. **保持引擎的做法**：在 log 空间画线性轴，副轴是纯线性 rescale。什么都不用改。
2. 一定要 `scale_y_log10()`：**必须显式给副轴 `breaks=`**，并对映射函数兜一层
   `pmax(v, 1e-12)` 防 `log(0)`：

   ```r
   scale_y_log10(
     "Adjusted hazard ratio (95% CI)",
     breaks = c(0.5, 1, 2, 5, 10, 25, 50),
     sec.axis = sec_axis(function(v) (log(pmax(v, 1e-12)) - log(ylo)) / sf,
                         name   = "Number of participants",
                         breaks = seq(0, 100 * ceiling(hmax / 100), by = 50)))
   ```

3. 嫌双轴脆弱就用 `--layout stacked`（patchwork 上下双面板），没有副轴数学，最稳。

### 5.2 直方图柱子高度失真 —— 用 `geom_rect` 不用 `geom_tile`

`geom_tile(height=)` 的 height 是**数据空间的差值**，在非线性/变换轴上画出来高度不对。
引擎用的是：

```r
geom_rect(aes(xmin = mid - w/2, xmax = mid + w/2, ymin = ylim[1], ymax = ylim[1] + cnt * sf))
```

自己改图时照抄这个写法。

顺带一条已踩过的坑：**knot 标记不要放在 y = HR 参考线（1.0）附近**，会和虚线糊成一团。
引擎默认 `--knot-style tick`，把短刻度画在面板最底部
（`y` 从 `ylim[1]` 到 `ylim[1] + 0.035 * diff(ylim)`）。
要复现 IJE 原文的竖虚线用 `--knot-style line`，但四条竖线 + 参考线 + 拐点线 = 一排栅栏，慎用。

### 5.3 ribbon 被 scale limits 截成断带

**症状**：置信带中间缺一截，控制台有 `Removed n rows containing missing values`。

**原因**：`scale_y_continuous(limits = c(a,b))` 会把超出范围的数据**整行丢弃**，
ribbon 于是断掉。

**修法**：用 `coord_cartesian(ylim = ...)` 裁视野，不用 `scale_*_continuous(limits=)` 裁数据。
引擎已经全用 `coord_cartesian(ylim = ylim, expand = FALSE)`，手改时别退化。

同一条规则的另一面：**一组要"叠着看"的对比图（不同模型/不同 knot 数/男女分层），
y 轴 limits 必须手工写死成同一套**，否则每张图自动缩放，读者无法比较。
引擎单张图是自动定范围的，做成组图时要自己统一。

### 5.4 中文字体在 PDF 里缺字

`[实测]` 用 ggplot2 4.0.3 画带中文的图，三个 device 的行为完全不同：

| device | 结果 |
|---|---|
| `device = "pdf"`（R 内置 pdf） | **中文全丢**。逐字报 `conversion failure on '体重指数 BMI' in 'mbcsToSbcs': for 体 (U+4F53)`，一个字一条 warning，PDF 只有 4.4 KB |
| `device = grDevices::cairo_pdf` | **正常**，字形嵌入，PDF 20 KB |
| PNG（ggsave 默认） | **正常** |
| `cairo_pdf` + `theme(text = element_text(family = "Microsoft YaHei"))` | **正常**，14.6 KB |

结论：

- **引擎的 PDF 走 `cairo_pdf`，天然是中文安全的**（`run_rcs.R` 里
  `ggsave(paste0(fig, ".pdf"), g, width = W, height = H, device = grDevices::cairo_pdf)`）。
  中文只会在你自己改成 `device="pdf"` 时炸。
- 想指定具体中文字体（期刊要求黑体/宋体）：

  ```r
  g + theme(text = element_text(family = "Microsoft YaHei"))   # 或 "SimSun" / "Noto Sans CJK SC"
  ```

  `[实测]` 本机 `cairo_pdf` 直接认这个字体名，**不需要**先 `windowsFonts()` 注册
  （本机 `names(windowsFonts())` 只有 `serif, sans, mono`，照样能用）。
- `[笔者补充]` 如果某台机器上 PNG 也缺字，再补注册：
  ```r
  grDevices::windowsFonts(yh = grDevices::windowsFont("Microsoft YaHei"))
  ```
  或改用 `ragg::agg_png()`。这两条本机未复现（本机 PNG 直接就对）。

### 5.5 `cairo_pdf` 不可用时的回退

先确认：

```r
capabilities("cairo")   # [实测] 本机 TRUE
```

若为 `FALSE`（自编译的精简版 R、部分 Linux 容器），`run_rcs.R` 的 PDF 那一行**没有兜底**，
会直接终止在 `[7/8] figures`，**表格、JSON、draft 全都写不出来**。

三种绕法，按推荐度排序：

1. **只要 PNG**（对多数投稿够用）：改用你自己的出图循环，或先跑一遍确认，
   实在不行把 PDF 那步的产物当可选。PNG 是 `dpi = 300`，多数期刊接受。
2. **改用 `pdf()` + Type 1 字体**：纯英文图没问题；**有中文就会缺字**（§5.4）。
3. `[笔者补充]` **改用 `svglite` 出矢量图**再由排版环节转 PDF：
   `ggsave("fig.svg", g, device = svglite::svglite)`。本机未测。

### 5.6 直方图/副轴数值可疑

`--layout overlay` 的缩放因子是

```r
sf <- (hist_share * diff(ylim)) / max(h$counts)     # hist_share = 0.28
```

副轴刻度是 `~ (. - ylim[1]) / sf` 反解回计数。两个边界情况：

- 截断范围内一个观测都没有（`sub` 为空）→ `max(h$counts)` 无意义，图会崩或全空。
  查 `--trunc` 是不是给反了（`0.99,0.01`）。
- `--trunc` 给的不是 0–1 的分位数而是原始取值 → `quantile()` 会报错或给出荒谬范围。
  **`--trunc` 收的是分位数**（默认 `0.01,0.99`），不是 BMI 的 18 和 40。

---

## 6. 数据问题

### 6.1 列名被 `check.names` 改写导致 `--covars` 找不到列

`run_rcs.R` 读 CSV 用的是：

```r
utils::read.csv(opt$data, stringsAsFactors = FALSE, check.names = TRUE)
```

`check.names = TRUE` 会把非法标识符字符全换成 `.`。`[实测]`：

| CSV 表头 | R 里的实际列名 |
|---|---|
| `BMI (kg/m2)` | `BMI..kg.m2.` |
| `HbA1c %` | `HbA1c..` |
| `eGFR (mL/min/1.73m2)` | `eGFR..mL.min.1.73m2.` |
| `2h-glucose` | `X2h.glucose`（数字开头会补 `X`） |

于是 `--exposure "BMI (kg/m2)"` 必然报 `RCS_MISSING_COLUMNS: BMI (kg/m2)`（`[实测]` 确认）。

三种修法：

1. **改 CSV 表头**（最省事、也最该做）：全部改成 `bmi`、`hba1c`、`egfr` 这种纯小写下划线名。
2. **传改写后的名字**：`--exposure BMI..kg.m2.`。能跑，但这名字会原样出现在图轴、
   Methods 和图注里，很难看 —— 至少配上 `--x-label "BMI (kg/m²)"`。
3. **改用 `.rds` 输入**：`saveRDS(df, "d.rds")` 后 `--data d.rds`。
   `.rds` 路径不经过 `read.csv`，列名原样保留。

查真实列名的一行命令：

```r
Rscript -e "print(names(read.csv('d.csv', check.names=TRUE)))"
```
（Windows 上写成 `.R` 文件再跑，见 §3.5。）

### 6.2 结局编码非 0/1

| 模型 | 1/2 编码会怎样 |
|---|---|
| `logistic` | **直接报错**。`[实测]` `Error in eval(family$initialize) : y values must be 0 <= y <= 1` |
| `cox` | **⚠️ 静默出错，最危险的一种** |

`[实测]` Cox + status 编码为 1/2：

```
0/1 coding: n_events = 1018    loglik = -7974.927
1/2 coding: n_events = 11570   loglik = -7974.927   EPP = 2892.5
```

`survival::Surv()` 认 1/2（1=删失、2=事件），所以**模型本身完全正确**（loglik 一模一样）。
但引擎的事件计数写的是

```r
n_events = sum(d[[outcome]] == 1, na.rm = TRUE)
```

于是把**删失数**当成了事件数：1018 → 11570，EPP 从 ~254 变成 2892.5。
后果：

- EPP 守卫失效，样本明明不够也不会 warning；
- 生成的 Methods / draft 里的事件数是错的，直接写进论文；
- `_results.json` 的 `n_events` 是错的。

**动手前先查一眼**：

```r
table(df$status, useNA = "ifany")   # 必须是 0 和 1
```

Poisson 的结局必须是非负整数计数；linear 的结局是数值，不检查。

### 6.3 因子协变量

`read.csv(stringsAsFactors = FALSE)` 把字符列读成 character，
`glm`/`coxph` 在建模时会自动转 factor，**所以字符型的 sex/smoking 直接传 `--covars` 是可以的**
（`[实测]` `--covars age,sexf`，`sexf` 是 `"M"/"F"` 字符列，正常跑通）。

要注意的四点：

1. **数字编码的分类变量会被当成连续变量。** `male` 是 0/1 时当连续处理，结果恰好一样；
   但 `race = 1..5` 当连续就是错的。**在 CSV 里把它存成 `"White"/"Black"/...` 这类字符**，
   或自己先做哑变量。
2. **参照水平是字母序第一个。** R 默认 `factor(levels = sort(unique(x)))`。想指定参照
   要么改成字典序在前的名字，要么先 `relevel()` 后存成 `.rds`。
3. **`rcs_absolute()`（绝对风险图）把非数值协变量固定在众数**：
   ```r
   lv <- names(sort(table(v), decreasing = TRUE))[1]
   ```
   数值协变量固定在均值。所以绝对风险曲线画的是"一个典型个体"的**条件**风险，
   **不是人群平均风险**。图注和正文不要写成 "population-average"，要人群平均得走标准化 /
   g-computation（引擎不做）。
4. **只有一个水平的因子**会让模型秩亏 → `RCS_RANK_DEFICIENT`。
   完整病例筛选后某个水平被清空了很容易造成这个。

### 6.4 缺失值处理与多重插补下 knot 位置必须固定

**引擎做的是完整病例分析（complete-case）**：

```r
d <- data[stats::complete.cases(data[, needed, drop = FALSE]), , drop = FALSE]
```

`needed` = exposure + outcome + time + covars + weights + offset + svy 列。
被删掉的行数在控制台和 `_results.json` 里都有（`n_dropped`）：

```
n = 12588 (0 dropped for missingness); events = 1018; ...
```

**看到 `n_dropped` 很大就说明多重插补是必需的，不是可选的。**

多重插补下用这个引擎的正确姿势（这是审稿人 R12 类问题的高频失分点）：

1. 用 `mice` 等做插补，得到 m 个完整数据集，**分别存成 m 个 CSV**。
2. **在插补前（或在堆叠数据上）算一次结点位置**，然后**给每个插补集传同一组
   `--knot-values`**：

   ```r
   kn <- Hmisc::rcspline.eval(df_observed$bmi, nk = 4, knots.only = TRUE)
   paste(sprintf("%.6g", kn), collapse = ",")   # 拿去当 --knot-values 的值
   ```
   ```bash
   for i in 1 2 3 ... m; do
     Rscript scripts/run_rcs.R --data imp_$i.csv --exposure bmi --outcome death \
       --time futime --model cox --covars age,sex \
       --knot-values 20.828,26.5737,31.5426,43.3929 \
       --prefix imp$i --outdir out/
   done
   ```
3. 用 `_curve_data.csv` 的 `log_est` 与 `se` 按 **Rubin 规则**合并（引擎不代劳）。
   合并的是 log 尺度的估计和 SE，合并完再 `exp()`。

**两个常见错法**：

- ❌ 先算样条基再插补（插补模型看不到原始暴露的分布）。
- ❌ 每个插补集各自用默认分位数算结点 —— **结点位置在插补集之间不一样，基函数不可比，
  Rubin 合并没有意义**。这正是 `--knot-values` 存在的理由。

Methods 里对应的句式：

> "Multiple imputation by chained equations (m = 20) was performed; the spline basis was
> constructed within each imputed dataset using knot locations fixed at the values derived from
> the observed data, and estimates were combined by Rubin's rules."

### 6.5 复杂抽样：lonely PSU

`[实测]` 报错原文（**现在只会在你自己建 design 时看到，引擎路径已内建修复**）：

```
Error in onestrat(`attr<-`(x[index, , drop = FALSE], "recentering", recentering),  :
  Stratum (1) has only one PSU at stage 1
```

成因：引擎建 design 时写死 `nest = TRUE`（PSU 编号在 strata 内嵌套），
若某个 strata 里只出现一个 PSU 值，方差就算不出来。

**引擎的现行处理**（`rcs_core.R`，`svydesign()` 之后）：

```r
old_lonely <- getOption("survey.lonely.psu")
options(survey.lonely.psu = "adjust")
on.exit(options(survey.lonely.psu = old_lonely), add = TRUE)
```

即：自动把孤立层按样本均值中心化，跑完再把全局选项还原。
`[实测]` 这个设置确实能把上面那个错解掉 —— 在还没有内建修复的版本上手动
`options(survey.lonely.psu = "adjust")` 后，同一份数据从报错变成
`p_overall = 5.81e-11`、`p_nl_lrt = NA`、`p_nl_wald = 5.29e-09`。

**但"不报错"不等于"没问题"，孤立层仍要自己查**：

1. **看设计表**：
   ```r
   with(df, table(strata_col, psu_col))    # 每个 strata 至少要有 2 个 PSU
   ```
   NHANES 的 `SDMVSTRA` / `SDMVPSU` 本身是合规的；出问题通常是你**先做了子集筛选**
   （限定某年龄段/某性别）。引擎自己的完整病例过滤**不会**制造孤立层：design 用完整
   数据构建，完整病例通过 `subset(design, ...)` 作为域取出，被排除行仍留在层/PSU 记账里。
   出现孤立层就意味着那一层的方差是"凑"出来的，**要在 Limitations 里说一句**。
2. **正统做法是 `subset(design, ...)` 而不是先删行再建 design。**
   引擎内部对完整病例过滤已经就是这么做的；但 CLI 没有 `--domain` 参数，
   **你自己按年龄/性别筛过再喂进来的 CSV 仍然是先删行**——若域分析很重要，
   在 R 里自建 full design 后 `subset()`，或至少喂完整数据让引擎的设计层看到所有行。
3. 合并稀疏层（要有抽样设计依据，别乱并）。

### 6.6 任何 `--weights` 都会走 survey 路径

**这是引擎的一个刻意设计，容易误判成 bug。** 判据是：

```r
use_survey <- !is.null(weights)
```

也就是说：**只要给了 `--weights`，就走 `svydesign()` + `svyglm()`/`svycoxph()`，
即使你没给 `--svy-strata` / `--svy-psu`**（此时 `ids = ~1`）。

理由写在代码注释里：把原始抽样权重（几百到几千量级）喂给裸 `glm`，IRLS 会发散 ——
一次验证跑出过 **1e14 量级的系数、满篇 `Inf` 的 draft，而退出码仍是 0**。
`svyglm` 会把权重归一化并给出设计法标准误。

连带影响（都不是 bug）：

| 现象 | 原因 |
|---|---|
| `p_nonlinear_lrt` 是 `NA` | 伪似然，LRT 不成立（[§4.6](#46-加权后-p_nonlinear_lrt-变-na)） |
| `_knot_sensitivity.csv` 的 AIC 整列 `NA` | `aic = if (use_survey) NA_real_ else AIC(fit)` |
| logistic 的 family 变成 `quasibinomial` | survey 路径固定用 quasi 家族 |
| 加权 Cox 出不了绝对风险图 | `RCS_UNSUPPORTED`：survey 没有 `svycoxph` 的 `survfit` 方法 |
| 装不上 `survey` 就完全没法加权 | `RCS_MISSING_PACKAGE`，不再有"裸 glm 加权"这条退路 |

**真频数权重（聚合行）不要走 `--weights`。** 那是完全不同的东西 ——
把行按频数展开成个体行再跑。

### 6.7 权重列本身的问题

- 权重有 `NA` → 那些行被 `complete.cases` 直接删掉，`n_dropped` 会跳。
- 权重为 0 或负 → `svydesign` 会报错或给出无意义结果。先 `summary(df$wt)`。
- **权重列名叫 `wt` / `weights` / `offset` 这类常见名不再是问题**：引擎把它们复制进
  `.rcs_wt` / `.rcs_off` 这样的保留名再进公式，避开了
  "`glm` 先在 `data` 里找同名列、把局部变量遮蔽掉" 的经典坑。
- NHANES 的正确用法仍然是**三个参数一起给**：`--weights` + `--svy-strata` + `--svy-psu`。
  只给权重虽然能跑（`ids = ~1`），但方差没有考虑分层与聚集，对 NHANES 是错的。

---

## 7. 性能：什么慢、慢多少、怎么调

`[实测]` 逐组件计时。数据 nafld1，n = 12 588，1 018 events，Cox，k = 4，2 个协变量，
Windows 11 / R 4.6.0，单核：

| 组件 | 耗时 | 说明 |
|---|---|---|
| `fit_rcs()`（Cox） | **0.19 s** | 拟合本身根本不是瓶颈 |
| `fit_rcs()`（logistic，同 n） | 0.14 s | |
| `rcs_curve()` | 0.02 s | 300 个网格点 |
| `rcs_diagnostics()`（含 `cox.zph`） | 0.02 s | |
| `knot_sensitivity(3:5)` | **0.39 s** | 三次重拟合，便宜到没有理由关掉 |
| `threshold_analysis()`（100 个候选切点，无 bootstrap） | **3.61 s** | 100 次两段式重拟合 |
| `davies_threshold_test()` | 0.72 s | |
| `segmented_breakpoint()` | **19.3 s** | ⚠️ **单项最贵**。只在没有 bootstrap CI 时才被调用 |
| bootstrap 每次重抽样 | **≈ 2.6 s** | 每次重抽样内部要重跑那 100 个候选切点 |
| **端到端（默认参数，含阈值 + 敏感性 + 两张图 + R 启动）** | **21.6 s** | |

推论与调参建议：

| 想干什么 | 怎么做 | 预计耗时（n≈1.3 万，Cox） |
|---|---|---|
| 快速看一眼形状 | `--threshold no --no-sensitivity` | **< 2 s** |
| 常规出稿 | 默认（segmented CI） | ~22 s |
| 要 bootstrap 拐点 CI，先探路 | `--boot 200` | ≈ 200 × 2.6 s ≈ **9 分钟** |
| 要 bootstrap 拐点 CI，正式版 | `--boot 1000` | ≈ **44 分钟** |

几条实操规则：

1. **`--boot` 的耗时是线性的，按 2.6 s × B × (n / 12588) 估**（Cox；logistic 相近）。
   n = 5 万时 `--boot 1000` 大概 3 小时。**先用 `--boot 200` 看 CI 大致宽度**，
   宽得离谱就不必再跑 1000 次了 —— 结论已经出来了（§4.7）。
2. **给了 `--boot` 就绕开了 19 s 的 `segmented_breakpoint()`**，因为只有 bootstrap 失败
   （成功次数 < 20）时才回退。所以 `--boot 1000` 的真实增量是 44 min − 19 s。
3. **`--boot` 少于 20 次成功等于白跑**（静默回退到 segmented），别用 `--boot 10` 试水，
   至少给 30。
4. `threshold_analysis()` 的候选点数（100）和搜索范围（10th–90th 百分位）**写死在函数签名里，
   没有 CLI 开关**。要改必须从 R 里调：
   ```r
   thr <- threshold_analysis(obj, search = c(0.05, 0.95), n_candidates = 40, boot = 500)
   ```
   `n_candidates` 减半，扫描和 bootstrap 都直接减半。
5. 结点敏感性 0.39 s，**任何时候都不要用 `--no-sensitivity` 来"省时间"** —— 它省不到时间，
   却少了审稿人必问的那张附图。
6. **真正的大样本（n > 50 万）**：`coxph` 本身仍然快，瓶颈还是那 100 次重拟合。
   先在 10% 随机子样本上把规格（结点数、参考值、协变量）定下来，最后只跑一次全量。
   `[笔者补充]` 本机未在 50 万级数据上实测。

---

## 8. 如何验证引擎给的数是对的（rms 对拍）

引擎刻意**不用** `rms::Predict()`（那条路对加权/survey/稳健方差不友好），
自己用 `[B(x) − B(ref)]' β` 手算对比。既然是手算的，就得能对拍。

`rms` 是完全独立的实现（Harrell 本人写的、审稿人最认的那套），是最好的参照物。

### 8.1 最小对拍脚本

把下面这段存成 `.R` 文件再 `Rscript` 跑（**别用 `Rscript -e` 传多行**，见 §3.5）：

```r
suppressWarnings(suppressPackageStartupMessages({
  source("scripts/rcs_core.R")
  library(rms)
}))

d <- read.csv("cohort.csv")

## ---- 引擎侧 ----
o <- fit_rcs(d, "bmi", "status", model = "cox", time = "futime",
             covars = c("age", "male"), nk = 4)

## ---- rms 侧：datadist 必须先建并注册，否则 Predict 报错 ----
dd <- datadist(d); options(datadist = "dd")
## 用引擎算出的结点，保证两边的基完全一致
f  <- cph(Surv(futime, status) ~ rcs(bmi, o$knots) + age + male,
          data = d, x = TRUE, y = TRUE,
          eps = 1e-9)          # ★ 见 8.3：不写这个两边会差在小数点后第 3 位

## ---- 1) 结点 ----
print(rbind(engine = o$knots, rms = as.numeric(f$Design$parms$bmi)))

## ---- 2) 系数与 logLik ----
cat("max |coef diff| =", max(abs(unname(coef(f))[1:3] - unname(o$b[o$sp_idx]))), "\n")
cat("logLik  engine", as.numeric(logLik(o$fit)), " rms", as.numeric(logLik(f)), "\n")

## ---- 3) 两个 P 值 ----
a_w <- anova(f)              # Wald
a_l <- anova(f, test = "LR") # 似然比
iw  <- grep("Nonlinear", rownames(a_w))[1]   # 行名是 " Nonlinear"，含前导空格，别硬编码
il  <- grep("Nonlinear", rownames(a_l))[1]
cat("P-overall   engine chisq", o$p_overall$chisq,        " rms", a_w["bmi", "Chi-Square"], "\n")
cat("P-nl Wald   engine chisq", o$p_nonlinear_wald$chisq, " rms", a_w[iw, "Chi-Square"],   "\n")
cat("P-nl LRT    engine chisq", o$p_nonlinear_lrt$chisq,  " rms", a_l[il, "Chi-Square"],   "\n")

## ---- 4) 曲线 ----
ref  <- median(d$bmi)
grid <- seq(quantile(d$bmi, .01), quantile(d$bmi, .99), length.out = 25)
cv   <- rcs_curve(o, ref = ref, grid_n = 300)
pr   <- as.data.frame(Predict(f, bmi = grid, ref.zero = TRUE, fun = exp))
cat("max |HR diff| =", max(abs(approx(cv$x, cv$estimate, xout = grid)$y - pr$yhat)), "\n")

## ---- 5) 单点对比 ----
print(contrast(f, list(bmi = 30), list(bmi = ref)), fun = exp)
print(point_contrasts(o, ref = ref, at = 30))
```

### 8.2 实测对拍结果

`[实测]` nafld1，n = 12 588，Cox，k = 4，`cph` 用**默认** `eps`：

| 量 | 引擎 | rms | 差异 | 判定 |
|---|---|---|---|---|
| 结点位置 | 20.82796 / 26.57372 / 31.54261 / 43.39294 | 完全相同 | 0 | ✅ 必须完全相等 |
| logLik | −7948.672 | −7948.672 | 0 | ✅ 必须相等 |
| 样条系数 | — | — | max 1.08e-3 | ⚠️ 见 §8.3 |
| P-overall χ²（Wald, df=3） | 107.872 | 107.980 | 0.1 | ⚠️ 见 §8.3 |
| P-非线性 χ²（Wald, df=2） | 94.110 | 94.257 | 0.15 | ⚠️ 见 §8.3 |
| **P-非线性 χ²（LRT, df=2）** | **79.3169** | **79.3168** | 1e-4 | ✅ |
| 曲线 HR（25 个点） | — | — | max 2.2e-3 | ⚠️ 见 §8.3 |
| 曲线 CI 下限 / 上限 | — | — | max 1.8e-3 / 2.5e-3 | ⚠️ |
| BMI 30 vs 参考值的 HR | 1.04896 (1.01853–1.08030) | 1.04898 (1.01855–1.08032) | 2e-5 | ⚠️ |
| 参考点（rms `Adjust to`） | 28.87588 | 28.87588 | 0 | ✅ |

### 8.3 那些"差一点点"是怎么回事 —— 已定位，是 `cph` 的默认收敛容差

**`rms::cph()` 的默认 `eps = 1e-4`，比 `survival::coxph()` 的 `eps = 1e-9` 松五个数量级。**

`[实测]` 把 `eps` 收紧后逐项对拍：

| `cph(eps=)` | max \|coef diff\| | rms 的 Wald P-overall χ² |
|---|---|---|
| `1e-4`（默认） | 1.08e-3 | 107.98006 |
| `1e-9` | **2.02e-14** | **107.87228** |
| `1e-12` | 2.02e-14 | 107.87228 |

引擎的值是 **107.8723** —— 与 `eps = 1e-9` 的 rms **完全吻合**。

所以：

- **所有"差一点点"都来自 `cph` 的收敛容差，不是方法学分歧，不是引擎的 bug。**
- 对拍时**务必写 `cph(..., eps = 1e-9)`**，否则你会在小数点后第 3 位追一个不存在的问题。
- LRT χ² 之所以在默认 `eps` 下也几乎相同（79.3169 vs 79.3168），
  是因为对数似然对参数的一阶导在最优点附近为 0，二阶小量被抹掉了。

### 8.4 对拍判定标准（照这个查）

| 量 | 要求 | 不达标说明什么 |
|---|---|---|
| **结点位置** | **必须逐位完全相等** | 两边用的不是同一组结点。检查是否给 `rcs()` 传了 `o$knots` 而不是 `4`；或暴露列有 `NA` 差异 |
| **logLik** | **必须相等到 6 位有效数字** | 模型规格不同：协变量集、完整病例集、tie 处理（`coxph`/`cph` 都默认 Efron）、权重 |
| **P-非线性（LRT）** | 应相等到 4 位有效数字 | 同上 |
| 样条系数 | `eps=1e-9` 下应到 1e-13 量级 | 若仍差很多 → 基函数不同（检查 `Hmisc::rcspline.eval` 的 `norm` 参数，两边都该是默认 2） |
| Wald χ² | `eps=1e-9` 下应到 5 位有效数字 | 差得多 → 方差矩阵不同（一边加了 `--robust` / 权重，另一边没加） |
| 曲线 HR / CI | `eps=1e-9` 下应到 1e-6 量级 | 差得多 → **参考值不同**。rms 的参考点是 `datadist` 的 `Adjust to`（连续变量 = 中位数）；引擎默认也是中位数，但你若传了 `--ref` 就必须同步改 `dd$limits["Adjust to","bmi"]` |
| 单点 contrast | 与曲线同量级 | 同上 |

**允许有差异且不必追的**：

- `cph` 默认 `eps` 造成的 1e-3 量级差（§8.3）；
- rms 的 `anova()` P 值打印成 `0`（它的格式化下限），拿 χ² 和 df 自己算 `pchisq()` 比对；
- 加权 / survey / `--robust` 路径下**没法对拍**：`cph`/`lrm` 不支持这些方差估计，
  这时改用 `survey::svyglm` + `survey::regTermTest()` 做对照 `[笔者补充，本机未实测]`。

### 8.5 顺带能验的两件事

1. **`splines::ns()` 路线等价性**（另一条独立实现）：
   ```r
   kn <- o$knots
   m1 <- coxph(Surv(futime, status) ~ ns(bmi, knots = kn[2:3], Boundary.knots = kn[c(1,4)]) +
                 age + male, data = d)
   m0 <- coxph(Surv(futime, status) ~ bmi + age + male, data = d)
   anova(m0, m1)     # LR χ² / df 应与引擎的 p_nonlinear_lrt 一致
   ```
   **系数会完全不同（基不同），但 logLik / AIC / 拟合值 / 非线性检验完全相同。**
   注意必须显式传 `knots=` 和 `Boundary.knots=`：`ns(x, df=3)` 的结点规则与 Harrell **不一样**。
2. **参考点处 HR 恰好为 1**：
   ```r
   subset(rcs_curve(o, ref = ref), abs(x - ref) == min(abs(x - ref)))
   ```
   `estimate` 应为 1.000000、`se` 应为 0。若不是精确的 1，说明网格里没有正好落在参考点上的点
   （引擎用 `seq()` 生成 300 个点，参考点不一定在网格上，读数会是 1.000x）—— 这是画图的
   插值误差，不是模型错，但**报告"参考点 HR = 1.00"时用的是构造性事实，不是从网格里读的数**。

---

## 9. 报障时该收集什么

出问题要找人（或找下一轮的自己）时，把下面五样一起给出来，能省掉一整轮来回：

```bash
# 1. 环境
Rscript scripts/install_dependencies.R          # 包版本 + R 版本

# 2. 完整命令行（原样复制，别改路径）
Rscript scripts/run_rcs.R --data ... --exposure ... 2>&1 | tee run.log

# 3. 数据形状（不含个体数据）
Rscript -e "..."    # 见下，写成 .R 文件跑
```

第 3 步的脚本内容：

```r
d <- read.csv("cohort.csv", check.names = TRUE)
cat("dim:", dim(d), "\n")
cat("names:", paste(names(d), collapse = ", "), "\n")
print(summary(d[, c("bmi", "status", "futime")]))      # 换成你的列
cat("outcome table:\n"); print(table(d$status, useNA = "ifany"))
cat("distinct exposure values:", length(unique(d$bmi)), "\n")
cat("missing per column:\n"); print(colSums(is.na(d)))
```

4. `<outdir>/session_info.txt`（引擎每次都写）。
5. `<outdir>/rcs_results.json` —— 里面有 `n` / `n_events` / `n_dropped` / 两个 P 值 /
   `shape_evidence` / `diagnostics`，**基本上一眼就能判断问题出在数据层还是统计层**。

**不要**贴个体级数据。上面这些聚合量足够定位九成的问题。
