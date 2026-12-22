# RCS 图形语法（figure grammar）

手工做图、改样式、或要把引擎产出的图改到某本期刊的口味时查这一份。

**权威依据**
- Discacciati A, Palazzolo MG, Park JG, Melloni GEM, Murphy SA, Bellavia A. *Estimating and presenting
  non-linear associations with restricted cubic splines.* Int J Epidemiol 2025;54(4):dyaf088.
  DOI 10.1093/ije/dyaf088，PMID 40527479。官方配套代码 `github.com/andreabellavia/RCSplines`。
- 论文已发表图形的**像素级实测**（研究语料 `02-figure-grammar.md`）。凡本文写「实测」的数值，都是从
  150 dpi 渲染页反解出来的，与配套代码互相验证过；凡写「逐字」的是论文或代码原文。
- Rothman KJ, Wise LA, Hatch EE. *Should graphs of risk or rate ratios be plotted on a log scale?*
  Am J Epidemiol 2011;174:376-7.（论文第 [16] 号引文，log 纵轴的规范出处）
- Austin PC. Stat Methods Med Res 2025. PMID 39431319, DOI 10.1177/09622802241287707（Cox+RCS 的四种图示法）。

**本文与代码的关系**：`scripts/rcs_plot.R` 是这套语法的实现，本文所有函数名/参数名/输出文件名都与该脚本
一致。凡 skill 的默认与论文原图不同的地方，本文明确标出，不含糊。

---

## 目录

1. [必备元素 checklist](#1-必备元素-checklist)
2. [⭐核心手法：线性轴画 log(比值)](#2-核心手法线性轴画-log比值)
3. [直方图叠加与副轴](#3-直方图叠加与副轴)
4. [图层顺序、线型与配色](#4-图层顺序线型与配色)
5. [坐标轴](#5-坐标轴)
6. [两种版式：overlay 与 stacked](#6-两种版式overlay-与-stacked)
7. [三种成套图：相对+绝对、knot 敏感性、分层](#7-三种成套图相对绝对knot-敏感性分层)
8. [可直接复制的 ggplot2 骨架](#8-可直接复制的-ggplot2-骨架)
9. [改样式的正确姿势](#9-改样式的正确姿势)
10. [速查卡](#10-速查卡)

---

## 1. 必备元素 checklist

出图后逐条打勾。★ = 硬性（缺了会被审稿人挑）；☆ = 强烈建议；○ = 视情况。
「引擎」列指 `Rscript scripts/run_rcs.R` 的默认产出是否已满足。

### A. 曲线主体

| | 要求 | 引擎默认 |
|---|---|---|
| ★A1 | 单条实心主曲线，深色高饱和，线宽 ≥ 1（ggplot `linewidth`） | ✅ `#00798c`，`linewidth = 1.0` |
| ★A2 | 95% CI 用**同色半透明阴影带**，无描边。不要用两条虚线代替色带，不要用误差棒 | ✅ `alpha = .22`，无 colour |
| ★A3 | 曲线在参考值处**精确穿过 1.00，且 CI 宽度为 0**。若不为 0，说明对比矩阵算错了 | ✅ 对比矩阵法保证 |
| ☆A4 | 网格点 ≥ 100（论文代码 100，实践 200–300） | ✅ `rcs_curve(grid_n = 300)` |
| ☆A5 | x 范围截到 1st–99th 百分位，避免尾部外推噪声主导画面 | ✅ `--trunc 0.01,0.99` |

### B. 坐标轴

| | 要求 | 引擎默认 |
|---|---|---|
| ★B1 | 比值型效应量（OR/HR/RR/IRR）**y 轴必须 log 尺度**，且用第 2 节的手法实现 | ✅ |
| ★B2 | y 刻度含 **1.00**，log 空间上下大致对称（0.25/0.5/1/2/4），标签固定两位小数 | ✅ `.nice_ratio_breaks()` 强制含 1 |
| ★B3 | x 轴标题带**单位**；偏态暴露建模用 log(x)，刻度标回原尺度 | ⚠ 需手动：`--x-label` 给单位；log 变换由你在建模前做 |
| ★B4 | 绝对风险图 y 轴**线性百分数**，不 log | ✅ `plot_absolute()` 用 `percent_format(accuracy = .1)` |
| ☆B5 | 一组对比图（不同模型／不同 knot 数／男女分层）**y 轴 limits 手工写死成同一套** | ❌ 引擎按每图自动算，见 §5.3 |
| ☆B6 | 画了 CI 时 y 轴标题写成 `Odds Ratio (95% confidence interval)` | ✅ 默认 `"<Effect> (95% CI)"` |

### C. 参考元素

| | 要求 | 引擎默认 |
|---|---|---|
| ★C1 | **零效应水平参考线**（OR/HR = 1，log 尺度上 y = 0）：虚线、灰、细 | ✅ `grey30`, `linetype = 2`, `linewidth = .4` |
| ★C2 | **knot 位置**要在图上或图注里交代 | ✅ `--knot-style tick`（默认）／`line`／`none`，三种都由图注自动配套描述 |
| ★C3 | 参考值不额外加点/箭头/标签，靠「曲线过 1 + CI 宽度 0 + 图注声明」三重表达 | ✅ 另加一条灰虚竖线 |
| ○C4 | 纯线性模型面板不画竖线（没有 knot 可指） | — |
| ☆C5 | 阈值分析的拐点若要画，用**另一种颜色**，别和 knot/参考值混淆 | ✅ `#d1495b` 红虚线 |

### D. 暴露分布底图

| | 要求 | 引擎默认 |
|---|---|---|
| ★D1 | 必须叠加暴露分布：直方图（30 bins）或 rug。论文逐字：「Consider including a histogram or a rug plot to illustrate the covariate distribution」 | ✅ `hist_bins = 30` |
| ★D2 | 直方图走副轴（`sec_axis`）。论文副轴显示**占比 %**；引擎显示**人数** | ⚠ 差异见 §3.3 |
| ★D3 | 缩放系数在数据映射与 `sec_axis` 里**必须是同一个值**（§3.1） | ✅ 引擎用同一个 `sf` 变量 |
| ☆D4 | 图层顺序固定，别让直方图盖住曲线 | ✅ 见 §4.1 |
| ☆D5 | 副轴标题 `Distribution of {暴露名}`（论文写法），多面板时只写最右一个 | ⚠ 引擎写 `No. of participants` |

### E. 版式与标注

| | 要求 | 引擎默认 |
|---|---|---|
| ★E1 | 论文原图单面板宽高比 ≈ **2:3 竖长方形**（实测 2.49 × 3.76 in）。不要画成 16:9 | ⚠ 引擎默认 `--width 6.0 --height 4.6`（单面板横向），要复刻论文体态自己传 |
| ★E2 | 多面板用 patchwork 横排，加粗 `A`/`B` tag 在面板左上角**外侧** | 需手工拼（§7.1） |
| ★E3 | 面板标题居中、说明该面板的模型/变换，不用灰底 strip | 需手工加 |
| ★E4 | x 轴标题**整个复合图只出现一次**；y 轴标题仅在量纲不同的面板重复 | 需手工调 |
| ☆E5 | 单曲线图**不要图例**；多曲线（knot 数/分层）图例放底部 | ✅ |
| ☆E6 | 主题 `theme_bw(base_size = 11)`，`panel.grid.minor` 去掉 | ✅ |
| ○E7 | 面板角上标两行 `P-overall` / `P-nonlinear` | ✅ 右上角（论文原图**没标**；中文圈包默认标左上角） |

### F. 图注（缺一不可，逐字模板见 `references/reporting-templates.md`）

★F1 一句话说清「暴露（含单位）→ 效应量 → 结局 → 模型」·
★F2 `The shaded area represents the 95% confidence interval.` ·
★F3 knot 数量与百分位位置 ·
★F4 参考值（数值 + 单位 + 依据） ·
★F5 `Models were adjusted for ...` 逐个列出（**论文示例图注缺这条，因为它是未调整的教学模型；真实论文必写**）·
★F6 直方图含义 ·
☆F7 缩写表 ·
☆F8 若画了零效应线：`The horizontal dashed line indicates the null value (OR = 1).` ·
★F9 x 轴截断范围（`references/reviewer-checklist.md` 里对应审稿人问题）。

> 引擎的 `legend_en()` / `legend_cn()` 已按 F1–F9 生成，并且会**根据 `--knot-style` 改写句子**
> （tick → "the short tick marks on the lower axis mark the knot positions"；line → "the vertical dotted
> lines mark the knots"；none → 直接把 knot 数值列出来）。改了图的样式就要同步改图注，
> 最省事的办法是改完样式重跑引擎，而不是手改文字。

---

## 2. ⭐核心手法：线性轴画 log(比值)

**规则**：比值型效应量（OR/HR/RR/IRR）的 y 轴要在 log 尺度上，但**不要用变换轴**。
正确做法是——**把 log(估计值) 当普通数值画在线性轴上，再把刻度放在 `log(好看的比值)` 上、标签用 `exp()` 标回**。

### 2.1 会报错的反例

```r
# WRONG -- transformed axis + secondary axis
ggplot(cd, aes(x, estimate)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = .22) +
  geom_line() +
  scale_y_continuous(
    trans    = "log",                                  # or scale_y_log10()
    sec.axis = sec_axis(~ (. - ymin) / sf, name = "No. of participants")
  )
# Error in if (max == min) : missing value where TRUE/FALSE needed
# In addition: Warning message: NaNs produced
```

**原因**：副轴继承主轴的变换。副轴映射 `(. - ymin)/sf` 在 `. = ymin` 处等于 0，再取 log 得到 `-Inf`/`NaN`，
ggplot 求副轴 break 范围时 `max`/`min` 拿到 NA 就炸。这是 `00b-figure-prototype-notes.md` 实测复现的坑 1，
不是偶发。

### 2.2 正确代码

```r
# RIGHT -- linear axis carrying log(ratio); breaks at log(nice ratios), labels via exp()
brks <- c(0.25, 0.5, 1, 2, 4, 6, 10)

ggplot() +
  geom_ribbon(data = cd, aes(x = x, ymin = log_lower, ymax = log_upper),
              fill = "#00798c", alpha = .22, inherit.aes = FALSE) +
  geom_line(data = cd, aes(x = x, y = log_est),
            colour = "#00798c", linewidth = 1.0, inherit.aes = FALSE) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey30", linewidth = .4) +  # null = 0, NOT 1
  scale_y_continuous(breaks = log(brks),
                     labels = sprintf("%.2f", brks),
                     sec.axis = sec_axis(~ (. - ylim[1]) / sf,     # plain linear rescale, always valid
                                         name = "No. of participants"))
```

### 2.3 为什么这样等价

- 视觉完全等同于真 log 轴：**OR 0.5 与 2.0 到 1.0 等距**（论文原图实测 ±70.7 px，对称 ✅）。
- 副轴的映射是纯线性的，`sec_axis()` 恒成立，不会碰到变换。
- 官方配套代码就是这么写的（逐字）：
  `aes(y = log(\`exp(Est.)\`), ymin = log(\`2.5%\`), ymax = log(\`97.5%\`))` +
  `scale_y_continuous(breaks = log(c(0.1,0.25,0.5,1,2,4,6,10,20)), labels = \(x) sprintf("%4.2f", exp(x)))`。

### 2.4 三个连带后果（最容易漏）

1. **零效应线画在 `yintercept = 0`，不是 1**。写 `geom_hline(yintercept = 1)` 会得到一条画在 OR = e ≈ 2.72
   位置的线，而且没有任何报错。
2. **拐点/knot 的竖线用的是 x 尺度**，与 y 无关；但如果建模变量本身是 `log(x)`，`xintercept` 也必须是
   log 尺度的值。
3. **数据框里要同时留 log 与原尺度两列**。`rcs_curve()` 返回的正是这样：
   `x, log_est, se, log_lower, log_upper, estimate, lower, upper`；对 `linear` 模型 `estimate == log_est`
   （均数差不取指数），`attr(curve, "ratio")` 为 `FALSE`，此时**不要**做 log 刻度。

`rcs_plot.R` 顶部的注释把这件事记在了第一行——改这段代码之前先读它。

### 2.5 刻度值怎么选

引擎用 `.nice_ratio_breaks(lo, hi)`：从固定候选表
`0.05 0.1 0.15 0.2 0.25 0.33 0.5 0.67 0.8 1 1.25 1.5 2 2.5 3 4 5 6 8 10 15 20 30 50`
里挑落在 `[lo*0.95, hi*1.05]` 的值；不足 3 个就退回 `signif(exp(pretty(log(range)), 5), 2)`；**最后强制并入 1**。
标签统一 `sprintf("%.2f", ...)`（论文用 `%4.2f`，即定宽右对齐，效果相同）。

> 论文原图的 breaks 向量里写了 `20` 但图上看不到——它落在面板外，正好卡住 y 上限。抄的时候别删，也别奇怪。

---

## 3. 直方图叠加与副轴

### 3.1 K 必须同值（唯一需要算的地方）

论文/官方代码的写法：

```r
K <- 15
geom_histogram(data = raw, aes(x = x, y = after_stat(density * width * K)),
               inherit.aes = FALSE, bins = 30, fill = "grey", colour = NA) +
scale_y_continuous(...,
  sec.axis = sec_axis(~ . / K, breaks = seq(0, .10, by = .025),
                      labels = scales::label_percent(accuracy = .1),
                      name = "Distribution of NT-proBNP"))
```

**`density * width * K` 与 `sec_axis(~ . / K)` 里的 K 必须是同一个数。**
写成函数参数传进去，不要在两处各硬编码一遍——这是最容易在改图时改一半的地方，改错了副轴刻度就整体骗人，
而且**不会报任何错**。`density * width` = 该 bin 内样本占比，所以副轴显示的是**占比 %，不是人数**。

### 3.2 K 的取值：OR 面板与概率面板不同

| 面板 | y 主轴 | K | 副轴刻度 | 直方图基线锚在 |
|---|---|---|---|---|
| OR/HR（log 尺度） | log(ratio) | **15** | `seq(0, .10, .025)` → 0.0%–10.0% | **OR = 1.00**（即 log 尺度的 0） |
| 事件概率（0–1 线性） | 概率 | **4**（已发表图实测）／**5**（仓库代码当前默认） | 同上 | **0%（面板底）** |

- OR 面板 K=15 已实测验证：副轴 10% 密度处正好落在 OR 4.4817 = e^(0.10×15) = e^1.5 ✅。
- 概率面板的 **K = 4 是从已发表图像素反解出来的**（副轴 10.0% 对应概率 40%）；而仓库 qmd（2025-06-18 更新）
  写的是 5。两者冲突，**以已发表图为准，但真正的结论是「K 本就该按数据调」**——它只是个视觉比例，
  让直方图最高柱占面板约 1/4 到 1/3 即可。把它做成参数，别当常数。
- ⭐ **OR 面板上直方图基线压在 OR = 1.00**，柱子从零效应线往上长，直方图顺带充当了零效应线的视觉锚。
  概率面板没有「1」这个特殊值，基线就锚在 0%。

### 3.3 引擎的做法与论文不同，知道差在哪

`plot_rcs_curve(layout = "overlay")` 里：

```r
h  <- hist(sub, breaks = hist_bins, plot = FALSE)
sf <- (hist_share * diff(ylim)) / max(h$counts)          # hist_share = 0.28
geom_rect(data = hs, aes(xmin = mid - w/2, xmax = mid + w/2,
                         ymin = ylim[1], ymax = ylim[1] + cnt * sf), ...)
...
sec.axis = sec_axis(~ (. - ylim[1]) / sf, name = "No. of participants")
```

三处有意的差异：

| | 论文 | 引擎 `rcs_plot.R` | 为什么 |
|---|---|---|---|
| 副轴量纲 | 占比 %（`density*width*K`） | **人数**（`counts`，`sec_axis` 名为 `No. of participants`） | 中文圈与 NHANES 类读者习惯看人数；`n` 比 `%` 更能说明尾部有多稀 |
| 缩放常数 | 固定 K（15 / 4） | **自适应 `sf`**，让最高柱恰占面板高度的 `hist_share = 0.28` | 免得换个数据集就要手调 K |
| 基线 | OR = 1.00 | **面板底 `ylim[1]`** | 引擎显式画了零效应线（论文没画），不需要用直方图去暗示 1.0 |

「K 必须同值」这条规则在引擎里的形态是：**`sf` 是同一个局部变量，既进 `geom_rect` 又进 `sec_axis`**。
你要是手动改 `hist_share` 或改 `ylim`，两处会同步；但你要是在图对象上再 `+ coord_cartesian(ylim = ...)`
改范围，`sf` 和副轴闭包**不会跟着变**，直方图与副轴就对不上了（§9.2）。

### 3.4 别踩的两个技术坑

- **柱子用 `geom_rect(aes(xmin,xmax,ymin,ymax))`，不要用 `geom_tile(height=)`**。`geom_tile` 的 `height`
  是数据空间的差值，在非线性轴/自定义映射下画出来的柱高不对。
- **不要用 `geom_histogram()` 的默认 `stat` 去和一个已经算好的 `ylim` 对齐**——overlay 面板里柱高必须由你
  自己算（`hist(..., plot = FALSE)` 拿 counts），否则 y 范围会被直方图撑开，曲线被压扁。
  stacked 版式因为直方图在独立面板里，才可以直接用 `geom_histogram(bins = hist_bins)`。

---

## 4. 图层顺序、线型与配色

### 4.1 z-order

论文原图实测的顺序（直方图与 CI 带重叠处像素 = `0.25×#00798c + 0.75×#BEBEBE` ⇒ CI 带在直方图之上）：

```
直方图（底） → 曲线 → 半透明 CI 带 → 竖线（顶）
```

论文让 ribbon 压在曲线上不会让曲线变淡，因为同色：`0.25×C + 0.75×C = C`——这是个巧劲。

引擎 `core()` 里的顺序略有不同，且是有意的：

```
直方图（geom_rect，overlay 时先建） → 零效应 hline → knot 层 → 参考值线 → 拐点线 → CI 带 → 曲线（顶）
```

差别：**引擎把竖线放在 CI 带下面、把曲线放在最顶**。理由是引擎的参考线/拐点线是灰、红两种颜色，
压在半透明带上会串色；曲线在最顶保证任何情况下都不被淡化。两套顺序都可用，别混着改一半。

### 4.2 配色（十六进制，可直接抄）

引擎 `RCS_PALETTE`（`rcs_plot.R` 顶部）：

```r
RCS_PALETTE <- c(curve   = "#00798c",   # 主曲线：暗青绿 teal
                 ribbon  = "#00798c",   # CI 带：同色，alpha = .22，无描边
                 hist    = "grey78",    # 直方图填充，白描边 linewidth = .12
                 refline = "grey30",    # 零效应横线 + 参考值竖线
                 knot    = "grey45",    # knot tick / knot dotted line
                 cut     = "#d1495b")   # 阈值分析拐点线（暗红）
```

多曲线（knot 敏感性 / 分层 / 多时点）序列，来自论文调色板：

```r
c("#00798c", "#d1495b", "#edae49", "#66a182", "#2e4057", "#8d5524")
#   青绿      暗红       金黄       灰绿       深蓝灰     褐（引擎补的第 6 色）
```

论文原图实测对照：曲线最暗像素 `(0,121,140)` = `#00798C` ✅；CI 带 `#C0DDE3` = `#00798c` @ alpha 0.25 over
white ✅；直方图 `#BEBEBE` = R 色名 `"grey"`，**无描边** ✅；竖线黑色（最暗 21–30）。
引擎把直方图改成 `grey78` + 白描边，是为了在密集 bin 下柱子之间还能看出边界。

**灰度打印安全性**：单曲线图只有「暗青绿 + 25% 淡青 + 中灰 + 灰虚线」四层明度，转灰度仍可区分，可放心用。
多曲线序列的前三色（#00798c / #d1495b / #edae49）灰度差异也够；第 4、5 色开始就要靠线型辅助了。

**中文圈变体**（`07-cn-conventions.md`）：主曲线红色（`"red"` / `#B24745`）+ 粉带（alpha 0.1–0.3）是最流行
配方，`plotRCS` 默认蓝 `#0072B5FF`。要投中文期刊/国内合作者要图，把 `curve`/`ribbon` 改红即可，其余不动。

### 4.3 线型与线宽

| 元素 | 引擎 | 论文原图（实测） |
|---|---|---|
| 主曲线 | `linewidth = 1.0`，实线 | `lwd = 1.5`（≈ 2.9 pt @150dpi） |
| CI 带 | `alpha = .22`，无 colour | `alpha = .25`，无 colour |
| 零效应横线 | `linetype = 2`（dashed），`grey30`，`.4` | **没画**（靠直方图基线暗示，见下） |
| 参考值竖线 | `linetype = 2`（dashed），`grey30`，`.4` | 黑 dashed，5 px 实 / 5 px 空 |
| knot 竖线（`--knot-style line`） | `linetype = 3`（dotted），`grey45`，`.35` | 黑 dashed（与参考值同款） |
| knot tick（默认） | 面板底部短竖段，高度 = `0.035 × diff(ylim)`，`grey45`，`.55` | 无此样式 |
| 拐点线 | `linetype = 2`，`#d1495b`，`.5` | 论文无阈值分析 |
| 网格 | `panel.grid.minor` 去掉，major `grey92` `.25` | `theme_bw` 默认 grey92 |

**关于零效应线的分歧（重要）**：论文已发表图**没有** `geom_hline(yintercept = 1)`——实测 OR=1 那一行的最暗
像素与 OR=2 那一行同为 235（`grey92` 网格线），证明只是普通网格线。它靠「直方图基线压在 OR=1」隐性表达。
**但传统流行病学/临床论文的绝对主流是画一条显式零效应线**，读者和审稿人的第一个动作就是找 CI 带在哪里越过 1。
引擎因此默认画，并在图注里写 `The horizontal dashed line indicates the null value (OR = 1).`
（此处「主流做法」是研究语料作者的判断 + 11 篇实证论文归纳，不是论文原文的规定。）

### 4.4 参考值线与 knot 线怎么区分

- 官方**仓库代码**的原意：参考值 `lty = 2`（dashed），knots `lty = 3`（dotted），图注逐字
  "Vertical dashed line indicates the referent value / Vertical dotted lines indicate knots' location"。
- 但**已发表图里三条竖线线型完全相同**（实测各 55–56 段、5 px 实 / 5 px 空），全是 dashed，图注也写 dashed。
  原因是那个例子里参考值 = 中位数 = 正中间那个 knot，两者重合，区分没有意义。
- **规则**：参考值恰好落在某个 knot 上时可以统一样式；**只要参考值 ≠ 任一 knot，就必须做样式区分**
  （引擎的做法：参考值 grey30 dashed、knot grey45 dotted 或 tick、拐点 `#d1495b` dashed，三者一眼可分）。
- 三条竖线同时出现时面板会变成栅栏。这正是 `--knot-style tick` 成为默认的原因。

### 4.5 knot 标记的三种样式及适用场景

| `--knot-style` | 画法 | 用在 |
|---|---|---|
| `tick`（默认） | 面板底部 3.5% 高度的短竖段，grey45 | **绝大多数投稿图**。已经有参考值线（+ 可能有拐点线）时，再加 4 条贯通虚线会糊；短 tick 信息量相同而不抢戏 |
| `line` | 全高 dotted 竖线 grey45 | **复刻论文/方法学教学图**、审稿人明确要求「标出结点」、或 knot 位置本身是讨论对象（如 knot 敏感性说明图） |
| `none` | 不画 | 面板已经很挤（分层多曲线、多面板小图）、或期刊要求图面极简。此时**图注必须列出 knot 的数值**——引擎的 `legend_en()` 在 `knot_style = "none"` 时会自动把 knot 值写进图注 |

⚠ **overlay 版式 + tick 的一个已知视觉问题**：tick 画在 `ylim[1]` 起的底部 3.5%，而直方图柱也从 `ylim[1]`
往上长。grey45 的 tick 压在 grey78 的柱上对比度偏低。若直方图很高（`hist_share` 调大）或 bin 很密，
改用 `--knot-style line`，或把 tick 颜色调深（§9.1）。

另有一条来自原型实测的教训（`00b` 坑 3）：**knot 标记绝对不要放在 y = 参考线的高度上**。原型把三角标记放在
`y = min(lower)`，恰好压在 HR = 1 的虚线上，视觉糊成一团。要么放面板最底（并 `coord_cartesian(clip = "off")`），
要么直接 `geom_rug(sides = "b")`。

---

## 5. 坐标轴

### 5.1 偏态暴露：log x 轴 + 原尺度标签

**做法不是 `scale_x_log10()`**，而是：**建模前就把暴露取自然对数**，坐标轴保持线性，只把 breaks 放在
`log(整数)` 上、labels 用 `exp()` 标回。论文逐字：*"The natural log of NT-proBNP was used to account for the
highly skewed nature of the covariate."*

```r
scale_x_continuous(breaks = log(c(5, 10, 20, 50, 150, 400, 1000, 3000, 8000)),
                   labels = \(z) sprintf("%.0f", exp(z)))
```

- 实测验证：9 个刻度像素位置对 `log10(值)` 回归，斜率恒为 103.0 ± 0.3 px/decade，完美线性 ✅。
- **breaks 不必是等比 decade，取「人眼友好的近似半对数」**：5, 10, 20, 50, **150**, 400, 1000, 3000, 8000。
  其中 `150` 是特意插入的——参考值中位数 = 154 pg/mL，要让读者能在轴上定位它。
  **抄这条习惯：把参考值/临床切点附近的整数放进 breaks。**
- 轴标题必须带单位：`NT-proBNP (pg/mL)`。（论文正文写 `pg/mL`、图注写 `pg/ml`，大小写不一致，是瑕疵，勿模仿。）
- 引擎不会替你做 log 变换：`run_rcs.R` 收到什么列就 spline 什么列。流程是
  「先在数据里建 `log_x` 列 → `--exposure log_x --x-label "NT-proBNP (pg/mL)"` → 出图后自己补上面这行
  `scale_x_continuous`」。knot tick、参考值线、拐点线都在 log 尺度上，与新刻度自动一致，不用再换算。

### 5.2 y 轴范围在系列对比图中必须写死一致

论文 Figure 1A/1B/2A/2B/3A **五个面板的 y limits 完全相同**（实测面板高 562–564 px，OR=1 到面板顶均为
302 px）。这是**刻意固定**的：否则 Fig 1A 的直线只到 OR 5.2，面板会缩得矮一半，读者就没法把五张图叠着看。

**规范：同一篇论文里做「模型对比 / knot 数对比 / 男女分层 / 多结局」的一组 RCS 图，y 轴 limits 必须手工
写死成同一套。** 反解论文的设定是 `limits = log(c(0.1, 15))` + 默认 5% 扩展。

引擎**没有** `--ylim` 选项，`plot_rcs_curve()` 按每张图自己算范围
（`range(c(cd$lo, cd$hi, 0))` 再上下各 pad 6%）。所以做系列图时：

- 简单情形（各图都是 stacked，或不要直方图）：出图后 `+ coord_cartesian(ylim = log(c(0.5, 4)), expand = FALSE)`
  覆盖。⚠ overlay 版式下这会让直方图与副轴脱钩（§3.3、§9.2）。
- 稳妥情形：从各图的 `*_curve_data.csv` 手工重画（§9.3），一次性把 `ylim` 写死。这也是唯一能保证
  「四张图的面板高度、刻度位置像素级一致」的办法。

### 5.3 用 `coord_cartesian(ylim=)`，不要用 `scale_y_continuous(limits=)`

```r
# WRONG -- drops out-of-range rows, the ribbon comes out with gaps
scale_y_continuous(limits = log(c(0.5, 4)))
# Warning: Removed 37 rows containing missing values (`geom_ribbon()`)

# RIGHT -- zooms the viewport, keeps every row
coord_cartesian(ylim = log(c(0.5, 4)), expand = FALSE)
```

`scale_*_continuous(limits=)` 是**过滤数据**：超出范围的行整行变 NA，`geom_ribbon` 会在那一段**整段断掉**，
画出一条中间缺口的置信带——而且只给一条 warning，图照出。`coord_cartesian()` 是**裁视野**，数据全留，
带子被切齐在面板边缘，这才是想要的。引擎两个版式都用 `coord_cartesian(..., expand = FALSE)`。

（`expand = FALSE` 关掉默认 5% 留白，因为 `ylim` 已经自带 6% pad；overlay 版式还要靠它让直方图柱底
严丝合缝贴在面板底边。改 `ylim` 时记得一并保留 `expand = FALSE`，否则柱底会浮起来一条缝。）

### 5.4 绝对风险面板的 y 轴

线性，不 log。论文 Fig 3B 实测 11 档 0%–100%，`breaks = seq(0,1,0.1)`, `limits = c(0,1)`,
`labels = percent_format()`，标题 `Probability of HHF (%) (95% confidence interval)`。
引擎 `plot_absolute()` 用 `scales::percent_format(accuracy = 0.1)`，范围随数据。
事件率很低时（NHANES 类常见 1–5%），**不要强行 0–100%**，那会把曲线压成一条直线；让它自适应，
但在图注里写清 y 轴范围。

---

## 6. 两种版式：overlay 与 stacked

`--layout overlay|stacked`，对应 `plot_rcs_curve(layout=)`。

| | `overlay`（默认） | `stacked` |
|---|---|---|
| 结构 | 单面板，直方图灰柱在底部占 `hist_share = 0.28`，右侧副轴 | 上下双面板，曲线在上、独立直方图在下，`patchwork::wrap_plots(heights = c(3.2, 1))` |
| 依赖 | 无 | **需要 `patchwork`**；缺包时报 `RCS_MISSING_PACKAGE: layout='stacked' needs the patchwork package; use --layout overlay instead.` |
| 返回值 | `ggplot` 对象 | `patchwork` 对象（改样式要用 `&` 不是 `+`，见 §9.1） |
| 副轴 | 有（人数） | 无（下面板自己有 y 轴 `No.`） |
| 期刊气质 | NHANES 数据挖掘类、中华系列、`ggrcs` 风格 | EHJ / Circulation / Lancet 子刊 / BMJ 风格 |
| 何时选它 | 版面只给一栏；读者习惯双 y 轴；要复刻 IJE 原图 | 要极简的主面板；直方图信息重要；要把 y 范围写死做系列对比（没有副轴闭包的牵连） |

**一条历史注记**：原型阶段的结论是「要 log 轴就得双面板，要同面板直方图就只能线性轴，二选一」。
**第 2 节的手法让这个二选一失效了**——因为主轴始终是线性的（只是承载 log 值），两种版式都能拿到真正的
log 间距。所以现在选版式纯粹是审美与期刊气质问题，不再是技术妥协。

**中文圈补充**：`ggrcs` 之所以存在，就是为了做 overlay 这一款（作者的动机是密度曲线 y 值太小、
叠在直方图上看不见，必须双坐标轴做比例变换）。国内合作者说「要那种下面带直方图的图」时，指的是 overlay。

---

## 7. 三种成套图

### 7.1 相对 + 绝对成对出图

**规则**：比值曲线回答「与参考值相比」，绝对风险曲线回答「一个人会怎样」。两者应当**成对呈现**，
审稿人越来越常要第二张。引擎默认两张都出：`*_curve.png` 与 `*_absolute.png`（Cox 需要 `--risk-times 5,10`）。

拼成一张双面板图（论文 Figure 3 的形态）：

```r
library(patchwork)
(pA | pB) +
  plot_annotation(
    tag_levels = "A",
    caption = "Vertical dashed lines indicate the 10th, 50th, and 90th percentiles") &
  theme(plot.tag = element_text(face = "bold", size = 14))
ggsave("fig3.tiff", width = 7.0, height = 4.5, dpi = 600, compression = "lzw")
```

语法要点（实测自论文）：
- **x 轴标题整图只出现一次**，居中于两面板之间的底部 → 给 pA 去掉 `axis.title.x`。
- **左 y 轴标题只在量纲不同时两边都写**：Fig 1/2 两面板同为 OR，只有 A 写；Fig 3 A 写
  `Odds Ratio (95% confidence interval)`、B 写 `Probability of HHF (%) (95% confidence interval)`。
- **右副轴刻度两面板都有，副轴标题只在最右面板写**。
- 面板标题居中（`plot.title = element_text(hjust = .5)`），内容是模型/变换名，不是「A」「B」。
- 面板编号是加粗大写 `A`/`B`，在面板左上角**外侧**，由 `tag_levels = "A"` 生成。
- 图内 caption 右对齐一行小字说明竖线含义——注意它与期刊排版的 Figure legend **重复但措辞不同**，两处都要有。

### 7.2 多结点敏感性叠图

引擎默认产出：`*_knot_sensitivity.png` + `*_knot_sensitivity.csv`（AIC 表），由
`plot_knot_sensitivity(curves, ratio, x_label, y_label, base_size)` 画，数据来自
`knot_sensitivity(obj, nks = c(3,4,5), ref, trunc)`；`--sensitivity 3,4,5,6` 可改，`--no-sensitivity` 关掉。

语法（与官方代码一致）：

1. 各 knot 数的曲线**叠在同一个面板**，不分面，按 `factor(nk)` 上色；
2. **一律不画置信带**——4–8 条带会糊成一团；
3. **不画直方图/副轴**——这张图是模型比较，不是结果呈现；
4. 图例在**底部**，标题 `No. of knots`（引擎）／`Number of knots`（论文）；
5. **各条曲线必须用同一个参考值**（`knot_sensitivity()` 把 `ref` 透传给每个 `rcs_curve()`，已保证）；
6. **AIC 与曲线并列报告**——图放正文/附录，`*_knot_sensitivity.csv` 里的
   `n_knots / knot_percentiles / knot_values / AIC / p_overall / p_nonlinear` 做成附表。
   论文 Table 2 Part 1b 逐字：*"Rely on information criterion (e.g. AIC, BIC) indexes and visual comparison
   (described in part 2) to compare models with different RCS transformations"*。
7. 引擎版**没有画参考值竖线**（官方代码画了 `geom_vline(xintercept = referent.value, lty = 2)`）。
   要补就 `gs + geom_vline(xintercept = ref, linetype = 2, colour = "grey30", linewidth = .4)`。

⚠ 敏感性分析的**曲线数据不落盘**（只有 AIC 表落盘）。要手工重画这张图，得 `source()` 脚本后自己调
`knot_sensitivity()` 拿 `$curves`（列：`x, log_est, se, log_lower, log_upper, estimate, lower, upper, nk`）。

### 7.3 分层曲线图

引擎**不产出**分层图（`--help` 里没有 `--by`），这是手工活。规则来自 11 篇实证论文的归纳：

1. **两条曲线必须来自同一个模型**（用分层变量作 stratifier / 交互项），而不是各层单独拟合。
   BMJ 那句黄金图注逐字：
   > "Both curves arise from a single restricted cubic spline analysis using ACS diagnosis as a stratifier.
   > The reference for the hazard ratio was set at 1 in both subgroups. The probability distribution of
   > troponin level in patients with or without ACS is displayed below the x axes."
   >
   > （BMJ 2019;367:l6055，PMID 31748235，DOI 10.1136/bmj.l6055）
2. **各层用同一个参考值**，否则曲线不可比；若不得不各层不同，图注必须写清。
3. **必配 `P for interaction`**（LRT 或交互项 Wald）。没有它，曲线之间的差异不能称为「不同」。
   标在图内右上角或写进图注。
4. 层数 ≤ 3 时可以各带一条淡 ribbon（`alpha` 降到 .12–.15）；≥ 4 层只画线。
5. 每层的分布图分别画（BMJ 是 "displayed below the x axes"，即 stacked 下面板按层分色）；
   overlay 单面板画不下两个直方图，分层图基本只能走 stacked。
6. 各层样本量/事件数要在图或表里给出；**事件数 < 100 的层不解读形状**。

语法骨架：

```r
# curves: rbind of per-stratum rcs_curve() output, all from ONE model, with column `grp`
ggplot(curves, aes(x = x, y = log_est, colour = grp, fill = grp)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey30", linewidth = .4) +
  geom_ribbon(aes(ymin = log_lower, ymax = log_upper), alpha = .14, colour = NA) +
  geom_line(linewidth = 1) +
  scale_colour_manual(values = c("#00798c", "#d1495b")) +
  scale_fill_manual(values   = c("#00798c", "#d1495b")) +
  scale_y_continuous(breaks = log(brks), labels = sprintf("%.2f", brks)) +
  annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.3, size = 3,
           label = "P for interaction = 0.03") +
  labs(x = "Exposure (unit)", y = "Hazard ratio (95% CI)", colour = NULL, fill = NULL) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())
```

---

## 8. 可直接复制的 ggplot2 骨架

与 `scripts/rcs_plot.R` 的 `plot_rcs_curve(layout = "overlay")` 等价的最小实现。
括号里标的是脚本中对应的参数名。

```r
## deps: ggplot2, scales.  Inputs:
##   cd   -- data.frame from rcs_curve(): x, log_est, se, log_lower, log_upper,
##           estimate, lower, upper   (+ attributes ref / ratio / trunc_range / effect_label)
##   raw  -- the raw exposure vector  (plot_rcs_curve arg: raw_x)
##   kn   -- knot positions           (obj$knots)
library(ggplot2); library(scales)

PAL <- c(curve = "#00798c", ribbon = "#00798c", hist = "grey78",
         refline = "grey30", knot = "grey45", cut = "#d1495b")   # == RCS_PALETTE

ratio <- TRUE                                   # attr(curve, "ratio")
ref   <- 24.1                                   # attr(curve, "ref")
rng   <- c(18.8, 42.0)                          # attr(curve, "trunc_range")
hist_bins <- 30; hist_share <- 0.28             # plot_rcs_curve(hist_bins=, hist_share=)

## ---- 1. work in log space for ratios -----------------------------------
d <- data.frame(x  = cd$x,
                y  = if (ratio) cd$log_est   else cd$estimate,
                lo = if (ratio) cd$log_lower else cd$lower,
                hi = if (ratio) cd$log_upper else cd$upper)
null_line <- 0                                  # log(1) == 0, and 0 for mean differences too

## ---- 2. y range, padded, then FROZEN ------------------------------------
ylim <- range(c(d$lo, d$hi, null_line), finite = TRUE)
ylim <- ylim + c(-1, 1) * 0.06 * diff(ylim)
brks <- c(0.25, 0.5, 1, 2, 4)                   # .nice_ratio_breaks(exp(ylim[1]), exp(ylim[2]))

## ---- 3. histogram, scaled by ONE constant shared with the secondary axis --
sub <- raw[raw >= rng[1] & raw <= rng[2] & is.finite(raw)]
h   <- hist(sub, breaks = hist_bins, plot = FALSE)
sf  <- (hist_share * diff(ylim)) / max(h$counts)          # <-- the "K"
hs  <- data.frame(mid = h$mids, w = diff(h$breaks)[1], cnt = h$counts)

## ---- 4. assemble; layer order matters -----------------------------------
g <- ggplot() +
  geom_rect(data = hs, aes(xmin = mid - w/2, xmax = mid + w/2,
                           ymin = ylim[1],   ymax = ylim[1] + cnt * sf),
            fill = PAL["hist"], colour = "white", linewidth = .12) +
  geom_hline(yintercept = null_line, linetype = 2, colour = PAL["refline"], linewidth = .4) +
  annotate("segment", x = kn, xend = kn,                       # knot_style = "tick"
           y = ylim[1], yend = ylim[1] + 0.035 * diff(ylim),
           colour = PAL["knot"], linewidth = .55) +
  # knot_style = "line" instead:
  # geom_vline(xintercept = kn, linetype = 3, colour = PAL["knot"], linewidth = .35) +
  geom_vline(xintercept = ref, linetype = 2, colour = PAL["refline"], linewidth = .4) +
  # threshold inflection point, if any:
  # geom_vline(xintercept = cut, linetype = 2, colour = PAL["cut"], linewidth = .5) +
  geom_ribbon(data = d, aes(x = x, ymin = lo, ymax = hi),
              fill = PAL["ribbon"], alpha = .22, inherit.aes = FALSE) +
  geom_line(data = d, aes(x = x, y = y),
            colour = PAL["curve"], linewidth = 1.0, inherit.aes = FALSE) +
  scale_y_continuous(breaks = log(brks), labels = sprintf("%.2f", brks),
                     sec.axis = sec_axis(~ (. - ylim[1]) / sf, name = "No. of participants")) +
  coord_cartesian(ylim = ylim, expand = FALSE) +               # never scale_y_continuous(limits=)
  labs(x = "BMI (kg/m2)", y = "Hazard ratio (95% CI)") +
  annotate("text", x = rng[2], y = ylim[2], hjust = 1.02, vjust = 1.3, size = 11/3.2,
           label = "P-overall < 0.001\nP-nonlinear = 0.004") +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(linewidth = .25, colour = "grey92"))

ggsave("curve.png", g, width = 6.0, height = 4.6, dpi = 300)          # run_rcs.R --width/--height
ggsave("curve.pdf", g, width = 6.0, height = 4.6, device = grDevices::cairo_pdf)
```

**若暴露是 log 变换过的**，再追加一行（§5.1）：

```r
g + scale_x_continuous(breaks = log(c(5, 10, 20, 50, 150, 400, 1000, 3000, 8000)),
                       labels = \(z) sprintf("%.0f", exp(z)))
```

**stacked 版式**的差别只有三处：主面板不放 `geom_rect`、不放 `sec.axis`、去掉 x 轴文字，
下面板 `geom_histogram(bins = hist_bins, fill = PAL["hist"], colour = "white", linewidth = .12)` +
`labs(y = "No.")`，两面板都 `coord_cartesian(xlim = rng, expand = FALSE)` 保证 x 对齐，最后
`patchwork::wrap_plots(g1, g2, ncol = 1, heights = c(3.2, 1))`。

---

## 9. 改样式的正确姿势

### 9.1 直接在返回的 ggplot 对象上叠加（首选）

`plot_rcs_curve()` / `plot_knot_sensitivity()` / `plot_absolute()` **都返回对象，不写盘**
（`run_rcs.R` 才调 `ggsave`）。所以在 R 里可以直接改：

```r
source("scripts/rcs_core.R"); source("scripts/rcs_plot.R")   # 需要 ggplot2 + scales
obj   <- fit_rcs(dat, exposure = "bmi", outcome = "death", time = "futime",
                 model = "cox", covars = c("age", "sex"), nk = 4)
curve <- rcs_curve(obj)
g <- plot_rcs_curve(curve, raw_x = obj$x, obj = obj,
                    x_label = "BMI (kg/m2)", knot_style = "line",
                    p_overall = obj$p_overall$p, p_nonlinear = obj$p_nonlinear_lrt$p)

g + theme(text = element_text(family = "serif")) +           # 换字体
    labs(title = "Restricted cubic spline transforms") +
    theme(plot.title = element_text(hjust = .5))
```

规则与陷阱：

- **`+ theme(...)` 永远安全**：主题元素是覆盖式的，加多少次都行。换字体、改字号、挪图例、加标题都走这条。
- **`+ scale_y_continuous(...)` 会整个替换掉原来的 scale**，包括那条 `sec.axis`，ggplot 只给一句
  `Scale for y is already present. Adding another scale for y, which will replace the existing scale.`
  overlay 版式下这等于把直方图副轴删了（柱子还在，副轴刻度没了）。要改 y 刻度，把
  `sec.axis = sec_axis(~ (. - ylim[1]) / sf, name = "No. of participants")` 一起写回去——但你在外面拿不到
  `ylim` 和 `sf`（它们是函数局部变量）。**结论：overlay 版式要改 y 轴，就改脚本参数或走 §9.3 重画。**
- **`+ coord_cartesian(...)` 同样是替换**。overlay 版式下改了 `ylim`，直方图柱高（基于旧 `ylim` 算的 `sf`）
  和副轴映射都不会跟着变，图会变成「柱子高度对不上副轴刻度」——静默错误，没有 warning。
- **`layout = "stacked"` 返回的是 patchwork 对象**：`+ theme(...)` 只作用于**最后一个**面板，
  要作用于全部面板必须用 `&`：`p & theme(text = element_text(family = "serif"))`。
- `plot_rcs_curve()` 的 `shape` 参数**目前只是接收、不使用**（`run_rcs.R` 会传进来）。想在图上写
  "U-shaped" 之类的形状标签，自己 `annotate("text", ...)`。
- 想关掉图内 P 值标注：`annotate_p = FALSE`。想改标注位置（中文圈习惯左上角）：设 `annotate_p = FALSE`，
  然后自己 `annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.3, label = ...)`。
- 直方图占比：`hist_share`（默认 0.28）；bin 数：`hist_bins`（默认 30）；不画参考值竖线：`show_ref = FALSE`。
  这几个都是 `plot_rcs_curve()` 的参数，但 **`run_rcs.R` 没有把它们暴露成命令行选项**——要调就得在 R 里调用
  函数，或改脚本。

### 9.2 改了样式，记得同步图注

图注里对 knot 标记方式、版式、y 轴是否 log 的描述，是 `legend_en()` / `legend_cn()` 按
`layout` / `knot_style` 参数生成的。手工改了图的这些方面，图注就不再准确。
**最省事的做法是改命令行参数重跑 `run_rcs.R`，让图和图注一起变**，而不是改完图再手改文字。

### 9.3 从 `*_curve_data.csv` 完全自己重画

需要「像素级可控」时（系列图锁定 y 范围、期刊模板字体、要把四条曲线拼一张、要交给 Illustrator）
走这条路。引擎的数值产物是完整的，重画不会丢信息。

```r
library(ggplot2); library(jsonlite)
cd <- read.csv("out/rcs_curve_data.csv")     # x, log_est, se, log_lower, log_upper,
                                             # estimate, lower, upper
js <- fromJSON("out/rcs_results.json")       # reference_value, knot_values, knot_percentiles,
                                             # n, n_events, p_overall, p_nonlinear_reported,
                                             # shape, shape_evidence, ...
ref <- js$reference_value
kn  <- js$knot_values

brks <- c(0.5, 1, 2, 4)
ggplot(cd, aes(x = x)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey30", linewidth = .4) +
  geom_vline(xintercept = ref, linetype = 2, colour = "grey30", linewidth = .4) +
  geom_ribbon(aes(ymin = log_lower, ymax = log_upper), fill = "#00798c", alpha = .22) +
  geom_line(aes(y = log_est), colour = "#00798c", linewidth = 1) +
  scale_y_continuous(breaks = log(brks), labels = sprintf("%.2f", brks)) +
  coord_cartesian(ylim = log(c(0.5, 4)), expand = FALSE) +      # <-- 系列图在这里写死
  labs(x = "BMI (kg/m2)", y = "Hazard ratio (95% CI)") +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank())
```

**必须知道的三件事**：

1. **CSV 丢属性**。`ref` / `trunc_range` / `ratio` / `effect_label` 是 `rcs_curve()` 挂在 data.frame 上的
   attributes，`write.csv` 不会保存。它们在 `*_results.json` 里（`reference_value`、`knot_values` 等），
   x 截断范围就是 CSV 里 `x` 的 `range()`。
2. **`estimate` 列已经是 exp 过的**（ratio 模型）。要画 log 尺度用 `log_est` 列，别自己再 `log(estimate)`
   ——数值一样，但徒增出错机会；`linear` 模型两列相同且**不该**做 log 刻度。
3. **原始暴露向量不在任何产物里**。要重画直方图，得回到原数据框自己取 `dat$bmi`，
   并按 `range(cd$x)` 截断到与曲线相同的范围（引擎就是这么做的：`raw_x[raw_x >= rng[1] & raw_x <= rng[2]]`）。
   绝对风险曲线在 `*_absolute_data.csv`（列 `x, estimate, lower, upper`，Cox 多一列 `time`）。
   knot 敏感性的曲线数据**不落盘**，见 §7.2。

---

## 10. 速查卡

```
RCS 图 = 曲线 + 阴影CI + 灰直方图 + knot标记 + 横null线 + log刻度y轴 + 图注7要素

y 轴   线性轴画 log(effect)；breaks = log(c(.25,.5,1,2,4))；labels = sprintf("%.2f", brks)
       null 线在 y = 0（不是 1）；绝对风险面板线性百分数不 log
       系列对比图 ylim 手工写死一致；裁范围用 coord_cartesian(ylim=, expand=FALSE)
x 轴   偏态暴露：建模前 log(x)，breaks = log(整数)，labels = exp()；标题必须带单位
       截到 1st-99th 百分位（--trunc 0.01,0.99），图注写明
副轴   sec_axis 的 K/sf 必须与柱高映射同一个变量；论文 K：OR 面板 15、概率面板 4(实测)/5(仓库)
       论文基线锚 OR=1.0 / 概率 0；引擎锚面板底、副轴显示人数
配色   curve/ribbon #00798c (alpha .22)、hist grey78 白描边、refline grey30、knot grey45、cut #d1495b
       多曲线 #00798c #d1495b #edae49 #66a182 #2e4057 #8d5524；中文圈改红线粉带
线型   null/参考值 dashed(2)、knot dotted(3) 或底部 tick、拐点 dashed 红；主曲线 linewidth 1.0
层序   直方图 -> null线 -> knot -> 参考值 -> 拐点 -> CI带 -> 曲线（引擎；论文是竖线在最顶）
版式   overlay = 单面板副轴（NHANES/中华系列）；stacked = 双面板（EHJ/Lancet 子刊，需 patchwork）
成套   相对 + 绝对成对；knot 敏感性叠图（不画 CI、不画直方图、图例底部、并报 AIC）；
       分层图必须同一模型 + 同一参考值 + P for interaction
禁忌   不用 trans="log"/scale_y_log10() 配 sec_axis（NaN 直接报错）
       不用 scale_y_continuous(limits=) 裁范围（ribbon 断带）
       不用 geom_tile(height=) 画柱（高度失真）
       不 exp() 单个样条系数；knot 标记不要压在参考线高度上
       overlay 版式不要在外面 + coord_cartesian(ylim=)（直方图与副轴静默脱钩）
```
