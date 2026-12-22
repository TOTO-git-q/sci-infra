# 方法学笔记 · RCS 的决策与数学依据

> 这一份是给**做 RCS 分析时随手翻**的参考书，不是论文。它回答 `SKILL.md` 里所有"为什么是这样"的问题：
> knots 怎么定、参考值怎么选、两个 P 值到底在检验什么、曲线是怎么算出来的、什么时候不该用 RCS。
>
> **分工**（别在这里找的东西）：逐字投稿措辞 → `reporting-templates.md`；图面像素细节 → `figure-grammar.md`；
> 审稿意见应答 → `reviewer-checklist.md`；报错与结果异常 → `troubleshooting.md`；Stata/SAS → `other-software.md`。
>
> **主方法学依据**：Discacciati A, Palazzolo MG, Park J-G, Melloni GEM, Murphy SA, Bellavia A.
> *Estimating and presenting non-linear associations with restricted cubic splines.*
> Int J Epidemiol 2025;54(4):dyaf088. PMID 40527479, DOI 10.1093/ije/dyaf088.
> 配套代码：<https://github.com/andreabellavia/RCSplines>
>
> **标记法**
> - `[P]` = 论文原文明确支持，引号内为逐字引用，括号内为期刊页码（正文页 1–6）。
> - `[E]` = 由论文推出、或来自 Harrell/Hmisc/Stata 官方文档、配套代码、其他文献的扩展。
> - `[V]` = 本机实跑验证过的数值（R 4.6.0 / rms 8.1.1 / Hmisc 5.2.6 / survival 3.8.6）。
> - `[C]` = 从本 skill 的 `scripts/*.R` 源码读出的引擎实际行为。
> - 【未核实】= 素材里标注为二手来源或未逐字核对纸质原文，转述时保留此标记。

---

## 目录

1. [样条族谱：从直线到 RCS](#1-样条族谱从直线到-rcs)
2. ["restricted" 限制的到底是什么](#2-restricted-限制的到底是什么)
3. [基变量、自由度与嵌套关系](#3-基变量自由度与嵌套关系)
4. [对比向量：整条曲线的全部数学](#4-对比向量整条曲线的全部数学)
5. [换参考值 = 曲线垂直平移](#5-换参考值--曲线垂直平移)
6. [两个检验：Wald vs LRT](#6-两个检验wald-vs-lrt)
7. [第三个检验：阈值 LRT 与 Davies](#7-第三个检验阈值-lrt-与-davies)
8. [knots：数量与位置](#8-knots数量与位置)
9. [样本量、事件数与自由度预算](#9-样本量事件数与自由度预算)
10. [相对效应 vs 绝对效应](#10-相对效应-vs-绝对效应)
11. [RCS 与邻近方法的取舍](#11-rcs-与邻近方法的取舍)
12. [经典文献清单](#12-经典文献清单)
- [附录 A · 引擎函数与数学对象的对照表](#附录-a--引擎函数与数学对象的对照表)
- [附录 B · 形状判定算法（classify_shape）](#附录-b--形状判定算法classify_shape)
- [附录 C · 素材里的已知不确定项](#附录-c--素材里的已知不确定项)

---

## 1. 样条族谱：从直线到 RCS

论文有意把样条讲成**分类法的连续化延伸**，这是最有教学价值的切入角度 [P]：

> "Spline transformations can be intuitively described as an extension of this categorical approach [15].
> In particular, we retain the use of predefined points of the covariate distribution (e.g. 10th, 50th,
> and 90th percentiles), formally defined as 'knots.' However, we now use more flexible functional forms
> to model the association of the covariate with the outcome within intervals defined by consecutive knots." (p.2)

也就是说：**knots 就是分类法里的 cut-offs**，区别只在于结点之间放的不是常数（阶跃），而是多项式，并在结点处加约束。

### 1.1 五级阶梯：每一级加了什么约束

| 级 | 函数形式 | 结点间用什么 | 结点处的约束 | 尾部（外结点之外） | 论文图 |
|---|---|---|---|---|---|
| 1 | **linear** | 一条直线，全程 | —— | 直线 | Fig. 1A (p.3) |
| 2 | **categorical**（阶跃） | 常数 | **无**，允许跳跃 | 常数 | Fig. 1B (p.3) |
| 3 | **piecewise linear** | 一次多项式 | **连续性**（不许跳） | 直线 | Fig. 2A (p.4) |
| 4 | **unrestricted cubic spline** | 三次多项式 | 连续性 + **光滑性**（一阶、二阶导连续） | 三次（自由摆动） | Fig. 2B (p.4) |
| 5 | **restricted cubic spline = natural spline** | 三次多项式 | 连续性 + 光滑性 + **两端二阶导 = 0** | **强制直线** | Fig. 3A (p.5) |

论文逐字 [P]：

> 第 3 级："we could model the exposure–outcome relationship with a 'piecewise' linear function that is
> allowed to change the slope at each knot, together with a constraint that enforces continuity of the
> function at the knots to avoid unrealistic jumps as observed with categorization (Fig. 2A)." (p.2)

> 第 4 级："The flexibility of the exposure–outcome function can be further increased by using
> 'unrestricted' cubic splines, which are functions where cubic (degree 3) polynomials are specified within
> each interval, together with constraints for continuity and smoothness at each knot [11]." (p.2)

> 第 5 级：见 §2。

### 1.2 每一级换来了什么、赔上了什么

| 从 → 到 | 买到 | 赔上 |
|---|---|---|
| 1 → 2 | 不再假设线性 | 假设组内平坦 + 组界处跳跃；功效损失；切点任意（Greenland 1995；Royston 2006） |
| 2 → 3 | 去掉跳跃，恢复连续 | 结点处斜率突变，导数不连续，图上是折线 |
| 3 → 4 | 光滑，导数连续，视觉上是真曲线 | 尾部稀疏区剧烈摆动、过拟合 |
| 4 → 5 | 尾部稳定，可外推，泛化能力提升 | **尾部形状被强制成直线，因此尾部不可解释**（见 §2.3） |

### 1.3 术语：RCS ≡ natural spline

论文明确画等号（"restricted cubic splines (RCS),' or 'natural splines'", p.2）[P]。因此 R 里
`rms::rcs()`、`Hmisc::rcspline.eval()` 与 `splines::ns()` 属于**同一个函数空间**：

- **基不同、系数不可互换**，但**拟合值、log-likelihood、AIC、预测曲线、非线性检验全都相同** [V]。
- 实测对拍（04 号素材）：`cph` 与 `coxph + ns()` 的 partial loglik 都是 `-317.8944`，完全相同；
  线性模型侧 `max |fitted difference| = 5.4e-13` [V]。
- 对应关系：rms 的 k 个结点里，**首尾两个是 boundary knots、中间 k−2 个是 interior knots**：
  `ns(x, knots = kn[2:(k-1)], Boundary.knots = kn[c(1, k)])` [V]。
- ⚠️ `ns(x, df = 3)` 的**结点放置规则与 Harrell 不同**（`ns` 用等距分位数、boundary 取 min/max）。
  要复现 Harrell 范式必须显式传 `knots=` 与 `Boundary.knots=` [V]。

本 skill 的引擎走 `Hmisc::rcspline.eval(x, knots = knots, inclx = TRUE)` 这一条 [C]，
因为它的第一列恰好是 x 本身（见 §3）。

---

## 2. "restricted" 限制的到底是什么

### 2.1 定义

> "This increased flexibility of splines transformations comes at the risk of increased instability and
> potential overfitting at the tails of the covariate distribution. A common approach to address these
> limitations is to use cubic polynomials for the intervals between the first and the last knot, and to
> **reintroduce a linearity assumption at the two tails of the covariate distribution** (i.e. before the
> first knot and after the last knot). This extension is known as 'restricted cubic splines (RCS),' or
> 'natural splines,' and provides an optimal modeling tool that can balance flexibility and
> generalizability in many applied settings [11]." (p.2) [P]

拆解成三句：

- **cubic** = 相邻结点之间是 3 次多项式；
- **restricted / natural** = 在**第一个结点之前**和**最后一个结点之后**强制函数为**一次**（直线）；
- 数学上等价于**在两个边界结点处令二阶导为 0**，这就是"自然边界条件"，也是"natural spline"这个名字的来源 [E]。

### 2.2 它买到了什么

约束把两个尾部各自的自由度从 3 降到 1，总参数从"非限制三次样条"的 k+3 降到 **k−1**（见 §3）。
效果是尾部不再随最后几个观测剧烈摆动 [P]。Schuster 2022 的表述 [E]：

> "In RCS models, the spline functions are linear in the tails (i.e., before the first and after the last knot)"

### 2.3 代价：**尾部不可解释的根源**

线性尾**不是免死金牌**。它只是把"乱扭"换成了"直线外推"——**直线的斜率仍然由靠近边界的少量观测决定**。
所以尾部的估计既不是数据说的，也不是模型学的，而是**约束强加的**：

- Arnes 2023（PMC10910934，逐字）[E]：
  - 「RCS models are often unreliable in the tails, i.e., before the first boundary knot and after the last.」
  - 「predictions for RCS models are most reliable between the boundary knots」
  - 该文的仿真评估**刻意只在 boundary knots 之间取测试点**，理由是「RCS models are not reliable outside the
    interval of the predictor variable observations」。
- Govindarajulu 2009（PMID 20231865）：右偏暴露下比较 P-splines / RCS / NS / FP，各法在
  「sparsely populated tails」都会偏离真曲线 [E]。

**由此得出三条硬规则**，`SKILL.md` 的 "Hard rules" 里各对应一条：

1. **主图 x 轴截断**。引擎默认 `trunc = c(0.01, 0.99)`，即 P1–P99；`--trunc` 可改 [C]。
   截断范围会写进 `results.json` 的 `plot_range`，也会自动进 Methods 与图注 [C]。
   实测意义：不截断时同一模型的 HR 上界能到 **1300**，截断后 ~50，图才可读 [V]。
2. **不解读外结点之外的任何数字**，包括表格里的 "HR at the 99.9th percentile"。
3. **图注必须写明截断范围**。

> 注意区分两条边界：`trunc` 是**绘图**边界（P1/P99），**外结点**是**约束**边界（k=4 时 P5/P95）。
> P1–P5 与 P95–P99 这两段虽然画在图上，但已经落在线性约束区内了。若要严格，把这两段也一并声明为不解释区。

---

## 3. 基变量、自由度与嵌套关系

### 3.1 核心公式：k 个 knots → k−1 个基变量，且 sp1(x) ≡ x

> "An RCS transformation using k knots will replace the original covariate x with **k-1 new variables**,
> and **the first of these new variables will always coincide with the original covariate x itself**." (p.2) [P]

> Table 1 脚注 a："When using restricted cubic splines, the first transformation sp1(x) coincides with x
> itself." (p.4) [P]

三结点 logistic 模型的完整写法（论文式 (2)，p.2）[P]：

```
log(odds) = β0 + β1·sp1(x) + β2·sp2(x)
```

> "where sp1(x) is the original covariate x, and **sp2(x) is a complex function of the original variable
> and the knots' location**." (p.2)

⚠️ 论文**从未给出基函数的代数式**（只说是 "a complex function"）。要写公式必须引 Harrell 2015 或
Devlin & Weeks 1986。Harrell 教材网页版（<https://hbiostat.org/rmsc/genreg>）逐字 [E]：

> "For j=1, …, k−2, X_{j+1} = (X−t_j)_+^3 − (X−t_{k−1})_+^3 (t_k−t_j)/(t_k−t_{k−1}) + (X−t_k)_+^3 (t_{k−1}−t_j)/(t_k−t_{k−1})"

（`Hmisc::rcspline.eval` 默认 `norm = 2`，整体再除以 `(t_k − t_1)²`，文档说这是为了让非线性项
*"be on the x-scale"*。改 `norm` 只改基的缩放，不改拟合值。）

### 3.2 为什么这条性质如此重要：嵌套 → LRT 合法

> "Moreover, **the equality of the first RCS transformation with x itself makes the linear model (1)
> nested within the RCS model (2)**." (p.2) [P]

链条是这样的：

```
sp1(x) ≡ x
   ↓
线性模型 = RCS 模型在 β2 = … = β_{k−1} = 0 处的子模型
   ↓
两个模型嵌套，参数空间是子集关系
   ↓
① 似然比检验（LRT）合法，df = k−2
② "非线性检验 = 除第一项外的联合检验" 这条简洁规则成立
```

若基函数不含原始 x（例如 `Hmisc::rcspline.eval(..., inclx = FALSE)`，或某些 B-spline 参数化），
这两条都不成立——引擎因此**强制** `inclx = TRUE` [C]：

```r
# rcs_core.R
rcs_basis <- function(x, knots) {
  b <- Hmisc::rcspline.eval(x, knots = knots, inclx = TRUE)   # inclx=TRUE 不可省
  ...
}
```

### 3.3 df 速查表

【笔者补充：由论文的 k−1 规则推出，论文正文未列此表，也未写出 df 的具体数字】

| k（knots） | 基变量数 = k−1 | P-overall 的 df（= k−1） | P-non-linearity 的 df（= k−2） |
|---|---|---|---|
| 3 | 2 | 2 | **1** |
| 4 | 3 | 3 | 2 |
| 5 | 4 | 4 | 3 |
| 6 | 5 | 5 | 4 |
| 7 | 6 | 6 | 5 |

**k=3 的特例**：非线性检验 df=1，退化为对单个系数 sp2(x) 的检验。所以论文说 [P]：

> "In this case, the test for non-linearity is directly reported in the model output as the P-value for sp2(x)." (p.2)

引擎对此不做特判——`wald_block(b, V, sp_idx[-1])` 在 df=1 时自动退化为等价的单系数 Wald 检验 [C]。

### 3.4 引擎里的对应物

| 数学对象 | 引擎里的名字 | 位置 |
|---|---|---|
| 结点向量 t₁…t_k | `obj$knots`（数值）、`obj$knot_pct`（百分位） | `rcs_knots()` |
| 基矩阵 B(x) | `rcs_basis()` 返回，列名 `rcs_1 … rcs_{k-1}` | `rcs_basis()` |
| sp1(x) ≡ x | 列 `rcs_1` | 同上 |
| 全部样条系数在 coef() 中的下标 | `obj$sp_idx` | `fit_rcs()` |
| β（全模型） | `obj$b` | `fit_rcs()` |
| V（全模型协方差阵） | `obj$V` | `fit_rcs()` |
| 只含线性项的嵌套模型 | `obj$fit_linear`（公式里只留 `spline_names[1]` + covars） | `fit_rcs()` |

⚠️ `obj$b` / `obj$V` 是**整个模型**的系数与协方差阵（含协变量、含 glm 的截距）；
一切曲线计算都先用 `sp_idx` 取出样条子块再做，不要整块拿去乘 [C]。

### 3.5 单个 spline 系数**永远不可解释**

这是 `SKILL.md` 的第一条硬规则，数学理由是 sp2…sp_{k−1} 是"x 与结点位置的复合函数"，
不对应任何可命名的量。论文 Table 1 就是活教材 (p.4) [P]：

| Coefficients | Estimate | SE | P-value |
|---|---|---|---|
| (Intercept) | −2.5356 | 0.3928 | <0.0001 |
| sp1(x) | 0.0190 | 0.0871 | **0.827** |
| sp2(x) | 0.5119 | 0.0968 | <0.0001 |

同一个模型的整体关联 P<0.0001，且 1000 pg/mL vs 中位数的 **OR = 3.11 (95% CI 2.65–3.67)**。
**只看第一项系数会得出完全相反的结论。**

> "The main challenge in using RCS is that the regression results alone, such as those presented in
> Table 1, do not provide any meaningful information about the magnitude of the association or on the
> shape of the exposure–outcome relationship." (p.3) [P]

---

## 4. 对比向量：整条曲线的全部数学

### 4.1 推导

论文给出的解释路径 [P]：

> "However, the parameter estimates can be used to derive the measures of association (e.g. ORs, HRs)
> with confidence intervals (CIs) **for each possible value of x as compared to a reference value**.
> These can then be graphically presented to illustrate the shape and the magnitude of the association." (p.3)

设线性预测子为 `η(x) = B(x)'β_spline + Z'γ`（Z 为协变量）。对同一个人比较暴露取值 x 与 x_ref：

```
log ratio(x)  = η(x) − η(x_ref)
              = [B(x) − B(x_ref)]' β_spline + (Z'γ − Z'γ)
              = [B(x) − B(x_ref)]' β_spline          ← 协变量项完全相消
```

记对比向量 **L(x) = B(x) − B(x_ref)**（长度 k−1 的行向量），则：

```
log ratio(x) = L(x)' β_spline
Var[log ratio(x)] = L(x)' V_spline L(x)              ← 二次型
SE(x) = sqrt( L(x)' V_spline L(x) )
95% CI = exp( L(x)'β ± 1.96 · SE(x) )                ← 比值型结局
```

**协变量相消**这一步就是论文那句话的数学内容 [P]：

> "The inclusion of additional covariates in a model where the main predictor is evaluated with RCS
> **does not affect the derivation and presentation of effect measures such as ORs and HRs**, but it does
> affect the prediction of risks and event probabilities." (p.4)

加协变量只改变 β 与 V 的**数值**，不改变**算法**。这也是为什么调整与未调整的曲线用同一段代码。

> ⚠️ 相消的前提是**模型里没有 x × 协变量的交互项**。有交互时 L 里必须带上交互列，
> 曲线也变成"给定修饰因子取值的曲线"（分层曲线）。引擎不支持交互，见 `SKILL.md`
> "When this is the wrong tool" 一节指向的 `interactionRCS`。

### 4.2 为什么参考点处 CI 宽度恒为 0

直接代入 x = x_ref：

```
L(x_ref) = B(x_ref) − B(x_ref) = 0    （零向量）
  ⇒ log ratio(x_ref) = 0' β = 0        ⇒ ratio = exp(0) = 1.00   （恒等）
  ⇒ Var = 0' V 0 = 0                   ⇒ SE = 0  ⇒ CI 宽度 = 0    （恒等）
```

两条都是**代数恒等式，与数据无关**。论文的表述 [P]：

> "At the referent value, where the curve shows the association comparing this specific value with the
> value itself, the OR is 1, and **the CI has width zero by construction**." (p.3)

Table 2 Part 2a 把它写成操作要求 (p.5) [P]：

> "Define a reference value where the measure of association will be one and **the width of the
> confidence interval zero by construction**"

**因此图上那个"掐腰"是参数化的产物，不是数据在该点特别精确的证据。** 图注必须说这句话
（引擎的 `legend_en()` 自动写入 "at which the confidence interval has zero width by construction"）[C]。

> 🔎 **一个只有读代码才知道的细节** [C]：`rcs_curve()` 的网格是
> `seq(lo, hi, length.out = grid_n)`（默认 300 点），**并不会把 `ref` 插进网格**。
> 所以 `*_curve_data.csv` 里通常**找不到 se 恰好等于 0 的那一行**——最窄的那一行是离
> `ref` 最近的网格节点，偏差最大为 `(hi − lo)/598`，肉眼不可见但数值上不为零。
> 需要"恰好为 1.00 且 CI 宽度为 0"的数字时，用 `*_point_contrasts.csv`（`point_contrasts()`
> 在**精确的 x 值**上算对比），不要从曲线 CSV 里找。

### 4.3 语言无关伪代码（换软件也能自己实现）

```
输入:
  beta      : 全模型系数向量
  V         : 全模型协方差阵
  idx       : 样条系数在 beta 中的下标（k−1 个，第 1 个对应 x 本身）
  knots     : 结点位置向量 t_1 … t_k（必须与拟合时完全相同）
  x_ref     : 参考值
  grid      : 要画的 x 值序列（默认 P1..P99 上取 300 点）
  z         : 正态分位数，双侧 95% 取 1.959964

1. b <- beta[idx]                       # 只取样条子块
   Vs <- V[idx, idx]

2. B_ref <- rcs_basis(x_ref, knots)     # 1 × (k−1)

3. 对 grid 上的每个 x:
     B_x  <- rcs_basis(x, knots)        # 1 × (k−1)
     L    <- B_x − B_ref                # 对比向量
     est  <- L %*% b                    # 标量：log ratio
     var  <- L %*% Vs %*% t(L)          # 标量：二次型
     se   <- sqrt(max(var, 0))          # max(·,0) 防浮点负值
     lo   <- est − z*se
     hi   <- est + z*se

4. 比值型结局 (cox / logistic / poisson):
     estimate = exp(est); lower = exp(lo); upper = exp(hi)
   差值型结局 (linear):
     estimate = est;      lower = lo;      upper = hi      # 不取指数

5. 绘图时把 est/lo/hi 直接画在**线性轴**上，用 exp() 标注刻度。
   （不要用 log 变换的坐标轴——见 figure-grammar.md 与 §4.5）
```

**批量化写法**（引擎实际用的）：把整个网格的基矩阵一次算出来，行向量减法用 `sweep`，
二次型的对角线用 `rowSums((L %*% V) * L)` 取，而不是构造 300×300 的完整矩阵 [C]：

```r
# rcs_core.R :: rcs_curve()
Bg <- rcs_basis(grid, obj$knots)
Br <- rcs_basis(ref,  obj$knots)
L  <- sweep(Bg, 2, as.numeric(Br), FUN = "-")
est <- as.numeric(L %*% bb)
se  <- sqrt(pmax(0, rowSums((L %*% VV) * L)))     # = diag(L V L') 的高效写法
```

配套官方 R 代码做的是同一件事，只是交给 `Epi::ci.lin()` 收尾 [E]：

```r
contrast.matrix <- sweep(grid.rcs, 2, ref.rcs, FUN = "-")
log.or <- Epi::ci.lin(model, ctr.mat = contrast.matrix, subset = coefs.rcs, Exp = TRUE)
```

`aod::wald.test` 与 `Epi::ci.lin` 的数学都很浅，本引擎自己实现以省掉 6 个依赖 [C]：

- `aod::wald.test(V, b, Terms = T)` ≡ `t(b[T]) %*% solve(V[T,T]) %*% b[T]`，df = `length(T)`
- `Epi::ci.lin(m, ctr.mat = L, subset = T)` ≡ `est = L %*% b[T]`；`se = sqrt(diag(L %*% V[T,T] %*% t(L)))`

### 4.4 三条数值注意事项

1. **`pmax(0, ·)` 不是装饰**。二次型在参考点附近理论值为 0，浮点误差会给出 −1e−18，`sqrt()` 直接产生 NaN。
2. **画 log 尺度时在线性轴上画 log(est)，用 `exp()` 标刻度**，不要用 `scale_y_continuous(trans="log")`
   或 `scale_y_log10()` 再叠 `sec_axis()`——后者会让副轴继承 log 变换，对轴扩展产生的负计数取 log
   得到 NaN，报错信息还完全无关（`Error in if (max == min)... missing value where TRUE/FALSE needed`）[V]。
   官方配套代码也是在线性轴上画 log 值 [E]。细节在 `figure-grammar.md`。
3. **网格必须够密**。300 点是引擎默认；点太少时 `classify_shape()` 找到的极值点会落在网格分辨率上。

---

## 5. 换参考值 = 曲线垂直平移

### 5.1 证明

设两个候选参考值 r₁、r₂。

```
log ratio_{r1}(x) = [B(x) − B(r1)]'β
log ratio_{r2}(x) = [B(x) − B(r2)]'β
                  = [B(x) − B(r1)]'β + [B(r1) − B(r2)]'β
                  = log ratio_{r1}(x) + c        其中 c = [B(r1) − B(r2)]'β 是与 x 无关的常数
```

即：**在 log 尺度上整条点估计曲线平移常数 c；在比值尺度上整条曲线乘以常数 exp(c)。**

【笔者补充：这一步由论文 §5.3 的公式直接推出，论文本身没有明写，但对解读至关重要】

### 5.2 什么不变、什么变

| 量 | 换参考值后 | 理由 |
|---|---|---|
| 曲线**形状** | **不变** | d/dx 作用在 log ratio 上时常数 c 消失，导数与 x_ref 无关 |
| **拐点 / nadir / peak** 的横坐标 | **不变** | 同上，极值点由 f′(x)=0 决定 |
| 单调区间、凹凸性 | **不变** | 同上 |
| U 型 / J 型 / L 型的判定 | **不变** | 由形状决定 |
| 曲线的**垂直位置**（哪一段在 ratio=1 线上下） | **变** | 平移 c |
| **CI 的"腰"在哪** | **变** | Var(x) = L(x)'V L(x) 在 x = ref 处为 0，腰随 ref 走 |
| CI 的**整体宽窄** | **变** | 参考点放在数据稠密区，整条带更窄；放稀疏区，整条带被撑宽 |
| **"哪一段显著"** | **变** | ⚠️ 见 §5.3 |

Austin PC 2025（PMID 39431319）的独立佐证 [E]：

> 「the choice of reference level will not change the intervals in which the curve was increasing and the
> intervals in which the curve was decreasing」

决定曲线单调性/凹凸的导数式中「do not include xref」。

### 5.3 为什么**禁止**靠挑参考点制造显著

关键在于：**Var 不是平移不变的。** 每换一个 r，检验的零假设就换了一个：

```
r = r1 时检验的是   H0: f(x) = f(r1)
r = r2 时检验的是   H0: f(x) = f(r2)
```

这是**不同的科学问题**，不是同一个问题的不同呈现。所以"CI 是否跨过 1"这件事**会随参考值改变**，
而且改变的方向是可预期的：把参考点挪到风险最低的地方，整条曲线被抬高，更多区段的 CI 会脱离 1。

由此：

1. **参考值必须事前指定**，并在 Methods 写明依据；
2. **绝对禁止**把本数据估计出来的 nadir / 最低风险点当作主分析的参考值。这与
   Royston/Altman/Sauerbrei 对 "data-derived optimal cutpoint" 的批评同源
   （「the use of a data-derived 'optimal' cutpoint leads to serious bias」，PMID 16217841）[E]。
   具体三重后果：(a) 所有 HR 被系统性推高；(b) CI 未计入 nadir 自身的估计不确定性，因而过窄；
   (c) 参考点选择本身构成了一次未申报的模型选择。
3. **换参考值应当作敏感性分析**：换 1–2 个替代参考值重画，确认"哪一段 CI 不跨 1"的结论未变；
   不变才可以在正文断言某区间显著。

### 5.4 参考值选择优先级 [E]

| 优先级 | 选择 | 说明 |
|---|---|---|
| 1 | **指南 / 临床阈值** | BMI 22 或 24；SBP 120 mmHg；LDL-C 1.8 mmol/L；HbA1c 5.7%。可跨研究比较，且天然"事前指定" |
| 2 | **整数化的分布锚点** | 如"最接近中位数的整数"，Methods 声明是事前决定 |
| 3 | 中位数（引擎默认） | 不算错，但**不可比**：不同研究/亚组的中位数不同；且常无临床含义 |
| ❌ | 本数据估出的 nadir / 最低风险点 | 见 §5.3 |
| ❌ | 最小观测值 | 常落在极稀疏区甚至临床不可能区（Austin 2025 的例子：creatinine 最小值 0.000226，「not clinically plausible for living patients」） |

引擎接口：`--ref VALUE` 给数值，`--ref-basis TEXT` 给 Methods 里对它的描述（默认 `"the median"`）[C]。
两者要配套改，否则 Methods 会说"the median of x (18.5)"这种自相矛盾的话。

> ⚠️ `plot_rcs_curve()` 只在 `ref` 落在绘图范围 `[rng[1], rng[2]]` 内时才画参考值竖线 [C]。
> 参考值取在 P1 以下或 P99 以上时，图上那条线会**静默消失**，但计算照常。

---

## 6. 两个检验：Wald vs LRT

### 6.1 两个检验各自的 H0

Table 2 Part 1c 是最权威的表述 (p.5) [P]：

> "**Test for linearity (to be used with caution)**: joint Wald test for all the restricted cubic splines
> terms **except for the first one** (i.e. the covariate itself); likelihood ratio test (LRT) comparing
> linear and RCS model."
>
> "**Test for overall covariate–outcome association**: joint Wald test for all the restricted cubic splines
> terms, **including the first one** (i.e. the covariate itself)"

| 检验 | H0 | 检验哪些系数 | 统计量 | df |
|---|---|---|---|---|
| **P-overall** | 全部样条系数 = 0 | β₁ … β_{k−1}（**含** x 本身） | joint Wald | k−1 |
| **P-non-linearity** | 除第一项外全部 = 0 | β₂ … β_{k−1}（**不含** x 本身） | joint Wald | k−2 |
| **P-non-linearity（替代）** | 同上 | 线性模型 vs RCS 模型 | **LRT** | k−2 |

（df 一列为【笔者补充】，由 k−1 规则推出，论文未直接写出数字。）

### 6.2 Wald 与 LRT 的数学差异

| | **Wald** | **LRT** |
|---|---|---|
| 计算什么 | 在 MLE 处对 log-likelihood 做**二次近似**，量 `b' V⁻¹ b` | 直接比较两个模型的**最大化 log-likelihood**，量 `2(ℓ₁ − ℓ₀)` |
| 需要拟合几次 | **1 次**（只要 b 和 V） | **2 次**（全模型 + 嵌套的线性模型） |
| 参数化不变性 | ❌ **不是**。同一个假设换个参数化，Wald 统计量会变 | ✅ **是**。似然值与参数化无关 |
| 小样本 / 少事件表现 | 二次近似失真，可能**严重高估**（也可能反向：Hauck–Donner 效应下反而趋零） | 通常更接近名义水平 |
| 需要真实似然吗 | ❌ 不需要，任何 V 都能算（robust / sandwich / survey） | ✅ 需要。伪似然、加权似然下不成立 |
| 论文立场 | Table 2 把 overall 与 non-linearity 都写成 joint Wald，把 LRT 列为非线性的替代 [P] | 同上 |
| 应用文献惯例 | —— | 多数应用论文报的 "P for non-linearity" 是 LRT |

### 6.3 实测：同一个模型，Wald χ² = 60.10 vs LR χ² = 42.44

本机在 `cph(Surv(time,status) ~ rcs(bmi,4) + age + sex)` 上实跑（模拟数据 n=2000，**仅 47 events**）[V]：

```
                Wald Statistics
 Factor     Chi-Square d.f. P
 bmi        86.81      3    <.0001
  Nonlinear 60.10      2    <.0001        <-- Wald
 age         2.93      1    0.0869
 sex         0.01      1    0.9417
 TOTAL      87.03      5    <.0001

                Likelihood Ratio Statistics
 Factor     Chi-Square d.f. P
 bmi        76.63      3    <.0001
  Nonlinear 42.44      2    <.0001        <-- LR，同一模型，差了近 40%
```

**结论**：事件数少时 Wald 会明显高估。两者在这个例子里结论一致（都远小于 0.05），
但在临界区（P 在 0.02–0.10 之间）足以翻转结论。**能用 LRT 就用 LRT。**

旁证：用 `splines::ns()` 手工做 `anova(m0, m1)` 得到 **χ² = 42.44, df = 2**，与 rms 的 `test="LR"`
完全一致 [V]——说明两条实现路线在似然层面等价（§1.3）。

### 6.4 何时哪个不可用

| 场景 | LRT | Wald | 引擎行为 |
|---|---|---|---|
| 普通 glm / coxph，无权重 | ✅ 首选 | ✅ 可算 | 两个都算，报告 LRT |
| `--weights` 抽样权重（无 strata/psu） | ❌ **不可用** | ✅ | 回退 Wald |
| `--robust`（sandwich 方差） | ❌ **不可用** | ✅ | 回退 Wald |
| `--weights + --svy-strata/--svy-psu`（complex survey） | ❌ **不可用** | ✅ | 回退 Wald |
| 多重插补（Rubin 合并） | ⚠️ 需 D1/D2/D3 型合并检验，不能直接 `anova()` | ✅ 可用合并后的 b/V | 引擎不处理 |

理由：加权与 robust 方差下的"似然"是**伪似然（quasi-/pseudo-likelihood）**，
`2(ℓ₁ − ℓ₀)` 不再渐近服从 χ²。引擎在 survey 路径上直接把 family 换成
`quasibinomial()` / `quasipoisson()`，`logLik` 因此本就不可用 [C]。

引擎的判据只有一行 [C]：

```r
# rcs_core.R :: fit_rcs()
lrt_ok <- is.null(wt) && !robust && !use_survey
```

**注意 `--weights` 单独出现（不带 strata/psu）就已经关掉 LRT 了**，不必等到走 survey 路径。

### 6.5 引擎的实际行为（读结果时必须知道）

1. **P-overall 永远是 Wald**，即使 LRT 可用 [C]。这忠实于论文 Table 2 的规定。
   若审稿人要求 overall 也用 LR，得自己再拟合一个"不含暴露"的模型来比——引擎不提供。
2. **P-non-linearity 两个都算、都存进 JSON**：`p_nonlinear_wald`、`p_nonlinear_lrt`，
   另存一个 `p_nonlinear_reported` 表示实际采用了哪一个 [C]。
   取用规则：`p_nl <- if (is.finite(obj$p_nonlinear_lrt$p)) LRT else Wald` [C]。
3. **Methods 会自动说明用了哪一个** [C]：LRT 可用时写
   "a likelihood ratio test comparing the spline model with the corresponding model containing only the
   linear term"；否则写 "a joint Wald test of the non-linear spline terms (a likelihood ratio test is not
   available under the weighted/robust variance estimator)"。**不要手工改掉这句话。**
4. k=2 时（理论上不该出现）`p_nonlinear_wald` 与 `p_nonlinear_lrt` 都是 NA [C]。

### 6.6 P for non-linearity **不**检验什么

这是审稿人最常抓的点，也是 `SKILL.md` 硬规则的来源。

| 常见误读 | 实情 |
|---|---|
| "P<0.05 → 存在阈值 / 切点" | 完全不等价。非线性 ≠ 分段常数 ≠ 存在断点。要主张阈值，需证明关系在切点处**不连续**且切点之间**平坦**（Harrell） |
| "P<0.05 → 是 U 型 / J 型" | 非线性检验对形状**不可知（shape-agnostic）**。U 型要另证：nadir 落在数据范围内 + 两侧斜率符号相反且各自显著 |
| "P≥0.05 → 关系是线性的" | 这是"接受零假设"。少事件时该检验功效极低 |
| "P 值大小反映非线性强弱" | 大样本下极微弱的曲率也会 P<0.001 |
| "它是模型诊断" | 它是一个**受 k 选择支配**的假设检验；换 k 就换 df 就换 P |

论文的告诫 [P]：

> "A note of caution must be made for the interpretation of these statistical tests. Graphical
> presentations of the exposure–outcome association ... might suggest the presence of non-linear
> associations even when conventional thresholds of statistical significance are not met. On the other
> hand, small P-values might only reflect minimal departures from linearity if the sample size is large
> enough." (p.2)

> "Ultimately, the conclusion on whether the association is linear or not should be driven by **results of
> these different tests, qualitative assessment of the exposure–outcome relationship, and subject
> knowledge about the underlying mechanism** relating the two variables." (p.3)

**三判据缺一不可**：① 检验（Wald/LRT）+ ② 信息准则与曲线的视觉/定性评估 + ③ 机制合理性。

### 6.7 为什么不要"先检验线性、不显著就退回线性模型"

这是 pre-test 问题，有原始证据 [E]：

Grambsch PM, O'Brien PC. *The effects of transformations and preliminary tests for non-linearity in
regression.* Stat Med 1991;10(5):697-709. PMID 2068422, DOI 10.1002/sim.4780100504

> 「With either approach, the resulting test for association between the two variables can have an
> inflated type I error.」
> 「In the case of quadratic regression, the type I error will be increased by roughly 50 per cent.」

Harrell 据此主张：**不要先检验线性再决定模型**，直接用事前指定的样条把 df 花掉。
`SKILL.md` 的 "Do not silently swap in a linear model because a P value crossed a threshold" 就是这条。

---

## 7. 第三个检验：阈值 LRT 与 Davies

阈值分析不在论文覆盖范围内，但在 NHANES 风格与中文圈论文里近乎强制。它的数学地位与前两个检验**不同**。

### 7.1 估计量是什么

引擎拟合的是**连续分段线性（broken stick）**：`η = β_x · x + β_h · (x − c)₊ + covariates`，
其中 `(u)₊ = max(u, 0)` [C]。因此：

- 拐点前斜率 = `β_x`
- 拐点后斜率 = `β_x + β_h`
- **`β_h` 本身就是斜率变化量**，它的 CI 与 P 值就是阈值表里的 "effect difference / effect ratio" 那一行 [C]
- 函数在 c 处**连续**（不跳跃），只是导数不连续

引擎的 `threshold_analysis()` 在 `search = c(0.10, 0.90)` 的分位数区间上取 100 个候选切点，
逐个拟合取 log-likelihood 最大者 [C]。这正是文献里"recursive algorithm maximizing the log-likelihood"
的显式版本。

> ⚠️ **引擎用 P10–P90，06 号素材推荐的模板写的是 P5–P95。** 两者都可辩护（P10–P90 更保守，
> 保证切点两侧各有足够数据），但**Methods 里的百分位必须与实际跑的一致**。
> `methods_en()` 硬写的是 `.ordinal(10)` 与 `.ordinal(90)`，与代码同源，不会漂 [C]。

### 7.2 为什么这个 LRT 是 anti-conservative

零假设 `H0: β_h = 0` 之下，**切点 c 根本不存在**（是 nuisance parameter present only under the alternative）。
标准的 Wilks 定理不适用，因为：

1. c 在 H0 下不可识别，参数空间在边界上退化；
2. 我们还在 100 个候选 c 上**取了最大值**，这等价于做了 100 次检验取最优，却按 1 次检验的 df=1 报 P。

结果就是 P 值系统性偏小。引擎照样报它（因为领域期望它），但同时提供两个校正 [C]：

- **Davies 检验**：`davies_threshold_test()`，专门处理"nuisance parameter 只在备择下存在"的情形。
  首选 `segmented::davies.test()`；`coxph` 没有对应方法时，引擎自己扫候选切点、取 hinge 项的最大 |t|，
  再套 Davies 上界 `p_adj = min(1, p_point + V · exp(−M²/2) · sqrt(2/π))`，其中 V 是标准化过程的总变差 [C]。
  归属：Davies RB. *Hypothesis testing when a nuisance parameter is present only under the alternative.*
  Biometrika 1987;74(1):33-43。【未核实：Davies 1977（正态情形）与 1987（χ² 情形）两版上界的常数写法不同，
  引擎注释指向 1987；若要在稿件里写出公式请核对原文。】
- **拐点的 CI**：`--boot N` 走百分位 bootstrap（`threshold_analysis(boot=)`），
  否则回退到 `segmented_breakpoint()` 的 Muggeo 模型式 CI；`results.json` 的
  `threshold.cut_ci` 与 `thr$ci_source`（`"bootstrap"` / `"segmented"` / `"none"`）记录来源 [C]。
  Muggeo VMR. *Estimating regression models with unknown break-points.* Stat Med 2003;22(19):3055-71,
  DOI 10.1002/sim.1545 [E]。

### 7.3 剖面似然：看一眼再下结论

阈值分析跑起来时引擎会额外写出 `*_loglik_profile.csv`（`cut` × `loglik` 两列）[C]。
**这个文件比 P 值更有信息量**：

- 剖面在最大值附近**陡峭** → 切点被数据识别得比较好；
- 剖面**几乎平坦**（常见于曲线在拐点附近本就很平的情形）→ 切点位置基本是噪声，
  换个 bootstrap 样本就能挪很远。这时无论 LRT 的 P 多小，都应放弃阈值声明。

### 7.4 spline nadir 与 breakpoint 是两个不同的估计量

- **nadir** = 光滑曲线 f(x) 的最小值点，由 `f′(x)=0` 定义（引擎在 `classify_shape()` 里取 `which.min(y)`）[C]；
- **breakpoint** = 两条直线相交的点，由分段模型的剖面似然最大化定义。

两者**没有理由相等**，实际也经常差好几个单位。`results_en()` 会在两者相差超过暴露全距 5% 时
自动加一段解释，防止读者以为论文自相矛盾 [C]。**不要把两个数字混用**，也不要挑其中更好看的那个报。

---

## 8. knots：数量与位置

### 8.1 Harrell 默认百分位表（引擎硬编码）

`rcs_core.R` 里的 `HARRELL_PCT` [C]，与 `Hmisc::rcspline.eval` 的实现逻辑一致
（`outer = .10`（nk=3）/ `.05`（4≤nk≤6）/ `.025`（nk>6），再 `p <- seq(outer, 1-outer, length = nk)`）：

| k | 百分位 |
|---|---|
| 3 | 10, 50, 90 |
| 4 | **5, 35, 65, 95**（引擎默认） |
| 5 | 5, 27.5, 50, 72.5, 95 |
| 6 | 5, 23, 41, 59, 77, 95 |
| 7 | 2.5, 18.33, 34.17, 50, 65.83, 81.67, 97.5 |

**[V] 实测核对**（`survival::nafld1$bmi`, n=12580，直接调 `Hmisc::rcspline.eval(x, nk, knots.only=TRUE)`
反算经验分位数，与上表逐位吻合）：

```
nk=3  knots: 22.28 28.87 39.32                          pct: 10.0% 50.0% 90.0%
nk=4  knots: 20.83 26.57 31.53 43.32                    pct: 5.0% 35.0% 65.0% 95.0%
nk=5  knots: 20.83 25.49 28.87 33.08 43.32              pct: 5.0% 27.5% 50.0% 72.5% 95.0%
nk=6  knots: 20.83 24.80 27.49 30.37 34.25 43.32        pct: 5.0% 23.0% 41.0% 59.0% 77.0% 95.0%
nk=7  knots: 19.90 24.01 26.45 28.87 31.69 35.64 47.14  pct: 2.5% 18.3% 34.2% 50.0% 65.8% 81.7% 97.5%
```

小样本保护规则（`Hmisc` 文档逐字）：「For fewer than 100 non-missing values of x, the outer knots are the
5th smallest and largest x.」Stata `mkspline` 有等价规则 [E]。

> **为什么要硬编码而不是回读经验分位数** [C]：拟合后从数据反算百分位会得到 `5.001`、`34.98`
> 这样的数（因为并列值），Methods 里写"the 5.001th percentile"看起来像错误。
> 引擎因此在 `knots_auto == TRUE` 且 k∈3..7 时报告**名义百分位**，其余情形才回退到经验值
> （`round(sapply(knots, function(v) 100 * mean(x <= v)), 1)`）。

### 8.2 论文怎么说

Table 2 Part 1a (p.5) 与正文 (p.2–3) [P]：

> "Begin with **three or four knots**, and check whether results are robust to alternative options"
> "increasing the number of knots (e.g. **more than five**) will increase the wiggliness of the RCS and
> might increase the risk of overfitting"
> "Specific settings where additional knots (e.g. **6–8**) might be beneficial include studies with
> **time-series data**"
> "we recommend comparing results of models with **3–5 knots**, which provide a good balance between
> adequate fit and limited wiggliness."

位置：

> "The default location options of common software functions (e.g. 10th/50th/90th percentiles in the
> *rcs* R function or the *mkspline* Stata command) are generally adequate" (p.5, Table 2)

> ⚠️ **【笔者补充 · 重要更正性说明】** 这句话里的 "10th/50th/90th in the rcs R function" **只对 k=3 成立**。
> `rms::rcs()` / `Hmisc::rcspline.eval()` 的出厂默认是 **nk = 5**，Stata `mkspline … , cubic`
> 不指定 `nknots()` 时默认也是 **5 个结点**。**永远显式写出 k**，不要依赖隐式默认。

### 8.3 共识："数量比位置重要"

- Schuster 2022（PMID 38455295）[E]：
  「generally the fit of a spline model is **more dependent on the number of knots than on the knot
  locations**」；「In general, a small number of knots (i.e., 3 to 5) is sufficient to model a non-linear
  relationship」；「Increasing the number of knots generally improves the fit ... but may also lead to
  overfitting ... the fitted function does not only follow the main features of the data but also small and
  random fluctuations」。
- Harrell RMS Ch.2（<https://hbiostat.org/rmsc/genreg>）[E]：
  「**locations not important in most situations**」；「place knots where data exist — fixed quantiles of
  predictor's marginal distribution」；`Usually k=3,4,5. Often k=4`；n<30 用 k=3，n≥100 可用 k=5。
- Harrell 另一条**硬约束**：结点**不得依据结局 Y 选取**，只能用暴露的边际分布 [E]。
  这就是 Methods 里必须写 "were not selected on the basis of model fit to the outcome" 的原因，
  `methods_en()` 已内置这句话 [C]。

### 8.4 反方证据（做敏感性分析时要知道自己在防什么）

1. **Arnes JI et al. 2023**, Front Epidemiol 3:1283705. PMID 38455941, DOI 10.3389/fepid.2023.1283705
   （R 包 `knutar`，BIC 驱动的 backward greedy knot 搜索）[E]：
   - 「there are, for example, **rarely any biological or other reasons** dictating that the relationship
     between predictor and response variables must align with **equal-sized quantiles** between the
     boundary knots」
   - 「if certain subintervals have too few observations, it can result in **instability of estimates**
     where the estimates become very sensitive to the specific values in these regions」
   - **偏态暴露的双重失败**：「Placing inner knots by a regular sequence of quantiles may lead to too few
     knots and **underperformance in the sparser regions**」，同时「the standard knot selection process can
     lead to **overfitting in denser regions**」
   - 仿真里 4 个情景下 BIC 与预测误差都优于标准等分位数放置。
2. **Lambert PC**, *Sensitivity analysis to location of knots*（stpm2 文档，
   <https://pclambert.net/software/stpm2/knot_positions_sensitivity/>）[E]：
   - 固定 boundary knots、只动内部 knots 时「predicted hazard and survival functions to be **very robust**
     to these changes」——这是支持"位置不重要"的一边；
   - 但作者自己的默认位置（0, 25, 50, 75, 100 百分位）在 4 个仿真情景里 AIC **优于** Harrell 的
     (5, 27.5, 50, 72.5, 95)，优势比例 **53.1%–99.0%**。
   - 结论不是"Harrell 错了"，而是**"哪套百分位更好"本身依赖数据生成机制，没有普适最优解**。
3. **Perperoglou 2019**（STRATOS TG2，PMID 30841848）[E]：
   「Even in simple data, using routines from different packages would lead to different results」；
   「Most differences can be attributed to **the choice of hyper-parameters rather than the basis used**」。

### 8.5 例外：偏态暴露

这是"数量比位置重要"这条共识的**唯一实际例外**。等分位数放置在强右偏暴露上会把结点全挤到低值端，
造成 Arnes 说的"稀疏区欠拟合 + 稠密区过拟合"双失败。

**首选对策不是挪结点，而是先做变换** [P]：

> "The natural log of NT-proBNP was used to account for the highly skewed nature of the covariate." (p.2)

这不矛盾：**对数变换处理的是尺度/稀疏问题，RCS 处理的是形状问题，二者可以叠加**。
论文所有图都是"建模用 log(x)、x 轴刻度标签回写原始单位（5, 10, 20, 50, 150, 400, 1000, 3000, 8000 pg/mL）" [P]。

### 8.6 什么时候**必须**做 knot 敏感性分析

触发任一条即强制跑 [E]：

1. 暴露分布明显偏态：**|skewness| > 1** 或 **P99/P50 > 3**
2. 主结论依赖曲线形状（声称 J/U/L 型、声称阈值、声称"平台期"）
3. P for non-linearity 落在 **0.01–0.20** 的灰区
4. **事件数 < 200** 或 **EPP < 15**
5. 审稿意见质疑 knot 选择

> 🔎 前两个判据引擎已经替你算好了：`results.json → diagnostics.skewness`（`mean(z³)`）
> 与 `diagnostics.tail_ratio`（`quantile(x,.99) / median(x)`）就是**为这两条规则准备的** [C]。
> 判据 4 看 `diagnostics.events_per_parameter` 与 `diagnostics.epp_ok`。

**执行规格**（引擎默认已经做了）：主分析 k=4，敏感性 k=3 与 k=5，同尺度叠图 + AIC 表 [C]。
`knot_sensitivity()` 函数本身默认 `nks = 3:7`，但 `run_rcs.R` 传进去的默认是 `c(3,4,5)`；
`--sensitivity 3,4,5,6,7` 可放宽，`--no-sensitivity` 关闭 [C]。
输出：`*_knot_sensitivity.csv`（n_knots / knot_percentiles / knot_values / AIC / p_overall / p_nonlinear）
与 `*_knot_sensitivity.png`（同参考值的多曲线叠图）[C]。

判读：三条曲线在 P5–P95 区间内**形状定性一致** → 可写 "Results were robust to the number of knots"；
不一致 → 必须降调为 "the shape of the association was sensitive to model specification" [E]。

### 8.7 ❌ 禁止：用 AIC 在 k=3..7 里挑最小的然后只报那一个

这是 data-driven model selection，会让后续的 CI 与 P 值偏窄/偏小（model selection uncertainty 未计入）[E]。
AIC 表的用途是**展示稳健性**，不是**选模型**。论文的立场也是"信息准则 + 视觉比较"并用 [P]：

> "Rely on information criterion (e.g. AIC, BIC) indexes and visual comparison ... to compare models with
> different RCS transformations" (p.5, Table 2)

若非选不可，应报告 bootstrap model-selection stability（Sauerbrei 2023）[E]。

### 8.8 两个会让实际结点数与你写的 k 不一致的机制

1. **`fractied`（Hmisc 层）** [E]：`rcspline.eval(..., fractied = 0.05)`。当 x 最小值或最大值处的
   **并列比例 ≥ 5%**（典型：大量 0 值的暴露），算法会自动挪掉外侧结点并**少用一个结点**。
   分析零膨胀变量时务必回读实际结点核对。
2. **引擎的显式护栏** [C]：`rcs_knots()` 在去重后发现 `length(unique(k)) < nk` 时直接抛
   `RCS_KNOT_COLLAPSE`，让失败可见而不是静默降级；`fit_rcs()` 另有 `RCS_RANK_DEFICIENT`
   捕获"样条项被模型丢弃"的情形。两者都建议改用更少结点或 `--knot-values`。
   报告时以 `results.json → n_knots / knot_values / knot_percentiles` 为准，
   它们是从**拟合后的对象**回读的，不是从命令行参数抄的。

---

## 9. 样本量、事件数与自由度预算

### 9.1 df 记账

```
RCS(k) 为暴露消耗的自由度 = k − 1        （1 个线性 + k−2 个非线性）
k=3 → 2 df    k=4 → 3 df    k=5 → 4 df

模型总 df = (k−1) + 连续协变量数 + Σ(每个分类协变量的水平数 − 1) [+ glm 的截距]
```

⚠️ **数据探索本身也花 df**。在同一份数据上试了 k=3,4,5 再挑一个，实际消耗超过名义值 [E]。

### 9.2 EPV 15 规则的来源

- **本 skill 采用的 15 这个数来自 Harrell RMS** [E]：「You should not estimate more than **n/15**
  regression coefficients」，对二分类/生存结局则是 **events/15**。
- 更早、更广为人知的是 **10 EPV**：Peduzzi P, Concato J, Kemper E, Holford TR, Feinstein AR.
  *A simulation study of the number of events per variable in logistic regression analysis.*
  J Clin Epidemiol 1996;49(12):1373-9. PMID 8970487, DOI 10.1016/S0895-4356(96)00236-3。
  该文用 Monte Carlo 在 EPV = 2, 5, 10, 15, 20, 25 上做仿真（基于一项 673 例、252 例死亡、
  7 个预测因子的心脏试验数据），得出 EPV < 10 时估计偏倚与覆盖率失真的结论。
  **Harrell 的 15 是在此基础上更保守的经验法则，不是同一篇文献。**

### 9.3 争议：这条规则本身不该被当成硬标准

- Riley RD, Snell KIE, Ensor J, Burke DL, Harrell FE, Moons KGM, Collins GS.
  *Minimum sample size for developing a multivariable prediction model: PART II — binary and
  time-to-event outcomes.* Stat Med 2019;38(7):1276-1296. PMID 30357870, DOI 10.1002/sim.7992 [E]
  - 「This reinforces why **rules of thumb (eg, 10 EPP) should be avoided**.」
  - 案例中真实的 EPP 需求从 **4.8 到 23** 不等，取决于结局发生率、预测因子数与目标收缩量。
- van Smeden M, Moons KGM, de Groot JAH, Collins GS, Altman DG, Eijkemans MJC, Reitsma JB.
  *Sample size for binary logistic prediction models: beyond events per variable criteria.*
  Stat Methods Med Res 2019;28(8):2455-2474. PMID 29966490, DOI 10.1177/0962280218784726 [E]
  - 「**EPV does not have a strong relation with metrics of predictive performance**, and is not an
    appropriate criterion for (binary) prediction model development studies.」
- Sauerbrei W, Kipruto E, Balmford J. Diagn Progn Res 2023;7:7. PMID 37069621,
  DOI 10.1186/s41512-023-00145-1 [E]
  - 「one or more IPs [influential points] can drive the functions and models selected」
  - 「with a small sample size, MFP was not able to detect some non-linear functions and the selected
    model differed substantially from the true underlying model」
  - → **对 RCS 同样适用**：尾部的几个点常常决定了曲线末端是上翘还是下弯。
    建议做一次"剔除暴露最极端 1% 观测"的敏感性分析。

**怎么用这条规则**：把 EPV 15 当作**报警线而不是及格线**——低于它一定要处理（减结点或减协变量），
高于它也不等于样本量够。**检出非线性所需的样本量远大于检出关联所需的样本量**，
所以少事件时 "P for non-linearity = 0.4" 完全不能当作"关系是线性的"的证据 [E]。

### 9.4 建议映射表与引擎行为

推荐映射（06 号素材的硬规则）[E]：

```
events < 100          → 不做 RCS，用线性（必要时 log 变换）；Limitations 说明
100 ≤ events < 200    → k = 3
200 ≤ events < 1000   → k = 4（默认）
events ≥ 1000         → k = 4 主分析，k = 5 敏感性分析
另：总模型 df 必须 ≤ events / 15，否则减 knot 或减协变量。
```

引擎的实现 [C]：

| 项 | 行为 |
|---|---|
| 计算 | `rcs_diagnostics()`：`n_parameters = length(obj$b)`；`events_per_parameter = denom / n_par`，其中 `denom` 对 cox/logistic 取 `n_events`，其余取 `n` |
| 判据 | `epp_ok = is.finite(epp) && epp >= 15` |
| 提示 | `run_rcs.R` 在 `!epp_ok` 时打印 `WARNING: X.X events per parameter (<15). Consider fewer knots; note it in Limitations.` |
| 落地 | `methods_en()` 自动写出 "the full model estimated N parameters from M events (X.X per parameter)" |
| **不做的事** | **引擎不会自动降 k**。它只警告，决定权在你 |

⚠️ 两个口径细节：`n_events` 是 `sum(outcome == 1)`，所以**结局必须编码成 0/1**；
`n_parameters` 对 glm **包含截距**、对 coxph 不含（Cox 无截距），跨模型比较 EPP 时注意这半个参数的差异 [C]。

⚠️ 分母是**完整个案后**的 n / events：`fit_rcs()` 先做 `complete.cases()` 再算一切，
被删掉的行数记在 `obj$n_dropped` / `results.json → n_dropped` [C]。行数 < 50 直接抛 `RCS_TOO_FEW_ROWS`。

---

## 10. 相对效应 vs 绝对效应

### 10.1 为什么必须成对

> "In applied settings, it is recommended to **complement** the measures of association estimated from the
> regression model (e.g. ORs, HRs) with measures of occurrence of the outcome that can improve the
> clinical and public health interpretation of regression results, such as absolute risks or event
> probabilities." (p.3) [P]

分工：**比值曲线回答"相对于参照者"，绝对风险曲线回答"对一个人会发生什么"。**
论文的 Fig. 3 就是并列的 A（OR 曲线）+ B（预测概率曲线），共享同一 x 轴与直方图 [P]。

**关键结构差异** [P]：

> "Of note, **when presenting model predictions, such as event probabilities, it is not necessary to
> specify a reference value**." (p.3)

⇒ 绝对效应图**没有参考点，因此没有"掐腰"**，CI 带在全程都有宽度。

### 10.2 logistic / poisson / linear 的算法

**在 link 尺度上加减，再反变换**——不要在概率尺度上加减，否则 CI 会越界 [0,1]。

```
lp(x)      = 线性预测子
se(x)      = SE(lp)                      （delta 法给出的 link 尺度 SE）
prob(x)    = linkinv( lp(x) )
prob_lo(x) = linkinv( lp(x) − 1.96·se(x) )
prob_hi(x) = linkinv( lp(x) + 1.96·se(x) )
```

论文配套 Stata 代码原样 [P/E]：

```stata
predict ylogit, xb
predict yse, stdp
gen yprob   = invlogit(ylogit)
gen yproblb = invlogit(ylogit - invnorm(.975)*yse)
gen yprobub = invlogit(ylogit + invnorm(.975)*yse)
```

引擎实现 [C]：`rcs_absolute()` 走 `predict(obj$fit, newdata = nd, type = "link", se.fit = TRUE)`
再套 `obj$fit$family$linkinv`，并额外做一次**上下界翻转防御**：

```r
flip <- res$lower > res$upper
if (any(flip)) { tmp <- res$lower[flip]; res$lower[flip] <- res$upper[flip]; res$upper[flip] <- tmp }
```

这不是多余的：**单调递减的变换会让上下界翻转**，本机实测过 rms 的
`Predict(cph_fit, bmi, time=5*365.25, fun = function(x) 1-x)` 输出
`yhat 0.04905 / lower 0.06608 / upper 0.03171`（lower > upper！），rms 不会重排序 [V]。

### 10.3 Cox 的算法

```
event probability at time t, exposure x  =  1 − S₀(t) ^ exp( lp(x) )
```

可以在**多个时点**上各画一条曲线（论文配套 R 代码 `data_probability(model, covariate, time = c(.5,1.5,2.5,3.5))`）[P/E]。

引擎实现 [C]：`survival::survfit(obj$fit, newdata = nd, se.fit = TRUE, conf.type = "log-log", conf.int = conf)`
再 `summary(times = times, extend = TRUE)` 取 `1 - surv`。`--risk-times 5,10` 传时点，
不传时对 Cox 直接抛 `RCS_MISSING_TIMES` 并跳过这张图。

> ⚠️ **官方配套代码在这里有一个必须修正的缺陷**（引擎已修）[E/C]：
> 它写 `data.frame(1-surv, 1-lower, 1-upper)` 却命名为 `(Estimate, 2.5%, 97.5%)`。
> 因为 `1−x` 单调递减，**风险的下界应来自生存的上界**：`risk_lower = 1 − surv_upper`。
> 画 ribbon 看不出来，**出表会错**。引擎的 `rcs_absolute()` 明确写了
> `lower = 1 - sm$upper`、`upper = 1 - sm$lower`，源码注释也标了 "do not copy it"。

### 10.4 conditional vs marginal：区别与各自的适用场景

论文把这条列为"最容易被误用的一点" [P]：

> "The inclusion of additional covariates ... does not affect the derivation and presentation of effect
> measures such as ORs and HRs, **but it does affect the prediction of risks and event probabilities**.
> We refer the reader to the existing literature on the different approaches to handling third covariates
> when deriving model predictions, including **marginal and conditional** estimation [17–20]." (p.4)

| | **Conditional（条件式）** | **Marginal（边际式）** |
|---|---|---|
| 做法 | 把协变量固定在某个代表性取值（均值/众数/某类特定人群） | 对协变量分布做标准化（g-computation）或 IPW 加权 |
| 回答的问题 | "**这一类**人（age=60、女性…）在暴露 = x 时的风险" | "**如果全人群**的暴露都设为 x，平均风险是多少" |
| 适用 | 临床个体化解读；论文里画 3 条线（如 age 的 P10/P50/P90） | 公共卫生/政策解读；因果推断口径；期刊近年偏好 |
| 与回归系数的关系 | 直接由模型给出 | 需要额外一步平均 |
| 坑 | **非线性 link 下"在均值处预测" ≠ "预测的均值"**（Jensen 不等式）；OR 还有不可折叠性（non-collapsibility），条件 OR ≠ 边际 OR **即使没有混杂** | Cox 的 delta 法 SE 偏小，需 bootstrap |

核心文献 [E]：
- **Muller CJ, MacLehose RF.** *Estimating predicted probabilities from logistic regression: different
  methods correspond to different target populations.* Int J Epidemiol 2014;43:962–70.
  —— 篇名就是结论：**不同的预测概率算法对应不同的目标人群**，必须声明用了哪一种。
- **Cole SR, Hernán MA.** *Adjusted survival curves with inverse probability weights.*
  Comput Methods Programs Biomed 2004;75:45–9. —— IPW 调整生存曲线的标准做法。
- Nieto FJ, Coresh J. Am J Epidemiol 1996;143:1059–68（调整生存曲线综述）。
- Bellavia A, et al. Am J Epidemiol 2024;193:1155–60（Cox + 复杂非线性交互下的 HR 与绝对风险）。

**引擎给的是哪一种** [C]：

```r
# rcs_core.R :: rcs_absolute()
# Hold covariates at a typical person: mean for numeric, modal level otherwise.
```

⇒ **conditional**，且固定在"数值型取均值、因子型取众数"这个**平均协变量剖面**上。
注意这是一个**可能并不存在的人**（平均年龄 + 最常见性别），不是人群平均风险。
函数签名里有 `at =` 可以逐个覆盖，但 `run_rcs.R` **没有把它暴露成命令行参数**。

**要 marginal 曲线怎么办**（引擎不做，需自己补）[E/V]：

1. 手工 g-computation（最透明）：对每个 x，把**全样本**的暴露改成 x，预测后取平均。
   用设计阵均值做对比可顺带得到解析 SE：
   ```r
   Xbar <- t(sapply(c(ref, vals), function(v)
     colMeans(model.matrix(delete.response(terms(gfit)),
                           data = transform(dat, bmi = v))[, -1, drop = FALSE])))
   D   <- sweep(Xbar[-1, , drop = FALSE], 2, Xbar[1, ], "-")
   est <- as.vector(D %*% coef(gfit)); se <- sqrt(rowSums((D %*% vcov(gfit)) * D))
   ```
   [V] 无交互项时，标准化结果与条件版 `contrast()` 几乎相同（HR 15.202 vs 15.208）；
   **一旦有交互项，或改用非线性尺度（风险差、生存概率），两者就会分离，这时必须用标准化。**
2. `marginaleffects::avg_comparisons()` / `avg_predictions()`。
   ⚠️ [V] 它对 `coxph` 会主动警告默认 delta 法 SE 偏小
   （"only take into account uncertainty in the regression coefficients"），
   **Cox 做标准化请用 bootstrap**：`inferences(., method = "boot")`。
3. IPW 路线（论文配套代码的做法）：`WeightIt::weightit(x ~ covars, method = "cbps")` 生成权重，
   logistic 走 `glmtoolbox::glmgee(..., weights=, id=)`，Cox 走 `coxph(..., weights=, robust=TRUE)`，
   平衡性用 `cobalt::bal.tab(stats = c("c","k"), thresholds = c(cor = .1), poly = 2)` 检查 [E]。
4. 专用包 【本机未装，仅据文档】：`stdReg2::standardize_coxph()`（直接出标准化生存曲线/RMST，
   `contrasts = "difference"/"ratio"`）、`riskRegression::ate()`（双稳健 AIPW）。

**报告口径**：用了标准化就要写 "standardized / marginal risk"，纵轴是绝对风险或风险差，不再是 HR。

---

## 11. RCS 与邻近方法的取舍

### 11.1 决策表

| 场景 | 首选 | 理由 |
|---|---|---|
| 单一暴露的剂量反应曲线（最常见的流行病学论文） | **RCS，k=4** | 图形化、可解释、软件成熟、审稿人熟悉、**df 固定可报告** |
| 多个连续协变量同时需要确定函数形式的解释性模型 | **MFP** | 有正式的 function selection procedure（closed test），比逐个手工调样条系统 |
| 需要极高灵活度、有 local structure、样本量大 | **P-spline / penalized spline**（`mgcv::gam`） | 惩罚项自动控制平滑度，无需手选 knot |
| 与既往分类分析对齐 / 面向临床读者 | 分类作 **secondary** | 只用既定切点，不用本数据搜出的最优切点 |
| 事件数很少（EPP < 10） | **线性**（或 log 变换后线性） | 见 §9 |
| Cox 下要一条纯非参 HR 曲线 | `smoothHR` | 见 11.5 |
| 关注暴露 × 修饰因子的**非线性交互** | `interactionRCS` | RCS 主线不支持交互 |
| 跨研究合并剂量反应 | `dosresmeta` | 另一套工作流 |

三者可以并列报告：**主结果 RCS，附录给 MFP 选出的函数与 P-spline 曲线**，说明"结论不随方法族改变"。

### 11.2 分类化（categorization）：为什么不做主分析

- Greenland S. Epidemiology 1995;6(4):356-365. PMID 7548341 [E]：
  「Standard categorical analysis is based on an **unrealistic model** for dose-response and trends and
  does not make efficient use of within-category information.」
- Harrell（<https://www.fharrell.com/post/errmed/>）给出的**切点有效性验证条件**——
  这是反驳"我们用的是临床切点"最有力的一句 [E]：
  「To validate them, the relationship between T and outcome risk would have to be shown to be
  **discontinuous at the cutpoints, and flat between them**.」
  以及：「Cutpoints are arbitrary and manipulatable; cutpoints can be found that can result in **both
  positive and negative associations**.」唯一让步：「Legal mandates comprise most of the situations where
  I can imagine a threshold being appropriate.」
- **定位**：分类分析（quartiles + P for trend）可作 secondary / 与既往文献对齐，放在 Table；
  主分析必须是连续 RCS；切点用**指南或既往文献的既定切点**。

### 11.3 Fractional polynomials（MFP，Royston & Sauerbrei 路线）

Binder H, Sauerbrei W, Royston P. Stat Med 2013;32(13):2262-2277. PMID 23034770,
DOI 10.1002/sim.5639 [E]：

- 「From limited information, a suitable explanatory model cannot be obtained.」
- 「With a medium amount of information, **MFP performs better than splines** on several criteria.」
- 「**MFP better recovers simpler functions, whereas splines better recover more complex functions.**」
- 「For a large amount of information and no local structure, MFP and the spline procedures often select
  similar explanatory models.」
- 「**Prediction performance from all types of models is similar.**」

Govindarajulu 2009（PMID 20231865）：右偏暴露 + Cox 下，「fractional polynomials and RCS were **least
biased**, on average」，而 P-splines 拟合最好 [E]。

**回应"你为什么不用 FP"的官方口径**——STRATOS TG2（含 Harrell 与 Royston 本人）[E]：

> Sauerbrei W, et al. Diagn Progn Res 2020;4:3. PMID 32266321, DOI 10.1186/s41512-020-00074-3
> 「Our overview revealed that **there is not yet enough evidence on which to base recommendations** for
> the selection of variables and functional forms in multivariable analysis.」

⇒ 学界尚无定论。**关键是事前指定 + 透明报告 + 敏感性分析，而不是"选对了那个方法"。**

### 11.4 P-splines / GAM（penalized smoothing）

- 原始文献：Eilers PH, Marx BD. *Flexible smoothing with B-splines and penalties.* Stat Sci 1996;11:89–121。
- 论文只在最后列名，未展开 [P]：
  > "Nevertheless, alternative spline transformations, such as **B-splines, M-splines, or P-splines**,
  > exist and could be considered on a case-by-case basis [10, 21, 25]." (p.5–6)
- **什么时候更合适**：样本量大、真实关系有 local structure、不想手选 knot、以预测为主要目的。
- **什么时候不合适**（也是 `SKILL.md` 把它列为"wrong tool"的理由）：
  报告规范不同（有效 df 是**估计出来的小数**，不是事前固定的整数），
  "P for non-linearity" 的含义随之改变，与传统流行病学论文的表格范式对不上。
- 实务提示：中文圈的"平滑曲线拟合"实际上**就是 GAM**（EmpowerStats 官方描述：
  "平滑曲线拟合（样条平滑）基于 R 语言的广义相加模型（GAM）实现"）[E]。
  所以当用户说"平滑曲线拟合 + 阈值效应分析"时，他期待的是 GAM 曲线 + 分段回归表，
  而不是严格意义上的 RCS——两者产出长得几乎一样，`SKILL.md` 的流程可以直接满足，
  但 Methods 里的措辞要如实写自己跑的是哪一个。

### 11.5 smoothHR

Meira-Machado L, Cadarso-Suárez C, Gude F, et al. *smoothHR: an R package for pointwise nonparametric
estimation of hazard ratio curves of continuous predictors.* Comput Math Methods Med 2013;2013:745742
（论文参考文献 [24]）[P/E]。

- **定位**：Cox 下 HR 曲线的**逐点非参数**估计，专门做"HR 随连续预测因子变化"这一件事。
- **何时更合适**：只要一条 HR 曲线、不想被 knot 数支配、愿意接受非参平滑的报告口径。
- **何时不合适**：需要把同一个模型的系数拿去做别的事（点对比表、绝对风险、交互），
  或需要一个固定可报告的 df。

### 11.6 Linear spline（LSP）作为对照

Schuster 2022 的取舍主张值得记住 [E]：**RCS 更适合预测**（给定暴露值预测结局），
**LSP 更适合人群层面的效应解释**（因为分段斜率可直接解读）；
RCS「results in regression coefficients that are harder to interpret」——
**所以 RCS 必须配图**。这句话可以直接拿来解释为什么本 skill 把"出图"当成分析的一部分而不是附加项。

---

## 12. 经典文献清单

每条 1–3 句核心主张 + DOI/PMID。**Methods 里至少要引 2 篇方法学文献**（P8 陷阱）。

### 12.1 必引（RCS 的方法学出处）

1. **Durrleman S, Simon R.** *Flexible regression models with cubic splines.*
   Stat Med 1989;8(5):551-561. PMID 2657958, DOI 10.1002/sim.4780080504
   - RCS 进入医学统计的**原始出处**，"we used restricted cubic splines" 的标准引文。
   - 「We describe the use of cubic splines in regression models to represent the relationship between the
     response variable and a vector of covariates. This simple method can help prevent the problems that
     result from inappropriate linearity assumptions.」
   - 用 Stanford Heart Transplant 数据把 RCS 与非参数方法对比，示范 age–survival 关系。

2. **Greenland S.** *Dose-response and trend analysis in epidemiology: alternatives to categorical analysis.*
   Epidemiology 1995;6(4):356-365. PMID 7548341, DOI 10.1097/00001648-199507000-00005
   - 流行病学界"别再做分类剂量反应"的**纲领性**文章；把 fractional polynomial 与 spline 并列推荐。
   - 「Standard categorical analysis is based on an unrealistic model for dose-response and trends and does
     not make efficient use of within-category information.」
   - 姊妹篇：*Avoiding power loss associated with categorization and ordinal scores in dose-response and
     trend analysis.* Epidemiology 1995;6(4):450-454. PMID 7548361,
     DOI 10.1097/00001648-199507000-00025（专门量化分类化的功效损失）。

3. **Harrell FE.** *Regression Modeling Strategies.* 2nd ed. Springer 2015
   （在线版 <https://hbiostat.org/rmsc/>）
   - knot 数与百分位位置的**标准表**（§8.1）；`Usually k=3,4,5. Often k=4`；EPV 15 规则。
   - 「locations not important in most situations」；「Place knots where data exist—fixed quantiles of
     predictor's marginal distribution.」
   - 反对 pre-test linearity；反对分类化；主张"事前把 df 花掉"。

4. **Desquilbet L, Mariotti F.** *Dose-response analyses using restricted cubic spline functions in public
   health research.* Stat Med 2010;29(9):1037-1057. PMID 20087875, DOI 10.1002/sim.3841
   - 应用侧**最常被引的 how-to**；提供 SAS 宏 `%RCS_Reg`（linear / logistic / Cox / GEE 通吃）。
   - 明确 RCS 的三个用途：「(i) to characterize a dose-response association between a continuous exposure
     and an outcome, (ii) to visually and/or statistically check the assumption of linearity of the
     association, and (iii) to minimize residual confounding when adjusting for a continuous exposure」。
   - 同时提供 test for overall association 与 test for non-linear association 两个检验。
   - 【未核实：全文有付费墙，上述逐字引用取自摘要；其"5th/95th 边界 knot"等细节由二手来源佐证，
     未取得原文逐字引用与页码。】

5. **Discacciati A, Palazzolo MG, Park JG, Melloni GEM, Murphy SA, Bellavia A.**
   *Estimating and presenting non-linear associations with restricted cubic splines.*
   Int J Epidemiol 2025;54(4):dyaf088. PMID 40527479, DOI 10.1093/ije/dyaf088
   - **本 skill 的主方法学依据，也是目前最该引的一篇**（IJE 2025，附 R / Stata / SAS 三套代码）。
   - 把 RCS 定位为"分类化的柔性延伸"，把工作拆成 model fitting 与 graphical presentation 两步，
     并强调**第二步才是难点**。
   - 四条可直接照抄的操作规范：起手 3–4 个 knot 并检验稳健性；软件默认 knot 位置一般够用；
     参考点处 CI 宽度为 0 是构造产物；非线性检验的 P 值不能单独下结论。
   - 【未核实：06 号素材里的部分逐字引用抓自出版商网页，页码未逐字核对纸质 PDF；
     01 号素材的引用则来自全文 PDF 提取，页码可信度较高。】

6. **Austin PC.** *Graphical methods to illustrate the nature of the relation between a continuous variable
   and the outcome when using restricted cubic splines with a Cox proportional hazards model.*
   Stat Methods Med Res 2025;34(2):277-285. PMID 39431319, DOI 10.1177/09622802241287707
   - 讲清楚"**Cox + RCS 之后不再有单一 HR**"：HR 取决于被比较的两个个体的取值。
   - 给出四种作图法（relative HR、累积发生率、hazard、累积 hazard），并证明四者定性结论一致。
   - 「the choice of reference level will not change the intervals in which the curve was increasing and the
     intervals in which the curve was decreasing」——§5 的独立佐证。

### 12.2 当代教程 / 综述

7. **Schuster NA, Rijnhart JJM, Twisk JWR, Heymans MW.** *Modeling non-linear relationships in
   epidemiological data: the application and interpretation of spline models.*
   Front Epidemiol 2022;2:975380. PMID 38455295, DOI 10.3389/fepid.2022.975380
   - 非数学化讲解 linear spline 与 RCS 的差别；「the fit of a spline model is more dependent on the number
     of knots than on the knot locations」；「a small number of knots (i.e., 3 to 5) is sufficient」。
   - RCS 适合预测、LSP 适合效应解释；RCS「results in regression coefficients that are harder to interpret」。

8. **Gauthier J, Wu QV, Gooley TA.** *Cubic splines to model relationships between continuous variables and
   outcomes: a guide for clinicians.* **Bone Marrow Transplantation** 2020;55(4):675-680.
   PMID 31576022, DOI 10.1038/s41409-019-0679-x
   - ⚠️ **刊名勘误**：不是 *J Thromb Haemost*，是 **Bone Marrow Transplantation**（Nature Portfolio，
     该刊 "Statistics Series"）。引错会被审稿人抓。
   - 面向临床医生的非数学入门；示范如何用 cubic splines「get the maximum information from data points」。

9. **Perperoglou A, Sauerbrei W, Abrahamowicz M, Schmid M.** *A review of spline function procedures in R.*
   BMC Med Res Methodol 2019;19:46. PMID 30841848, DOI 10.1186/s12874-019-0666-3（STRATOS TG2）
   - 系统盘点 R 里各 spline 包；结论是**超参数（knot 数/位置/惩罚）比基函数类型更决定结果**。
   - 「Even in simple data, using routines from different packages would lead to different results.」

10. **Sauerbrei W, Perperoglou A, Schmid M, Abrahamowicz M, Becher H, Binder H, Dunkler D, Harrell FE,
    Royston P, Heinze G.** *State of the art in selection of variables and functional forms in multivariable
    analysis — outstanding issues.* Diagn Progn Res 2020;4:3. PMID 32266321,
    DOI 10.1186/s41512-020-00074-3
    - STRATOS TG2 官方承认"证据不足以给出方法选择的推荐"，列出 7 个待研究议题。
    - **用途：回应"你为什么不用方法 X"的审稿意见。**

### 12.3 分类化与 cutpoint 批评

11. **Royston P, Altman DG, Sauerbrei W.** *Dichotomizing continuous predictors in multiple regression:
    a bad idea.* Stat Med 2006;25(1):127-141. PMID 16217841, DOI 10.1002/sim.2331
    - 「the use of a **data-derived 'optimal' cutpoint leads to serious bias**」——反对"数据里搜切点"的
      标准引文，同样适用于把 nadir 当参考值、把递归拐点当临床切点。
12. **Altman DG, Royston P.** *The cost of dichotomising continuous variables.*
    BMJ 2006;332(7549):1080. PMID 16675816, DOI 10.1136/bmj.332.7549.1080
    - 一页 Statistics Note，给临床合作者/审稿人看最有效。
13. **Bennette C, Vickers A.** *Against quantiles: categorization of continuous variables in epidemiologic
    research, and its discontents.* BMC Med Res Methodol 2012;12:21.（论文参考文献 [5]）

### 12.4 检验与推断的陷阱

14. **Grambsch PM, O'Brien PC.** *The effects of transformations and preliminary tests for non-linearity in
    regression.* Stat Med 1991;10(5):697-709. PMID 2068422, DOI 10.1002/sim.4780100504
    - 先做线性预检验再定模型，会把关联检验的 type I error 抬高约 **50%**。"不要 pre-test" 的原始证据。
15. **Davies RB.** *Hypothesis testing when a nuisance parameter is present only under the alternative.*
    Biometrika 1987;74(1):33-43.
    - 阈值/断点检验的理论基础：切点在 H0 下不可识别时，标准 χ² 参考分布失效；给出上界式近似 P 值。
16. **Muggeo VMR.** *Estimating regression models with unknown break-points.*
    Stat Med 2003;22(19):3055-71. DOI 10.1002/sim.1545
    - `segmented` 包的方法学原文；断点的迭代估计与其标准误/CI。

### 12.5 样本量与方法比较

17. **Peduzzi P, Concato J, Kemper E, Holford TR, Feinstein AR.** *A simulation study of the number of
    events per variable in logistic regression analysis.* J Clin Epidemiol 1996;49(12):1373-9.
    PMID 8970487, DOI 10.1016/S0895-4356(96)00236-3 —— **10 EPV 规则的出处**。
18. **Riley RD, Snell KIE, Ensor J, Burke DL, Harrell FE, Moons KGM, Collins GS.** Stat Med
    2019;38(7):1276-1296. PMID 30357870, DOI 10.1002/sim.7992 ——「rules of thumb (eg, 10 EPP) should be
    avoided」。
19. **van Smeden M, et al.** Stat Methods Med Res 2019;28(8):2455-2474. PMID 29966490,
    DOI 10.1177/0962280218784726 ——「EPV ... is not an appropriate criterion」。
20. **Binder H, Sauerbrei W, Royston P.** Stat Med 2013;32(13):2262-2277. PMID 23034770,
    DOI 10.1002/sim.5639 —— MFP vs splines 的仿真对比。
21. **Govindarajulu US, et al.** *The comparison of alternative smoothing methods for fitting non-linear
    exposure-response relationships with Cox models in a simulation study.* Int J Biostat 2009.
    PMID 20231865, DOI 10.2202/1557-4679.1104
22. **Sauerbrei W, Kipruto E, Balmford J.** Diagn Progn Res 2023;7:7. PMID 37069621,
    DOI 10.1186/s41512-023-00145-1 —— 影响点与小样本会左右选出来的函数形式。
23. **Arnes JI, Hapfelmeier A, Horsch A, Braaten T.** *Greedy knot selection algorithm for restricted cubic
    spline regression.* Front Epidemiol 2023;3:1283705. PMID 38455941, DOI 10.3389/fepid.2023.1283705
    —— R 包 `knutar`；等分位数放置在偏态暴露上的双重失败。

### 12.6 呈现规范与绝对效应

24. **Rothman KJ, Wise LA, Hatch EE.** *Should graphs of risk or rate ratios be plotted on a log scale?*
    Am J Epidemiol 2011;174:376–7. —— 论文对数 y 轴建议的依据（参考文献 [16]）。
25. **Muller CJ, MacLehose RF.** Int J Epidemiol 2014;43:962–70. —— 不同预测概率算法对应不同目标人群。
26. **Cole SR, Hernán MA.** Comput Methods Programs Biomed 2004;75:45–9. —— IPW 调整生存曲线。
27. **Bellavia A, Melloni GEM, Park JG, et al.** *Estimating and presenting hazard ratios and absolute risks
    from a Cox model with complex nonlinear interactions.* Am J Epidemiol 2024;193:1155–60.
    —— 同一课题组前作，RCS + 交互 + 绝对风险的直接延伸。
28. **Orsini N, Greenland S.** *A procedure to tabulate and plot results after flexible modeling of a
    quantitative covariate.* Stata J 2011;11:1–29. —— Stata `xblc` / `xbrcspline`。
29. **Meira-Machado L, Cadarso-Suárez C, Gude F, et al.** *smoothHR.*
    Comput Math Methods Med 2013;2013:745742.
30. **Eilers PH, Marx BD.** *Flexible smoothing with B-splines and penalties.* Stat Sci 1996;11:89–121.

### 12.7 非线性可能来自偏倚（写 Discussion 用）

31. **Hamilton FW, Hughes DA, Spiller W, Tilling K, Davey Smith G.** *Non-linear Mendelian randomization:
    detection of biases using negative controls with a focus on BMI, Vitamin D and LDL cholesterol.*
    Eur J Epidemiol 2024;39(5):451-465. PMID 38789826, DOI 10.1007/s10654-024-01113-9
    - 「Recent work has identified that this method can lead to estimates that are **seriously biased**」；
      建议做负对照结局、剔除极端分层的敏感性分析、生物学合理性检查与三角验证。
32. **Burgess S.** *Towards more reliable non-linear mendelian randomization investigations.*
    Eur J Epidemiol 2024;39(5):447-449. PMID 38789825, DOI 10.1007/s10654-024-01121-9
33. **Kassaw NA, Zhou A, Mulugeta A, Lee SH, Burgess S, Hyppönen E.** Int J Epidemiol 2024;53(2):dyae046.
    PMID 38508868, DOI 10.1093/ije/dyae046
    - **酒精 J 型的标准反例**：「In conventional analysis, the association between alcohol consumption and
      mortality outcomes was 'J-shaped'. In contrast, MR analyses supported a positive linear association
      with premature mortality, with no evidence for curvature (Pnonlinearity ≥ 0.21 for all outcomes).」
    - ⇒ 任何 U/J 型结论，Discussion 必须逐条讨论 reverse causation（"sick quitter"）、residual
      confounding、暴露测量误差、选择偏倚。

---

## 附录 A · 引擎函数与数学对象的对照表

| 数学对象 / 决策 | 函数 | 文件 | 关键默认值 |
|---|---|---|---|
| Harrell 百分位表 | `HARRELL_PCT` | `rcs_core.R` | k = 3..7 硬编码 |
| 结点定位 | `rcs_knots(x, nk, knots)` | `rcs_core.R` | `nk = 4`；`--knot-values` 可覆盖 |
| 基矩阵 B(x) | `rcs_basis(x, knots)` | `rcs_core.R` | `inclx = TRUE`，列名 `rcs_1..rcs_{k-1}` |
| 联合 Wald 检验 | `wald_block(b, V, idx)` | `rcs_core.R` | `t(b) V⁻¹ b`，`MASS::ginv` 兜底 |
| 拟合 + 两个 P 值 | `fit_rcs(...)` | `rcs_core.R` | `complete.cases`；n<50 报错；LRT 见 §6.4 |
| 对比曲线 | `rcs_curve(obj, ref, grid_n, trunc, conf)` | `rcs_core.R` | `grid_n = 300`，`trunc = c(.01,.99)` |
| 绝对风险 | `rcs_absolute(obj, at, times, grid_n, trunc, conf)` | `rcs_core.R` | `grid_n = 200`；协变量取均值/众数（conditional） |
| 形状判定 | `classify_shape(curve, p_nonlinear, alpha, ratio)` | `rcs_core.R` | 见附录 B |
| 分段模型 | `.fit_piecewise(obj, cut)` / `.fit_single_line(obj)` | `rcs_core.R` | `η = β_x·x + β_h·(x−c)₊ + covars` |
| 阈值分析 | `threshold_analysis(obj, search, n_candidates, boot, conf, seed)` | `rcs_core.R` | `search = c(.10,.90)`，100 候选，`seed = 20250813` |
| Davies 检验 | `davies_threshold_test(obj, search, k)` | `rcs_core.R` | `k = 20`；`segmented` 缺席时自算上界 |
| 断点 CI（模型式） | `segmented_breakpoint(obj, psi_start)` | `rcs_core.R` | Muggeo 法，`psi` 起点默认中位数 |
| knot 敏感性 | `knot_sensitivity(obj, nks, ref, trunc)` | `rcs_core.R` | 函数默认 `3:7`；CLI 默认 `3,4,5` |
| 点对比表 | `point_contrasts(obj, ref, at, percentiles, conf)` | `rcs_core.R` | 默认 P10/P25/P75/P90 + IQR 对比 |
| 诊断 | `rcs_diagnostics(obj)` | `rcs_core.R` | EPP≥15；skewness；tail_ratio；`cox.zph` |
| 主图 | `plot_rcs_curve(...)` | `rcs_plot.R` | `layout` overlay/stacked；`knot_style` tick/line/none |
| Methods / Results / 图注 | `methods_en` `results_en` `legend_en` `methods_cn` `results_cn` | `rcs_report.R` | 全部从拟合对象取数 |
| 阈值三线表 | `threshold_table(obj, thr)` | `rcs_report.R` | 含 Davies 行 |
| 切点取整 | `.smart_round(v, x)` | `rcs_report.R` | 按 `diff(range(x))` 定小数位：>500→0，>50→1，>5→2，else 3 |

**产出文件**（`SKILL.md` 的表格之外还有一个）：`*_loglik_profile.csv` —— 阈值分析跑起来时输出的
剖面对数似然（`cut` × `loglik`），用途见 §7.3。

---

## 附录 B · 形状判定算法（classify_shape）

`results.json` 里的 `shape` 是**算法给出的一个声明**，不是观察记录。判读结果前先知道它怎么来的 [C]：

```
输入: 曲线的 log 尺度拟合值 y(x)、P-non-linearity、alpha（默认 .05）

1. 若 P-non-linearity 缺失或 ≥ alpha:
     直接返回 "linear (positive)" 或 "linear (inverse)"（按 lm(y ~ x) 的斜率符号）
     —— 注意这只是**标签**，不代表接受了线性假设（见 §6.6）

2. 否则，令 span = diff(range(y))，meaningful = 0.15·span，
   inner = x 落在 P15..P85 之间：
   - 最小值在 inner 且两端相对最小值的抬升都够深   → "U-shaped"
   - 最大值在 inner 且两端相对最大值的落差都够深   → "inverted U-shaped"
   - 否则比较前后半程的平均斜率 s1、s2:
       |s2| < 0.35·|s1|  → "L-shaped (saturation)" / "inverse L-shaped (saturation)"
       |s2| > 2.50·|s1|  → "J-shaped" / "inverse J-shaped"
       最小值在 inner    → "U-shaped (shallow)"
       其余              → "monotonic increasing/decreasing (non-linear)"

3. 同时返回 nadir = x[which.min(y)]、peak = x[which.max(y)]，
   以及 evidence 字符串（P 值、极值点位置、两个半程斜率）
```

**使用规则**：

- 阈值 0.15 / 0.35 / 2.5 / P15–P85 都是**工程取值，没有文献背书**。它们让分类可复现，不让分类正确。
- **形状词必须与两段式斜率一致**：U 型 = 一负一正；L 型/饱和 = 一个显著、一个趋零。
  不一致时以斜率为准，改词。`SKILL.md` 的 Step 3 就是这条。
- `shape_evidence` 存在的意义是让你**核对而不是相信**。把它和图、和 `*_threshold_table.csv` 对照一遍再往外写。

---

## 附录 C · 素材里的已知不确定项

写稿前需要复核的地方，逐条列出以免转述时把不确定当确定：

1. **论文页码**：01 号素材的页码来自 7 页 PDF 的文本提取（正文页 1–6），可信度较高；
   06 号素材的部分 Discacciati 2025 与 Austin 2025 引文抓自出版商网页，**未逐字核对纸质页码**。
2. **Desquilbet & Mariotti 2010**：全文付费墙。仅摘要中的"三个用途"是逐字引用；
   其"5th/95th 边界 knot""overall vs non-linear 两个检验"等细节来自二手来源（SAS 用户会议论文、
   Arnes 2023 正文），**未取得原文逐字引用**。
3. **Gauthier 2020 刊名**：正确为 *Bone Marrow Transplantation* 2020;55:675-680（PMID 31576022），
   不是 *J Thromb Haemost*。这是素材里明确记录的一处勘误。
4. **df 速查表（§3.3）与检验汇总表的 df 列（§6.1）**：【笔者补充】，由论文的 k−1 规则推出，
   论文正文未直接写出 df 数字。
5. **换参考值 = 垂直平移（§5.1）**：【笔者补充】，由对比向量公式直接推出，论文未明写。
   Austin 2025 提供了独立的同向佐证。
6. **"10th/50th/90th in the rcs R function"（论文 Table 2）**：【笔者补充的更正】——这只对 k=3 成立，
   `rms::rcs` 与 Stata `mkspline … cubic` 的出厂默认结点数都是 5。
7. **Davies 上界的常数**：引擎源码注释归属 Davies (1987)；Davies 1977（正态情形）与 1987（χ² 情形）
   的上界写法不同。【未核实：若要在稿件中写出公式，请核对原文。】
8. **论文 Table 2 标题的印刷错误**："Graphical presentation **of of** the exposure–outcome relationship"，
   转抄时应更正为一个 "of"。
9. **`*_loglik_profile.csv` 与 `--sensitivity` 的默认差异**（函数默认 3:7 vs CLI 默认 3,4,5）
   来自读码，未实跑核验；以 `run_rcs.R` 的实际输出为准。

## Appendix D - Penalised engine (`--engine gam`): rulings and sources (English)

This appendix records every statistical ruling made for the second engine, so that the Methods text the
engine drafts can be audited against it. The rest of this file concerns the RCS engine and is Chinese.

**Model.** `mgcv::gam(y ~ s(x, bs = "tp", k = K) + covariates, method = "REML")`, K = `--gam-k` (default
10), a penalised thin-plate regression spline (Wood 2003; Wood, *Generalized Additive Models: An
Introduction with R*, 2nd ed., 2017). Families: Gaussian (linear), binomial (logistic), Poisson (with an
`offset()` term when `--offset` is given), and `cox.ph()` (Cox). The smoothing parameter is estimated by
REML (Wood 2011, JRSSB 73:3-36), which is less prone to under-smoothing than GCV. Complete cases are
taken on the exposure, outcome, time, covariates and offset, exactly as in the rcs engine.

**Cox.** `?cox.ph` states that the event/censoring time is the response, that censoring information is
supplied through the `weights` argument ("1 indicating an event and 0 indicating censoring"), that ties are
handled by **Peto's correction**, and that estimation is by penalised partial likelihood. The engine
therefore refuses an event column that is not coded 0/1 (a 1/2 coding would silently weight events by 2)
and states the tie convention in Methods. The rcs engine's `survival::coxph` uses the Efron
approximation, so the two Cox curves can differ slightly for heavily tied data for that reason alone.

**Curve and band.** The curve is `[X(x) - X(ref)] b` from the linear-predictor matrix
(`predict(type = "lpmatrix")`), against the same reference value the rcs engine uses; the band is
`b +/- 1.96 se` with `se` from the Bayesian posterior covariance of the coefficients. Because the
parametric covariate columns cancel in the difference, the contrast is the same for every covariate
profile. The covariance used is mgcv's smoothing-parameter-uncertainty-corrected `Vc` when available
(`vcov(fit, unconditional = TRUE)`), otherwise the conditional `Vp`; `_results.json` records which
(`vcov_smoothing_uncertainty`). The band is a pointwise **Bayesian credible interval** (Nychka 1988;
Marra and Wood 2012), which has close to nominal average coverage across the curve but is not a
simultaneous band. Because the reference row is subtracted, the band has zero width at the reference by
construction, as in the rcs engine.

**P-overall.** The `p-value` column for the smooth in `summary.gam()`: Wood's (2013, Biometrika 100:221-228)
approximate Wald-type test of H0: s(x) = 0, referred to a chi-square (F for the Gaussian family) on the
smooth's reference degrees of freedom. It is a test of *any* association, including its linear part.

**P-non-linearity (ruling).** The spec offered two choices: the nested-model test
`anova(gam_linear, gam_smooth, test = "Chisq")`, or an EDF-based test. This engine uses the nested-model
test: the same model with the exposure entered linearly (a plain GAM with no smooth, i.e. a GLM) against the
penalised smooth, deviance difference referred to chi-square (F for the Gaussian family, whose scale is
estimated) on the **difference in effective degrees of freedom**. It was preferred over the EDF-based
`summary()` test because that test includes the linear component and so answers the P-overall question, not
the non-linearity question.

*The unguarded test is badly anti-conservative at the boundary, so the reference degrees of freedom are
floored at 1.* A smooth that has collapsed to a line has an EDF difference near 0 (here typically 0.003-0.014).
A chi-square (or F) reference with that few degrees of freedom puts almost all its mass at zero, so even a
negligible deviance difference looks significant. Measured on simulated data with a straight-line truth
(n = 500, one covariate, 200 replicates per cell, nominal 5%, `rcs-analysis-probe2.R` / `probe3.R`, R 4.6.0,
mgcv 1.9.4):

| Truth | Unguarded `anova.gam` rejection | With df floored at 1 (as shipped) |
|---|---|---|
| logistic, linear | 0.62 | 0.040 |
| Gaussian, linear | 0.685 | 0.010 |
| Poisson, linear | - | 0.035 |
| Cox, linear | - | 0.025 |
| logistic, mildly curved (power) | 0.97 | 0.97 |
| Gaussian / Poisson / Cox, mildly curved (power) | 1.00 (Gaussian) | 1.00 / 1.00 / 0.995 |

The EDF difference was below 1 in 70% of the linear-truth logistic replicates. The smoke test pins one
such fixture (raw P about 0.013, EDF difference 0.004, guarded P 0.97). When the EDF difference is at least
1 the engine reports `anova.gam`'s own statistic and P unchanged (asserted in the smoke test); the floor
only ever applies below 1, and `_results.json` records `p_nonlinear_df`, `p_nonlinear_df_used` and
`p_nonlinear_df_floored`. The tested null is still the usual approximate one: smoothing-parameter selection
is conditioned on, so the P value should be read as approximate, as for all mgcv model comparisons.

**Shape and turning point.** `classify_shape()` (rcs_core.R) is applied unchanged to the gam curve. For the
shapes with an interior extremum (U-shaped, shallow U, inverted U) the turning point is the fitted
curve's minimum or maximum, with a 95% interval from the 2.5th-97.5th percentile of the extremum's location
across 1000 draws from the Gaussian posterior of the coefficients (`mgcv::rmvn`, seeded by `--seed`).
`share_at_boundary` reports the fraction of draws whose extremum sat on the edge of the plotted range; above 5%
the Results say the location is poorly determined. This is a description of the fitted curve, not a
data-selected cut-point test, so no Davies correction applies and no two-piecewise table is produced.

**Basis-dimension sensitivity.** Refit at k = 5, 10, 20 (the primary k is added if different). Each fit is
checked with `mgcv::k.check()`, which returns the k-index and its simulation P that `gam.check()` prints
(the plotting side of `gam.check()` is deliberately not called: it opens a graphics device). A basis may be
too small when the k-index is below 1 with a small P and the EDF is close to k' = k - 1; the engine flags it
when k-index < 1, P < 0.05 and EDF >= 0.8 k'. The verdict "robust" requires the curve at every other k to
agree with the primary curve within the wider of the two pointwise CIs at every plotted point (the same
agreement rule as the cross-engine check); otherwise "sensitive".

**Cross-engine check and RC-21.** See `qc-rules.md`. The comparator is `fit_rcs()` with the same data,
covariates, offset and `--knots` (default 4); a failure to place its knots (heavily tied exposure) skips the
check without stopping the penalised analysis.

**Not offered / refused.** Survey designs: `mgcv::gam(weights = w)` produces a weighted penalised fit whose
standard errors ignore stratification and clustering, so the engine refuses (`MS_NOT_IMPLEMENTED`) rather
than present non-design-based intervals; the rcs engine fits `svyglm`/`svycoxph` under the full design.
Also refused: `--robust`, `--family`, and non-English drafts. Not produced: the absolute-risk curve, the
two-piecewise threshold table.

**Sources.** Wood SN. Thin plate regression splines. JRSSB 2003;65:95-114. Wood SN. Fast stable restricted
maximum likelihood and marginal likelihood estimation of semiparametric generalized linear models. JRSSB
2011;73:3-36. Wood SN. On p-values for smooth components of an extended generalized additive model.
Biometrika 2013;100:221-228. Marra G, Wood SN. Coverage properties of confidence intervals for generalized
additive model components. Scand J Stat 2012;39:53-74. Wood SN, Pya N, Saefken B. Smoothing parameter and
model selection for general smooth models. JASA 2016;111:1548-1575 (the `cox.ph` family). mgcv help pages
`?cox.ph`, `?k.check`, `?anova.gam`, `?vcov.gam`.

---

*文件版本：2026-08-13。修改前请先读 `SKILL.md`，本文件的所有函数名、参数名与默认值都必须与
`scripts/rcs_core.R`、`rcs_plot.R`、`rcs_report.R`、`run_rcs.R` 的实际代码保持一致。*
