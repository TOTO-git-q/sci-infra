# Stata 与 SAS 实现（以及 R 侧 rms 路线）

本 skill 的引擎（`scripts/rcs_core.R` + `run_rcs.R`）只跑 R。但合作者常常只有 Stata 或 SAS，
审稿人也可能要求"用另一个软件复核"。这份文件负责三件事：

1. 给出 Stata / SAS 的**完整可跑流程**，做到与引擎同一套规范（同样的结点、同样的两个 P 值、
   同样的参考点对比、同样的图形语法）；
2. 说明**为什么三个软件默认给出的结点位置不一样**——这是跨软件复现结果对不上的头号原因；
3. 给一张**跨软件核对清单**，换软件时逐项对数。

R 侧另有 `rms` 这条"传统范式"路线，第 4 节速查，并解释本 skill 的引擎为什么**不走 rms::Predict**。

---

## 目录

- [0. 先记住这条：三软件共享同一个数学内核](#0-先记住这条三软件共享同一个数学内核)
- [1. Stata 全流程](#1-stata-全流程)
  - [1.1 建基：`mkspline … , cubic nknots() displayknots`](#11-建基mkspline--cubic-nknots-displayknots)
  - [1.2 保存结点：`r(knots)`](#12-保存结点rknots)
  - [1.3 拟合：`logit` / `stcox` / `regress` / `poisson`](#13-拟合logit--stcox--regress--poisson)
  - [1.4 两个检验：`testparm`（含/不含第一项）](#14-两个检验testparm含不含第一项)
  - [1.5 `estat ic`：AIC / BIC](#15-estat-icaic--bic)
  - [1.6 曲线数据：`xbrcspline` 与 `xblc`](#16-曲线数据xbrcspline-与-xblc)
  - [1.7 出图：`twoway` 叠直方图 + 对数 y 轴](#17-出图twoway-叠直方图--对数-y-轴)
  - [1.8 绝对效应（预测概率 / 事件概率）](#18-绝对效应预测概率--事件概率)
  - [1.9 结点数敏感性分析](#19-结点数敏感性分析)
  - [1.10 包的安装与三个必踩的坑](#110-包的安装与三个必踩的坑)
  - [1.11 完整 .do 片段（可直接改用）](#111-完整-do-片段可直接改用)
- [2. SAS 全流程](#2-sas-全流程)
  - [2.1 现代写法：`EFFECT … = spline(… / naturalcubic)`](#21-现代写法effect--spline--naturalcubic)
  - [2.2 `KNOTMETHOD=` 的陷阱](#22-knotmethod-的陷阱)
  - [2.3 与参考值的对比：`ESTIMATE`](#23-与参考值的对比estimate)
  - [2.4 出图：`PROC TEMPLATE` + `PROC SGRENDER`](#24-出图proc-template--proc-sgrender)
  - [2.5 论文官方 SAS 宏清单](#25-论文官方-sas-宏清单)
  - [2.6 Desquilbet & Mariotti 的 `%RCS_Reg` 宏](#26-desquilbet--mariotti-的-rcs_reg-宏)
  - [2.7 Harrell 的老 `%RCSPLINE` 宏](#27-harrell-的老-rcspline-宏)
  - [2.8 完整 SAS 骨架](#28-完整-sas-骨架)
- [3. 三种软件的结点百分位默认值对照](#3-三种软件的结点百分位默认值对照)
- [4. R 侧 rms 路线速查，及本 skill 引擎为何不用它](#4-r-侧-rms-路线速查及本-skill-引擎为何不用它)
- [5. 论文官方配套仓库 github.com/andreabellavia/RCSplines](#5-论文官方配套仓库-githubcomandreabellaviarcsplines)
- [6. 跨软件复现核对清单](#6-跨软件复现核对清单)

---

## 0. 先记住这条：三软件共享同一个数学内核

不管在哪个软件里，RCS 的"出结果"过程都是同一段代数。把它记牢，任何软件的任何函数都只是它的包装：

```
1. 选 k 个结点 t_1 … t_k              -> 结点位置决定基函数，必须跨软件一致
2. 把 x 展开成 k-1 列基 B(x)          -> 第 1 列就是 x 本身
3. 拟合 y ~ B(x) + covariates         -> 得到 beta 与协方差阵 V
4. P-overall      = 对全部 k-1 个系数的联合检验（df = k-1）
   P-nonlinearity = 对第 2…k-1 个系数的联合检验（df = k-2）
5. 选参考值 x_ref
   log-ratio(x) = [B(x) - B(x_ref)]' beta
   SE(x)        = sqrt( [B(x)-B(x_ref)] V [B(x)-B(x_ref)]' )
   95% CI       = exp( log-ratio ± 1.96 * SE )
6. 画曲线 + CI 带 + 分布直方图；在若干临床有意义的 x 上取点写进正文
```

第 5 步的对比矩阵写法（`sweep(grid_basis, 2, ref_basis, "-")`）就是论文配套 R 代码 `data_or_hr()`
的核心，也是本 skill 引擎 `rcs_curve()` / `point_contrasts()` 的实现。**任何软件只要能拿到
`beta` 和 `V`，就能自己算这条曲线**——`xbrcspline`、`%LOGISTIC_ODDS_RCS`、`rms::Predict`
都只是在替你做第 5 步而已。

由此得到跨软件复现的第一原则：**先对齐结点位置，再对齐参考值，最后才比效应量。**
结点对不上，后面一切都对不上。

---

## 1. Stata 全流程

### 1.1 建基：`mkspline … , cubic nknots() displayknots`

```stata
mkspline bmis = bmi, cubic nknots(4) displayknots
```

| 部分 | 含义 |
|---|---|
| `bmis = bmi` | 以 `bmi` 为源，生成 `bmis1 bmis2 bmis3`（k−1 = 3 个变量） |
| `cubic` | **不写就是 linear spline（分段直线），不是 RCS。这是最容易犯的错。** |
| `nknots(#)` | 结点个数，允许 3–7，**不写默认 5**（不是 3） |
| `displayknots` | 打印结点位置，并把它们存进 `r(knots)` |

生成的变量数与 R 一致：k 个结点 → k−1 个基变量，且 **`bmis1` 就是 `bmi` 本身**
（可以 `assert bmis1 == bmi` 验证）。这与引擎 `rcs_basis()` 用 `inclx = TRUE` 是同一个约定，
也是"两个 P 值"能分开检验的前提。

显式指定结点位置（跨软件复现时最保险的做法）：

```stata
mkspline bmis = bmi, cubic knots(20.83 26.57 31.53 43.32)
```

### 1.2 保存结点：`r(knots)`

`displayknots` 之后立刻抓走，否则被下一条命令覆盖：

```stata
mkspline bmis = bmi, cubic nknots(4) displayknots
matrix knotslocation = r(knots)
matrix list knotslocation
```

后面的 `xbrcspline` 必须吃这个矩阵（`matknots()`），**画图用的结点必须与建模用的结点是同一套**。
Methods 里写的百分位也从这里抄。

### 1.3 拟合：`logit` / `stcox` / `regress` / `poisson`

```stata
* logistic
logit y bmis1 bmis2 bmis3 age i.sex

* Cox（需要先 stset）
stset futime, failure(death==1)
stcox bmis1 bmis2 bmis3 age i.sex

* 线性
regress y bmis1 bmis2 bmis3 age i.sex

* Poisson（人时用 exposure()）
poisson cases bmis1 bmis2 bmis3 age i.sex, exposure(pyears) irr
```

与本 skill 引擎的模型对应：`--model logistic|cox|linear|poisson`。
复杂抽样（NHANES）在 Stata 侧是 `svyset` + `svy: logit …`；此时和引擎一样，
**似然比检验不可用**，`testparm` 给的是 Wald 检验（设计校正的 adjusted Wald F），
Methods 里要写清楚是 Wald 而不是 LRT。

### 1.4 两个检验：`testparm`（含/不含第一项）

这是论文配套 `continuous/Stata/rcs_logistic.do` 的原样写法：

```stata
testparm bmis1 bmis2 bmis3   // P for overall association   (df = k-1 = 3)
testparm bmis2 bmis3         // P for non-linearity         (df = k-2 = 2)
```

**记忆法：含 `bmis1` = 问"有没有关联"；去掉 `bmis1` = 问"是不是直线"。**
`testparm` 给的是 Wald 检验，与引擎的 `wald_block()` 同一个统计量。

要做似然比检验（引擎在无加权时默认报的那个），Stata 侧需要显式嵌套模型比较：

```stata
quietly logit y bmis1 bmis2 bmis3 age i.sex
estimates store full
quietly logit y bmis1 age i.sex          // 只留线性项 = 线性模型
estimates store lin
lrtest full lin                          // P for non-linearity, df = k-2
```

注意 `lrtest` 要求两个模型用**同一批观测**；样条项与线性项的缺失模式一致时才成立，
稳妥做法是先 `mark`/`markout` 出分析样本再拟合两次。

> ⚠️ 事件数少时 Wald 会明显高估显著性。本机对同一个 Cox 模型实测：Wald 非线性 χ²=60.10，
> LR 非线性 χ²=42.44，差近 40%。**能做 LRT 就做 LRT**，这也是引擎的默认行为。

### 1.5 `estat ic`：AIC / BIC

```stata
estat ic
```

用于线性 vs 样条、以及不同结点数之间的比较（对应引擎 `_knot_sensitivity.csv` 的 `AIC` 列）。
`stcox` 之后 `estat ic` 给的是基于偏似然的 AIC，跨模型比较时只能在**同一批观测、同一结局**下比。

### 1.6 曲线数据：`xbrcspline` 与 `xblc`

两个都出自 Orsini & Greenland, *Stata Journal* 2011;11(1):1–29（论文参考文献 [10]）。

**`xbrcspline`**（论文配套代码用的就是这个）：

```stata
xbrcspline bmis, matknots(knotslocation) ref(24) values(16(0.5)40) eform ///
    gen(xplot hr lo hi)
```

| 选项 | 含义 |
|---|---|
| `matknots(matname)` | 传入 §1.2 保存的结点矩阵，**必填** |
| `ref(#)` | 参考值。与引擎 `--ref` 同义 |
| `values(numlist)` | 要计算的 x 网格。**务必让参考值落在网格上**，否则曲线不会正好过 1 |
| `eform` | 输出 OR/HR（指数化）；线性模型不要加 |
| `gen(x est lo hi)` | 生成四个新变量：x、点估计、CI 下限、CI 上限 —— 直接对应引擎的 `*_curve_data.csv` |

论文配套 `rcs_logistic.do` 的原样（x 是 log 尺度，`ref(5)` 对应 e⁵≈148 pg/mL，即中位数附近）：

```stata
xbrcspline xrcs, values(`r(levels)') ref(5) matknots(knotslocation) eform ///
    gen(xplot or orlb orub)
```

**`xblc`**（`postrcspline` 包）：更通用，不限 RCS，也支持 fractional polynomials，能同时出表和出图：

```stata
xblc bmis*, covname(bmi) at(18(0.5)40) reference(24) eform ///
    line(lp(solid)) ci
```

两者选择：想要一份干净的曲线数据交给 `twoway` 自己排版 → `xbrcspline`；
想要一步出表+出图、或者要和 MFP 对照 → `xblc`。

### 1.7 出图：`twoway` 叠直方图 + 对数 y 轴

论文配套代码的原样：

```stata
twoway (histogram bmi, yaxis(2) percent color(gs12) bin(30)) ///
       (line lo hi hr xplot, lp(- - l) yaxis(1) yscale(log axis(1) alt)) ///
     , yline(1, lp(dash) lc(gs8)) ///
       xline(24, lp(dash)) ///
       xline(20.83 26.57 31.53 43.32, lp(dot)) ///
       ytitle("Hazard ratio (95% CI)", axis(1)) ///
       ytitle("Distribution of BMI (%)", axis(2)) ///
       xtitle("BMI (kg/m{sup:2})") ///
       legend(off) graphregion(color(white))
```

要点，与 `references/figure-grammar.md` 和引擎 `rcs_plot.R` 保持同一套视觉语法：

- **`yscale(log)` 必开**。比值是乘性的，线性纵轴会让 U 形曲线严重不对称。
- 直方图走 **`yaxis(2)` + `percent`**，显示的是**占比**而不是人数（论文副轴名："Distribution of x"）。
- **两种竖线，样式不同**：`xline(ref, lp(dash))` = 参考值虚线；`xline(knots…, lp(dot))` = 结点点线。
  论文图注逐字模板：
  > "Vertical dashed line indicates the referent value
  > Vertical dotted lines indicate knots' location"
- `yline(1, lp(dash))` 参考水平线。
- x 轴截到 P1–P99 再画（`if inrange(bmi, r(p1), r(p99))`）。尾部是线性外推，不可解释，
  不截断会把 y 轴撑到荒谬量级。

### 1.8 绝对效应（预测概率 / 事件概率）

论文强调相对效应与绝对效应**成对呈现**，Stata 侧的原样算法：

**Logistic** —— 先在 logit 尺度上加减 1.96·SE，再反变换，保证 CI 落在 [0,1] 内：

```stata
predict ylogit, xb
predict yse, stdp
gen yprob   = invlogit(ylogit)
gen yproblb = invlogit(ylogit - invnorm(.975)*yse)
gen yprobub = invlogit(ylogit + invnorm(.975)*yse)
```

**Cox** —— 取基线生存 S₀(t) 与线性预测 lp，按

```
event probability at time t = 1 - S0(t)^exp(lp)
```

在多个时点各画一条曲线（对应引擎 `--risk-times 5,10` 与 `*_absolute.png`）。

绝对效应图**不需要参考值**，因此没有"掐腰"，CI 带全程有宽度。
条件预测要把协变量固定在具体取值（论文示例取 age 的 P10/P50/P90 画三条线），
图注必须写清固定在哪些值上。

### 1.9 结点数敏感性分析

论文配套 `rcs_logistic.do` 就是标准动作，不是可选项：

```stata
forvalues k = 3/7 {
    quietly mkspline s`k'_ = bmi, cubic nknots(`k')
    quietly logit y s`k'_* age i.sex
    display "--- `k' knots"
    estat ic
    quietly xbrcspline s`k'_1, matknots(kn`k') ref(24) values(16(0.5)40) eform ///
        gen(x`k' or`k' lb`k' ub`k')
}
* 五条曲线叠一张图 + 直方图 + 对数 y 轴 + 按结点数标图例
twoway (line or3 or4 or5 or6 or7 xplot), yscale(log) ...
```

对应引擎的 `--sensitivity 3,4,5` → `*_knot_sensitivity.csv` / `.png`。
**AIC 表 + 多曲线叠图，两样都要**，这是回应"结点数是否影响结论"的标准答复。

### 1.10 包的安装与三个必踩的坑

```stata
* Orsini 的后估计包（提供 xblc、adjustrcspline、mkspline2）
ssc install postrcspline, replace
* xbrcspline（Orsini, 2009 Nordic Stata Users Group）
ssc install xbrcspline, replace
* 需要时：分数多项式对照
* mfp 是官方命令，无需安装
```

坑 1（**最常见**）：`postrcspline` 包里的部分命令要求样条由 **`mkspline2`** 生成，
而不是官方的 `mkspline`；`xbrcspline` 则配官方 `mkspline` + `matknots()` 即可。
**别混用**——症状是命令报"找不到 spline 信息"或结点被悄悄换掉。

坑 2：Stata 18 起另有官方 `makespline` 命令，语法与 `mkspline` **完全不同**（面向机器学习/
partialling-out 框架）。不要因为名字像就替换。

坑 3：`mkspline` 不写 `cubic` 得到的是 linear spline，模型能跑、结果全错，且没有任何警告。

### 1.11 完整 .do 片段（可直接改用）

```stata
*==============================================================
* RCS dose-response, Cox model.  Stata 对照本 skill 引擎的默认设定：
*   4 knots at Harrell 的 P5/P35/P65/P95，参考值 = 中位数，x 截到 P1-P99
*==============================================================
version 17
clear all
set more off
use "cohort.dta", clear

*--- 0. 分析样本：先固定，保证所有模型同一批观测 --------------
mark  touse
markout touse bmi death futime age sex
keep if touse

*--- 1. 建基（cubic 必写；displayknots 必写） ------------------
mkspline bmis = bmi, cubic nknots(4) displayknots
matrix knotslocation = r(knots)
matrix list knotslocation          // 抄进 Methods

*--- 2. 参考值与绘图范围 --------------------------------------
summarize bmi, detail
local ref = r(p50)                 // 参考值 = 中位数；有指南阈值就换成阈值
local lo  = r(p1)
local hi  = r(p99)
display "referent = `ref' ; plot range = `lo' to `hi'"

*--- 3. 拟合 ---------------------------------------------------
stset futime, failure(death==1)
stcox bmis1 bmis2 bmis3 age i.sex
estimates store full

*--- 4. 两个 P 值（Wald） --------------------------------------
testparm bmis1 bmis2 bmis3         // P for overall association, df=3
testparm bmis2 bmis3               // P for non-linearity,      df=2

*--- 4b. 非线性的似然比检验（首选，事件数少时 Wald 会高估） -----
quietly stcox bmis1 age i.sex
estimates store lin
lrtest full lin                    // df = k-2 = 2

*--- 5. 信息准则 -----------------------------------------------
estimates restore full
estat ic

*--- 6. 曲线数据（参考值必须落在 values() 网格上） --------------
xbrcspline bmis, matknots(knotslocation) ref(`ref') ///
    values(`lo'(0.25)`hi') eform gen(xplot hr lo hi)
list xplot hr lo hi if abs(xplot - `ref') < 0.13    // 核对：hr=1, lo=hi=1

*--- 7. 出图：直方图（副轴，%）+ 对数 y 轴 + 两种竖线 -----------
twoway (histogram bmi if inrange(bmi,`lo',`hi'), yaxis(2) percent ///
            bin(30) color(gs12) lcolor(none))                     ///
       (line lo hi hr xplot, yaxis(1) lp(- - l)                   ///
            lcolor(navy navy navy) lwidth(thin thin medthick))    ///
     , yscale(log axis(1)) ylabel(0.5 1 2 4 8, axis(1) angle(0))  ///
       yline(1, lp(dash) lcolor(gs8))                             ///
       xline(`ref', lp(dash))                                     ///
       xline(20.83 26.57 31.53 43.32, lp(dot))                    ///
       ytitle("Hazard ratio (95% CI)", axis(1))                   ///
       ytitle("Distribution of BMI (%)", axis(2))                 ///
       xtitle("BMI (kg/m{sup:2})")                                ///
       legend(off) graphregion(color(white))
graph export "rcs_curve.png", replace width(1800)

*--- 8. 正文要引用的代表点（相当于引擎的 point_contrasts） -------
foreach v in 20 22 28 30 {
    xbrcspline bmis, matknots(knotslocation) ref(`ref') values(`v') eform ///
        gen(xx`v' hr`v' lb`v' ub`v')
    list xx`v' hr`v' lb`v' ub`v' in 1
    drop xx`v' hr`v' lb`v' ub`v'
}

*--- 9. 结点数敏感性 -------------------------------------------
forvalues k = 3/5 {
    preserve
    quietly mkspline t_ = bmi, cubic nknots(`k')
    quietly stcox t_* age i.sex
    display as text "=== `k' knots ==="
    estat ic
    restore
}
```

---

## 2. SAS 全流程

### 2.1 现代写法：`EFFECT … = spline(… / naturalcubic)`

**这是首选**。SAS 官方博客明确说 `EFFECT` 语句 *"replaces the need to use older macros such as
Frank Harrell's %RCSPLINE macro"*。

```sas
proc phreg data=cohort;
  class sex / param=ref;
  effect spl = spline(bmi / naturalcubic basis=tpf(noint)
                            knotmethod=percentilelist(5 35 65 95));
  model futime*death(0) = spl age sex;
  store phfit;
run;
```

Logistic 同理：

```sas
proc logistic data=cohort;
  class sex / param=ref;
  effect spl = spline(bmi / naturalcubic basis=tpf(noint)
                            knotmethod=percentilelist(5 35 65 95));
  model y(event='1') = spl age sex;
  store logfit;
run;
```

要点：

- **`naturalcubic` 才是 restricted cubic spline**。只写 `spline(...)` 默认是 B-spline，不是 RCS。
- `basis=tpf(noint)` 用截断幂基并去掉截距列；`NOINT` 非必需，官方博客建议加上，
  "makes the parameter estimates table simpler"。
- k 个结点 → **k−1 个参数**，与 R / Stata 一致。
- 支持 `EFFECT` 的过程：**PROC PHREG / LOGISTIC / GENMOD / GLMSELECT / GLIMMIX / PLM** 等。
  复杂抽样走 `PROC SURVEYLOGISTIC` / `PROC SURVEYPHREG`（同样支持 `EFFECT`）。
- 两个 P 值：整体关联看 `MODEL` 输出里 `spl` 的 Type 3 检验（df = k−1）；
  非线性检验要用 `CONTRAST` 语句把**除第一个以外**的样条参数联合起来检验（df = k−2），
  或者拟合线性模型后用 `-2 Log L` 之差手工做 LRT。

### 2.2 `KNOTMETHOD=` 的陷阱

**这是 SAS 侧跨软件复现失败的第一原因。**

| 写法 | 结点位置 | 是否 = Harrell 默认 |
|---|---|---|
| `PERCENTILELIST(5 35 65 95)` | 精确指定百分位 | ✅ **要复现 Harrell 就用这个** |
| `LIST(20.83 26.57 31.53 43.32)` | 精确指定数值 | ✅（先在 R/`PROC UNIVARIATE` 算好） |
| `PERCENTILES(4)` | **等距**百分位（4 个结点 → 20/40/60/80） | ❌ 不是 Harrell |
| `EQUAL(n)` | 在 x 值域上等距 | ❌ |
| `RANGEFRACTIONS(…)` | 按取值范围的分数定位 | ❌（论文宏里作为备选出现） |

> ⚠️ `KNOTMETHOD=PERCENTILELIST` 需 **SAS/STAT 15.1（SAS 9.4M6）** 及以上。更早的版本只能
> 用 `LIST(...)`，先把百分位换算成具体数值。
>
> ⚠️ `PERCENTILES(n)` 的括号里是**结点个数**，不是百分位列表。写成
> `knotmethod=percentiles(5 35 65 95)` 在语义上是错的（该写法在部分二手资料里出现过，
> 不要照抄）。要给百分位列表就必须用 `PERCENTILELIST`。

### 2.3 与参考值的对比：`ESTIMATE`

论文官方宏内部的写法（`&refval.` 是参考值在样条基上的取值行，`&k.` 是网格点）：

```sas
estimate splxvar[-1, &refval.][1, &k.];
```

读法：对样条效应 `splxvar`，取 **网格点系数 − 参考点系数**，正是 §0 第 5 步的
`B(x) − B(x_ref)`。SAS 会给出这个线性组合的估计、SE 与 CI；加 `exp` 选项即得 OR/HR。

手写版（对整条曲线扫一遍，用 `PROC PLM` 更省事）：

```sas
proc plm restore=phfit;
  effectplot fit(x=bmi) / clm;                 /* 快速看形状 */
  estimate 'BMI 30 vs 24' spl [-1, 24] [1, 30] / exp cl;
  estimate 'BMI 20 vs 24' spl [-1, 24] [1, 20] / exp cl;
run;
```

这几行就是正文里 "compared with the referent, HR at BMI 30 was …" 的正规算法，
对应引擎的 `*_point_contrasts.csv`。

### 2.4 出图：`PROC TEMPLATE` + `PROC SGRENDER`

论文官方宏的绘图链路是固定的四个图层：

```
PROC TEMPLATE
  ├─ bandplot       -> 95% CI 带
  ├─ seriesplot     -> 曲线本体
  ├─ referenceline  -> y=1 的水平线；参考值与结点的竖线
  └─ histogram      -> 暴露分布（放在第二 y 轴）
PROC SGRENDER  -> 用上面的模板渲染出图
```

骨架：

```sas
proc template;
  define statgraph rcsplot;
    begingraph;
      entrytitle "Adjusted hazard ratio by BMI";
      layout overlay /
        xaxisopts=(label="BMI (kg/m^2)")
        yaxisopts=(label="Hazard ratio (95% CI)" type=log
                   logopts=(tickvaluelist=(0.5 1 2 4 8)))
        y2axisopts=(label="Distribution of BMI (%)" display=(ticks tickvalues label));
        histogram bmi / yaxis=y2 binaxis=false scale=percent
                        fillattrs=(color=cxD9D9D9) datatransparency=0.4;
        bandplot   x=xplot limitlower=lo limitupper=hi / yaxis=y
                   fillattrs=(color=cx4A90A4) datatransparency=0.75;
        seriesplot x=xplot y=hr / yaxis=y lineattrs=(color=cx1B5E6B thickness=2);
        referenceline y=1     / lineattrs=(pattern=shortdash color=gray);
        referenceline x=24    / lineattrs=(pattern=dash);         /* 参考值 */
        referenceline x=20.83 / lineattrs=(pattern=dot);          /* 结点 */
        referenceline x=26.57 / lineattrs=(pattern=dot);
        referenceline x=31.53 / lineattrs=(pattern=dot);
        referenceline x=43.32 / lineattrs=(pattern=dot);
      endlayout;
    endgraph;
  end;
run;

proc sgrender data=curve_and_raw template=rcsplot;
run;
```

注意 `yaxisopts=(type=log)`——与 Stata 的 `yscale(log)` 和引擎的 log 刻度是同一件事。

### 2.5 论文官方 SAS 宏清单

仓库 `continuous/SAS/` 下八个宏，按"相对/绝对 × 未调整/已调整 × logistic/Cox"排列：

| 文件 | 用途 |
|---|---|
| `OR_spline.sas` | logistic 的 OR 曲线，未调整 |
| `OR_splines_adj.sas` | logistic 的 OR 曲线，已调整 |
| `HR_splines.sas` | Cox 的 HR 曲线，未调整 |
| `HR_splines_adj.sas` | Cox 的 HR 曲线，已调整 |
| `logistic_splines_evprob.sas` / `_adj.sas` | logistic 的预测概率曲线 |
| `cox_splines_eventprob.sas` / `_adj.sas` | Cox 的绝对风险曲线（可多时点） |
| `Macro_Splines_Pseudo.sas` / `Macro_Splines_Cox.sas` / `Deriving_Pseudo_Values_Macro.sas` | pseudo-value 方法（延伸，非主线） |
| `SAS_Simulation_Example.sas` | 模拟数据示例 |

主宏 `%LOGISTIC_ODDS_RCS` 的参数清单（论文示例逐字）：

```
%LOGISTIC_ODDS_RCS(
    indat=      ,   /* 输入数据集 */
    trim=       ,   /* 曲线两端的截尾（对应引擎的 --trunc / P1-P99） */
    censvar=    ,   /* 删失变量（Cox 版用） */
    predvar=    ,   /* 暴露变量 */
    refval=     ,   /* 参考值 */
    knotmethod= ,   /* PERCENTILELIST 或 RANGEFRACTIONS */
    ptknots=    ,   /* 结点百分位列表，如 5 35 65 95 */
    grpdiff=    ,   /* 分组比较 */
    grpref=     ,   /* 分组的参照组 */
    bygrp=      ,   /* 分层出图 */
    xlabel= , xvals= ,        /* x 轴标题与刻度 */
    ylabel= , yvals= ,        /* 主 y 轴（OR/HR） */
    y2label=, y2vals= ,       /* 副 y 轴（分布） */
    title=      ,
    knotlines=  ,   /* 是否画结点竖点线 */
    refline=    ,   /* 是否画参考值竖虚线 */
    reflineodds=,   /* 是否画 OR=1 水平线 */
    hist=       ,   /* 是否叠直方图 */
    nbins=      ,   /* 直方图分箱数 */
    grid=       ,   /* 网格线 */
    linear=         /* 同时拟合线性模型做对照 */
)
```

这份参数清单本身就是一张图形规范核对表：`trim` / `knotlines` / `refline` / `hist`
四项恰好对应本 skill 图形语法里的截尾、结点点线、参考值虚线、分布直方图。

### 2.6 Desquilbet & Mariotti 的 `%RCS_Reg` 宏

来源：Desquilbet L, Mariotti F. *Dose-response analyses using restricted cubic spline functions
in public health research.* Stat Med 2010;29(9):1037–57. PMID 20087875,
DOI [10.1002/sim.3841](https://doi.org/10.1002/sim.3841)。
这是应用侧最常被引的 how-to，公共卫生领域 RCS 论文的标准方法学出处之一，
也是本 skill 源论文的参考文献 [11]。

宏 `%RCS_Reg` 一站式覆盖 **linear / logistic / Cox / GEE**，自动出曲线图与两个 P 值：

```sas
%RCS_Reg(infile  = mydata,
         main    = bmi,          /* 暴露 */
         knots   = 5 35 65 95,   /* 结点百分位 */
         typmod  = 2,            /* 模型类型：linear / logistic / Cox / GEE */
         adjust  = age sex,      /* 协变量 */
         refval  = 24,           /* 参考值 */
         ... );
```

> ⚠️ 上面这段参数写法来自二手转述（`research/06-pitfalls.md`），**`typmod` 的取值编码与
> 完整参数名单未经原文逐字核对**（Stat Med 原文有付费墙）。真要用，请以宏文件头部的
> 注释块为准；宏本身与文档由作者随论文发布。

选择建议：**能用 `EFFECT` 语句就用 `EFFECT`**（原生、可控、不依赖外部宏版本）。
`%RCS_Reg` 的价值在于一步出图、且审稿人认得这篇文献；论文里两条路都要在 Methods 写清楚。

### 2.7 Harrell 的老 `%RCSPLINE` 宏

```sas
%rcspline(bmi, 20.83, 26.57, 31.53, 43.32);   /* 生成 bmi1 bmi2 ... */
proc phreg data=cohort;
  model futime*death(0) = bmi bmi1 bmi2 age sex;
run;
```

宏只做变量派生，**结点要自己先用 `PROC UNIVARIATE` 算**。
它与 `EFFECT` 语句的**基函数不同，但预测值相同**（SAS 官方博客确认）——
这与 R 侧 `splines::ns` 与 `rms::rcs` 的关系完全一致：基不同、张成同一个函数空间、
拟合值/logLik/AIC/曲线/非线性检验全都一样，只有系数不可互换。

### 2.8 完整 SAS 骨架

```sas
/*==============================================================
  RCS dose-response, Cox model.  对照本 skill 引擎的默认设定：
  4 knots at P5/P35/P65/P95，参考值=中位数，x 截到 P1-P99
 ==============================================================*/

/*--- 0. 结点与截尾范围：先算出来，写进 Methods -----------------*/
proc univariate data=cohort noprint;
  var bmi;
  output out=pcts pctlpts=1 5 35 50 65 95 99
                  pctlpre=p_;
run;
proc print data=pcts; run;      /* 抄结点位置与 P1/P99 */

/*--- 1. 拟合（naturalcubic + PERCENTILELIST 才是 Harrell RCS）--*/
proc phreg data=cohort;
  class sex / param=ref;
  effect spl = spline(bmi / naturalcubic basis=tpf(noint)
                            knotmethod=percentilelist(5 35 65 95));
  model futime*death(0) = spl age sex;
  /* P for overall association: spl 的 Type 3 检验, df = k-1 = 3 */
  /* P for non-linearity: 联合检验第 2..k-1 个样条参数, df = k-2 = 2 */
  contrast 'non-linearity' spl 0 1 0, spl 0 0 1;
  store phfit;
  ods output ParameterEstimates=pe ContrastTest=ct;
run;

/*--- 2. 非线性的似然比检验：拟合线性模型比 -2 Log L -------------*/
proc phreg data=cohort;
  class sex / param=ref;
  model futime*death(0) = bmi age sex;
  ods output FitStatistics=fit_lin;
run;
/* chi2 = (-2LogL_linear) - (-2LogL_spline), df = k-2 */

/*--- 3. 参考值对比：正文要引用的代表点 --------------------------*/
proc plm restore=phfit;
  estimate 'BMI 20 vs 24' spl [-1,24] [1,20] / exp cl;
  estimate 'BMI 28 vs 24' spl [-1,24] [1,28] / exp cl;
  estimate 'BMI 30 vs 24' spl [-1,24] [1,30] / exp cl;
  ods output Estimates=contrasts;
run;

/*--- 4. 整条曲线：在 P1-P99 网格上逐点对比 ----------------------*/
data grid;
  do bmi = 16 to 40 by 0.25;  output;  end;
run;
proc plm restore=phfit;
  score data=grid out=curve / ilink;   /* 或用 effectplot / 循环 estimate */
run;

/*--- 5. 出图：见 §2.4 的 PROC TEMPLATE + PROC SGRENDER ----------*/
```

---

## 3. 三种软件的结点百分位默认值对照

**这一节是全文最该记住的一张表。** 跨软件结果对不上，八成是因为默认结点不同，
而三个软件的默认**结点个数**也不同。

| k（结点数） | Harrell 默认百分位（R `Hmisc`/`rms`，Stata `mkspline`） |
|---|---|
| 3 | 10, 50, 90 |
| 4 | 5, 35, 65, 95 |
| 5 | 5, 27.5, 50, 72.5, 95 |
| 6 | 5, 23, 41, 59, 77, 95 |
| 7 | 2.5, 18.33, 34.17, 50, 65.83, 81.67, 97.5 |

生成规则（`Hmisc::rcspline.eval` 源码）：`outer = .05`（nk>3）/ `.1`（nk=3）/ `.025`（nk>6），
再 `p <- seq(outer, 1-outer, length = nk)`。这张表**已在本机用真实数据（`survival::nafld1$bmi`,
n=12580）逐位实测核对过**，与 Harrell 教材网页版所列一致。

### 各软件的默认与偏差

| 软件 / 函数 | 默认结点个数 | 默认位置 | 与 Harrell 表的差异 |
|---|---|---|---|
| R `rms::rcs(x)` | **5**（系统选项 `nknots`） | 上表 | 一致 |
| R `Hmisc::rcspline.eval(x, nk=)` | **5** | 上表 | 一致；但 `fractied=0.05` 会在端点并列多时**自动少用一个结点** |
| R `splines::ns(x, df=)` | 由 `df` 推 | **等距分位数**，boundary 取 x 的 min/max | ❌ **不同**。要复现 Harrell 必须显式传 `knots=` 与 `Boundary.knots=` |
| **本 skill 引擎** | **4**（`--knots`） | 上表，**硬编码在 `HARRELL_PCT`** | 一致；默认从 5 改成 4，因为 4 是应用文献最常用 |
| Stata `mkspline …, cubic` | **5**（`nknots()`） | 上表 | 一致，但多一条小样本保护规则（见下） |
| SAS `knotmethod=PERCENTILELIST(…)` | 需显式给 | 你给什么就是什么 | ✅ 用它复现 Harrell |
| SAS `knotmethod=PERCENTILES(n)` | 需显式给 | **等距**百分位 | ❌ **不是** Harrell |
| SAS `knotmethod=EQUAL(n)` | 需显式给 | x 值域上等距 | ❌ |
| SAS `%RCSPLINE` 老宏 | 无默认 | 手工传数值 | 取决于你自己算的百分位 |

### 三条容易出事的细节

1. **小样本外侧结点保护规则。** `Hmisc` 文档：*"For fewer than 100 non-missing values of x,
   the outer knots are the 5th smallest and largest x."* Stata `mkspline` 有等价规则：
   最小结点不低于第 5 小值、最大结点不高于第 5 大值。n < 100 时 R 与 Stata 可能与
   "纯分位数"结果有微小差异，跨软件比对时这属于**预期内**的差异，不必追平。

2. **零膨胀/大量并列。** `rcspline.eval(..., fractied = 0.05)`：当 x 最小值或最大值处的并列
   比例 ≥5% 时，算法会自动挪掉那个外侧结点并**少用一个结点**——实际结点数与你写的 `nk` 不符。
   R 侧回读 `fit$Design$parms$<var>` 核对；引擎侧 `rcs_knots()` 会在结点塌陷时直接报
   `RCS_KNOT_COLLAPSE` 而不是悄悄降级。

3. **论文原文的一处措辞需要修正着读。** 源论文 Table 2 写：
   > "The default location options of common software functions (e.g. 10th/50th/90th percentiles
   > in the rcs R function or the mkspline Stata command) are generally adequate" (p.5, Table 2)
   >
   > ⚠️ **【笔者补充 · 更正性说明，来自 `research/01-article-methods.md`】** 这句话里的
   > "10th/50th/90th" 只对 **k=3** 成立。`rms::rcs()` 与 Stata `mkspline` 的默认结点数都是
   > **5**，对应 P5/P27.5/P50/P72.5/P95。引用这句话时不要连带把百分位抄错。

**因此：跨软件复现时，永远显式指定结点，不要依赖任何一个软件的默认值。**
最稳的做法是在 R 里算一次

```r
Hmisc::rcspline.eval(x, nk = 4, knots.only = TRUE)
```

得到具体数值，然后 Stata 用 `mkspline …, cubic knots(<数值>)`、SAS 用
`knotmethod=LIST(<数值>)` 传同一组数值。这样连百分位插值算法的差异都绕开了。

---

## 4. R 侧 rms 路线速查，及本 skill 引擎为何不用它

### 4.1 rms 五步速查

```r
library(rms); library(survival)

## 1. datadist 必须在拟合前建好并注册（存的是"名字"字符串，不是对象）
dd <- datadist(dat); options(datadist = "dd")

## 2. 拟合。x=TRUE, y=TRUE 不是可选项
fit <- cph(Surv(time, status) ~ rcs(bmi, 4) + age + sex,
           data = dat, x = TRUE, y = TRUE, surv = TRUE)
#   logistic -> lrm(...,  x=TRUE, y=TRUE)
#   linear   -> ols(...,  x=TRUE, y=TRUE)

## 3. 两个 P 值：anova 的 "bmi" 行 = overall，" Nonlinear" 行 = 非线性
a <- anova(fit, test = "LR")            # 用 LR，不要用默认 Wald
i <- grep("Nonlinear", rownames(a))[1]  # 行名有一个前导空格，别硬编码
p_overall <- a["bmi", "P"]; p_nl <- a[i, "P"]

## 4. 曲线：ref.zero=TRUE 让参考点处效应为 0，fun=exp 换成 HR
p <- Predict(fit, bmi = grid, ref.zero = TRUE, fun = exp)
#   参考点 = datadist 的 "Adjust to" 值（连续变量 = 中位数）
#   logistic 预测概率：Predict(fit, bmi, fun = plogis)，不要加 ref.zero
#   线性均值差：      Predict(fit, bmi, ref.zero = TRUE)，不要加 fun

## 5. 代表点效应量
contrast(fit, list(bmi = 30), list(bmi = median(dat$bmi)))   # print(..., fun = exp)
```

`datadist` 为每个连续变量存 7 个值（实测行名）：`Low:effect` / `Adjust to` / `High:effect` /
`Low:prediction` / `High:prediction` / `Low` / `High`。`Adjust to` 就是 `ref.zero` 的参考点，
`Low/High:prediction` 是 `Predict()` 的默认作图范围（`q = 10/max(n,200)` 的两侧分位数）。

rms 的几个坑（详见 `references/troubleshooting.md`）：
`options(datadist=)` 忘了注册或拟合后才注册会直接报错；`anova()` 的 `test="LR"` 需要
`x=TRUE, y=TRUE`；对 U 形关系不要主推 `summary()` 给的 IQR HR（实测一个真实 U 形关系被
报成 "HR 2.60"，毫无意义）。

### 4.2 引擎与 rms 的差异对照

| | 本 skill 引擎（`rcs_core.R`） | rms 路线 |
|---|---|---|
| 基函数 | `Hmisc::rcspline.eval(x, knots=, inclx=TRUE)` | `rms::rcs(x, nk)` |
| 基是否相同 | **完全相同**（实测逐元素差 = 0） | 同左 |
| 拟合器 | 裸 `glm()` / `coxph()` / `survey::svyglm()` / `survey::svycoxph()` | `lrm()` / `cph()` / `ols()` |
| 参考点 | 任意值，`--ref` 直接传 | `datadist` 的 `Adjust to`（连续变量固定为中位数） |
| 曲线 | 手工对比矩阵 `L = B(grid) − B(ref)`，`est = L b`，`se = sqrt(diag(L V L'))` | `Predict(ref.zero=TRUE, fun=exp)` |
| 两个 P 值 | `wald_block()` + 无加权时自动 LRT | `anova(fit, test="LR")` 的 `bmi` 行与 ` Nonlinear` 行 |
| 加权 / 复杂抽样 | 支持（`--weights --svy-strata --svy-psu`） | ❌ 基本不可用 |
| 全局状态 | 无 | 依赖 `options(datadist=)` 这个全局变量 |
| 配套设施 | 无 | `validate()` / `calibrate()` / `nomogram()` / `ggplot.Predict` |

### 4.3 为什么引擎不用 `rms::Predict()`

这是刻意的设计选择，和论文官方配套代码的选择一致（作者用的是 plain `glm()`/`coxph()` +
手工对比矩阵，不是 `lrm()`/`cph()`）。三条理由：

**理由一：`datadist` 的参考值不灵活。**
`Predict(ref.zero=TRUE)` 的参考点被写死为 `datadist` 的 `Adjust to`，连续变量就是中位数。
本 skill 明确鼓励把参考值设成**指南阈值或临床正常值**（`--ref`），因为那样曲线才回答临床医生
已经在问的问题。在 rms 里换参考值要去改全局 `datadist` 对象：

```r
dd$limits["Adjust to", "bmi"] <- 24     # 能用，但是在改全局状态，容易和别的分析串味
options(datadist = "dd")
```

这既不可审计，也和"同一个 R 会话里跑多个参考值的敏感性分析"直接冲突。
手工对比矩阵则是纯函数：`ref` 只是一个参数，改它不会影响任何别的东西。

**理由二：与加权 / survey 生态不兼容。**
`survey::svyglm()` 和 `survey::svycoxph()` 返回的对象 rms 不认，`lrm()`/`cph()` 也不接受
`svydesign`。NHANES 类分析必须走 `survey`，而**最常见的缺陷正是主回归加权、样条曲线没加权，
导致图和表来自两个不同的模型**。引擎把两者绑在同一个 design 上，代价就是放弃 rms。
IPW 边际估计（`coxph(weights=, robust=TRUE)`、`glmtoolbox::glmgee()`）同理。

**理由三：手工对比矩阵可审计，且顺手解决几个具体问题。**
`L = B(grid) − B(ref)` 五行代码就能读懂，参考点处 CI 恰好为 0 是**构造出来的**而不是碰巧
（引擎 `rcs_curve()` 注释里写明了这点）；`point_contrasts()` 复用同一个 `contrast_one()`
做任意两点对比，包括 Harrell 推荐的 IQR contrast；阈值分析、结点敏感性分析都直接吃同一个
`b` / `V`，不需要每次重建 `datadist`。

**什么时候还是该用 rms：** 需要 `validate()` / `calibrate()` 做内部验证、需要 `nomogram()`、
或者要一份 `anova()` 表当作"传统范式"的证据交给审稿人。这几件事引擎不做，用 rms 单独跑一遍
即可——**基函数相同，拟合等价，两条路线的曲线应该重合**（这本身就是一个好的交叉验证，见 §6）。

---

## 5. 论文官方配套仓库 github.com/andreabellavia/RCSplines

源论文：Discacciati A, Palazzolo MG, Park JG, Melloni GEM, Murphy SA, Bellavia A.
*Estimating and presenting non-linear associations with restricted cubic splines.*
Int J Epidemiol 2025;54(4):dyaf088.

正文原话：
> "As accompanying material, we also provide software documentation for incorporating RCS in
> regression modeling in R, Stata, and SAS, available online at
> https://github.com/andreabellavia/RCSplines" (p.2)

目录结构（核对自 GitHub，README 更新日期 2025-06-18）：

```
RCSplines/
├── README.md
└── continuous/
    ├── data_example.xlsx                    <- 论文全部示例所用数据集（>7000 subjects，
    │                                           基于 FOURIER 试验的分布模拟生成）
    ├── R/
    │   ├── rcs_logistic_cox.qmd             <- Quarto 教程全文（logistic + Cox 两条线）
    │   └── R_functions.R                    <- data_or_hr() / data_probability()
    ├── Stata/
    │   ├── rcs_logistic.do                  <- mkspline -> logit -> testparm x2 -> estat ic
    │   │                                       -> xbrcspline -> twoway；含 3-7 结点敏感性
    │   ├── rcs_cox.do                       <- 同上，stcox 版；含 1-S0(t)^exp(lp) 绝对风险
    │   └── pseudovalues/
    └── SAS/
        ├── OR_spline.sas / OR_splines_adj.sas          <- logistic 的 OR 曲线（未调整/已调整）
        ├── HR_splines.sas / HR_splines_adj.sas         <- Cox 的 HR 曲线
        ├── logistic_splines_evprob.sas / _adj.sas      <- logistic 预测概率
        ├── cox_splines_eventprob.sas / _adj.sas        <- Cox 绝对风险
        ├── Macro_Splines_Pseudo.sas / Macro_Splines_Cox.sas
        ├── Deriving_Pseudo_Values_Macro.sas
        └── SAS_Simulation_Example.sas
```

R 教程的 HTML 渲染版：<https://andreabellavia.github.io/RCSplines/continuous/R/rcs_logistic_cox.html>

两个 R 函数的签名（论文与仓库）：

```r
data_or_hr(model, covariate, referent.value, data,
           conf.level = 0.95, length.grid.x = 100)
#   返回 x 网格 + Estimate + CI 上下限；attributes 含 knots.location / p.overall / p.nonlinearity

data_probability(model, covariate, time, newdata, data,
                 conf.level = 0.95, length.grid.x = 100)
#   Cox 必须传 time，返回含 time 列；newdata 用于 conditional 预测
```

### 用这个仓库时要知道的三件事

1. **官方 R 代码在 Cox 绝对风险处有一个标签互换缺陷。** `data_probability()` 构造
   `data.frame(1-surv, 1-lower, 1-upper)` 却命名为 `(Estimate, 2.5%, 97.5%)`；
   因为 `1−x` 单调递减，风险的 2.5% 界应当来自生存的 **upper**。画 ribbon 看不出来，
   **出表会错**。本 skill 引擎 `rcs_absolute()` 已修正（代码里有注释标明"do not copy it"）。

2. **官方依赖 6 个额外包**（`Epi`、`aod`、`glmtoolbox`、`WeightIt`、`cobalt`、`readxl`）。
   本 skill 引擎不装它们，因为数学都很浅：
   - `aod::wald.test(V, b, Terms=T)` ≡ `t(b[T]) %*% solve(V[T,T]) %*% b[T]`，
     df = `length(T)`，`pchisq(..., lower.tail=FALSE)` → 引擎 `wald_block()`
   - `Epi::ci.lin(model, ctr.mat=L, subset=T)` ≡ `est = L %*% b[T]`，
     `se = sqrt(diag(L %*% V[T,T] %*% t(L)))`，`est ± qnorm(.975)*se` → 引擎 `rcs_curve()`

3. **官方识别样条系数用正则**：`paste0("rcs\\(", name.x, ".*\\)", name.x, "'*$")`，
   匹配 `rcs(x, 4)x`、`rcs(x, 4)x'`、`rcs(x, 4)x''`。引擎不需要这个，因为它把基列命名成
   `rcs_1 … rcs_{k-1}` 后用 `match()` 精确定位（`rcs_core.R` 的 `sp_idx`）。
   如果你要读官方代码或改写它，这条正则值得记住。

---

## 6. 跨软件复现核对清单

换软件（或换路线：引擎 ↔ rms ↔ Stata ↔ SAS）后，**按顺序**逐项对上。
顺序很重要：前一项对不上时，后面全部无意义。

| # | 对什么 | 容差 | 对不上时先查 |
|---|---|---|---|
| 1 | **分析样本量 n（与事件数）** | 完全相同 | 缺失值处理口径。R `complete.cases` 是列表删除；Stata 各命令自动 drop；SAS `PROC` 默认也删。用 `mark`/`markout`（Stata）或先建分析数据集，把三边固定成同一批人 |
| 2 | **结点个数 k** | 完全相同 | 三个软件默认不同（R/Stata 默认 5，引擎默认 4，SAS 无默认）。**显式写死** |
| 3 | **结点位置（k 个具体数值）** | 小数点后 2 位 | §3。首选：在 R 里 `rcspline.eval(x, nk, knots.only=TRUE)` 算好，另两边传数值而不是百分位。仍差 → 看 n<100 的外侧结点保护规则、端点并列 `fractied` |
| 4 | **基变量列数** | = k−1 | 少一列 = 结点被自动挪掉（`fractied`）或模型秩亏（引擎报 `RCS_RANK_DEFICIENT`） |
| 5 | **第一个基变量 == 原始 x** | 完全相同 | Stata `assert bmis1 == bmi`。不成立说明基的参数化不同（如误用 `ns()` 或 B-spline），此时系数不可比，但第 7 项以后仍应相同 |
| 6 | **样条系数 beta（k−1 个）** | 3 位有效数字 | **只有在基函数相同时才应该相同**。`ns()`、SAS `%RCSPLINE`、B-spline 基不同 → 系数必然不同而拟合等价，跳过本项直接看第 7 项 |
| 7 | **模型 logLik / −2LogL / AIC** | 小数点后 1 位 | **这是"基不同但模型等价"的判据**。实测：`cph` 与 `coxph + ns()` 的 partial loglik 均为 −317.8944，完全相同 |
| 8 | **P for overall association**（df = k−1） | 同量级，P<0.001 时同报为 `<0.001` | 检验的系数块是否含第一项；Wald 还是 LR |
| 9 | **P for non-linearity**（df = k−2） | 同上 | 同上。**Wald 与 LR 会差很多**（实测 χ² 60.10 vs 42.44，差近 40%），比对时必须两边用同一种检验 |
| 10 | **参考值 x_ref** | 完全相同 | rms 走 `datadist` 的 `Adjust to`；引擎/Stata/SAS 显式传。差一点点（如中位数的插值口径）就会让整条曲线平移 |
| 11 | **参考点处：估计 = 1.00，CI 宽度 = 0** | `est` 到 1e−6；`upper − lower` < 1e−6 | **这是最灵敏的单点检查**。不为 1 → 预测网格里没有包含参考点（实测不含时读数 1.005，含则 1.000000）。CI 宽度不为 0 → 用的不是对比矩阵，而是"两个独立预测相减"的错误算法 |
| 12 | **曲线上若干点的效应量** | 相对差 < 1%，或 CI 有 ≥95% 重叠 | 取 P10 / P25 / P75 / P90 四点 + IQR contrast（引擎 `*_point_contrasts.csv` 就是这五行）。仍差 → 协变量调整值不同（条件预测）、或一边做了标准化一边没做 |
| 13 | **绝对风险曲线（如出）** | 相对差 < 2% | 协变量固定在什么值上；Cox 的时点是否一致；CI 上下界是否被 `1 − S` 翻转过（见 §5 第 1 点） |
| 14 | **拐点 / 阈值位置** | 落在对方的 95% CI 内即可 | 阈值是数据驱动的搜索结果，跨软件差异比曲线大得多。**不要求点估计相同，要求区间相容** |
| 15 | **结点敏感性表（AIC by k）** | AIC 排序相同 | 排序不同说明有一边的结点位置口径不同（回到第 3 项） |

### 报告哪一边的结果

跑通两套之后，**正文只报一套，另一套写进补充材料或 Methods 一句话**：

> "Analyses were performed in R 4.6.0; results were independently reproduced in Stata 18
> (`mkspline`, `xbrcspline`), with knot locations fixed at the same values."

不要在正文里混着报（图来自 R、表来自 Stata），这会撞上 skill 的硬规则
"never let the figure and the tables come from differently-specified models"。

### 拿引擎当"标准答案"

本 skill 引擎的输出文件恰好覆盖上表大部分核对项，可以直接拿来对：

| 核对项 | 引擎里去哪看 |
|---|---|
| 1, 2, 3, 8, 9, 10 | `*_results.json`（`n` / `n_events` / `n_knots` / `knot_values` / `knot_percentiles` / `p_overall` / `p_nonlinear_lrt` / `p_nonlinear_wald` / `reference_value`） |
| 6, 7 | `*_model_summary.txt`（系数表）；`*_results.json` 的 `aic` |
| 11, 12 | `*_curve_data.csv`（找 `x` 最接近参考值的那一行：`estimate` 应为 1、`lower==upper`）；`*_point_contrasts.csv` |
| 13 | `*_absolute_data.csv` |
| 14 | `*_results.json` 的 `threshold.cut` / `threshold.cut_ci` |
| 15 | `*_knot_sensitivity.csv` |
| 复现环境 | `session_info.txt` |
