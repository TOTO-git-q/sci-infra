# forest.R —— 共享森林图渲染器

位置：`skills/_shared/scripts/forest.R`（库文件，无 `SKILL.md`，被各 skill 用相对路径
`source("../../_shared/scripts/forest.R")` 引入，写法参照
`rcs-analysis/scripts/run_rcs.R` 的 `source()` 方式）。

配套测试：`skills/_shared/tests/test_forest.R`（用 `survival::nafld1` 内置数据，三种预设各出一张
PNG，不联网，`Rscript test_forest.R` 直接跑）。

规格来源：`research/phase2/P0-assoc-workflow.md` 第 3.3 节"森林图确切排版规范"——本文件是该节
规格的可运行实现，用 `forestploter 1.1.4`（本机已装、已实测）。列结构、行结构、点大小公式、
参考线、脚注四条硬性内容，全部照该节的验收标准做，不是另起一套审美。

---

## 1. 输入契约：effect_table 的 tidy schema

`forest_plot()` 只吃一个 tidy `data.frame`，列名对齐 `P0-assoc-workflow.md` 第 7 节定义的
`effect_table.R` 共享 schema（两个并行开发的 agent 以该节列结构为共同基准，谁都不私改列名）：

| 列 | 类型 | 说明 |
|---|---|---|
| `term` | character | 行标签的底层取值，如 `"age_lt60"`、`"Q4_vs_Q1"` |
| `estimate` | numeric | 点估计（HR/OR/RR/beta），**自然尺度**（不是 log），标题行/参照行留 `NA` |
| `ci_low` / `ci_high` | numeric | 95% CI，自然尺度 |
| `p_value` | numeric | 可选，不参与绘图，只做透传 |
| `p_adjusted` | numeric | 可选，不参与绘图，只做透传 |
| `n_unweighted` | integer | 该行未加权样本量（NHANES 惯例：N 永远报未加权，见 `05-reporting-norms.md`） |
| `n_events` | integer | 可选，生存/二分类结局的事件数；连续结局直接不给这列 |
| `design_df` / `model_spec_hash` | — | 可选，透传，`forest.R` 不使用 |

以上是 `effect_table.R` 的通用基础列。**亚组森林图**额外需要几列排版专用的元数据——这是
`effect_table.R` 的通用 schema没有理由携带的东西，只有 `forest.R` 认得，缺了会自动推断：

| 列 | 类型 | 说明 |
|---|---|---|
| `group` | character | 亚组**变量**的展示名，如 `"Age, y"`；Overall 行留 `NA` |
| `p_interaction` | numeric | P for interaction，**只在每个亚组变量的标题行填一次**，其余行 `NA`（规格原文："只在标题行填一次，不在每个水平行重复"） |
| `row_type` | character | `"overall"` \| `"header"` \| `"reference"` \| `"level"`；给了就直接用，不给就自动推断 |
| `label` | character | 左列的确切显示文字；给了就直接用（此时不再自动缩进） |

`preset = "multi-model"` / `"multi-method"` 额外需要：

| 列 | 类型 | 说明 |
|---|---|---|
| `panel` | character | 该行属于哪个系列（如 `"Model 1"/"Model 2"/"Model 3"`，或 `"PSM"/"IPTW"/"Overlap weighting"`）。系列顺序 = 该值在表里首次出现的顺序（或 factor 的 level 顺序），**不会按显著性重排**——这是规格 3.3 节第 3 条"亚组呈现顺序必须预先声明并保持一致"的直接落实 |

**行顺序不会被 `forest_plot()` 改变。** 想要什么亚组/系列顺序，`effect_table` 里就得已经是
那个顺序。

### row_type 自动推断规则（缺列时）

优先级从上到下：

1. `term` 大小写不敏感匹配 `overall_label`（默认 `"Overall"`）→ `"overall"`；
   若整表都没有匹配上且第一行的 `group` 是 `NA`/空 → 第一行按 `"overall"` 处理（兜底）。
2. 剩余行中，`group` 非空 且 `p_interaction` 非 `NA` 且 `estimate` 是 `NA` → `"header"`
   （标题行的判定标准就是"有 P-interaction、没有点估计"，这与规格"P-interaction 只填在
   没有点估计的那一行"是同一件事的两种表述）。
3. 剩余行中 `estimate` 是 `NA` → `"reference"`（参照组，画 `"Reference"` 文字，不画点）。
4. 其余 → `"level"`。

没有 `group` 列时整张表退化成不带类别标题的平铺列表（打印一条 `MS_NOTE` 提示，不报错）——
这对只有一个亚组变量、不需要类别标题行的简单场景是合理的默认行为；这种情况下第一行的 `term`
文本会原样保留，不会被"首行兜底为 Overall"的推断逻辑覆盖（2026-08-14 修复：这条兜底此前在
完全没有 `group` 列的平铺表上也会误触发）。

`label`/`row_type` 两列**三种预设都认**（`subgroup`/`multi-model`/`multi-method`）——
给了就直接用，不给才落到上面的自动推断规则（2026-08-14 修复：`multi-model`/`multi-method`
此前完全忽略这两列，只跑自动推断，会覆盖调用方显式给的行标签）。

---

## 2. 三种预设

### `preset = "subgroup"`（亚组 + P-interaction，单一效应量序列）

五列布局，从左到右（对应规格 3.3 节表格，列宽比例是叙事上的目标比例，`forestploter` 按内容
自动定宽，不是像素级强制百分比）：

| 列 | 内容 | 目标宽度占比 |
|---|---|---:|
| 1 Subgroup（`first_col_header=` 可改标题文字，见下） | 类别标题（**加粗**，不缩进）/ 水平名（不加粗，缩进 2 空格，`indent=` 参数可改）/ `Overall` | 26% |
| 2 N | 未加权 `N/事件数`（有事件数就拼接 `12,588/1,018`，没有就只显示 N）；标题行留空 | 10% |
| 3 （CI 图形列，表头留空） | 点估计 + 横线 CI；Overall 用**菱形**（`is_summary`），其余用**方块** | 34% |
| 4 效应量文本 | `1.18 (1.05-1.34)`；参照组显示 `"Reference"`；标题行留空 | 20% |
| 5 P for interaction | 只在类别标题行显示（如 `0.009`）；其余留空 | 10% |

```r
source("../../_shared/scripts/forest.R")

fp <- forest_plot(
  effect_table,                 # tidy data.frame, 见上面的 schema
  preset = "subgroup",
  ratio = TRUE,                 # HR/OR/RR: 对数刻度 + 参考线在 1；差值型效应量传 FALSE (线性刻度 + 参考线在 0)
  overall_label = "Overall",    # 匹配 term 找 Overall 行
  effect_label = "HR (95% CI)", # 第 4 列表头；不传就是 "Estimate (95% CI)"
  digits = 2,
  footnote = build_forest_footnote(
    adjustment_vars = c("age", "sex", "race", "smoking status"),
    svy_design = TRUE,
    p_interaction_method = "wald_f_design_df",
    n_subgroups = 4),
  title = "Figure 1. Association between BMI and all-cause mortality by subgroup"
)
save_forest(fp, "figures/subgroup_forest.png")   # 或 .pdf
```

**`first_col_header=`（2026-08-14 新增）**：第 1 列的表头文字以前硬编码成 `"Subgroup"`；现在是
`forest_plot()` 的一个参数，默认值仍是 `"Subgroup"`（不传等于以前的行为）。当左列其实不是"亚组"
（比如 `multi-model` 预设常常只有一个 term，如"BMI，每增加 1 个单位"）时可以传一个更贴切的标题：

```r
fp <- forest_plot(effect_table, preset = "subgroup", ratio = TRUE,
                  first_col_header = "Exposure category")
```

**`xlab=`（2026-08-14 新增）**：可选的 x 轴标题，直接透传给 `forestploter::forest()` 自己的
`xlab=` 参数。和 `title=`/`footnote=` 不同（那两个是本文件自己拼出来的额外行，见第 5 节），
`xlab` 是 `forestploter` 原生的、已经算进 gtable 自身布局预算的参数，不需要 `.finalize_forest()`
那套"浮动标注会盖住坐标轴"的绕行处理：

```r
fp <- forest_plot(effect_table, preset = "subgroup", ratio = TRUE,
                  xlab = "Hazard ratio (95% CI)")
```

### `preset = "multi-model"` / `"multi-method"`（并排比较，多序列 dodge）

结构相同，只有默认图例标题不同（`"Model"` vs `"Method"`）。每个 `panel` 值出一份带偏移
（dodge）的散点+CI，画在**同一个** CI 图形列里，用颜色/形状区分（复用 `rcs_plot.R` 已定的
teal/red/gold 配色家族，保持全套件视觉统一），并在每个系列后面各出一列效应量文本：

```
Subgroup | N | (CI 图形列, 多系列 dodge) | Model 1 | Model 2 | Model 3
```

```r
fp <- forest_plot(
  effect_table,          # 需要 panel 列；term 相同的行会被当成同一行的不同系列
  preset = "multi-model",
  ratio = TRUE,
  legend_position = "bottom"   # 系列多、图例长时用 bottom 比默认的 right 更不易挤压表格
)
save_forest(fp, "figures/model_progression_forest.png")
```

`multi-method` 用法完全一致，只是把 `panel` 换成方法名（如 `"PSM"`/`"IPTW"`/
`"Overlap weighting"`），默认图例标题变成 `"Method"`。

**已知限制**：`forestploter` 的 `is_summary`（菱形标记）不支持多系列 (`Can not be used with
multiple group 'forestplot'`，来自包自身文档)，所以 multi-model/multi-method 预设里即使有
一行 `term == overall_label`，也只会画成普通的 dodge 方块/圆/三角，不会有菱形——如果这一点
对某次汇报很重要，用单独一张 `preset="subgroup"` 的森林图表达 Overall。

---

## 3. 点大小、参考线、对数刻度

- **参考线**：`ratio=TRUE` 时在 x=1，`ratio=FALSE` 时在 x=0，灰色虚线（`grey40`, dashed），
  与 `rcs-analysis` 已定的排版惯例同构。
- **对数刻度**：`ratio=TRUE` 时 `x_trans="log"`，刻度自动做十进制友好的对数刻度；
  `ratio=FALSE` 走线性刻度。
- **点大小 ∝ 1/方差**：`size = 1/((log(hi)-log(lo))/3.92)^2`（ratio 尺度，log 空间算 SE）或
  `1/((hi-lo)/3.92)^2`（差值尺度），来自规格 3.3 节验证过的公式（`3.92 = 2 x 1.96`，95% CI
  半宽换算成 SE 的标准写法），再线性映射到 `[0.2, 0.6]` 的 `forestploter` 点大小区间——直接
  喂原始 1/方差数值会让点要么看不见要么撑满整行，这一步只是把统计权重变成合理的可视范围。
- **截断 x 轴**：默认 `xlim=NULL` 时自动取全部被画的 CI 的并集（加 8% padding）。如果某个
  亚组的 CI 宽到会把其余行压成细线，规格要求**必须**主动截断并声明——这是一个需要人判断
  "多宽算太宽"的决定，`forest_plot()` 不会替你悄悄截断，只会在自动算出的范围超过 50 倍
  （ratio 尺度）时打印一条 `MS_NOTE` 提醒你考虑手动设置 `xlim=` 和 `arrow_lab=`（两者都是
  `forestploter::forest()` 的原生参数，直接透传）。截断后请在图注里写清楚截断范围，同规格
  3.3 节的要求。
  **FIX（2026-08-14，真实 propensity-score HR 森林图上发现的问题）**：自动算出的范围现在**一定
  包含参考线的值**（ratio 尺度是 1，差值尺度是 0），哪怕全部 CI 都落在参考线的同一侧——这类图
  以前很常见（比如经过良好匹配的 PSM 比较，每个 HR 都 > 1），自动 x 轴永远够不到 1，画出来的
  灰色虚线要么被裁到画布外、要么死死贴在边缘看不清，参考线形同虚设。现在参考线的值会先并入
  取值范围再加 padding，保证它永远在可见范围内、两侧都有一份 padding。这条 FIX 不需要传任何
  新参数，`xlim=NULL`（默认）的调用方直接受益。

---

## 4. 脚注：`build_forest_footnote()`

规格 3.3 节列了四条"必需，缺一不可"的脚注内容。手写这四句每次都要重新措辞、容易漏，所以
封装成一个函数，直接产出这套圈内共识的英文表述：

```r
build_forest_footnote(
  adjustment_vars = c("age", "sex", "race", "smoking status"),  # 完整调整变量清单；NULL 则不写这条
  stratifying_note = TRUE,        # 自动加一句 "except the stratifying variable, which was not
                                   # adjusted for in its own analysis"（3.2 节：线性代数必然，不是文风选择）
  svy_design = TRUE,               # TRUE 时加复杂抽样声明
  p_interaction_method = "wald_f_design_df",  # 或 "lrt_naive" / "custom"（配 custom_method_text）
  n_subgroups = 4,                 # > 5 时自动追加多重比较提醒句
  extra = NULL,                    # 额外要加的自定义行，character vector（可以是多行）
  extra_note = NULL                # 2026-08-14 新增：单条自由文本，永远追加在最后一行
                                    # （在 extra= 之后），用来放 meta 分析的 I^2、竞争风险的
                                    # sdHR/csHR 提醒、剂量反应的参考剂量说明这类"某一类模块
                                    # 才需要"的脚注，不用为每个领域单独开一个参数
)
```

返回一个用 `"\n"` 分隔多行的字符串，直接传给 `forest_plot(..., footnote = )`。长文本会被
`forest.R` 自动按表格实际宽度换行（见下一节），不用自己手工插入换行符。

**`extra_note=` 和 `extra=` 的区别**：`extra=`（原有参数）接受一个 character vector，每个元素
单独一行，插在"多重比较提醒句"之后；`extra_note=`（2026-08-14 新增）只接受**一条**字符串，
永远追加在 `extra=` 之后，是整份脚注真正的最后一行。两者可以同时用；`extra_note=NULL`（默认）
不追加任何内容，不影响任何现有调用方的产出。

**`n_subgroups > 5` 这个图注提醒阈值，和 `research/phase2/P0-assoc-workflow.md` AW-09 那条
QC 拦截规则的 `subgroups >= 4` 阈值不是同一件事，数值不同是故意的，不是矛盾**：
`build_forest_footnote()` 的 `> 5` 只决定"要不要在图注里追加一句提醒读者考虑多重比较校正"，
是排版层面的措辞开关；AW-09 的 `>= 4` 是 `assoc-workflow` 模块（尚未开发）QC 层的**拦截**
阈值，决定"要不要默认拦下草稿产出、逼用户显式表态要不要开 FDR"。两者服务不同的关卡（前者永远
只是提醒，不拦截任何东西；后者可以真的拦住产出物），触发点不需要对齐——一个亚组数=4 的分析
会被 AW-09 拦下要求用户表态，但图注不会加提醒句（因为还没到 5 个）；这不是 bug。

**`stratifying_note` 句和 P-for-interaction 方法句现在都门控在 `n_subgroups` 上（2026-08-14
修复）：** 只有 `n_subgroups` 被显式传入且为正数时，这两句才会出现（多重比较提醒句本来就已经
门控在 `n_subgroups > 5`，不受影响）。修复前这两句无条件追加——只要 `adjustment_vars` 非空且
`stratifying_note=TRUE`（默认）就加第一句，`p_interaction_method` 只要不是显式给了空文本的
`"custom"` 就加第二句——导致任何不传 `n_subgroups` 的调用方（例如 multi-method/multi-model
预设，没有亚组、没有 P-interaction 列的图）都会在图注里莫名多出两句关于"亚组"和"交互检验"的
话。`propensity-score`（`references/troubleshooting.md` #9）和 `latent-class` 都独立踩过这个
坑，此前都绕开 `build_forest_footnote()` 自己手写图注；现在调用方只要老实传
`n_subgroups = NULL`（默认值，不传亚组数）就会得到干净的图注，不再需要手写绕行。
`assoc-workflow`（本套件唯一的 `subgroup` 预设调用方）在这条代码路径上永远传
`n_subgroups = length(subgroups)` 且该路径只在 `length(subgroups) >= 1` 时才执行，所以这次
修复不改变它的输出。

---

## 5. 尺寸怎么算的（`save_forest()` 为什么不用你猜宽高）

`forestploter::forest()` 返回一个 `gtable`，行高列宽是**固定物理单位**（mm/pt/lines），不是
ggplot 那种按画布自动缩放的相对单位。这意味着：

- `forest()` 自带的 `title=`/`footnote=` 参数画出来的文字是**悬浮标注**，锚定在表格固定位置
  之外，跟你给 `ggsave()` 多大的画布高度**没有关系**——本文件开发过程中实测过，同一个 plot
  对象存成 1.6in 高和 4.0in 高，标题/表格/坐标轴的相对位置像素级一样，只是画布周围多出的
  空白不同，**footnote 和坐标轴刻度文字的重叠完全不会因为画布变大而消失**。
- 所以 `forest_plot()` 根本不用 `forest()` 自己的 `title=`/`footnote=` 参数，而是拿到裸
  `gtable` 后用 `gtable::gtable_add_rows()` 把标题行、脚注行当成表格**真正的行**加进去
  （高度按文字的 `grobHeight()` 现算），这样它们的高度就参与了表格自身的布局账本。
- `save_forest()` 默认使用的宽高，就是这张最终 gtable 的**真实物理尺寸**
  （`grid::convertWidth/Height(sum(p$widths/heights), "in")`）——不是拍脑袋的经验公式，是
  量出来的。正常情况下不需要自己传 `width=`/`height=`；确实需要覆盖时，`save_forest(fp, path,
  width=, height=)` 两个参数直接传英寸数覆盖默认值。

**FIX（2026-08-14，标题顶部被裁切）**：标题行是用 `gtable_add_rows(..., pos = 0)` 插进整张
gtable **最顶上**的——它上面没有别的行，它自己的上边距就是标题文字和画布物理边缘之间**唯一**
的缓冲区（脚注不一样，脚注上面永远还有整张图表本体，天然带着缓冲）。以前这段上边距是固定
4mm，对 `base_size + 3`（标题默认字号，比正文大 3pt）的粗体字不总够——粗体字形的实际墨迹
有时会略微超出字体本身的 metrics 给出的名义高度。现在改成 `max(4, (base_size + 3) * 0.35)`
毫米，随字号放大而放大，且永远不低于原来的 4mm 下限，所以调小 `base_size` 的调用方不会比以前
更紧张，调大的调用方（`base_size > 10`）会按比例拿到更多顶部空间。这条 FIX 只在传了
`title=` 时才有影响，不传 `title=` 的调用方完全不受影响。

---

## 6. 错误码

| 代码 | 触发条件 |
|---|---|
| `MS_MISSING_PACKAGE` | 没装 `forestploter`（>=1.1.4 已实测）或 `gtable` |
| `MS_SCHEMA_MISMATCH` | `effect_table` 缺 `term`/`estimate`/`ci_low`/`ci_high` 中的任一列；或 `preset` 是 multi-model/multi-method 但没有 `panel` 列 |
| `MS_EMPTY_DATA` | `effect_table` 零行 |
| `MS_INVALID_INPUT` | `save_forest()` 收到的不是 `forest_plot()` 返回的 `ms_forest` 对象 |
| `MS_NOTE`（`message()`，非报错） | 缺 `group` 列（退化成平铺列表）；多序列预设里同一 `term` 在不同 `panel` 下 `n_unweighted` 不一致（取第一个 panel 的值）；自动 x 轴范围超过 50 倍宽（提示考虑手动截断） |

---

## 7. 与 effect_table.R 对接（已实测打通）

`skills/_shared/scripts/effect_table.R` 的列名现在就是本文件第 1 节写的正典名字——
`term/level/analysis_id/effect_type/estimate/ci_low/ci_high/p_value/p_adjusted/
n_unweighted/n_events/stratum_var/stratum/...`，直接来自 `P0-assoc-workflow.md` 第 7 节，
和这里的 `ci_low/ci_high/p_value/p_adjusted/n_unweighted/n_events` 是同一套名字，不需要
任何改名桥接就能直接喂给 `forest_plot()`：

```r
source("../../_shared/scripts/effect_table.R")
source("../../_shared/scripts/forest.R")

et <- new_effect_table()
et <- add_effect_rows(et, term = "Overall", analysis_id = "model3", effect_type = "HR",
                      estimate = 1.00, ci_low = 0.94, ci_high = 1.07, n_unweighted = 12588, n_events = 1018)
et <- add_effect_rows(et, term = "<60", analysis_id = "model3", effect_type = "HR",
                      estimate = 1.18, ci_low = 1.05, ci_high = 1.34, n_unweighted = 8312, n_events = 221,
                      stratum_var = "agegrp", stratum = "<60")
et <- add_effect_rows(et, term = ">=60", analysis_id = "model3", effect_type = "HR",
                      estimate = 0.97, ci_low = 0.91, ci_high = 1.05, n_unweighted = 4276, n_events = 797,
                      stratum_var = "agegrp", stratum = ">=60")

et$group <- ifelse(et$stratum_var == "agegrp", "Age, y", NA)
```

**历史备注**：早期版本的 `effect_table.R` 用过一套不同的字面列名（`model`/`lower`/`upper`/
`p`/`p_adj`/`n`/`n_event`），需要靠 `as_forest_input()` 改名才能喂给本文件的 `forest_plot()`。
全套件列名对齐后 `effect_table.R` 直接采用了 P0 §7/本文件的名字，`as_forest_input()` 因此
变成一个不做任何事的透传函数（仅保留供旧调用点向后兼容，标记为 deprecated）——上面的例子
不再需要那一步。

**重要边界**：`effect_table.R` 的 `estimate` 和 `n_unweighted` 是 schema 里的 required 列
（`assert_effect_table()` 会拒绝 `NA`），这是它自己"数字必须自洽"的校验规则；但本文件的
**类别标题行**恰好定义为"没有点估计、只有 P-interaction 的那一行"（第 1 节），两者天然不兼容——
标题行不是一个真实的效应量估计，不该、也不能通过 `add_effect_rows()` 产出。落地做法：标题行
单独拼一个"裸" `data.frame`（只给 `term`/`group`/`p_interaction`，其余留给 `dplyr::bind_rows()`
自动补 `NA`），和 `et` 按行顺序合并：

```r
header <- data.frame(term = "Age, y", group = "Age, y", p_interaction = 0.009,
                     estimate = NA_real_, ci_low = NA_real_, ci_high = NA_real_,
                     stringsAsFactors = FALSE)
et2 <- dplyr::bind_rows(et[et$term == "Overall", ], header, et[et$term != "Overall", ])

fp <- forest_plot(et2, preset = "subgroup", ratio = TRUE,
                  footnote = build_forest_footnote(adjustment_vars = "age, sex", n_subgroups = 1))
save_forest(fp, "figures/subgroup_forest.png")
```

这条链路（`effect_table.R` 构造 → 手工拼标题行 → `forest_plot()`）已经端到端跑通并渲染成功，
不是纸面推演。

---

## 8. 跑测试

```powershell
cd "skills\_shared\tests"
Rscript test_forest.R
```

用 `survival::nafld1`（R 自带数据集，不联网）拟合真实的 Cox 模型（`coxph`）+ LRT 交互检验，
构造三种预设各一张 effect_table，各出一张 PNG 到 `tests/_out/`，并检查两类边界情况
（缺必需列、零行、multi-model 缺 panel 列）都触发对应的 `MS_*` 错误码。全部通过打印
`All checks passed.` 并以状态码 0 退出。
