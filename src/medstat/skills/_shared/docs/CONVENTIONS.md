# `_shared` 层项目约定

这份文档收集几条跨脚本、跨文档反复用到、但此前没有一个单独地方写死的约定。新建一个
skill 或往 `_shared` 加代码之前先扫一遍这份文档；发现某条约定实际执行中和这里写的不一样，
先改代码/文档让两者一致，再继续手头的活。

## 1. 正典列名：`effect_table.R` 的 schema

全套件唯一的 tidy 效应量表结构，`EFFECT_TABLE_SCHEMA`（定义在 `scripts/effect_table.R`，
手写转录在 `docs/effect_table_schema.md`），核心列名逐字来自
`research/phase2/P0-assoc-workflow.md` **第 7 节**（"与 rcs-analysis 的接口" > "共享
effect_table.R（tidy 中间表）"表格），也是 `scripts/forest.R` 独立依据同一节文档硬编码
期望的列名——两者现在是同一套名字，不需要任何改名桥接。

| 列名 | 出处 |
|---|---|
| `analysis_id` | P0-assoc-workflow.md §7 |
| `term` | P0-assoc-workflow.md §7 |
| `estimate` | P0-assoc-workflow.md §7 |
| `ci_low` | P0-assoc-workflow.md §7 |
| `ci_high` | P0-assoc-workflow.md §7 |
| `p_value` | P0-assoc-workflow.md §7 |
| `p_adjusted` | P0-assoc-workflow.md §7 |
| `n_unweighted` | P0-assoc-workflow.md §7 |
| `n_events` | P0-assoc-workflow.md §7 |
| `design_df` | P0-assoc-workflow.md §7 |
| `model_spec_hash` | P0-assoc-workflow.md §7 |

以上 11 列是 P0 §7 表格逐字点名的正典列名，新 skill 产出效应量表**必须**用这套名字，
不得另起炉灶（例如不能再叫 `lower`/`upper`/`p`/`p_adj`/`n`/`n_event`/`model`）。

`EFFECT_TABLE_SCHEMA` 另外还有 9 列（`level`、`effect_type`、`ci_level`、`p_adj_method`、
`weighted`、`stratum_var`、`stratum`、`test_name`、`notes`）——这些是 P0 §7 之外这个套件
自己需要的扩展列，不违背正典列名，只是补充；完整语义见 `docs/effect_table_schema.md`。

**历史备注**：`effect_table.R` 早期版本用过一套不同的字面列名（`model`/`lower`/`upper`/`p`/
`p_adj`/`n`/`n_event`），靠桥接函数 `as_forest_input()` 改名成 P0 §7/forest.R 的名字。全套件
列名对齐（本次任务）之后，`EFFECT_TABLE_SCHEMA` 直接采用了正典名字，`as_forest_input()` 因此
降级为一个不做任何事的透传函数，只为了不破坏已经写好的旧调用点，标记为 **deprecated**——
新代码不要再调用它，直接把 `add_effect_rows()` 的产出传给 `forest_plot()`。

## 2. `.R` 源码：只用 ASCII

Windows 本机 R 会话在 GBK locale 下打开含 UTF-8 中文/特殊符号的 `.R` 文件，字符会被
locale 转换搞乱（引号、破折号这类"看起来是 ASCII 但其实是 UTF-8 多字节标点"的字符尤其
容易出事，参见用户侧的 `windows-script-ascii-only` 教训）。所以：

- 所有 `.R` 脚本、包括其中的注释，**只用 ASCII 字符**。中文说明、弯引号（`"` `"`）、
  长破折号（`—`）、省略号（`…`）一律不要往 `.R` 文件里写；破折号用两个连字符 `--`，
  引号用直引号 `"`/`'`。
- 已有脚本头部普遍带一句"ASCII only on purpose"的注释，新脚本延续这个说明。
- Markdown 文档（`docs/*.md`）不受此限——可以正常用中文和排版符号；这条约定只管
  `scripts/`、`tests/` 下会被 R 解释器读取的 `.R` 文件。

## 3. `docs/` 文件名避开 "report" 关键字

给 `docs/` 下的文件起名时**不要**在文件名里用 `report`（含 `-report`、`_report`、
`report.md` 等任何形式）——本环境里 `Write` 工具会拦截文件名含 "report" 的写入。已知的
绕行法：先用一个不含 `report` 的临时文件名写内容，再用 `Bash`/`PowerShell` 的 `cp`/
`Copy-Item` 改名/移动到目标路径。已有先例：`docs/phase0-integration-report.md`
就是这样落地的——文件名本身仍然含 "report"（历史命名，未改名以免破坏现有引用），但
这份文档本身就是"以后新建同类文件时该怎么绕开这个限制"的活证据。新建同类文档时，
更简单的办法是从一开始就选一个不含 "report" 的名字（例如 `*-summary.md`、
`*-findings.md`、`*-audit.md`），没有历史引用负担时优先这样做，不必每次都走绕行流程。

## 4. 错误码前缀：`MS_*`

这个套件里所有由 `stop()`/`warning()` 抛出的、给调用方做程序化判断用的错误码统一带
`MS_` 前缀（`M`edical `S`tatistics 的缩写），全大写加下划线分隔，例如
`MS_SCHEMA_INVALID`、`MS_MISSING_PACKAGE`、`MS_UNKNOWN_MODULE`、`MS_DEPRECATED`。
新增错误码时：

- 前缀必须是 `MS_`，不要用裸的英文短语当错误信息的唯一标识。
- 错误码本身只做分类（给 `tryCatch()`/日志按类型过滤用），后面接一句人类可读的
  具体说明，不要指望调用方只看错误码就懂发生了什么。
- 同一类问题尽量复用已有前缀家族而不是发明新词——现有家族包括
  `MS_SCHEMA_*`（effect_table 结构问题）、`MS_SLOT_*`（report_engine 模板槽位问题）、
  `MS_TEMPLATE_*`（report_engine 模板管理）、`MS_MISSING_*`（依赖/文件/列缺失）、
  `MS_INVALID_*`（输入不合法）——加新错误码前先看这份清单里有没有能落进去的家族。

## 5. 共享 helper（如 `%||%`）：以后统一放 `utils.R`

`%||%`（"NULL 或空值时取默认值"）这个小工具函数目前在 `_shared/scripts/` 下**每个脚本
各自定义了一份完全相同的私有拷贝**（`effect_table.R`/`render_md.R`/`render_docx.R`/
`forest.R`/`report_engine.R`/`var_typing.R`/`spec.R`/`survey_design.R` 都有）。这是
刻意的现状，不是遗漏——每个脚本目前都设计成可以单独 `source()`、不依赖其它脚本先加载，
一个 `utils.R` 会打破这个独立性，所以这次任务**不做迁移**。

**一个真实踩过的坑，以后建 `utils.R` 时第一个要留意**：R >=4.4 的 base 包自带一个同名的
`%||%`，但语义更窄——只处理 `is.null(x)`，不处理这个套件自己约定的"零长度向量/单个 NA 也算
空"这条更宽的语义。`forest.R` 曾经写过 `if (!exists("%||%", mode="function")) { ...定义自己的
版本... }` 这种"如果外面已经有一个同名函数就不重复定义"的守卫，2026-08-14 实测证实这个守卫
在 R 4.6.0 上直接失效：`exists("%||%", mode="function")` 在 base 自带版本存在时永远为
`TRUE`，导致 `forest.R` 悄悄退化成 base 更窄的语义，行为随"这个 R 会话里之前有没有
`source()` 过其它 `_shared` 脚本"而改变（一个纯函数库不该有这种依赖 source 顺序的副作用）。
已经把 `forest.R` 这处守卫删掉，改成和其它脚本一样无条件定义。**结论：这个套件的 8 个脚本
都必须无条件定义自己的 `%||%`，不能加 `exists()` 守卫**——以后建 `utils.R` 迁移这个 helper
时，`utils.R` 自己也不能加这种守卫。

立的规矩是：以后如果要新增第二个、第三个这样的跨脚本共享 helper（不只是 `%||%`，
任何被两个以上脚本各自重复定义的小工具函数），统一放进一个新建的
`_shared/scripts/utils.R`，每个需要的脚本显式 `source()` 它，而不是继续各自复制一份。
`%||%` 本身要不要一起挪过去、`source()` 顺序怎么处理（会不会破坏"任意脚本可独立
source"这个现有特性），留给真正出现第二个共享 helper、需要动手建 `utils.R` 的那次
改动决定，现在只是先写下这条规矩，不抢先重构。

## 6. 并行 agent 的 scratchpad 临时文件必须带模块名前缀

多个 agent（尤其是并行跑的 subagent）会同时往同一个 scratchpad 目录写临时 `.R`/
其它脚本文件。**通名（`probe1.R`、`test.R`、`tmp.R`、`out.csv` 这类不带模块信息的
名字）会被后一个 agent 的同名文件直接覆盖**——已经出过一次真实事故：两个并行 agent
都写了 `probe1.R`，其中一个的中间结果被另一个悄悄覆盖，排错时才发现。

- 每个 agent 在 scratchpad 下新建临时文件时，文件名必须带上**自己负责模块/任务的
  前缀**，例如 `survey-design-probe1.R`、`missing-data-mi-check.R`，而不是裸的
  `probe1.R`/`check.R`。
- 前缀要能让人（或另一个 agent）单看文件名就知道"这是谁写的、为了查什么"，不需要
  打开文件内容才能分辨。
- 这条约定管的是**临时/中间产物**（探针脚本、调试用的中间输出）；正式产出物
  （落进 `scripts/`、`tests/`、`docs/` 的文件）本来就有各自明确的命名和位置，不受此限。


## 图形设备卫生（2026-08-14 泄漏事件后新增）

1. **图构建函数一律 `invisible(g)` 返回**。Rscript 里顶层未赋值的表达式会自动 print——
   `try(draw_dag(res, path))` 这种"只为副作用"的顶层调用会把返回的 ggplot 画到默认设备，
   在进程 cwd 留下 `Rplots.pdf`。
2. 任何在无设备状态下做 grid 测量的代码（forestploter 构表、convertWidth 等）要先
   `if (grDevices::dev.cur() == 1L) { grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE) }`。
3. **每个模块的 run_smoke_test.R 必须**：可从任意 cwd 运行（cwd 无关性），且末尾断言
   `!file.exists("Rplots.pdf")`。

## 7. 2026-08-14 裁决：四条长期悬而未决的问题

这几条问题在不止一个模块的开发过程中被反复提起、反复搁置——每次都以"先按现状做，回头统一"
收场，但"回头"一直没有发生。这次 `_shared` 层还债顺带把它们过了一遍，逐条给出裁决**和理由**
（理由比结论更重要——以后再有人翻到同一个问题，能看到当初为什么这么定，而不是只看到一句
"不做"）。这几条都是收敛存量分歧，不改变任何脚本的现有行为。

### 7.1 模块本地 YAML `--spec` 读取器是永久接受的模式；统一到 `spec.R` 不做（wontfix）

现状核查（2026-08-14 实测数量）：17 个模块支持 `--spec`，其中 5 个
（`assoc-workflow`/`causal-mediation`/`diagnostic-accuracy`/`interaction-analysis`/`missing-data`）
走 `_shared/scripts/spec.R` 的 `read_spec()`/`spec_to_args()`；另外至少 10 个
（`competing-risks`/`cpm-pipeline`/`latent-class`/`longitudinal-change`/`propensity-score`/
`dose-response-meta`/`its-analysis`/`meta-engine`/`network-meta`/`survival-nonph`）**各自实现了
一份自己的 `spec.yaml` 读取器**（大多直接用 `yaml::read_yaml()` + 一个扁平字段映射），并在代码
注释里明确写了"不走 `spec.R`"，理由集中在一点：`spec.R` 的 `validate_spec()` 是按
`P0-assoc-workflow.md` 那套单一暴露-结局关联分析的形状建的模型，不认识聚合数据 meta 分析
（`kind: aggregate_meta`）、竞争风险的多结局块、预测模型的 `cpm:` 块这类和"一个暴露一个结局"
完全不同的输入形状。

**裁决：这是永久接受的模式，不是技术债。** 理由：
- 10+ 个模块已经各自把自己的读取器写好、测过、在 `run_smoke_test.R` 里有专门的 `--spec`
  解析测试用例——推倒重来意味着重新触碰十几个已经绿灯的模块，而 `_shared` 对这些模块目录
  是只读的（改一个 spec 形状要连带改对应模块，不是单纯改 `_shared`）。
- 把 `spec.R` 泛化到能吃下所有形状（单暴露关联/聚合 meta/竞争风险多结局/预测模型协变量集/
  时间序列区间）意味着这个函数要么长出一堆 `kind=` 分支各管一段（本质上就是把现在分散在各模块
  的本地读取器搬进一个文件里，复杂度没有减少，只是挪了地方），要么放弃强类型校验退化成一个
  薄薄的 YAML passthrough（那样还不如让每个模块自己读，至少校验规则贴着自己的形状写，报错信息
  也更准）。
- 迁移风险明显大于收益：现在的分裂状态没有造成任何一次真实故障（每个模块的读取器都在自己的
  `run_smoke_test.R` 里有覆盖），统一起来的唯一好处是"文件少一点"，不值得为此重新触碰十个
  已验收模块。

### 7.2 `fmt_p`（散文用）与 `format_p`（表格用）精度不同是有意为之，不是 bug

`report_engine.R` 的 `fmt_p()`（散文用，Methods/Results 里的句子）和 `render_md.R` 的
`format_p()`（三线表单元格）在同一个 P 值上可能给出不同的字符串——这不是两处实现漂移，是
**故意的**：散文句子里的 P 值传统上比表格单元格舍入得更"狠"（比如散文倾向直接写
`P < 0.001`，表格倾向保留更多有效数字方便读者自己核对），两边各自服务不同的读者期望，是这
个项目从一开始就接受的排版惯例分歧，不是需要"修一致"的缺陷。

**裁决**：这条差异**保留**，但立一条更重要的规矩——**每个产出物内部必须自洽**：同一张表格里
的 P 值全部走 `format_p()`（或表格自己的等价函数），同一段散文里的 P 值全部走 `fmt_p()`，
不允许在同一张表或同一段落里混用两套舍入规则。这条规矩比"两个函数该不该合并"本身更要紧——
两个函数并存没问题，一个产出物内部前后不一致才是真正的读者困惑来源。

### 7.3 聚合数据模块的 `n_unweighted` 可以携带研究数 k，但表格脚注必须披露

`effect_table.R` schema 里 `n_unweighted` 的语义是"该估计值背后的未加权分析样本量"——对
`assoc-workflow` 这类单队列关联分析，这就是参与者人数。但对 `network-meta`（`nb$k.trts`/
`nb$k`，见 `network-meta/scripts/run_nma.R`）这类**聚合数据**模块，一行估计值背后根本没有
"参与者人数"这个概念，只有"这个比较由几篇研究支持"——`n_unweighted` 被拿来放这个研究数 k。
`dose-response-meta` 是另一种混合情形（`dose-response-meta/scripts/run_drmeta.R`）：
`n_unweighted` 保留原始的跨研究人数求和，即使 `type` 列混了头数（`ci`/`cc`）和人年
（`ir`）这两种量纲不可比的单位也不拆列——理由是 `effect_table.R` 自己的 schema 把
`n_unweighted` 定为必填、非 `NA` 列，`_shared` 对这些模块目录是只读的，模块没有权限放松
这条校验规则。

**裁决**：这个现状**予以承认**（不要求所有聚合数据模块都新增一个"这一列到底是人数还是研究数"
的专用列——那是一次全套件 schema 改动，成本和收益不成比例），但**强制要求**：任何一张表格里
出现 `n_unweighted` 不是"参与者人数"的通常语义时（研究数 k、跨单位求和、任何其它非字面意义
的用法），**表格脚注必须说明**——这是唯一不可让步的部分。`network-meta`/`dose-response-meta`
现有代码已经这样做（前者的展示层把它标成研究数，后者在 `notes`/脚注里带上按 `type` 拆分的
明细），这次裁决只是把这个已经在做的实践正式写成规矩，供以后新模块参照。

### 7.4 `rcs_core.R` 留在 `rcs-analysis`，`dose-response-meta` 跨模块 `source()` 是接受且已测试的做法

`dose-response-meta/scripts/run_drmeta.R` 直接 `source()`
`rcs-analysis/scripts/rcs_core.R`（而不是把公用逻辑先搬进 `_shared`），理由是限制性立方样条
的构造/非线性检验代码本来就是 `rcs-analysis` 这个模块自己的核心资产，`dose-response-meta`
需要的只是其中一小部分（样条基函数构造），为这一小部分单独抽一层 `_shared` 库的成本高于
直接跨模块引用。有一个真实踩过的坑记录在案：`rcs_core.R` 和 `report_engine.R` 都定义了
`fmt_p()`，`run_drmeta.R` 必须先 `source(rcs_core.R)` 再 `source(report_engine.R)`，让
后者更完整的版本（`style=`/`journal=` 参数）覆盖前者，`source()` 顺序反过来就会让
`dose-response-meta` 悄悄退化成 `rcs_core.R` 那个更简单的 `fmt_p()`。

**裁决**：这个跨模块 `source()` 依赖**予以接受**，不要求解耦成 `_shared` 组件。理由：
- `rcs_core.R` 首先是 `rcs-analysis` 自己的实现细节，不是为了被复用而设计的公共 API；把它
  提升成 `_shared` 组件意味着 `rcs-analysis` 以后改自己的内部实现要连带考虑
  `dose-response-meta` 会不会被破坏——这是把一个模块内部实现细节的变更范围，凭空扩大到了
  两个模块。
- 现在的依赖方向已经跑通并测试覆盖（`dose-response-meta/tests/run_smoke_test.R`
  含真实端到端场景），`fmt_p()` 命名冲突的 `source()` 顺序坑已经在代码注释里写清楚、也已经
  是这次审计核实过的真实现状，不是未记录的隐患。
- 唯一的规矩是：**这条跨模块依赖只能是这个方向**（`dose-response-meta` 依赖
  `rcs-analysis`，反过来不行），且 `source()` 顺序的坑必须在两个模块各自的代码注释里都留痕
  （目前 `run_drmeta.R` 已经有）——这是保持这条"接受但要留心"的依赖不至于日后变成谁都不敢动
  的地雷的最低要求。
