# 统一分析规格文件（spec.yaml）字段定义

> 依据：`research/landscape/ROADMAP.md` §4.4。
> 解析/校验/翻译实现：`../scripts/spec.R`（`read_spec()` / `spec_to_args()`）。
> 示例：`example_spec.yaml`。

## 设计原则（先说结论）

**一份 spec 驱动多个模块 ⇒ 协变量集与 design 对象天然一致 ⇒ 从机制上消灭
"图和表来自不同模型"这一类最难查的错误。**

具体机制：`assoc-workflow` 画森林图用的 Model 3、`rcs-analysis` 画剂量反应曲线用的协变量、
`causal-mediation` 调整的协变量集，如果来自三份手写的 CLI 调用，三次输入错一次都不会报错——
调整集悄悄漂移是"看不见的错"。让三个模块都从同一个 `spec.yaml` 的 `models.model3` 读取协变量，
使用户改一处、三个产出同步变、且不可能出现"表里 adjust 了 age 图里没 adjust"这种事。

这也是 RCS 的 SKILL.md 已经列为硬规则的做法（"数字自洽：同一模型喂所有产出"）在多模块层面的推广。

`spec.R` 不是模块的替代品，是模块的**共同输入层**：`read_spec()` 解析并校验一次，
`spec_to_args(spec, module)` 把同一份规格翻译成每个模块自己的 CLI 参数向量，模块本身
（如 `run_rcs.R`）完全不知道 spec 的存在——它只认识 `--exposure`/`--covars` 这些参数。
这保证了模块可以继续独立于 spec 被直接调用（调试、单元测试都更简单），spec 只是一层可选的
"批量正确性保障"，不是强依赖。

## 顶层字段一览

```yaml
data: nhanes_2011_2018.csv
id: SEQN
survey: {weights: WTMEC8YR, strata: SDMVSTRA, psu: SDMVPSU, cycles: 4, nest: true}
exposure: {var: bmi, type: continuous, transform: none, quantiles: 4, ref: median}
outcome:  {var: mortstat, type: cox, time: permth_exm, event: 1}
models:
  model1: []
  model2: [age, sex, race]
  model3: [age, sex, race, smoke, alcohol, pa, htn, dm, egfr]
subgroups: [agegrp, sex, race, smoke]
mediators: [crp, hba1c]
sensitivity: [cc_vs_mi, trim_1_99, exclude_early_events, evalue, fdr]
rcs: {knots: 4, trunc: [0.01, 0.99], threshold: auto}
output: {outdir: out/, prefix: run1, lang: en, seed: 20250813}
```

字段可以分批出现——一开始只写 `data`/`exposure`/`outcome` 也能通过校验并跑 RCS；
`models`/`subgroups`/`mediators` 是后续模块（`assoc-workflow`/`interaction-analysis`/
`causal-mediation`）上线后才会被消费，现在写了也不影响 `rcs-analysis`。

## 字段详细定义

### `data`（必填，字符串）

CSV 或 `.rds` 文件路径。相对路径按 spec 文件所在目录解析（不是当前工作目录），
这样 spec 可以从任何目录被调用而不改变含义。

**消费方**：全部模块（数据加载第一步）。

### `id`（可选，字符串）

参与者唯一标识列名（如 NHANES 的 `SEQN`）。当前 RCS 引擎不使用它，但
`propensity-score`（匹配后对照）、`missing-data`（插补前后核对行数）、
`causal-mediation`（中介 bootstrap 重抽样）需要稳定 ID。

**消费方**：propensity-score / missing-data / causal-mediation（均未上线）。

### `survey`（可选，对象）

| 子字段 | 类型 | 说明 |
|---|---|---|
| `weights` | 字符串 | 抽样权重列名。传给 `--weights` |
| `strata` | 字符串 | 分层变量列名。传给 `--svy-strata`，触发复杂抽样估计 |
| `psu` | 字符串 | 初级抽样单元（聚类）列名。传给 `--svy-psu` |
| `cycles` | 整数 | 合并的 NHANES 周期数，用于权重除法系数（本字段目前只做文档记录，
  真正的除法逻辑在 `survey-design` 模块的 `survey_design.R` 里，未上线前不参与 `spec_to_args` 翻译） |
| `nest` | 布尔 | 是否 `nest=TRUE`（PSU 编号在跨层不唯一时必须开启）。同上，暂只记录 |

不填 `survey` 等价于非加权分析——所有消费模块都要能在它缺失时退化为普通模型。

**消费方**：survey-design（真正的构造逻辑）、baseline-table、assoc-workflow、
trend-analysis、missing-data、competing-risks、causal-mediation、`rcs-analysis`
（已上线，`weights`/`strata`/`psu` 三项已实测对应 `run_rcs.R` 的
`--weights`/`--svy-strata`/`--svy-psu`）。

### `exposure`（必填，对象）

| 子字段 | 类型 | 说明 |
|---|---|---|
| `var` | 字符串，必填 | 暴露变量列名 |
| `type` | `continuous`\|`categorical`，默认 `continuous` | 连续暴露走 RCS/趋势检验；分类暴露走分位数分组表 |
| `transform` | `none`\|`log`\|`quantile`，默认 `none` | 建模前变换 |
| `quantiles` | 整数，默认 4 | 分位数分组的组数（Q1–Q4 是 4） |
| `ref` | 字符串或数值，默认 `median` | 参照水平；数值型直接传给 `--ref`，字符串 `median`/`min` 等由各模块自行解释 |

**消费方**：`rcs-analysis`（已上线：`var`→`--exposure`，`ref` 若为数值→`--ref`）、
assoc-workflow（`quantiles`/`transform` 驱动分位数表）、trend-analysis。

### `outcome`（必填，对象）

| 子字段 | 类型 | 说明 |
|---|---|---|
| `var` | 字符串，必填 | 结局列名（Cox/logistic 用事件指示变量，linear/poisson 用数值结局） |
| `type` | `cox`\|`logistic`\|`linear`\|`poisson`，必填 | 直接对应 `run_rcs.R` 的 `--model`，四个取值经与 `rcs_core.R:fit_rcs()` 的 `model` 形参核对一致 |
| `time` | 字符串，`type: cox` 时必填 | 随访时间列名，传给 `--time` |
| `event` | 数值，默认 1 | 事件编码（当结局列不是 0/1 而是多分类时说明哪个值算事件；当前 RCS 引擎不使用，为 `competing-risks` 预留） |

**消费方**：全部建模类模块；`rcs-analysis` 已上线（`var`→`--outcome`，`type`→`--model`，`time`→`--time`）。

### `models`（可选，对象，键名固定为 `model1`/`model2`/`model3`）

三个递进调整层级，每层可以是**两种形态之一**（`read_spec()` 都接受，`spec_to_args()` 都能
正确抽出协变量清单）：

- **纯数组形式**（`research/landscape/ROADMAP.md` §4.4 的原始约定）：协变量名的字符串数组，
  可以为空数组 `[]`（代表不调整/单纯 Model 1）：
  ```yaml
  models:
    model1: []
    model2: [age, sex, race]
  ```
- **映射形式**（`research/phase2/P0-assoc-workflow.md` §7 的实际约定，AW-06 QC 规则需要这个
  形态才有地方放 `rationale`）：
  ```yaml
  models:
    model1: {covars: [], rationale: "crude"}
    model2: {covars: [age, sex, race], rationale: "Tier 2: core sociodemographic confounders"}
  ```
  映射形式只认 `covars`（必须是字符串数组）和 `rationale`（可选，单个字符串）两个子键，出现
  其它子键会被拒绝（`MS_INVALID_SPEC`）。

**这两种形态曾经是两份 P0 报告互相矛盾的历史遗留**（ROADMAP §4.4 的示例是纯数组，
P0-assoc-workflow.md §7 引用同一段"共享 spec.yaml"却写成了映射形式，且该报告 §10 MUST 第 1
条明确要求 `models.model1/2/3.covars`）——2026-08-14 裁决：两种形态都支持，纯数组形式仍然是
最简单的写法（不需要 `rationale` 时用它），映射形式是 AW-06 规则（"每层调整集需要一句理由"）
真正落地时唯一能挂 `rationale` 的地方，两者不是互斥的"对/错"关系。

这是 NHANES 论文最通行的呈现范式（未调整 → 部分调整 → 完全调整），`assoc-workflow` 的三列
效应量表直接对应这三层。

**消费方**：assoc-workflow（三列表格逐层消费）、`rcs-analysis`（默认取 `model3` 作为
`--covars`，因为剂量反应曲线通常报"完全调整"曲线；可用 `spec_to_args(..., model_tier="model2")`
改取其他层）、causal-mediation（调整集通常与 `model3` 一致）。

若 spec 未写 `models`，`spec_to_args` 对 `rcs` 模块返回空的 `--covars`（不报错——RCS 允许无协变量
的单变量曲线，这是合法用法，不是遗漏）。

### `subgroups`（可选，字符串数组）

用于亚组森林图和 P for interaction 的分层变量列表。

**消费方**：assoc-workflow（森林图分层）、interaction-analysis（LRT 交互检验遍历这个列表）。

### `mediators`（可选，字符串数组）

候选中介变量列表，支持多个中介并列比较。

**消费方**：causal-mediation。

### `sensitivity`（可选，字符串数组，取自枚举）

| token | 含义 |
|---|---|
| `cc_vs_mi` | 完全案例分析 vs 多重插补对照 |
| `trim_1_99` | 按暴露 1st/99th 百分位截尾后重跑 |
| `exclude_early_events` | 剔除随访早期事件（排除反向因果/亚临床疾病） |
| `evalue` | 附加 E-value 未测混杂敏感性 |
| `fdr` | 对多重比较结果附加 BH-FDR 校正列（**默认不启用**，须显式列在这里；
  按项目守则"惯例与方法学理想冲突时默认输出惯例"，朴素 P 值是默认产出，FDR 是可选开关） |

不认识的 token 目前只被忽略（未上线的模块尚不消费），`read_spec()` 不会因未知 token 报错，
避免"先写 spec、模块还没上线"这个正常开发顺序被规格校验挡住。

**消费方**：assoc-workflow、missing-data、`_shared/p_adjust.R`（`fdr` 开关）、`_shared/evalue.R`（`evalue` 开关）。

### `rcs`（可选，对象，模块专属覆盖块）

不是所有模块专属参数都值得升到顶层公共字段——那样 spec 会为一个模块的细节膨胀。
约定：模块专属、其他模块不消费的参数放进以模块名命名的顶层块，如 `rcs:`。

| 子字段 | 对应 `run_rcs.R` 参数 |
|---|---|
| `knots` | `--knots` |
| `knot_values` | `--knot-values` |
| `trunc` | `--trunc`（写成两元素数组 `[0.01, 0.99]`） |
| `threshold` | `--threshold` |
| `boot` | `--boot` |

**消费方**：仅 `rcs-analysis`。未来 `assoc-workflow` 若有专属细节参数，同理开 `assoc:` 块，
不污染公共字段区。

### `output`（可选，对象）

| 子字段 | 说明 |
|---|---|
| `outdir` | 输出目录，各模块 `--outdir` |
| `prefix` | 文件名前缀，各模块 `--prefix` |
| `lang` | `en`\|`cn`\|`both`，各模块 `--lang` |
| `seed` | 随机种子，各模块 `--seed` |

**消费方**：全部模块（CLI 收尾参数，与统计逻辑无关，纯输出格式）。

## 校验规则（`read_spec()` 强制执行）

1. 文件必须存在且是合法 YAML（否则 `MS_FILE_NOT_FOUND` / `MS_YAML_PARSE_ERROR`）。
2. `data`、`exposure.var`、`outcome.var`、`outcome.type` 必须存在（否则 `MS_INVALID_SPEC`）。
3. `outcome.type` 必须属于 `cox`/`logistic`/`linear`/`poisson`（否则 `MS_INVALID_SPEC`）。
4. `outcome.type == "cox"` 时 `outcome.time` 必须存在（否则 `MS_INVALID_SPEC`）。
5. `models.model1`/`model2`/`model3`（若出现）必须是纯数组形式（字符串数组，见上面"两种形态"）
   或映射形式（`{covars: [...], rationale: ...}`），不能是标量数字或混了非字符串元素的数组
   （如 `model2: [age, 3]`）。**诚实说明这条校验实际能堵住什么、堵不住什么**（2026-08-14 之前
   这里的措辞过度承诺过）：YAML 解析后，`model2: age`（漏了方括号的常见笔误）和
   `model2: [age]`（正确的单协变量写法）产生**完全相同**的长度为 1 的字符串向量，R 层面
   无法区分这两种输入，所以这个具体笔误**堵不住**、也不该假装堵得住。真正能被这条规则拦下的
   是数字/逻辑标量（`model2: 3`）和混合类型数组（`model2: [age, 3]`）——这两种情况解析后
   会带上非字符串的元素或变成非字符向量，才有信号可以区分。

校验**不**检查 `data` 指向的文件是否存在、`exposure.var`/`outcome.var` 是否在该文件的列名里——
那是运行期（各模块自己 `read.csv` 之后）该做的事，spec 解析阶段没有加载数据，不该在这里假装能查。

## 未知字段校验（`read_spec()` 强制执行）

`validate_spec()` 对顶层字段和 `survey`/`exposure`/`outcome`/`rcs`/`output` 的子字段都做白名单
校验——出现一个不认识的键会被拒绝（`MS_INVALID_SPEC`），而不是像早期版本那样静默忽略。这条规则
的动机是一个真实发生过的失效模式：把 `survey.weights` 拼成 `survey.weight`（少一个 s）曾经
完全不报错，`spec_to_args()` 悄悄产出一份**不带 `--weights` 参数**的 CLI 调用，下游模块因此
跑成了未加权分析，且没有任何地方报错——这类"合法但没人要的字段"远比"完全非法的 YAML"危险，
因为后者至少会在 `MS_YAML_PARSE_ERROR` 处显眼地失败。

错误信息会给出最接近的已知键名建议（如 "unknown key 'survey.weight'. Did you mean 'weights'?"），
按编辑距离匹配，不保证总能猜对，但能省掉大多数手误的排查时间。

## 与 rcs-analysis 的参数名映射（已实测核对）

`spec_to_args(spec, module = "rcs")` 产出的键，逐一对应 `run_rcs.R --help` 打印的真实参数名
（核对方式：`tests/test_spec.R` 读取两边并断言集合一致，测试是只读比对，不改 rcs-analysis 任何文件）：

| spec 字段 | CLI 参数 |
|---|---|
| `data` | `--data` |
| `exposure.var` | `--exposure` |
| `outcome.var` | `--outcome` |
| `outcome.type` | `--model` |
| `outcome.time`（cox 时） | `--time` |
| `models.model3`（或 `model_tier=` 指定的层） | `--covars` |
| `exposure.ref`（数值时） | `--ref` |
| `survey.weights` | `--weights` |
| `survey.strata` | `--svy-strata` |
| `survey.psu` | `--svy-psu` |
| `rcs.knots` | `--knots` |
| `rcs.knot_values` | `--knot-values` |
| `rcs.trunc` | `--trunc` |
| `rcs.threshold` | `--threshold` |
| `rcs.boot` | `--boot` |
| `output.outdir` | `--outdir` |
| `output.prefix` | `--prefix` |
| `output.lang` | `--lang` |
| `output.seed` | `--seed` |

## 已知限制 / 未决问题

- `models` 只支持三层固定命名（`model1`/`model2`/`model3`）。若某篇论文需要 Model 4，
  目前的解法是把它塞进 `model3` 或在该模块的 CLI 直接加 `--covars` 覆盖——三层是 NHANES
  论文最通行的呈现范式，不为极少数场景加第四个键名，保持 schema 稳定。
- `survey.cycles`/`survey.nest` 目前只做文档记录，尚未接入 `spec_to_args`；`rcs-analysis`
  当前也不需要这两个字段（它接收现成的 `weights`/`strata`/`psu` 列名，合并周期与 nest
  逻辑假定已经在数据准备阶段做完）。**更新（`survey_design.R` 已交付后）**：`survey-design`
  模块本身已经上线，但它是一个纯 R 库（`build_design(weights=, svy_strata=, svy_psu=,
  svy_nest=, cycle_var=, ...)`），不是 `rcs-analysis` 那种 Rscript-CLI 形态，所以"消费方
  上线后回来给 `spec_to_args()` 加 `--cycle-var`/`--nest`"这个原先的假设不再成立。未来
  真正消费 `spec.yaml` + `survey_design.R` 的模块（大概率是 `assoc-workflow` 或
  `trend-analysis`）到时候二选一：（a）扩展 `spec_to_args()`，让它也能吐出一份 CLI 参数
  向量；或者（b）跳过 `spec_to_args()`，直接在 R 里读 `spec$survey$cycles`/
  `spec$survey$nest` 等字段传给 `build_design()`——`spec_to_args()` 的设计定位本来就是
  "翻译成某个 CLI 入口脚本的参数向量"，纯 R 库大概率用不上这一层。具体选哪条路径留给
  第一个真正消费方设计时再定，现在不预设 CLI 翻译这条路（详见
  `docs/phase0-integration-report.md` §5.2 第 2 条 / §6 第 1 条）。
- `spec_to_args()` 目前只实现 `module = "rcs"` 的完整翻译。其余模块（`baseline`/`assoc`/
  `trend`/...）尚未上线，调用时会报 `MS_UNKNOWN_MODULE` 并给出当前支持的模块列表，
  不会静默返回空向量。
