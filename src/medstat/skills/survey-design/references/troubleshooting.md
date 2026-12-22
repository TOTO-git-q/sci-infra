# 故障排查 · Troubleshooting

`survey-design` 引擎本身（`build_design`/`safe_domain`/`audit_design`/`weight_advisor`）住在
`_shared/scripts/survey_design.R`，这个 skill 的 `scripts/run_survey_audit.R` 只是 CLI 壳 +
Methods 草稿渲染。排障先看这个错误来自哪一层——`MS_*` 错误码两边共用同一个前缀，看错误信息
本身能不能定位到"CLI 参数问题"还是"设计构造/审计问题"。

## 0. 30 秒分诊表

| 症状 | 去哪节 |
|---|---|
| `Execution halted` 前有一行 `MS_INVALID_PARAMETER`/`MS_MISSING_COLUMNS` | §1 |
| `MS_CYCLE_FORBIDDEN_SPLIT` / `MS_CYCLE_SPAN_UNKNOWN` | §2 |
| 审计报告里某个字段是 `WARN`/`FAIL`，不确定是不是真问题 | §3 |
| `n_weighted`/`implied_population_total`/`deff_table` 变成 `NA` 但状态却是别的 | §4 |
| lonely PSU 敏感性表只有部分 SE 是 `NA` | §4 |
| `_design_audit.md` 里某个字段打印出字面量 `NULL` | §5（已知的共享层小毛病，非本模块 bug） |
| 想核对某个数字是不是引擎算错了 | §6 |
| `MS_UNKNOWN_ARGUMENT` | §1（拼错的 flag，如 `--domian`/`--svy-strat`，或多余的裸词参数） |
| `MS_INVALID_WEIGHT` | §1（权重列全零/全 NA/有负数/不是数值列） |
| `MS_EMPTY_DOMAIN` | §1（`--domain`/`--complete-vars` 命中 0 行） |
| `weight_lcd_crosscheck` 是 WARN/FAIL | §3（`--advise-weight-vars` 的推荐权重和 `--weights` 不一致，或某变量没有任何权重能完整覆盖） |

## 1. CLI 参数层报错（`run_survey_audit.R` 自己抛的）

| 错误 | 触发条件 / 修法 |
|---|---|
| `--data 和 --mi-object 不能同传` | 二选一：单一数据框走 `--data`，多重插补走 `--mi-object`。这不是随意的限制——design 必须建在每份插补集内部（Sec 5），混用两条路径会破坏这个顺序。 |
| `一个 --data 或 --mi-object 是必须的` | 至少给一个数据入口。 |
| `--weights 是必须的` | 没有默认权重；先跑 `--advise-weight-vars` 拿 `weight_advisor()` 的建议再决定传什么。 |
| `MS_UNKNOWN_ARGUMENT` | flag 拼错了（如 `--domian`、`--svy-strat`），或命令行里有一个没跟在 `--flag` 后面的裸词。`--help` 看完整 flag 列表；这不是"忽略未知参数"的宽松模式——引擎故意不接受拼错的 flag 悄悄跑成别的 scope。 |
| `MS_INVALID_WEIGHT` | `--weights` 指的那一列全部是 0、全部是 NA、含负数、或不是数值列——这些都不是可用的抽样权重，引擎在 `build_design()` 之前就拒绝，不会跑出一份 PASS/WARN 报告让你误以为设计是好的。 |
| `MS_EMPTY_DOMAIN` | `--domain`/`--complete-vars` 命中 0 行数据——检查表达式/变量名是不是打错了，或传错了数据集。 |
| `--no-nest 需要 --nest-reason` | 关掉 `nest=TRUE` 是一个真实的设计决定（NHANES PSU 编号跨 strata 复用），必须给出理由并写进审计报告，不能悄悄关掉。 |
| `--cycle-weight-map 条目不是 CODE=SPAN 形式` | 用 `;` 分隔多个 `CODE=SPAN` 对，例如 `"1999-2002=4;2003-2004=2"`（官方已合并的 1999-2002 四年权重，再与 2003-2004 常规两年周期按跨度比例合并），不要用逗号（周期代码本身可能含空格但不含分号）。**不要**把 `"1999-2000"`/`"2001-2002"` 分别当作两条独立条目传进来——引擎会用 `MS_CYCLE_WEIGHT_MAP_FORBIDDEN` 直接拒绝（这两个周期没有官方比例系数，见 §2）。 |
| `--mi-object 的第一个元素不是 data.frame` | `--mi-object` 指向的 `.rds` 必须是 `readRDS()` 后得到一个 list-of-data.frame 或 `mitools::imputationList`，不是已经建好的 design 对象。 |

## 2. 周期代码相关报错（`build_design(cycle_var=)` 内部抛的）

- `MS_CYCLE_FORBIDDEN_SPLIT`：`cycle_var` 列里出现了 "2019-2020"/"2019-March 2020" 这种写法。
  这不是笔误保护，是 NCHS 明确禁止的分析（2017-March 2020 预大流行文件的后半段不能单独分析或
  和 2017-2018 做趋势比较）。修法：把这些行的周期代码改成 `"2017-2020"`/`"2017-March 2020"`
  （与 2017-2018 部分合并成一个代码），或者如果你确实有文档化的理由要单独处理，显式给
  `--cycle-weight-map` 传一个覆盖项。
- `MS_CYCLE_SPAN_UNKNOWN`：`cycle_var` 里有引擎认不出跨度的代码（典型是 1999-2000/2001-2002，
  也可能是拼写错误的周期字符串）。修法：`--cycle-weight-map "该代码=跨度年数"`。
- `cycle_combination` 字段是 FAIL，note 里出现 "OVERRIDE DETECTED" 或 "OVERLAP DETECTED"：这是
  `run_survey_audit.R`（本模块自己的 CLI 层，不在 `build_design()` 内部）事后追加的两条校验——
  (a) 命中 2017-March2020 特例但 `--cycle-weight-map` 给了非 3.2 年的跨度；(b) 独立的
  `2017-2018` 周期代码和已经包含它的 `2017-2020`（或写法等价的）代码被一起合并，等于把同一批
  记录数了两遍。两种情况下草稿 Methods 都不会再引用 PMID 35593699 声称合规。

## 3. 审计报告字段的 WARN/FAIL 怎么读

`_design_audit.md`/`.json` 里每个字段自带 `status` 和 `note`，**先读 `note`，不要只看
PASS/WARN/FAIL 三个词就下结论**——这套件的原则是"体检报告只报数字与出处，不替用户下最终
判断"（`_shared/docs/survey_design.md` §1 第 5 条）。几个容易误读的字段：

- `strata_n`/`psu_n`/`design_df` 标 WARN，`note` 里写"没有真实设计信息，退化成行数尺度"——
  这通常意味着你根本没传 `--svy-strata`/`--svy-psu`，不是数据有问题。
- `weight_var` 标 WARN 只检查了列名是否形如 `WT*`，**不代表**这就是"正确"的权重——真正的
  最小公分母核对要靠 `--advise-weight-vars`。
- `cycle_combination` PASS 但你确实合并了多个周期：检查你有没有传 `--cycle-var`；如果没传，
  引擎会去扫 `SDDSRVYR`（或 `--cycle-scan-var` 指定的列），只有这一列的唯一值 > 1 才会主动
  FAIL——数据里如果根本没有这一列，这条检测形同虚设，不能光靠它兜底。

## 4. `n_weighted`/`deff_table` 变成 NA、lonely PSU 敏感性表部分 SE 是 NA

这两种都是"确实算不出来"，不是引擎的错——`audit_design()` 内部会自己套一层
`options(survey.lonely.psu = "adjust")`（这个库的默认值）再算，如果换了这个设置依然算不出来，
字段状态会诚实标 WARN 并说明"NOT AVAILABLE，不是零，不是 PASS"。敏感性表里某几格是 NA 常见于
`lonely.psu="fail"` 那一行——`fail` 本来就是"直接拒绝给数字"的设置，NA 是预期行为，不是 bug。

## 5. 已知的共享层小毛病（不在本模块修复范围内）

`_shared/scripts/survey_design.R::render_audit_md()` 对值为 `NULL` 的字段（比如
`cycle_combination` 在单周期无异常时 `value=NULL`）会打印字面量字符串 `"NULL"` 到 markdown
里，看起来像是哪里漏填了。这是纯排版层的小瑕疵，不影响 `.json`（`jsonlite` 序列化成合法
`null`），也不影响这份报告依据的 PASS 判定。**这属于共享层（`_shared/`）代码，本模块不修改
它**（见 `_shared/docs/CONVENTIONS.md` 与本任务的硬守则）；已记入 open_issues 交 orchestrator。

## 6. 想核对某个数字是不是引擎算错了

`degf(design)`、`svytotal(~1, design)`（经 `.ms_pop_total()` 绕过 survey 4.5 的
"subscript out of bounds" 已知问题）、`deff()` 都是直接调用 `survey` 包的公开函数，不是
本模块重新实现的算法——想核对就在一个干净的 R 会话里手动 `svydesign()` + `subset()` 相同的
参数，跑同样的 `survey::` 调用对拍。真正属于本模块自己逻辑的地方只有：周期合并系数计算
（`cycle_merge_coefficients()`）、lonely PSU 检测（`.ms_lonely_strata()`，不依赖报错触发，
原理见 `_shared/docs/survey_design.md` §4.2）、`weight_advisor()` 的经验匹配。这三处的实测
证据全部在 `research/phase2/P0-survey-design.md` 对应小节，带具体数字可以逐行核对。
