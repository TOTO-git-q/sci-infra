> 分发说明：以下保留上游开发环境示例。路径、环境和启用方式请以压缩包根目录 README.md 为准。

# medstat — 医学统计分析套件

把一份临床 / 流行病学数据，按发表级标准，一条命令跑成可以直接进论文的**表、图和 Methods/Results 文字**。

- 34 个分析模块，每个模块 = 一份 `SKILL.md`（给人和 AI 读的使用说明）+ 一个经过验证的 R 引擎。
- 每次运行都产出：三线表（markdown/CSV，可选 docx）、300 dpi 图、填好数字的 Methods/Results/图注草稿、
  QC 守卫报告、可回放的 spec、效应量表（统一 schema）、provenance。
- 不会把方法做错是第一目标：每个模块内置方法选择树、带出处的 QC 规则（触发阻断规则时扣住草稿，不扣表图）、
  以及按范本论文写的文字模板；数字从拟合对象直接填入，不手抄。
- 产出一律英文；本 README 和 `SUITE.md` 用中文写给维护者看。

## 版本 1.0.0（2026-12-20）

版本号在 `VERSION`；常驻服务的 `/health` 和 MCP `initialize` 都报它。

这一版把 MCP 从「每个会话一个 stdio 进程」改成**一个常驻服务，Claude、AGY、Codex 三家共用**，并且**认人把关**：
只有 lab-evidence 放行名单里的客户端（现在只有 Claude）能碰受限（DUA）数据。R 引擎、统计方法和产物目录没有改动。
服务怎么启动、怎么认数据、健康检查和日志见 [SERVICE.md](skills/_shared/docs/SERVICE.md)；
验收全文见 1.0.0 验收记录（未随包附带）。

验收摘要：

- 10 月 15 次真实运行在小主机原数据上重跑：33 张表、2,004 个格子，1,957 个逐字节相同，47 个是浮点末位差（≤ 5.5e-14），0 个不同。
- 会话记录里全部 52 次真实调用在本机用合成数据重放，旧服务和新服务逐次对比：400 张表全部逐字节相同；
  10 月路径被拒的 2 次现在一次成功；共线报错的 4 次回复里有一句点名共线列的 `error`。
- 三家对同一份非 DUA 数据各跑一次：12 张表哈希相同。局外客户端碰 DUA 数据一律一句话拒绝，并说交给 Claude。
- 引擎更新提交后，同一个服务进程下三家的下一次调用都是新代码。lab-evidence 能按全精度读服务跑出的运行目录。
- 修了一个并发提交的老毛病：几个运行同时跑完时偶发不带路径的 `[Errno 13] Permission denied`（运行登记的文件锁），现在排队提交。

没过、没跑的：

- `agreement` 模块冒烟在生产容器上 149 过 9 不过（R 引擎侧，这一版没碰；9 条列在验收记录里）。
- 34 个模块的全量冒烟和 `mcp/` 全部测试文件没有跑完：12-20 开跑后占满了本机内存，被叫停，定为下次再测。
- 旧 stdio 入口只核对了工具登记（7 个工具、3 个资源逐字一致），没有真起 stdio 客户端跑。
- AGY 对几分钟以上的长调用会不会超时，没有实测。

10 月的工程契约、M09 图表内容门控和复审记录：
[施工验收与交接](skills/_shared/docs/BUILD-ACCEPTANCE-20261016.md)、
[补充验收](skills/_shared/docs/COUNT-METADATA-FIX-ACCEPTANCE-20261016.md)、
[图表内容门控说明](skills/_shared/docs/CONTENT-GATE-M09.md)、
[第二轮复审](skills/_shared/docs/REVIEW-ROUND2-FINAL-20261016.md)。

## 快速开始

### 命令行

```bash
# 基线表（Table 1），四个 BMI 组，加趋势检验
Rscript skills/baseline-table/scripts/run_table1.R --data cohort.csv --strata bmi_group \
  --vars age,sex,smoking,sbp,diabetes,egfr,crp --factor-vars diabetes \
  --trend-test --strata-order "<18.5,18.5-24.9,25-29.9,>=30" --outdir out/table1

# CRP 与死亡的 Model 1/2/3 Cox 关联 + 亚组森林图
Rscript skills/assoc-workflow/scripts/run_assoc.R --data cohort.csv --exposure crp \
  --outcome death --model cox --time futime --model2 age,sex \
  --model3 age,sex,smoking,diabetes,egfr --subgroups age,sex --subgroup-cuts age=65 --outdir out/assoc

# 有序结局（mRS 0-6）的比例优势模型
Rscript skills/ordinal-regression/scripts/run_ordinal.R --data cohort.csv --outcome mrs90 \
  --outcome-levels 0,1,2,3,4,5,6 --exposure crp --model3 age,sex --outdir out/mrs
```

每个 runner 都有 `--help`。不知道该用哪个模块时先读 `skills/medstat/SKILL.md`（路由表 + 易混方法族的分流树 + 常见论文的多模块流水线）。

### 通过 MCP：一个常驻服务，三家共用

常驻服务 `mcp/service.py` 听本机 `127.0.0.1:18934`，三家各自在地址里报名字：
`http://127.0.0.1:18934/mcp?agent=claude`（`agy`、`codex` 同理）。7 个工具：`medstat_list_modules`、`medstat_describe`、
`medstat_run`、`medstat_read`、`medstat_validate_publication`、`medstat_run_scheme`（冻结分析方案）、
`medstat_review`（可插拔、仅建议性的 LLM 结果逻辑审阅），和原来逐字一致。`medstat_run(module, args)` 的 `args`
就是 CLI 旗标去掉 `--` 后的键值（写成下划线也认：`exposure_type` 就是 `--exposure-type`）；数据放在 `D:\research`、
`D:\dev`、`D:\work`、`D:\tmp` 下任何地方都直接读，不用先复制到运行根；返回清单含产物路径、触发的 QC 规则、引擎警告和效应量表。回复太长时用紧凑信封，
里面仍有效应量表前 8 行（4 位有效数字）、失败时的一句话 `error`，以及状态是 `blocked` / `needs_input` 时说缺什么、
怎么补的一句话 `status_reason`。全精度数字只在运行目录里。

每次调用都在新开的工作进程里跑，引擎更新后下一次调用就是新代码，不用重连。局外客户端（AGY、Codex、没报名字的）
碰到 DUA 数据会被一句话拒绝，并告诉它交给 Claude。旧入口 `python mcp/server.py`（FastMCP stdio）原样保留，用来回滚。

## 模块一览（34）

| 领域 | 模块 | 一句话 |
|---|---|---|
| 描述与基线 | `baseline-table` | Table 1：正态性路由、卡方/Fisher 决策树、SMD、复杂抽样加权表；配对/前后表；有序组趋势检验 |
| | `descriptive-distribution` | 固定规则的分布描述：固定分位网格组间差、直接/联合分层标准化到外部目标人群、固定权重加权分位数与 CDF；小格遮蔽，不拟合模型 |
| | `survey-design` | NHANES 式复杂抽样设计构建与体检：权重选择、周期合并、孤立 PSU、设计自由度 |
| 关联与剂量反应 | `assoc-workflow` | Model 1/2/3 递进调整、分位数 P for trend、亚组森林图、11 项敏感性分析、延迟进入、非劣效/等效框架 |
| | `rcs-analysis` | 限制性立方样条剂量反应：形状判定、拐点、P for non-linearity；`--engine gam` 惩罚样条第二引擎 |
| | `interaction-analysis` | 相加/相乘交互：RERI/AP/SI、Knol 表 |
| | `ordinal-regression` | 有序（比例优势/部分比例优势）与多分类 logistic，PO 假设检验，预测概率 |
| | `quantile-regression` | 分位数回归：中位数与尾部效应、系数随 τ 变化图、跨 τ 相等性检验 |
| | `trend-analysis` | 人群层面时间趋势：加权趋势三件套、年龄标准化、joinpoint/AAPC |
| 生存与事件 | `survival-nonph` | 非比例风险工作组：Schoenfeld、分时段 HR、RMST、里程碑；Royston-Parmar 第二引擎（相对生存/治愈）；`--primary descriptive` KM 包 |
| | `competing-risks` | 病因别与 Fine-Gray 并排、Aalen-Johansen CIF；多状态升级引擎 |
| | `recurrent-events` | 复发事件：AG/PWP/frailty、MCF、首次 vs 复发对照 |
| | `interval-censored-survival` | 区间删失（Turnbull NPMLE、ic_sp、参数 AFT/PH）与左截断 |
| | `time-dependent-exposure` | 住院后才发生的暴露：时依 Cox、landmark、风险集匹配、cLOS、PAF |
| | `hierarchical-endpoints` | 分层复合终点：win ratio / win odds / net benefit |
| 因果与设计 | `propensity-score` | PSM / IPTW / overlap 三法并排、平衡表、Love 图 |
| | `causal-mediation` | 反事实中介：NDE/NIE/CDE、proportion mediated 护栏、E-value |
| | `target-trial` | 目标试验模拟：七要素门、MSM-IPTW / clone-censor-weight / 序贯试验 |
| | `mendelian-randomization` | 两样本 MR：IVW/Egger/中位数/众数、诊断表、STROBE-MR 草稿 |
| | `self-controlled` | SCCS / SCRI / case-crossover |
| | `did-analysis` | 双重差分与事件研究：TWFE、平行趋势检验、安慰剂、staggered 守卫 |
| | `its-analysis` | 中断时间序列：Bernal 分段回归、HAC、反事实图 |
| 纵向与结构 | `longitudinal-change` | MMRM / LMM / GEE / 加权；`--engine glmm` 二分类与计数结局 |
| | `latent-class` | LCA / LPA / 轨迹类：模型选择、分类充分性、类-结局 |
| | `corr-structure` | Cronbach α / McDonald ω、相关热图、偏相关网络、PCA/EFA 平行分析 |
| | `missing-data` | 缺失模式、MICE 收敛诊断、完全病例 vs 插补并排、复杂抽样内嵌 MI |
| 诊断与预测 | `diagnostic-accuracy` | Se/Sp/LR/ROC、配对 DeLong 比较、多截断、STARD |
| | `cpm-pipeline` | 预测模型全流程：pmsampsize、校准/DCA/列线图、bootstrap 内验、外验 |
| | `agreement` | kappa / ICC / Bland-Altman / 误分类 QBA |
| 证据合成 | `meta-engine` | 配对 meta：MH/IV/Peto/GLMM、异质性、亚组/meta 回归、漏斗 |
| | `network-meta` | 频率学派网状 meta：league table、P-score、一致性 |
| | `dose-response-meta` | 剂量反应 meta：GL 两阶段 / 一阶段 RCS |
| | `dta-meta` | 诊断准确性 meta：双变量 Reitsma / HSROC |
| 设计 | `sample-size` | 24 种设计的样本量：均数/率/配对/生存/非劣效/等效/整群/重复测量/诊断/预测模型 |

明确不做的（路由表 §4 有清单和最近替代）：IPD meta、贝叶斯 NMA、单样本 MR、MR-PRESSO、空间统计、MRMC、适应性设计、事后功效。

## 运行环境

- R ≥ 4.6。两条路线：**容器**（`medstat-r` Docker 镜像，全部依赖齐全）和**原生 R**。本机的 `Rscript` 已路由到 WSL 容器，
  原生用 `Rscript-native`。容器独有的包（icenReg、did、mada、clinfun、coin、DescTools 等）在原生机上触发带类型的
  `MS_MISSING_PACKAGE` 拒绝，不会留下错误产物。
- 镜像 Dockerfile 在 `skills-dev/medstat/docker/`；容器是 `docker run --rm`，运行时装的包不会保留，加包要进 Dockerfile 重建。
- 每个模块的 `tests/run_smoke_test.R` 可从任意目录运行，双平台必须退出码 0、`FAIL 0`。

## 产物目录约定

```
<outdir>/
  tables/      *.csv + *.md 三线表（可选 .docx）
  figures/     *.png（300 dpi）+ *.pdf
  draft/       methods.md / results.md / 图注（数字已填）
  qc/          *_warnings.md|csv：触发的规则、是否阻断、建议
  provenance/  session_info、*_spec_used.yaml（可用 --spec 原样回放）
  *_effect_table.csv   统一 schema 的效应量表（analysis_id/term/estimate/ci_low/ci_high/p_value/...）
  *_results.json
```

## 参数取值参考

分析前想看已发表论文怎么设参数，用 lab-evidence 的 `find(module="…")`。原来的 `medstat_reference` 服务 2026-12-13 已下线。

## 仓库结构

```
skills/<module>/        SKILL.md + scripts/{run_*.R, *_core.R, *_qc.R, *_report.R} + tests/ + references/
skills/_shared/         effect_table / forest / render_md / render_docx / report_engine / survey_design / var_typing / spec
skills/medstat/SKILL.md 路由表（§1 全模块、§2 分流树、§3 流水线、§4 不覆盖清单、§6 标签旗标）
mcp/server.py           工具实现，模块注册表直接解析路由表 §1；也是旧的 stdio 入口
mcp/service.py          常驻服务前台（HTTP / stdio），每次调用开一个工作进程（mcp/worker.py）
mcp/gate.py             认人把关：放行名单、受限数据清单、拒绝的话
bin/                    Rscript 路由脚本；medstat-service.vbs（开机无窗口启动服务）
VERSION                 版本号
SUITE.md                健康记录：各模块状态、验收历史、_shared 清单、裁决记录
research/               建设与审计档案（范式普查、体检报告、整改日志）
```

## 开发约定（摘要，全文见 `skills/_shared/docs/CONVENTIONS.md`）

- `.R` 只用 ASCII；错误码一律 `MS_*`；效应量表只用正典列名。
- 分层铁律：套件只做科学层（方法、图表、结果逻辑/话术守卫），期刊版面与投稿格式不混入。
- 不改 estimator 和默认值，除非有可复现的统计错误。
- 调查设计：在全量数据上建一次设计，用 `subset()` 到分析子集；禁止先过滤再 `svydesign()`。
- 旧用法字节冻结：扩展一个模块时，既有命令的产出必须逐字节不变（冒烟测试带冻结检查）。
- 新模块按「范本复刻」SOP 建：先读范本论文 A 层 8–10 篇 + B 层 20–30 篇统计惯例频次，EXEMPLAR PACK 就是规格书。

## 近况

2026-12-20：1.0.0。MCP 改为常驻服务三家共用并认人把关；R 引擎不变；验收见上文「版本 1.0.0」。

2026-10-04：全量源码审核后集中整改（5 条 S2、12 条 S3 全修）；27 → 33 模块；33 模块双平台回归全绿；
不知情用户模拟四项手算核对全对；小主机镜像与仓库已同步；reference 服务扩到 33 个检索画像。
详情见 `research/fable-review-2/FINAL.md` 与 `SUITE.md` §4.16。

## Machine-readable module outputs

Each of the 34 modules declares artifact kind, semantic role, and optional row
schema in `skills/<module>/outputs.json`. MCP consumes these declarations without
relocating or rewriting statistical output. See
[`OUTPUT-CONTRACT.md`](skills/_shared/docs/OUTPUT-CONTRACT.md) for schemas, legacy
compatibility, object-export restrictions, and real-smoke inventory validation.

M09 display-only follow-through: [verified repairs, tests and retained blocks](skills/_shared/docs/M09-DISPLAY-REPAIRS-20261016.md).

M09 final formal boundaries: [34-engine representative acceptance and explicit exclusions](skills/_shared/docs/M09-FINAL-BOUNDARIES-20261016.md).

Formal 1134 review repairs: [eight-item completion, actual combined tests and retained optional-mode blocks](skills/_shared/docs/REVIEW-1134-FINAL-20261016.md).

Round-two scheme review: [routing, diagnostics and collision-safe paths](skills/_shared/docs/PR1-REVIEW-ROUND2-20261016.md).
