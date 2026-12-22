# medstat skill 套件索引

自建医学统计学 skill 套件。每个模块是一个 `SKILL.md` + R 引擎 CLI，一条命令产出图/表/Methods/Results/图注草稿。
产出只用英文（图表、草稿文本、变量标签）；本索引文件用中文写给自己看。

**分层铁律（2026-08-27 用户指令）**：本套件只做**科学层**——统计方法引擎、图表呈现、结果逻辑/话术守卫；这是最主要任务。**期刊层**（版面/投稿格式/期刊 house style/journal-dossier 系）不得混入：用户未明确要求期刊适配时不主动提及、不引入，投稿适配一律走套件外的 journal-style-targeting / journal-dossier-* skill。套件内唯一例外是 `_shared/render_docx.R` 既有的 P 值/CI 薄格式适配，不再扩张。

最近一次总验：**2026-09-02 全量体检——27 模块 + `_shared` 8 项，原生与容器双平台全部退出码 0**（`research/audit-0902/`；不知情用户模拟 4/4 通过；盲测抓出的 6 条引擎缺陷 + 6 条文档摩擦当日修完；MCP 薄壳原型 71/71 已装入 `.mcp.json`）。上一次：2026-08-24 Phase-3 收官（24 模块）。2026-10-04 起套件为 33 模块（见 §4.16）；2026-10-11 并入 `descriptive-distribution` 成为 34 模块（见 §4.18）。

---

## 1. 已上线模块

| 模块 | 一句话 | CLI 示例 | 状态 |
|---|---|---|---|
| `rcs-analysis` | 限制性立方样条剂量反应曲线：形状判定(J/U/L/阈值/饱和)、拐点、P for non-linearity，一条命令出图+阈值表+knot敏感性+Methods/Results/图注 | `Rscript scripts/run_rcs.R --data cohort.csv --exposure bmi --outcome death --time futime --model cox --covars age,sex,smoking --outdir out/` | 上线最早，acceptance 两轮；G1 补 QC 族 RC-01..20（每条有出处，冒烟 105→171，六条 blocking 只扣草稿不扣图表）；WP-N8：`--engine gam` 第二引擎（mgcv 惩罚薄板样条，REML，EDF；非线性 P=嵌套模型检验且 df 下限取 1；基维 k=5/10/20 敏感性含 k-index；曲线拐点用后验抽样区间；恒跑与 RCS 引擎的 5 分位交叉核对，不一致触发 RC-21；survey 参数拒绝 MS_NOT_IMPLEMENTED；默认引擎字节冻结）。示例：`Rscript scripts/run_rcs.R --engine gam --data cohort.csv --exposure bmi --outcome death --time futime --model cox --covars age,sex --outdir out/` |
| `survey-design` | NHANES 式复杂抽样设计构建+体检报告：权重选择建议、周期合并、孤立PSU侦测与敏感性、设计自由度、多重插补协同、SD-01~21 QC 守卫报告 | `Rscript scripts/run_survey_audit.R --data cohort.csv --weights WTMEC2YR --svy-strata SDMVSTRA --svy-psu SDMVPSU --advise-weight-vars bmi,ldl,fasting_glucose --outdir out/` | 上线，audit-findings + audit-resolution 齐套；G1 补 QC 规则族（每条有出处，冒烟 102→159 断言） |
| `baseline-table` | 发表级 Table 1：偏度路由正态性判断、卡方/Fisher决策树、SMD(含PSM平衡检查)、NHANES加权表、gtsummary/tableone 包装不重造轮子 | `Rscript scripts/run_table1.R --data cohort.csv --strata group_var --vars age,sex,bmi,bili,stage --factor-vars sex,stage --smd --journal jama --docx --outdir out/` | 上线，audit 齐套；G1 补 QC 族 BT-01..23（含五条悬空审计缺陷转守卫，冒烟 76→133） |
| `assoc-workflow` | NHANES 论文约70%定量内容一条龙：Model1/2/3递进调整、分位数+P for trend、亚组森林图+design-based P for interaction、11项敏感性分析菜单、AW-01~17 QC 守卫报告 | `Rscript scripts/run_assoc.R --data nhanes.csv --exposure bmi --outcome mortstat --model cox --time permth_exm --model2 age,sex,race --model3 age,sex,race,smoke,alcohol,pa,htn,dm,egfr --subgroups agegrp,sex,race,smoke --weights WTMEC8YR --svy-strata SDMVSTRA --svy-psu SDMVPSU --sensitivity trim_1_99,unweighted,evalue,fdr --outdir out/` | 上线，audit-findings + audit-resolution 齐套；可与 `rcs-analysis` 共享 `spec.yaml`。WP-N10 新增（均为新旗标、旧命令字节级不变）：`--entry-time` Cox 左截断/延迟入组（`Surv(entry,time,event)` 贯穿 Model1-3/分位数/亚组/交互/敏感性/survey；`--with-rcs` 与非 Cox 模型拒绝；AW-47 首个事件时点风险集<10 预警）；`--ni-margin --ni-direction`/`--equivalence-margin` 非劣效/等效性（TOST）框架，决策区间为两侧 (1-2α) CI，输出 `tables/*_ni.{csv,md}`；AW-48 无 `--margin-rationale` 则拦草稿 |
| `trend-analysis` | 人群层面时间趋势：加权趋势三件套(线性+多项式+omnibus)、年龄标准化周期估计表、joinpoint分段+双公式AAPC、趋势图 | `Rscript scripts/run_trend.R --data nhanes_pooled.csv --outcome obese --outcome-type binary --cycle-var cycle --covars age,male --weights WTMEC2YR --svy-strata SDMVSTRA --svy-psu SDMVPSU --age-var age --outdir out/` | 上线，audit 齐套；G1 补 QC 族 TR-01..16（joinpoint 静默 NaN CI=TR-04，冒烟 106→181） |
| `causal-mediation` | 反事实框架中介分析：NDE/NIE/CDE/PM(近零总效应护栏)、暴露-中介交互项、AGReMA(9/25项)对齐、E-value(含中介E-value)、因果图+Methods/Results/Limitations草稿 | `Rscript scripts/run_mediation.R --data cohort.csv --exposure bmi --mediator crp --outcome death --time futime --model cox --covars age,sex --outdir out/` | Wave 2 第二批上线，audit-findings + audit-resolution 齐套（201/201 smoke 断言） |
| `missing-data` | 缺失数据规范处理：缺失模式量化、MICE链式方程+真实收敛诊断(Rhat)、complete-case vs 多重插补并排对照表、NHANES复杂抽样内嵌MI(设计自由度修正mitools默认偏窄~10%的坑) | `Rscript scripts/run_mi.R --data cohort.csv --vars bmi,pir,crp,smoke --outcome sbp --outcome-type continuous --exposure bmi --covars age,sex --m 20 --maxit 20 --outdir out/` | Wave 2 第二批上线，audit-findings + audit-resolution 齐套（全绿，唯一一次非零退出经排查是批量总验时 cwd 被前序模块的残留 Rplots.pdf 污染触发的非承重检查，模块自身隔离检查从未失败，见 §4.1 脚注） |
| `interaction-analysis` | Knol & VanderWeele (2012) 双尺度交互报告：Knol四格/八格表、加法尺度RERI/AP/SI(delta法+MOVER敏感性)、乘法尺度比值比检验、自动重编码到最低风险参照、IA-01~13 QC守卫 | `Rscript scripts/run_interaction.R --data cohort.csv --exposure-a smoke --exposure-b htn --outcome mi --covars age,sex --outdir out/` | Wave 2 第二批上线，audit-findings + audit-resolution 齐套 |
| `competing-risks` | 竞争风险：病因别(csHR)与Fine-Gray子分布(sdHR)双列并排、Aalen-Johansen累积发生率(never 1-minus-KM)、标准化调整绝对风险+CI、CIF图+HR表+Methods/Results草稿；**+多状态升级引擎**（`--multistate`：mstate/msm/flexsurv 三引擎、状态占据概率+LoS（bootstrap CI）、转移特异 HR 森林、状态图/泳道/Sankey、`--test-markov` Markov 假设检验（AUC.test 三分支，P 自身为 bootstrap 不作决策闸）、可逆转移与面板数据） | `Rscript scripts/run_cmprsk.R --data cohort.csv --time futime --status event_type --objective etiologic --covars age,sex --outdir out/` | Wave 2 上线（60→104/104）；**Phase-5 R2 多状态升级**（2026-08-28）：277/277 原生+容器 276+1 显式跨平台 SKIP，旧命令 138 文件字节冻结未破，图形审 13 张过 |
| `time-dependent-exposure` | 住院后才发生的暴露（压疮/院感/谵妄）vs 院内死亡/出院：时依 Cox 双终点 + naive 对照 + landmark/风险集匹配 + cLOS + PAF（因果档有门） | `Rscript skills/time-dependent-exposure/scripts/run_tde.R --data x.csv --id id --entry t0 --exit t1 --exposure-onset onset --terminal-event status --covariates age,sex --analysis all --labels labels.csv --outdir out/` | ✅ R1 2026-08-23 闸过，junction 已装 |
| `agreement` | 一致性四路线：Cohen/加权/Fleiss kappa+PABAK 悖论组件、ICC 设计门(Shrout-Fleiss)、Bland-Altman 临床限门、结局误分类 QBA(episensr) | `Rscript skills/agreement/scripts/run_agreement.R --design kappa2 --data x.csv --rater1 a --rater2 b --scale binary --labels labels.yaml --outdir out/` | ✅ R2 2026-08-23 闸过，junction 已装 |
| `target-trial` | 目标试验模拟：七要素 protocol 门 + MSM-IPTW/clone-censor-weight/sequential trials 三路线、按期权重平衡诊断、竞争事件 CIF、TT-01..TT-32(含否定感知话术护栏) | `Rscript skills/target-trial/scripts/run_tte.R --data long.csv --protocol protocol.csv --config config.yaml --outdir out/` | ✅ R2 2026-08-24 闸过，junction 已装 |
| `propensity-score` | PS 工作组：logit-PS 匹配(Austin caliper)+IPTW+overlap 三法并排、cobalt 平衡表+Love 图、多方法森林图、caliper 敏感性、PS-01~QC 守卫 | `Rscript scripts/run_ps.R --data d.csv --treatment TREAT --outcome OUT --model cox --time TIME --estimand ATT --confounders a,b,c --outdir out/` | Wave 3 上线，双轮 opus 闸（一轮+二轮修复共 14 条）+ 最终复跑绿 |
| `cpm-pipeline` | 临床预测模型 TRIPOD+AI 全流程：pmsampsize 样本量、抑制变量扫描、单模型驱动 C 指数/校准/DCA/列线图、B=1000 bootstrap 内验、外部验证、CPM-01~12 | `Rscript scripts/run_cpm.R --data dev.csv --task prognostic --time t --outcome y --horizon 1,3,5 --predictors ... --external-data val.csv --outdir out/` | Wave 3 上线，双轮闸（27+20 条修复）+ 复跑绿 |
| `latent-class` | LCA/LPA/轨迹(LCGA/GMM)：模型选择表(k×IC+entropy+APPA+BLRT)、分类充分性面板、按类 Table 1(区分定义类指标防循环论证)、类-结局三臂(modal/后验加权/伪类抽取)、LC-01~13 | `Rscript scripts/run_lca.R --mode cross_sectional --data d.csv --indicators ... --k-range 1:6 --k-selected 3 --outcome y --outdir out/` | Wave 3 上线，双轮闸（26+16 条修复）+ 复跑绿 |
| `survival-nonph` | 非比例风险工作组：四变换 Schoenfeld 检验+斜率量化、分时段 HR 表(landmark 为末段)、RMST(预设 tau+敏感性)、里程碑生存率、复杂抽样变体(svycoxph 的设计法 Wald PH 检验)；**+RP 灵活参数第二引擎**（`--engine rp`：Royston-Parmar 基线/时依样条、HR(t) 曲线（单/多水平暴露各自成线）、相对生存/超额风险（生命表 S* 三源独立互证、>100% 不截断）、flexsurvcure 治愈份额（θ+SS/AAC bootstrap CI）、`--bg-sensitivity`；EHR≤全因 HR 为 typed warning 附机制说明） | `Rscript scripts/run_nonph.R --data d.csv --time t --event e --exposure x --primary rmst --tau 60 --tau-rationale "..." --outdir out/` | Wave 3 上线（双轮闸 20+17）；**Phase-5 R2 RP 升级**（2026-08-28）：325/325 双平台，默认引擎字节冻结未破（97 全同/0 实质差异），图形审 13 张+返修重放过 |
| `longitudinal-change` | 组别×时间纵向工作组：MMRM/LMM/GEE/加权四引擎 + GLMM（二分类/计数的个体特异 OR/IRR，glmer/glmmTMB，`--engine glmm`）、EMM 轨迹图表、逐时点组间差+同模型交互检验、KR/Satterthwaite df、LC-01~13 守卫 | `Rscript scripts/run_longitudinal.R --data trial.csv --design trial --outcome y --subject id --time visit --group trt --baseline base --baseline-handling ancova --outdir out/`；GLMM：`... --outcome-type binary --engine glmm [--random slope --nagq 7]` | Wave 3 上线，双轮闸（15+16 条修复）+ 复跑绿；WP-N6 加 GLMM 路线（LC-11~13，smoke 双平台绿） |
| `dose-response-meta` | 剂量反应 meta：GL 两阶段/Crippa 一阶段、合并 RCS 曲线+非线性 Wald、参考剂量敏感性表(强制)、knot 网格、k≥10 发表偏倚、DR-01~12 | `Rscript scripts/run_drmeta.R --data extraction.csv --outcome-type ir --exposure-unit "cups/day" --outdir out/` | Wave 3 上线，双轮闸（20+23 条修复）+ 复跑绿 |
| `sample-size` | 样本量总调度：24 种设计(均数/率/配对/ANOVA/相关/卡方/log-rank 事件数/非劣效/诊断精度/预测模型 Riley；WP-N4 新增 等效性 TOST 均数与率/整群随机 cluster_mean·cluster_prop/重复测量 Frison-Pocock/生存非劣效 survival_ni)全部接验证过的包引擎或带独立交叉校验的闭式，出 Methods 段落；等效/非劣效设计强制 `--margin-rationale` | `Rscript scripts/run_samplesize.R --design prop_2sample --p1 0.30 --p2 0.20 --alpha 0.05 --power 0.8 --dropout 0.1 --outdir out/` | Wave 3 上线（wrap 判决），双轮闸（15+13 条修复；二轮已升 conditional 零 blocker）+ 复跑绿；WP-N4（2026-10-04）新增 6 设计，原 18 设计 26 条命令×双平台逐文件 md5 冻结（除 --help 外零差异），冒烟 PASS 236/FAIL 0（容器+原生） |
| `mendelian-randomization` | 两样本 MR：IVW/Egger/加权中位数/加权众数四估计器、Q+Egger 截距+F+Steiger 诊断表、三大 IV 假设逐条挂证据、四标准图、STROBE-MR 草稿 | `Rscript scripts/run_mr.R --instruments snps.csv --exposure-name "LDL" --outcome-name "CAD" --effect-scale OR --n-exposure 400000 --n-outcome 180000 --outdir out/` | Wave 3 上线（wrap 判决），双轮闸（20+20 条修复）+ 复跑绿 |

| `meta-engine` | 配对 meta 引擎：2×2/连续/通用逆方差合并（MH/IV/Peto/GLMM）、单臂率 GLMM 合并（弃 Freeman-Tukey）、异质性全套+预测区间(HTS)、亚组/meta回归/留一、漏斗+Egger/Harbord+剪补(仅敏感性)、ME-01~22 | `Rscript scripts/run_meta.R --data studies.csv --design pairwise --input binary-2x2 --measure RR --event-e event_e --n-e n_e --event-c event_c --n-c n_c --outcome-label "All-cause mortality" --outdir out/` | Wave 4 上线（opus high 闸 7 blk/12 maj→修 23 条）+ 复跑绿 |
| `diagnostic-accuracy` | 诊断准确性：Se/Sp/PPV/NPV 精确 CI、LR/DOR、ROC/AUC(DeLong)+配对比较、多截断表、患病率投影、数据驱动截点强制 bootstrap CI+内验、STARD 2015 全表 | `Rscript scripts/run_diagacc.R --data cohort.csv --score s100b --reference outcome --positive-class Poor --cutpoint 0.205 --cutpoint-source prespecified --outdir out/` | Wave 4 上线（4 blk/10 maj→修 26 条）+ 复跑绿 |
| `its-analysis` | 中断时间序列：Bernal 分段回归(水平+斜率变化)、HAC 主分析+PW/GLS 敏感性、反事实横断面对比+标志性反事实图、季节性/washout/滞后/安慰剂日期四敏感性、IT-01~20 | `Rscript scripts/run_its.R --data series.csv --time-var period --outcome admissions --intervention-time 2005-01 --outcome-type count --outdir out/` | Wave 4 上线（6 blk/11 maj→修 19 条）+ 复跑绿 |
| `network-meta` | 网状 meta（netmeta 频率学派）：自建 league table、P-score 主排序+SUCRA 并报+反优效性措辞正则护栏、全局+局部一致性并报、传递性表强制、比较调整漏斗、NM-01~22 | `Rscript scripts/run_nma.R --data trials.csv --format contrast --sm MD --model random --reference plac --small-values desirable --labels 'plac=Placebo;...' --outdir out/` | Wave 4 上线（4 blk/12 maj→修 24 条）+ 复跑绿 |
| `hierarchical-endpoints` | 分层复合终点族：win ratio/win odds/net benefit 三量同框+强制报平局、逐层贡献表（tie 链闭合断言）、层级置换敏感性、DOOR 概率（CI 下限>50% 判据）、days-alive-and-free 双路线；WINS+自研内核互钉、BuyseTest 跨包互算 | `Rscript skills/hierarchical-endpoints/scripts/run_hce.R --data trial.csv --arm arm --hierarchy 'death:tte;hosp:tte;nt_probnp:continuous' --tie-break-at-level time --prespecified true --hierarchy-source guideline --labels labels.txt --outdir out/` | ✅ Phase-5 R1 首件（2026-08-28）：范本复刻制 SOP 首航，冒烟 148/148 双平台，图形审 6/6，junction 已装 |
| `self-controlled` | 自对照设计族：SCCS（含 modified/event-dependent 两种校正）/SCRI（自建同似然估计器绕开包的 washout 灌水坑）/case-crossover（个体 clogit+聚合条件泊松双路线，聚合强制过散前检）；设计示意图=配置回显自查（风险窗上/参照下）、三段重叠窗硬拦截、DLNM 可选滞后 | `Rscript skills/self-controlled/scripts/run_selfctrl.R --data events.csv --id case --obs-start sta --obs-end end --event event --exposure vax --risk-window 1-28 --pre-exposure-window 21 --labels 'vax=...;event=...' --outdir out/` | ✅ Phase-5 R1 第二件（2026-08-28）：冒烟 222/222 双平台，图形审全过（S4b 修 4 条图形返修），junction 已装 |
| `ordinal-regression` | 有序/无序多分类结局模型：比例优势(cumulative logit，ordinal::clm 主引擎+MASS::polr 二引擎 1e-4 交叉核对)+PO 假设检验(nominal_test LRT，装了 brant 则加 Brant，否则 typed MS_MISSING_PACKAGE 说明)+OR-03 触发时并报偏比例优势(clm nominal，逐阈值 OR，绝不静默保留或静默切换)；多项 logit(nnet::multinom，RRR 非 OR)；survey::svyolr 设计 df；预测概率堆叠图(delta 法 CI，可选参数 bootstrap)；--outcome-levels 必填(次序是科学声明)，二分类结局 OR-01 拦截 | `Rscript skills/ordinal-regression/scripts/run_ordinal.R --data trial.csv --outcome mrs --outcome-levels 0,1,2,3,4,5,6 --exposure treatment --model2 age,sex --model3 age,sex,nihss --labels 'mrs=...;treatment=...' --outdir out/` | 🟡 WP-N1 构建完成（2026-10-04）：冒烟 113/113（容器）+114/114（原生），待主会话验收、junction 与 GPT Pro 审计 |
| `interval-censored-survival` | 区间删失与左截断生存分析：Turnbull NPMLE(自写 EM+survfit 二引擎交叉核对，阶梯曲线+阴影 Turnbull 区间、固定时点生存给可识别上下界)+广义 log-rank 组间检验(interval::ictest→内置 Sun 1996 得分检验+置换 P→NPMLE 置换，typed 降级链)；icenReg::ic_sp 半参数 PH(bootstrap SE)；survreg Weibull PH(exp(-b/scale)+delta 法 CI)/lognormal/loglogistic AFT 时间比+AIC 三族比较；中点插补 Cox 恒作敏感性并排对照(SE 并列)；延迟进入(--entry-time，年龄作时间尺度)用 Surv(entry,exit,event) Cox+KM，风险集在进入后构建、不计入进入的 Cox 作有偏对照；IC-01 无效区间拦截(不可 force)、IC-05 全精确时间转 survival-nonph；复杂抽样 MS_NOT_IMPLEMENTED | `Rscript skills/interval-censored-survival/scripts/run_icsurv.R --data screen.csv --left L --right R --exposure arm --model2 age --covars age,sex --labels 'arm=...;age=...' --time-unit months --outdir out/` | 🟡 WP-N7 构建完成（2026-10-04）：冒烟 149/149（容器，含 icenReg）+144/144（原生，icenReg 缺失走 typed 路径），待主会话验收、junction 与 GPT Pro 审计 |

| `recurrent-events` | 复发事件族：首次+全部事件双列并报（typed warning，心内档 hard fail）、负二项年化率(+RD/NNT 七行计数表)、AG/LWYY/PWP(双时间尺)/WLW(按序+一致性检验+空事件序 NA 行)/joint frailty（frailtypack，终末事件死亡，参数零值按 `parameters$null_value` 动态标注）、MCF(Nelson-Aalen)/Ghosh-Lin(竞争死亡)、双联图+双块森林+事件数直方图 | `Rscript skills/recurrent-events/scripts/run_recur.R --data events.csv --id id --group arm --event event --start t.start --stop t.stop --specialty cardiology --death death --terminal-event joint_frailty --labels labels.csv --outdir out/` | ✅ Phase-5 R2 首件（2026-08-28）：冒烟 202/202 双平台，图形审 20 张（3 缺陷亲修后重放验图过），junction 已装 |
| `dta-meta` | 诊断试验准确性 meta（DTA）：双变量随机效应模型（mada::reitsma 主引擎 + lme4 精确二项 GLMM 二引擎 0.05 交叉核对，缺 mada 时 glmer 主引擎并在 Methods 声明）、汇总灵敏度/特异度+组间相关、LR+/LR-/DOR（参数模拟区间）、HSROC 曲线（Harbord 等价）+95% 置信/预测区域、配对森林图、阿值效应 Spearman 检验（DM-02）、I² 不报并声明（DM-07）、零格 0.5 仅用于展示不进拟合（DM-03）、单二元协变量 meta 回归、DM-01~10 | `Rscript skills/dta-meta/scripts/run_dtameta.R --data studies.csv --outdir out --labels "index_test=Rapid antigen test;target_condition=influenza"` | WP-N12（2026-10-04）：容器+原生双平台 smoke 100/0 |
| `did-analysis` | 双重差分/事件研究（有对照组的政策评估，ITS 无对照组）：TWFE（单位+时期固定效应，sandwich::vcovCL HC1 按单位聚类，线性 t(G-1)）、连续/二分类(LPM 主+logistic 交互 OR 次)/计数(quasi-Poisson+log 暴露 offset，率比之比)；事件研究(参照期-1、联合前趋势 Wald)；交错实施走 Callaway-Sant'Anna(did 包，缺包=typed MS_MISSING_PACKAGE 拒跑，--force 仅 TWFE)；安慰剂时间/结局；<20 簇自动 wild cluster bootstrap；平行趋势图；DD-01~13 | `Rscript skills/did-analysis/scripts/run_did.R --data panel.csv --outcome y --unit hospital --time year --treated reform --post post --event-study --placebo-time 2012 --outdir out/` | WP-N5 新模块（2026-10-04）：smoke 容器 113/0、本机 105/0（本机无 did，交错路径走 typed 拒绝） |
| `quantile-regression` | 分位数回归（偏态连续结局：住院天数/费用/生物标志物的中位数与尾部效应）：quantreg::rq 单 tau 或网格(0.1-0.9)、Model 1/2/3、默认 xy-pairs bootstrap（seed 固定、各 tau 共用抽样）+cluster bootstrap(Hagemann 2017)+nid/rank；survey 权重+PSU 簇 bootstrap（Methods 明示非完整设计法方差）；分位数过程图叠 OLS 均值参考线；跨 tau 系数相等性检验（bootstrap Wald+共同随机数为主引擎，anova.rq 互证）触发 QR-02；预测分位数；分位数交叉检查；QR-01~12（稀疏尾部硬拦、>20% 同值提示两部分模型、整数结局 LP 顶点退化解硬拦） | `Rscript skills/quantile-regression/scripts/run_qreg.R --data stays.csv --outcome los --exposure treatment --model2 age,sex --model3 age,sex,severity --tau-grid --labels "los=Length of stay (days);treatment=Treatment" --outdir out/` | 2026-10-04 WP-N9 新建；smoke 118/0，原生与容器双平台退出码 0；MCP 注册表已识别 |
| `corr-structure` | 量表信度与相关结构：Cronbach α（psych::alpha 主引擎+协方差公式二引擎 1e-6 核对，Feldt 或 bootstrap 区间）、McDonald ω（总+层级，注明非 tau-等价时 ω 优先）、分半信度、校正项总相关与删项后 α（绝不自动删项/反向计分）；相关矩阵(Pearson/Spearman，Fisher 区间，Bonferroni 校正显著标记)+层次聚类热图、偏相关网络(Holm)、PCA+平行分析(Horn，95 分位)+碎石图、KMO/Bartlett 闸门(EFA 时 KMO<0.5 阻断，--force 可越过)、可选 EFA(ml/minres，oblimin/varimax)、单一公共轴 vs 多领域检验(1 因子 vs k 因子，RMSEA/TLI/BIC+LRT，判定规则写进 Methods，结论按 方向/强度/保留意见 三段式)；survey::svyvar 设计加权相关(CI 声明非设计基)；--missing listwise|pairwise；CS-01..CS-17 | `Rscript skills/corr-structure/scripts/run_corrstruct.R --data panel.csv --items all-numeric --mode both --efa --labels 'liver1=ALT;...' --outdir out/` | 🟡 WP-N11 构建完成（2026-10-04）：冒烟 152/152（容器）+152/152（原生），待主会话验收、junction 与 GPT Pro 审计 |
| `descriptive-distribution` | 固定规则的分布描述（不拟合模型）：固定分位网格组间比较（均值差、分位差、SMD）、直接/联合分层标准化到外部或冻结目标人群（均值、0/1 比例、整个分布）、固定个人权重的加权分位数与 CDF（加权经验 CDF 左逆、保留并列、非 R type 7）；可选分层 iid bootstrap 逐点百分位区间（条件于固定权重）；小于 min_cell_n(默认10，只能加严)的人数连同依赖它的估计与区间一并遮蔽；只出聚合表与白名单图（分位网格曲线、分组柱图），不导出 ID/个人值；共享 run_record 的条件记录只含安全代码 | `Rscript skills/descriptive-distribution/scripts/run_descdist.R --data d.csv --spec skills/descriptive-distribution/references/examples/distribution_comparison.spec.json --outdir out/ --prefix study1` | 2026-10-11 由 Astra 的 B2 交付经审查并入（模块 34）：68/68 合成 R 测试（容器），4 个示例 CLI 退出码 0，无 row_key 导出；分位网格图例移出绘图区、纵轴/标题改为随绘制量变化 |

所有 21 个模块都 junction 到 `C:\Users\example-user\.claude\skills\<name>`，安装位置 `--help` 已逐个验证路径解析正常（2026-08-14，含 Wave 4 四条）。

---

## 2. `_shared` 共享基础设施清单

路径：`skills/_shared/`，被上面 9 个模块共同 `source()`，不重复实现。

### scripts/
- `effect_table.R` — 统一效应量表 schema + 校验（`as_forest_input()` 适配 forest.R）
- `forest.R` — 森林图渲染引擎（多模型/多方法 preset，PNG 输出）
- `render_docx.R` / `render_md.R` — 期刊格式化输出（NEJM/AMA/Lancet 的 P 值、CI 分隔符等约定）
- `report_engine.R` — Methods/Results 段落模板填充引擎（禁止手打数字，全部从结果对象取）
- `spec.R` — `spec.yaml` 驱动模式：解析、校验、`spec_to_args()`、回放(`--spec`)、provenance (`*_spec_used.yaml`)
- `survey_design.R` — svydesign 构建、`weight_advisor()`、`audit_design()`（PASS/WARN/FAIL）、孤立PSU处理、周期合并系数
- `var_typing.R` — 偏度路由的变量分类 + 检验推荐决策树（`classify_variable()` / `recommend_test()`），baseline-table 与 assoc-workflow 共用

### docs/
- `CONVENTIONS.md` — 套件级写作/命名约定
- `effect_table_schema.md` / `spec_schema.md` — 两份核心 schema 的权威定义
- `render_conventions.md` / `report_engine.md` / `survey_design.md` / `forest.md` — 各引擎的行为文档
- `example_spec.yaml` — 可运行的 spec 样例
- `audit-code.md` / `audit-contracts.md` / `audit-resolution.md` / `audit-statistics.md` / `phase0-integration-report.md` — `_shared` 自身的历史审计记录

### tests/（详见 §4）
8 个测试文件：`test_effect_table.R` / `test_forest.R` / `test_integration.R` / `test_primitives.R` / `test_render.R` / `test_spec.R` / `test_survey_design.R` / `test_var_typing.R`

---

## 3. 在研 / 候选模块

Wave 2（P1，4 个）已全部开发上线，见 §1；路线图见 `research/landscape/ROADMAP.md`，每个模块的深研报告在 `research/phase2/`。

### 3.1 Wave 3（P2 六引擎 + 两包装）— 2026-08-14 全部上线，见 §1/§4.3

### 3.1b Wave 4（rebuild 四件）— 2026-08-14 全部上线，见 §1/§4.4

深研规格（每份引用全部 PubMed 验真，R 包路线本机实跑验证）：`P2-meta-engine.md`（34 引用；8 项共识裁决+5 张构造数据集）、`P2-diagnostic-accuracy.md`（27 引用）、`P2-its-analysis.md`（23 引用）、`P2-network-meta.md`（24 引用；只走 netmeta 频率学派，JAGS 本机不可用）。

### 3.2 第三方 skill 审计裁决（`adopt`/`wrap`/`rebuild`，共 6 份）

穷尽检索 845 个第三方 skill 后的选型审计，报告在 `research/phase2/audit3p-*.md`；结论一律基于本机实跑，不采信第三方 SKILL.md 自述。

| 候选方向 | 审计报告 | 裁决 | 一句话理由 |
|---|---|---|---|
| `diagnostic-accuracy` | `audit3p-diagnostic-accuracy.md` | **rebuild** | 候选文档与代码脱节，标榜的函数调用不存在 |
| `its-analysis` | `audit3p-its-analysis.md` | **rebuild** | 845 个 skill 里穷尽检索后没有合格候选（用户目前也没有政策干预课题，ROADMAP 列为 P3） |
| `meta-engine` | `audit3p-meta-engine.md` | **rebuild** | 前科（文档包装、零代码支撑）在引擎类 skill 里再次复现 |
| `network-meta` | `audit3p-network-meta.md` | **rebuild** | 候选量级不足以撑起 wrap 判断，guide 示例代码本身可用但只是骨架 |
| `mendelian-randomization` | `audit3p-mendelian-randomization.md` | **wrap** | 四张固定图 + STROBE-MR 报告骨架实测形似度高；仅加权众数、Steiger 检验两个组件需要修复后再包 |
| `sample-size` | `audit3p-sample-size.md` | **wrap** | 多个候选中有已验证正确、可复用的部分；rebuild 会浪费这些已验证素材，但也有候选存在数值错误需要甄别 |

P3 候选清单及"明确不做"清单见 `ROADMAP.md` §0.1/§3.5。

---

## 4. 验收记录

### 4.1 本次总验（2026-08-14）— 全绿（9 模块首次总验）

从中立 cwd（`%TEMP%\claude\...\scratchpad`，不在任何模块目录下）逐个 `Rscript` 运行，记录 exit code：

**`_shared/tests/`（8/8 通过）**
| 测试文件 | exit code |
|---|---|
| test_effect_table.R | 0 |
| test_forest.R | 0 |
| test_integration.R | 0 |
| test_primitives.R | 0 |
| test_render.R | 0 |
| test_spec.R | 0 |
| test_survey_design.R | 0 |
| test_var_typing.R | 0 |

**各模块 `run_smoke_test.R`（9/9 通过）**
| 模块 | exit code | 断言数 |
|---|---|---|
| rcs-analysis | 0 | — |
| survey-design | 0 | — |
| baseline-table | 0 | — |
| assoc-workflow | 0 | — |
| trend-analysis | 0 | — |
| causal-mediation | 0 | 201/201 |
| missing-data | 0（首跑批量总验时 exit 1，见脚注） | — |
| interaction-analysis | 0 | — |
| competing-risks | 0 | 104/104 |

共 18 条测试套件，全部 `All checks passed.`／exit 0。日志中出现的 "FAIL"/"Error" 字样逐一核对，
均为断言文本本身在描述"设计上应该 FAIL 的场景"（如孤立PSU、周期合并缺 cycle_var、lonely.psu='fail'
的合法取值、多种 refuse-with-typed-error 的输入校验等），不是真实失败——已核对无遗漏。

**脚注（missing-data 首跑非零退出的排查）**：9 模块连续在同一个中立 cwd 里跑，`missing-data`
smoke test 第 10 节有两个 Rplots.pdf 检查——(a) 一个"聚合检查"，直接看这个测试进程自己启动时所在
cwd 里有没有 Rplots.pdf（测试文件自己注释明确写着这条"不是承重检查"，会被同目录里其他运行留下的
残留文件误报 FAIL）；(b) 一个"隔离检查"，真的把测试进程 chdir 到一个全新空目录里跑一次完整 pipeline
再看那个目录是否留下任何文件。首跑时 (a) FAIL、(b) PASS——说明问题出在批量总验复用同一个 cwd 上
（前面模块跑测试时留下的 Rplots.pdf 残留），不是 missing-data 自己的代码缺陷。清空 cwd 后单独重跑
missing-data smoke test，二者均 PASS，`All checks passed.`，exit 0（详见 `tests/run_smoke_test.R`
第521-560行的检查设计说明本身）。

**安装路径解析验证**：从 `C:\Users\example-user\.claude\skills\<name>\scripts\run_*.R --help` 分别执行，
9/9 exit 0，输出的 skill 名称/用法头与源码一致。

### 4.3 Wave 3 验收记录（2026-08-14）— 双轮 opus 闸 + 最终中立复跑 8/8 全绿

流程：8 个 sonnet builder 建设（自报冒烟全绿）→ 我独立中立复跑 8/8 绿 → **一轮 opus 合并评审位**（judge+对抗审计+引用 PubMed 验真，8 模块判决 7 fail/1 conditional，每模块 2~8 blocker）→ sonnet fixer 修复（13~27 条/模块）→（API 断流致 resume 全量重跑，意外形成）**二轮 opus 闸对修复后状态复审**（又挖出各 2~4 个更深层 blocker）→ 二轮 fixer（13~23 条/模块）→ 最终中立复跑 8/8 exit=0 零残留 → junction 安装。
配套 `_shared` 修理（单独位，消费者金丝雀验证）：forest.R 单 panel 渲染崩溃根因修复（forestploter `length(sizes)==1` 启发式）+ render 级回归用例、build_forest_footnote() n_subgroups 门控、EFFECT_TYPE_VOCAB 补 8 条目。
评审报告：`acceptance/reports/<模块>-acceptance.md`（含两轮 Fix log）。引用核查：8 模块共 66 个 PMID 验真，实错 2 处（sample-size 的 Obuchowski 误挂、MR 的 Burgess 2011 论断误挂），均已修。
已知遗留（deferred，全部书面在案）：多为 `_shared` 层归属（spec.R 不识新模块 block、effect_table 缺 row_role/contrast 列、forest 首列硬编码 Subgroup、rcs_core.R 待下沉）与新功能级项，收尾波统一清偿。

### 4.4 Wave 4 验收记录（2026-08-14）— opus high 闸 + 最终中立复跑 4/4 全绿

流程：4 个 opus 深研位出 P2 级规格（108 个引用验真零错配；meta-engine 位系断流重试位，对前任半稿全量重验并纠出 4 处真错）→ 4 个 sonnet builder（its/network 直建成功；meta-engine/diagnostic-accuracy 首位分别死于断流/内容过滤误杀，由独立 Agent 带 **worklog 续跑协议**接力建成，diag 位复用前任 core 骨架）→ 我中立复跑 4/4 绿 → **opus high 闸**（判决 4 fail：合计 21 blocker/45 major；引用 63 个验真零错配；两个预埋缺陷——its 的 --rel-ci bootstrap 静默降级、network-meta 冒烟永真断言——均被如数抓出）→ sonnet fixer 修 92 条 → 最终中立复跑 4/4 exit=0 零残留 → junction 安装。
worklog 续跑协议（用户 2026-08-14 指令）本轮首用：闸轮 8/8 位**零断流零重跑**。评审报告：`acceptance/reports/{meta-engine,diagnostic-accuracy,its-analysis,network-meta}-acceptance.md`（含 Fix log）。
已知遗留（deferred，书面在案）：多为 _shared 层（fmt_p/format_p 精度分歧、forest 页眉硬编码、effect vocab 缺 Se/Sp/LR 槽、n_unweighted 跨模块语义、spec.R 无 aggregate 分支）→ 收尾波统一清偿。

### 4.5 收尾波记录（2026-08-14）

四个并行位（全带 worklog 续跑协议，零断流）：
- **shared-debts**：effect_table 增 row_role/contrast 可选列（真 opt-in，不加宽既有 CSV）+ Se/Sp/PPV/NPV/LR/DOR 词表；forest.R 增 first_col_header/xlab 参数、修 .auto_xlim 不含空值和标题裁剪两个 gate 抓的真 bug、footnote 增 extra_note；report_engine 增 conf_level；CONVENTIONS.md 落 4 条正式裁决（本地 spec reader 永久化、fmt_p/format_p 双精度是惯例、聚合模块 n_unweighted 语义须脚注声明、rcs_core.R 跨模块 source 认可）。8 项 _shared 测试 + 3 金丝雀（assoc 92/drmeta 118/nma 148 断言）全过。
- **rcs-retrofit**：gap-v2 工单 10 项全部落地（含 --exposure-label/--prose-verbosity 新 CLI），顺手抓 3 个未列缺陷；smoke 新增 8 场景 55+ 断言。遗留：验收器文档修正 R-1~R-7（judge-rubric/HARNESS，非发货内容）。
- **router**：`skills/medstat/SKILL.md` 总入口上线（21 行路由表 + 5 棵消歧树 + 4 条流水线配方 + 不覆盖清单），junction 已装、skill 系统已注册。
- **citation-sweep**：全套件 483 处引用 / 225 个去重 PMID **穷尽**验真：223 清白，2 处错误（均在 baseline-table：Normand 2001 错挂 PMID 11244599→正号 11297888（PubMed 确认，DOI 10.1016/s0895-4356(00)00321-8）；PMID 37827064 第一作者 Yaqub→实为 Sherry AD）——已修 4 处（含清扫范围外的 run_table1.R 脚注一处）。报告：`acceptance/reports/citation-sweep-2026-08-14.md`。

**终验**：修复后全套件回归 21/21 模块 + 8/8 _shared 全绿（见页首）。

**2026-08-14 深夜补遗（Fable 亲检轮 + 精简清账轮）**：
- 21 模块逐一亲检（结构盘点/反模式扫/junction 验/验收档案对账/meta-engine 实弹亲读）：无新 blocker；修 2 处 polish（"a OR"→冠词按读音、cpm 冒烟死代码块）；
- **格式债清偿**：实测混排仅 meta-engine 一家（12 处 %.4g 调用点 + PI 双格式 + 绝对效应句），全部对齐 fmt_ci 口径，实弹草稿复验一句一个口径；
- 验收器文档 R-4/R-5/R-6 落地（R-1/2/3/7 经查早已在位）；7 个老 SKILL.md 补指针式 Known limitations 节；spec.R 注释英文化；
- 容器全量回归 21/21（见 §5b）。

### 4.6 文献锚定验收 + 修复波（2026-08-22）— Wave 3/4 共 12 模块

背景：用户指出 Wave 3/4 闸门未对照真实文献审、无真实使用模拟。本轮先补「采集」：按 `acceptance/exemplar-protocol.md` 每模块采 5 篇全文（PubMed/PMC，共 60 篇，卡片在 `acceptance/exemplars/<module>.md`），逐项比对模块输出 vs 论文惯例（只审 ①形似 ②话术）。
- **审计结论**（`acceptance/reports/<module>-exemplar-audit.md`）：14 条 FAIL，全部同一类——**原始变量名/机器字段泄漏到读者面**（rfs、race_black、mean_age、n_unweighted、drm_linear_2stage…）；约 48 条 WARN（诊断表混进主表、缺 Table 1、缺 PRISMA 流程图等）。
- **修复波**（codex terra high ×12 + `_shared` 显示名设施 1 位）：新增 `format_effect_table_for_display(display_names=, reader_facing=)` + `EFFECT_TABLE_DISPLAY_NAMES`（默认字节级不变）；各模块增 `--outcome-label`/`--modifier-labels` 等、诊断表迁 `qc/`、引擎调用/哈希迁 `provenance/`。fix log 附在各审计报告末尾：**约 52 项 fixed / 14 项 deferred**（deferred 均为需模块外数据的惯例项——PRISMA 流程、基线表、参与者流程——已写进各 SKILL.md Known limitations 并标 PMID）。
- **Fable 复验**：14 个 FAIL 关键词在 12 个 `_runs/<m>/out2` 读者面（draft/*.md, tables/*.md）0 命中（仅残留于机器 CSV，符合规则）；亲读 network-meta/propensity-score 草稿；顺手修 cpm 冒烟测试 `--outcome-label` 未 shQuote（测试假阴性）、network-meta 两处话术（`as specified by --order` 兜底改 `in the pre-specified order`；图例 `MD; values…` 改 `Effects are expressed as MD; …`）。中立目录复跑：原生 12/12 绿；容器 12/12 + _shared 8/8 全绿（首跑 propensity-score 冒烟红：修复器把 Windows Rscript 绝对路径硬编码进测试，已改 `R.home("bin")` 可移植写法后双平台绿）。


### 4.7 多模态图审 + 修图波（2026-08-22/23）— luna 看图 vs 论文图

背景：文字闸门看不见渲染缺陷。方法：11 个有图模块（sample-size 无图）各取 3 篇 PMC 论文的图（`acceptance/exemplars/figures/<m>/`，含图注）+ 我们全部 PNG，一次 `codex exec -m gpt-5.6-luna -i ...` 评（只审视觉/结构）。先盲打验证 luna 视觉（两张论文图逐项对像素，全对）。报告在 `acceptance/reports/figure-audit/`。
- **坑 1**：透明背景 PNG 在 luna 视图里是黑的 → 6 张被误判 FAIL；拍平重评后全是 WARN。透明背景本身定为缺陷（深色 PDF 阅读器同样黑）。
- **首审**（44 图）：7 真 FAIL（meta-engine 森林图表头叠印 ×2、trimfill 无图例；nma net heat 原始码、transitivity 标签裁切+箱体"错位"；cpm 列线图刻度不可读；dose-response knot 图注裁切）+ 6 透明背景 + ~24 WARN + 7 PASS。我亲眼核实 4 条 FAIL。
- **修图波**：terra ×11（brief `research/phase3/briefs/_figure_fix_common.md`）。**教训：terra 看不见图，修视觉缺陷基本靠猜**——meta-engine 表头改成字面 `
` 更糟、its 三个图例标题造成新 FAIL、latent-class 为了白底绕过 save_forest() 硬编码尺寸把图裁掉、nma 第一次被 codex 沙盒拒写（exit 仍为 0）。
- **Fable 亲手修 5 处**（各报告末尾 "Fable hand-fix log"）：meta-engine 臂名进列头+异质性两行；cpm 显示对象 nint=10 + 二值/零跨度轴；its 合并图例；latent-class→`_shared/forest.R` 加 `save_forest(bg=)`/`.auto_ticks()`/标题下行空间；nma transitivity 重写（16 个 design 只画得下 8 个标签是真因）+ 网络图画节点 + net heat 去覆盖字幕。
- **终评**：13 FAIL → 1（nma net heat：netmeta 自带布局的 design 标签与色条裁切，定为包限制）；PASS 7 → 13。中立目录复跑：原生相关模块全绿；容器 14/14（含 forest.R 下游 assoc/rcs/interaction）+ `_shared` 8/8 绿。
- **流程定论**：视觉缺陷的修复必须由能看图的主体闭环（Fable 亲看或 luna 复评），文字模型修图只配做"白底/图例文字"这类可文本验证的改动。


### 4.8 Phase-3 R1（2026-08-23）— `time-dependent-exposure` 新引擎 + `assoc-workflow` 率/聚类扩展

流程（brief：`research/phase3/briefs/_build_common.md` / `_gate_common.md`）：opus 建（worklog 续跑）→ opus high 闸（spec MUST 逐条 + 5 篇全文卡片 + 亲自破坏性复跑）+ luna 看图 → opus 修 → Fable 双平台复验 + 亲看图。
- **time-dependent-exposure**（新，~3.5k 行）：tmerge 计数过程单对象 → 病因别时依 Cox（死亡+出院双终点）+ 强制 naive "ever exposed" 对照（偏倚诊断）+ Fine-Gray 敏感性 + landmark/风险集匹配 + etm::clos() cLOS 整人 bootstrap + 关联/因果 PAF（因果档有假设门 + TD-17b 时变混杂必须真时变）；TD-01..TD-20 规则。闸：统计核心四项对抗全顶住（同 id 集、AJ≠1-KM、cLOS 非可加性可外部复现、PAF 门绕不过），5 blocker 全是旗标未接线（`--alpha` 不改 CI 文字、`--los-horizon` 空操作、`--day0-policy separate` 未实现、PAF 图题/图注估计量不一致、MISSING_LABEL 停机留半套产物）→ 全修；176/176 双平台绿；5 篇全文卡片（PMID 31151418/32047916/32102195/34036411/39754200）。已装 junction、路由表 + time 家族消歧树第 5 条。
- **assoc-workflow 扩展**：`--model poisson --offset VAR`（IRR、粗发病密度表、Poisson/quasi/NB 路由）+ `--model logistic --cluster VAR --cluster-method glmm|gee`（GLMM 给 ICC/MOR 单 profile 区间；GEE 明确不给）；AW-18..AW-43。硬约束验过：无新旗标的旧命令所有 CSV/MD/JSON/PNG **字节级不变**。闸 4 blocker（survey 模式 unweighted 敏感性漏 offset——估计 1.78 vs 正确 2.20；survey 下 family 标签全写 quasi 却带 AIC；`log(followup_years)` 漏进 Methods；Methods 三句机器碎片）→ 全修；268/268 双平台绿。
- Fable 顺手修：`_shared/forest.R` 长标题换行（旧 bug，所有森林图裁标题）、`.auto_ticks` 越界告警；TDE Figure 1 刻度改 1-2-5 梯 + 脚注底边距。
- 容器补包：graphPAF/ipw/TrialEmulation/episensr(需 libnode-dev)/GLMMadaptive/etm/optmatch；`AF` 已从 CRAN 下架不装。
- 遗留（open issues 汇总）：`_shared/spec.R` 未知键白名单需收录 8 个扩展键（现走模块本地桥）；`effect_table.R` ROW_ROLE_VOCAB 无 "estimand"；`build_forest_footnote()` 只认两种 p_interaction_method；`fmt_ci()` 分隔符随符号变。


### 4.9 Phase-3 R2（2026-08-23/24）— `agreement` + `target-trial`（套件 24 模块，Phase-3 收官）

同 R1 流程。
- **agreement**（~4.5k 行）：kappa 悖论组件自动升位、ICC 设计门、BA 临床限门、QBA（episensr 行=结局列=暴露方向手算核对）。闸四项对抗全净；2 blocker（宽表 kappa 路线 `--missing fail` 失效——NA 静默掉且散文写"无缺失"；AG-18 无分析数一致性检查）→ 修完，原生 124/容器 146 绿。建设期真 bug：**Rscript 顶层 `on.exit()` 在 stop() 时不执行**（staging 目录残留，用 `options(error=)`+`quit()` 替代——全套件适用教训）；episensr 2x2 方向；YAML 1.1 把 Yes/No 键静默转布尔。
- **target-trial**（~5.6k 行）：七要素 protocol 门（拟合前拒绝）、MSM-IPTW（手算复核到 2.2e-16）/CCW（宽限期不朽时间陷阱已闭）/sequential 三路线、竞争事件走 CIF 非 1-KM、TT-32 否定感知话术护栏（spec §10.8 可原文输出）。闸 5 blocker（轴标漏原始列名且扫描器不查轴、"the outcome of the outcome"、未知配置键静默忽略、ESS 标错 3.85 倍、TARGET 引文错刊+编造作者）+6 major（哨点：站点敏感性借用全队列 SE）→ 全修，320/320 双平台绿。builder 发现的 7 个数值级缺陷（合并权重模型 SMD 0.58→0.02、平衡诊断必须用当期未稳定权重、CCW 删失模型须分克隆臂拟合等）全部有 RULING 注释。
- 基建：`bin/medstat-r-route.ps1` 增 MEDSTAT_* 环境变量转发；容器补 vcd。两模块 junction 已装、路由表+因果家族纵向备注已加。
- 遗留 open issues（_shared 层，攒着下波做）：spec.R 未知键白名单收录扩展键；ROW_ROLE_VOCAB 加 "estimand"；build_forest_footnote 放开 p_interaction_method；fmt_ci 分隔符统一；forest.R 加 ci_sep= 与可选 P-interaction 列。
- 债务追加（2026-08-28，Phase-5 R2 flexparam）：survival-nonph 默认引擎的 spec 写手两缺口——`--exposure-type` 不入 resolved spec、`--weighted-logrank` 被 deparse 成 `c("fh01","fh11")` 不可回放；修任一都会破默认引擎字节冻结，S1 裁决维持不动，字节回归脚本以命令行补旗标绕行。

### 4.10 Phase-5 R1（2026-08-28）— 范本复刻制 SOP 首航：`hierarchical-endpoints` 上线（25 模块）

新 SOP（`acceptance/replication-sop.md`）全流程首跑：S0 范本采集（A 层 11 篇/B 层 19 篇、**6 组复算锚点**含 PARACHUTE-HF 逐字核验与 WINS/BuyseTest 跨包互算）→ S1 主会话审定冻结 → S2 opus 建设（138 断言自查绿）→ S3 复刻验收（**只判四项**：锚点复算 PASS/表格形似 FAIL 3/文字形似 FAIL 2/机械核 PASS——返修全部是"范文这样写而我们没有"，零条防御性挑刺，SOP 哲学落地）→ S4 修 7 条（含 2 条底线缺陷：HE-15 交叉校验浮点边界误伤改按对子数折算容差；DOOR 缺标签的裸 R 错误改 typed MS_LABEL_MISSING——根因是命名字符向量 `[["absent"]]` 直接 subscript-out-of-bounds 不走 NULL 分支，**通用教训**）→ 冒烟 148/148 双平台 → Fable 图形审 6/6（附录在 s3 报告）→ junction+路由（25 模块）。
旗标有效性机械检查（33 开关双向指纹比对）首战取代对抗闸的人肉接线检查，S3 读源确认非永真断言。
container 侧顺手抓出 self-controlled 测试的 system2 分号族第 7 例（裸 `"427;488"`）。
工程要点：win 统计量三量同框强制、分层时读者面一律原始配对百分比（加权值单独标注）、
`--strata` 只接分类变量、WINS 缺失值静默完整案例化被拦成 typed refusal。

**`self-controlled` 上线（2026-08-28，26 模块）**：同 SOP 全流程。S3 四项全 PASS（返修 10 条 4 中 6 小，
含三条"草稿陈述与实际执行不符"的不编造底线项）；S4 修 10 条断言 171→215；主会话图形审抓 4 条图形返修
（SCRI 示意图轴与参照期自相矛盾=按 role 筛窗漏掉 reference、暴露标签裁切、_shared forest 空挂交互列、
零事件窗缺 NA）交 S4b 修完 →222/222 双平台。建设期亮点：SCRI 不用 standardsccs（包的连续观察期语义会把
washout 灌进参照人时，实测 3.77→2.00 py），自建同似然估计器并与包函数在无 washout 场景互钉 1e-6；
S3 验收位实测背书该裁量。通用教训：命名字符向量 `[["absent"]]` 是 subscript-out-of-bounds 不走 NULL 分支
（typed error 的 lookup 一律用 match()）；ggplot 分层画点会按图层顺序训练离散轴（NA 行乱序，
用 scale_y_discrete(limits=) 钉死）。遗留入 §4.9 债务堆：`.forest_subgroup()` NA 估计印空串无钩子。

### 4.11 Phase-5 R2（2026-08-28）— 生存三升级第一弹：`recurrent-events` 上线（27 模块）

范本采集在小主机（A 层 10 篇/B 层 36 篇，efetch 逐条验真），S1 冻结（C-3 缺口采 joint frailty
结构锚+方向锚双料；V-2 双列冲突裁决：首次+全部为默认产出，typed warning，心内档 hard fail——
lens4 卡-19 第 1 条据此修订）。S2 建设 173 断言双平台 → S3 返修 12 条（含 W-9/W-7 显著性话术
不同轨、frailtypack 关联参数零值误标 1、WLW 宽表把随访截尾静默吞掉三条底线项）→ S4 全清 197/197，
`|| TRUE` 永真断言族第三例歼灭（改真断言 RD 53.0/NNT 18.87）。**PACK 偏离一处经 S1 批准**：
joint frailty 表脚注 "greater than 1"→按 `parameters$null_value` 动态代入（frailtypack 终末风险
`u^alpha·λ0·exp(Xγ)` 的无关联零值是 0，Wald P 手算互钉 e-13 位），正确性压倒模仿，PACK 附录留痕。
Fable 图形审 20 张抓 3 缺陷亲修：P 阈值注记 `p=<0.001` 双符号（新助手 `re_p_label` 统一 6 处
调用点）、JAMA 档双联图 CI 分隔符硬编码逗号与森林图连字符打架（改跟 `fmt$ci_sep`）、概率轴被
1.25 注记留白顶到 120%（加 100 上限）；顺手修 `--spec` 回放被 provenance `*_resolved` 信息键
卡死 + 路由器 `/ws` cwd 被打回 /tmp（bin/medstat-r-route.ps1）。定版 202/202 双平台，
demo1/demo3 重放验图通过。junction+路由 27 模块+生存家族消歧注（复发事件 vs 竞争风险 vs 纵向）。

**multistate→competing-risks 升级（2026-08-28）**：范本包同波小主机采集，S1 冻结批准三处偏离多数派
（作为竞争风险升级引擎交付等）。S3 返修 13 条全清，根因精华：`--test-markov` 活路径三连坑
（AUC.test 要 `msdata` class+attr、`to`=状态数非 max(tmat)+1、**id 必须 1..n 否则内部 bootstrap
重抽不到人**）；`summary(pt, from=2)[[1]]` 是空的（按状态索引陷阱）；`ms_resample()` 用 `%in%`
子集会把重复抽样降级成子抽样。AUC.test 的 P 值自身是 10 次 bootstrap（同数据 0.0008↔0.196），
判决语句只作描述不作决策闸——V-4 三分支（拒绝=42640878 逐字/保持/无可用统计量）。环境签名补平台
维度：跨平台字节基线显式 SKIP 并自报原因，不再假红。Fable 图形审 13 张抓 1 条（泳道图 legend("top")
遮顶部轨迹→`ms_legend_above()` 移出绘图区+图例矩形不进数据区的机械断言）。定版：原生 277/0、
容器 276/0+1 显式 SKIP、旧命令 138 文件字节冻结全程未破。

**flexparam→survival-nonph RP 第二引擎（2026-08-28）**：S3 判 ④PASS ①②③FAIL 返修 13 条——
①的三连是本波最重：`R=S/S*` 自洽断言写成恒真式（**永真反模式第三例**，修后 R/S/S* 三源独立互证，
三独立估计源之间无 1e-8 恒等式可断言，S1 批准 25% 相对一致性容差+合成网格保留 1e-8，PACK C0-1-S4 行）；
`expected_surv()` 漏除 time_scale（天单位下 199/200 行 NA 而自检照样 PASS→补"NA 超阈即 FAIL"护栏）；
`--exposure-type` 未接线（多分类暴露崩溃→逐水平 HR(t) 曲线/切片/对比全套）。**RP-09 S1 修订裁决**：
EHR≤全因 HR 从硬断言降 typed warning（出处 L&R 2009 四年龄组是"协变量与背景死亡强相关"特例），
锚-5 语境冒烟保留硬断言，PACK 附录 D 9-S4 行留痕。新断言 `reported_ratios_estimable` 当场抓获
demo2 简并（参照层无超额死亡→EHR 发散 7.7e5），S1 裁决重切（新 EHR 3.60/18.82/5.18 对真值
3.14/17.14/5.14，曲线入非参 95% 带 200/200）。Fable 图形审 4 条 `rp_survival` 家族返修
（概率轴 120%、风险表/x 轴缺 t=0（breaks 从首事件时间起算的根因）、长副标题裁断、末端标签贴边），
修复以 `attr(p,"rp_axis")` 出数字供机械断言。定版 325/325 双平台（S3 基线 216→+109 真断言），
默认引擎字节冻结未破。债务：spec 写手两缺口维持不动（见 §4.9）。

### 4.12 知识完整性修补批（2026-08-28 晚）— lens 审计驱动的一次性补齐

起因：SKILL.md 撰写工艺调研（research/skillmd-craft/，五份 lens 报告+SYNTHESIS）。判决摘要：md 无通用填充
（K4=0.7%）、契约准确率 ~99.9%（全套正文仅 1 处事实错）、但 W1 四家整族缺 QC 规则码（G1）+
~20 个实质旗标失载（G2）。据此执行：
- **文字修正批（sonnet）**：D-1..D-6 全清（cpm QC 范围含 description、assoc 率结局 AW-18..26 补述、
  meta 幽灵引用删除、HE spec 字段纠写、multistate help 默认值、ps_qc 过期注释）+ G3 三家 limitations +
  G4 指针 + G2 存量旗标补录；七个受影响模块冒烟复跑全绿，competing-risks 字节冻结三验未破。
- **G1 四家 QC 族（opus×4 并行）**：trend TR-01..16（106→181）、baseline BT-01..23（76→133）、
  survey SD-01..21（102→159）、rcs RC-01..20（105→171）——铁律=每条规则挂出处（Hard rules/审计
  已证缺陷/指南），只增不改，双平台绿。亮点：survey 把八条悬空 MINOR 审计发现转成运行时守卫且
  SD-01 造了真判别器；rcs 逐条用现行代码复核审计前提，废掉一条过时前提（BUG-02 已修）避免发明拦截，
  并顺藤抓出新活缺陷——weights-only 跑法 Methods 假称含 strata/PSU（主会话当场修：rcs_report.R 设计
  元素句按实际提供动态拼，双平台复跑绿）。
- **制度沉淀**：SOP S2 自查新增**旗标文档覆盖率检查**（comm -13 级成本，G2 类缺口出生即堵）；
  SKILL.md 撰写规范 v1 六条入 SYNTHESIS §2（否定句按"出处/相关/token"三问审查而非按极性，反例转写制，
  防御性内容预算制，不回溯重写老模块）。
- 教训入库：并行位共享 scratchpad 根目录会互相覆写裸日志名（各用子目录）；容器路由过 PowerShell 管道
  会截断 stdout（退出码可信，完整日志要在 WSL 内重定向）。

### 4.13 体检 + MCP 化（2026-09-02）

四路体检：原生/容器全量回归（35+35 单元全部退出码 0）、**不知情用户端到端模拟首次执行**（补课第 2 项：
四个真实任务只靠路由器+文档跑到发表级产物，路由零回退，39 次调用 1 次失败）、MCP 可行性评估与原型。
盲测抓到开发者视角审计全部漏掉的红线级缺陷：joint frailty 未收敛（frailtypack istop=4）被当结果——
全部 HR `1.65 (1.65–1.65)` P<0.001、QC 0 触发、草稿解读为真发现。修法：引擎读 istop → `MS_MODEL_NONCONVERGED`
→ 整块扣发（表 `--`+脚注 / Results 只写未收敛 / 不进 effect_table / results.json `converged:false`）→ 新增
RE-21/22/23（未收敛/零宽 CI/估计落 CI 外，critical）；主估计器未收敛则终止。同批：competing-risks `Surv(get(time))`
被同名数据列遮蔽裸崩（五处改 as.formula 构造，138 文件字节冻结未破）、meta-engine 缺统一收束行、assoc→rcs
handoff 丢标签、六条文档摩擦（路由器新增 §6 Labels 总表；`.rds` 假交接改口）。
**MCP 化**：薄壳 `mcp/server.py`（FastMCP，4 工具 `list_modules/describe/run/read` + 路由器/SKILL/help 资源），
封套含 `engine_warnings` / effect_table 主载荷 / `degenerate_estimates`（盲测直接输入，封套层即可拦住上述假结果）；
stdio 空闲超时 30 min 故全同步；容器路线复用路由器（实测无截断）；71/71 验收；`.mcp.json` 项目级，会话内实测可用；
27 份 SKILL.md 加 "Via MCP" 段（CLI 路径并存）。关键陷阱：stdio MCP 子进程必须 `stdin=DEVNULL`。
教训：回归位不得以"等后台任务"结束回合（两位各犯一次）；`res$flag` 布尔标志会被 `$` 部分匹配吞掉同前缀取件；
容器路由器经 PowerShell 宿主偶发 `SetConsoleWindowTitle` 管道 flake（重试即过，MCP 壳未复现）。

### 4.14 出版规范契约层（2026-09-04）

MCP 保留 `list_modules/describe/run/read` 旧契约，并新增第五工具
`medstat_validate_publication`；`medstat_run` 仅新增可选 `study_contract`。每次执行在请求的输出父目录下分配
UUID v4 独占叶目录，返回 `requested_outdir`，避免旧产物混入。共享 schema 版本化覆盖 StudyContract、
LiteratureEvidence、PublicationReview、PublicationManifest；成功收束统一写出 manifest、review、artifact index、
results outline 与 value map 五项产物，并登记流式 SHA-256 与 run registry。effect table 不再以少数列猜测，完整 20 列候选
必须真正通过共享 R `validate_effect_table()`；模块本地估计表仍只作为兼容摘要。响应预算采用结构化删减，任何长度下
均保持严格 JSON；非有限值转 `null` 并留下结构化 warning。四态统一为 `blocked/needs_input/review_required/
ready_for_manuscript_integration`。规则适配读取共享 universal/module v1 数据，执行 artifact aliases 与存在性检查；
自动检查和人工待审在 review 中分栏，不把尚无语义值映射支持的跨产物核对或图形字体/裁切审阅伪装为已自动完成。

### 4.2 各模块自身审计记录

深挖的模块级 audit（正确性/统计/健壮性/代码审查）：
- `skills/rcs-analysis/tests/`：`audit-statistics.md` / `audit-robustness.md` / `audit-code-review.md` /
  `validate-linear-poisson.md` / `validate-logistic.md` / `validate-survey.md`
- `skills/survey-design/tests/`、`skills/baseline-table/tests/`、`skills/assoc-workflow/tests/`、
  `skills/trend-analysis/tests/`、`skills/causal-mediation/tests/`、`skills/missing-data/tests/`、
  `skills/interaction-analysis/tests/`、`skills/competing-risks/tests/`：各自 `audit-findings.md`
  （发现的问题，对抗性深审、目标证伪）+ `audit-resolution.md`（逐条处置记录，全部修复且未拒绝
  任何一条，每条都有可重跑的回归断言）

跨模块 acceptance（人类评审视角）：`acceptance/reports/`
- `rcs-analysis-consensus-gap.md` + `-v2.md`
- `survey-design-acceptance.md`
- `baseline-table-acceptance.md`
- `assoc-workflow-acceptance.md`
- `trend-analysis-acceptance.md`
- `causal-mediation-acceptance.md`
- `missing-data-acceptance.md`
- `interaction-analysis-acceptance.md`
- `competing-risks-acceptance.md`

四个新模块（causal-mediation / missing-data / interaction-analysis / competing-risks）的验收路径：
round-1 acceptance 打分卡首判 `MS_ACCEPT_FAIL`（发现 blocker/major），全部工单转入各自的
`audit-resolution.md` 逐条修复 + 补回归断言 + 全量重跑确认，`_shared/` 全程未被这四个模块中的任何
一个改动过一个字符（各自 resolution 文件里都有独立复核记录）。

评审哲学（`acceptance/judge-rubric.md` 的落地版）：圈内共识优先，顶刊+官方指南的通行做法就是标准；
"不够严谨但符合惯例"不算缺陷，"违背官方规则/数字不自洽/编造"才算。

### 4.14 引擎缺陷登记表清偿批（2026-09-02）— 修复 B_engine_traps.md 4 项 open work order

来源：`D:\research\pressure-injury\playbook_intake\B_engine_traps.md`"Open work orders"表登记的 6 项里的 4 项（其余 2 项——`_shared/forest.R` 标题裁字、competing-risks 绝对风险 OOM——不在本轮范围）。

- **#1 rcs-analysis `.fitted_n()` 假 N**：复核后发现 `rcs_core.R` 现行代码**已经是修过的**（`fit[["n"]]` + `nobs(fit)` 兜底，注释里明确写着"`` `$` `` partial-matches"的坑），文件 mtime 2026-08-28——大概率是当天 G1 QC 规则批（见 §4.12）顺手带过，但登记表没同步。用 C3 量级模拟数据（n=19818，注入已知缺失）独立复核一次，`obj$n`/`obj$n_dropped` 与真实完整病例数精确相符；模块自带 `tests/run_smoke_test.R` 第 6b 节本就用 `survival::pbc` 复刻了当年 bug 的确切数字（真值 n=186/events=161 vs 历史 bug 会读出 n=418/events=25），180/180 全绿里包含这条。**未改一行代码**，只是登记表滞后，予以更正状态。
- **#6 rcs-analysis 曲线图缺关闭 P 值注记的 CLI 开关**：`rcs_plot.R::plot_rcs_curve()` 内部早已接受 `annotate_p`（默认 TRUE，overlay/stacked 两种布局都尊重它），只是 `run_rcs.R` 从未把它暴露成命令行参数。加 `--annotate-p TRUE|FALSE`（默认 TRUE，不给旗标时字节级不变），透传到唯一的绘图调用点。180/180 回归绿；`--annotate-p FALSE` 抽查渲染确认图上不再有 P-overall/P-nonlinear 文字，`_results.json` 里的数字不受影响。
- **#2 assoc-workflow `quantile_grouping()` 对二值/零膨胀暴露崩溃**：`assoc_core.R` 加了检测——切点并列到 `k < quantiles`（原来只是 warning）时，按暴露的非缺失取值种类数分流：≤2 种（二值/近常量，结构性天花板，不是数据问题）优雅跳过分位数分组（`qinfo$skipped=TRUE`，run 正常完成，主效应仍走 Model 1/2/3 连续暴露行即二值 OR/HR，分位数表写一行说明，绝不自动取反）；>2 种仍并列（真零膨胀/重度偏态）则 `stop()` 明确报错（`MS_QUANTILE_GROUP_EMPTY`，指出零膨胀+建议预设分档），不再让崩溃留到深处的 `contrasts()` 报出一句看不懂的错。**修复过程中真抓到一次回归**：第一版把"取值种类==2 就无条件跳过"写死，直接打穿了 assoc-workflow 自带回归里一个合法的 `--quantiles 2` 二值暴露聚类分位表用例（该用例本该正常产出 2 组，含真实 Events/Non-events/Clusters-represented 列）——停下来查明根因后改为"只在切点真的并列时才分流"，那条回归恢复绿。用构造数据复核：61.6% 患病率二值暴露 + 默认 `--quantiles 4` → exit 0，分位数表说明行在，Model 3 OR≈1.61；82% 零质量堆积的连续暴露（448 个不同值）+ 默认 `--quantiles 4` → exit 非零，报错文本点名"zero-inflated or heavily skewed"。assoc-workflow 全套回归 272/272（含那条被打穿又修好的聚类分位表用例）。
- **#3 assoc-workflow 亚组引擎"改名副本"静默全 NA（L-5 陷阱）**：`subgroup_forest_table()` 加两层：(a) 跑之前用**内容**（非列名）比对每个 `--subgroups` 变量与每个 Model 3 协变量，逐行值相同即 `stop()`（`MS_STRATIFIER_IS_COVARIATE_COPY`，点名是哪个协变量的改名副本），不用等到某层模型退化才发现；(b) 每层拟合前检查调整集里每个协变量在该层内的非缺失取值种类数，==1 的从该层模型剔除+`warning()`+记进该行 `notes` 列，其余层照常。构造数据复核：`careunit_sub` 是 `careunit_grp` 的逐值复制 → 触发 (a)，run 前即报错；`site` 分层下 `rare_flag` 仅在 `site==C` 内为常量 → 触发 (b)，A/B/C 三层全部拿到有限估计（C 层 notes 注明剔除了 rare_flag），换作旧引擎 C 层会静默 NA、exit 0。assoc-workflow 全套回归 272/272。

**影响范围**：只涉及输出的 N 读数（#1，实为确认已修）、新 CLI 开关 `--annotate-p`（#6）、分位数表说明行/二值暴露主效应呈现路径（#2）、亚组表 notes 列 + 运行前报错（#3）。**统计计算本身（点估计/CI/P 值的算法）在这 4 项里一处都没有改变**——#1 是读数修正，#2/#3 只加检测分支，#6 只加绘图开关。改动文件：`skills/rcs-analysis/scripts/run_rcs.R`；`skills/assoc-workflow/scripts/assoc_core.R`、`skills/assoc-workflow/scripts/run_assoc.R`（`rcs_core.R`/`rcs_plot.R` 未改动，backup 目录里没有它们）。备份：改前快照存于各自 `scripts/_backup/*.bak-20260902`。测试：`rcs-analysis/tests/run_smoke_test.R` 180/180、`assoc-workflow/tests/run_smoke_test.R` 272/272，两套件里**原有断言零回退**（唯一一次原有断言变红——上述 #2 修复过程中的聚类分位表用例——已定位根因、改对设计后复跑转绿，未通过改测试凑绿）。`B_engine_traps.md` 对应 4 条状态改为 `engine fixed (2026-09-02)`。

**小主机同步**：`rsync -av --partial --inplace`（WSL 内）把 `skills-dev/medstat/skills/` 整体推到 `user@research.invalid:~/medstat/skills/skills/`；md5sum 逐一核对 3 个改动文件（`assoc_core.R`/`run_assoc.R`/`run_rcs.R`）本机与小主机字节级相同。容器内冒烟：`~/bin/Rscript-medstat` 跑一段针对性脚本（logistic RCS，n=19818，注入 1234 行已知缺失）复核 #1 修法在小主机的 `medstat-r` 容器里同样生效——`engine-reported n = 18584`，精确等于真实完整病例数，明确区别于历史 bug 会读出的 null.deviance 截断值(8146)。

### 4.15 fable-review 科学层体检（2026-10-03）

以 `main` d28cbae 为基线，对 27 模块和共享统计层做五组审计；`research/fable-review/PROGRESS.md`
逐项记录 64 条发现，其中 62 条列入修复、A10/B10 两条裁决不改。修复覆盖调查设计方差与自由度、
中介和目标试验估计量、生存与复发事件、meta/NMA/MR/诊断内验、预测模型 IPCW Brier、潜类收敛与
类结局推断，以及 MCP 参数传递。D-b1 裁定 MR-Egger CI 与 P 同用 `t(n−2)`；D-NM-1 为两治疗
NMA 使用解析 rankogram，消除 `netmeta` 的矩阵降维崩溃。逐项数字与保留事项见
`research/fable-review/FINAL_REPORT.md`。本轮容器全量回归：`_shared` 9/9、27 模块 smoke 27/27、verified 27/27，退出码均为 0（最多两项测试同时运行）；MCP Python 套件 63 passed、3 skipped。正向数值 oracle 矩阵经容器路径适配及 2400 秒单项时限后 27/27 模块通过（每模块 smoke 与 verified 均过）；原样命令的既有路径不兼容及默认时限问题见终报。


### 4.16 fable-review-2 补强批（2026-10-04）— 套件 27 → 33 模块

在 4.15 体检之后做的功能补强，15 个工作包（WP-F1..F3 修复、WP-N1..N12 新增/扩展），由 sonnet 包代理实现、
工头逐包复跑双平台 smoke 后逐个提交，规格与工作日志在 `research/fable-review-2/`（`specs/`、`worklogs/`、
`FINAL.md`、`REGRESSION.md`）。新增 6 个模块：`ordinal-regression`、`did-analysis`、`interval-censored-survival`、
`quantile-regression`、`corr-structure`、`dta-meta`；扩展 6 个既有模块：`baseline-table`（配对检验 + Cochran-Armitage /
Jonckheere 趋势）、`survival-nonph`（描述性 KM 路线）、`sample-size`（等效性/整群/重复测量/生存非劣效 6 种新设计，
共 24 种）、`longitudinal-change`（`--engine glmm`）、`rcs-analysis`（`--engine gam`）、`assoc-workflow`
（`--entry-time` 延迟入组 + 非劣效/等效框架）。所有既有路线按 byte-freeze 验证（改前改后输出 md5 一致，仅规格点名的
文件可变）。路由器 `skills/medstat/SKILL.md` 与本表模块数同步为 33，MCP `_modules()` 解析出 33 个模块。
容器 R 镜像 `medstat-r` 同日重建，新增 brant/icenReg/mada/TOSTER/clinfun/did/glmmTMB/longpower；原生 R 缺 icenReg、
did、mada 等时对应路线给 typed `MS_MISSING_PACKAGE` 拒绝且不写科学产物，smoke 接受两种结果。逐包状态、提交哈希、
全量双平台回归表见 `research/fable-review-2/FINAL.md` 与 `REGRESSION.md`。

### 4.17 自动化对接批（2026-10-09）— MCP 5 → 7 个工具

决策：MedStat 是唯一的分析层；GT103 上的课题自动发现系统只交一份冻结的"分析方案"，不再自带估计器、诊断回放或审稿器。规格与工作日志在 `research/automation-integration/`（`SPEC.md`、`worklog.md`）。WP-I0 上游化 GT103 本地补丁（Linux 容器路由 `mcp/linux_runner.py`，镜像/读根/运行根走环境变量；语义键增加 `timepoint` 与 `strata` 别名；`publication_review` 的 `check_status` 增加 `pass`；`competing-risks` 的 `absolute_risk_ate` 只把声明的模型列交给 CSC，修掉"未用的 status/time 列使第一列预测变量被吞"）。WP-I1 `medstat_run_scheme`（`analysis_scheme.v1`：`frozen_hash` 与数据 sha256 先验证，逐步走与 `medstat_run` 同一条 `_execute_run`，聚合状态 completed / completed_with_failures / failed / non_estimable，同 `frozen_hash` 幂等）。WP-I2 `_shared/scripts/model_diagnostics.R` 写 `qc/model_diagnostics.{json,csv}`（assoc-workflow 每个模型层、rcs-analysis 样条模型与线性对照；logistic 用 lpSolve 符号设计可行性 LP 判分离，判不了就 null+原因），QC 新规则 AW-51 / RC-22 仅在触发时追加（干净运行的 QC 表字节不变）；assoc-workflow 的 `model_progression.csv` 新增可选 `contrast` 列（`per_unit`/`reference`/`vs_reference`/`trend`）；rcs 的 RC-12 严重度由 high 改为 medium 以与"不阻断"一致；`degenerate_estimates` 不再把检验统计量行（effect_type `other`、无区间、有 P 值）当作退化估计。WP-I3 `medstat_review`（`mcp/review_slot.py`，仅结果逻辑与措辞，不碰期刊层）：后端由 `MEDSTAT_REVIEW_BACKENDS` 指向的 JSON 配置（`codex_exec` / `command` / `none`），未配置即 dry run；只给聚合量、1..9 计数显示为 `<10`、拒绝行级键；答案必须通过 `llm_review.v1`，否则记为失败而不修补；`medstat_run` / `medstat_run_scheme` 仍无网络且从不调用审稿器；产物 `review/*` 被排除在引擎产物锚与人工证据之外。

---

### 4.18 descriptive-distribution 并入（2026-10-11）— 套件 33 → 34 模块

B2（Astra 起草、Claude 审查）的 `descriptive-distribution` 0.2.0 并入为模块 34：运行器复用套件 `skills/_shared/scripts/run_record.R`（不再随模块携带副本）；`module_rules_v1.json` 追加 `PUB-M-DESCDIST-001`；路由表、README 模块表与 MCP 计数同步为 34。既有模块未改动。自动化侧（GT103 仓库 `config/schemas/medstat-modules.json`、briefs 再生成）尚未同步。

---

### 4.19 常驻服务与认人把关（2026-12-20）— 1.0.0

MCP 从每会话一个 stdio 进程改为一个常驻服务（`mcp/service.py`，`127.0.0.1:18934`），Claude / AGY / Codex 三家共用，地址里报名字（`?agent=`）；每次调用开一个工作进程（`mcp/worker.py`），引擎更新后下一次调用即新代码。认人把关（`mcp/gate.py`）：放行名单取 lab-evidence 的 `CLEARED_AGENTS`（现只有 claude），受限数据按路径里的数据集名、受限课题目录、表头行级标识列和运行记录认；局外客户端一句话拒绝并说交给 Claude。工具与资源逐字不变；回复多 `effect_preview`、`error`、`status_reason`。顺手修了运行登记文件锁在 Windows 上读被锁字节导致的偶发 `[Errno 13]`。R 引擎未改。施工 Codex gpt-6.3-astra（medium）按规格写，Claude 审查补修。验收见 `skills/_shared/docs/ACCEPTANCE-1.0.0-20261220.md`（含没过、没跑的项），服务说明见 `skills/_shared/docs/SERVICE.md`。

## 5b. R 运行时与容器路由（2026-08-14 新增）

**默认路由**：`Rscript`/`R` 现在解析到 `skills-dev\medstat\bin\`（已挂用户 PATH 头部）的垫片，自动转发进 WSL Docker 容器 `medstat-r:latest`（rocker/r-ver **4.6.0** + 全套 86 核心包 + rstan/TwoSampleMR/CMAverse），对 cmd/PowerShell/Git-Bash 三种 shell 行为一致——从此不存在"agent 不认 R"或 Git-Bash 派生段错误问题。

- 镜像定义：`docker/Dockerfile` + `install_packages.R`（层1，核心 85 包）+ `install_packages2.R`（层2：epiR 需 GDAL/GEOS/PROJ 系统库 + 尽力档）；重建：WSL 里 `docker build -t medstat-r:latest .`
- 垫片：`bin\medstat-r-route.ps1`（核心）；`Rscript.cmd`/`R.cmd`/无扩展名 `Rscript`（Git-Bash 用）
- **原生快通道**：`Rscript-native` 命令，或设 `MEDSTAT_R_NATIVE=1`（本机 C:\Program Files\R\R-4.6.0）
- 调试：`MEDSTAT_R_DEBUG=1` 打印收到的 argv 和生成的 bash 命令

**三个来之不易的坑（都已在垫片/测试中修死）**：
1. `wsl.exe` argv 边界会把含空格参数搅成 `~+~` → 垫片改为把命令写成临时 .sh 文件执行，不走 argv；
2. **Unix Rscript 把脚本路径中的空格编码成 `~+~` 放进 `--file=`，且 `commandArgs()` 返回未解码原文**——套件所有模块的 here-locator 都解析 `--file=`，因此 `D:\research` 单独挂载为无空格挂载点 **`/ws`**，垫片优先翻译到它；
3. Unix 的 `system2()` 是拼字符串交给 `sh -c`，**参数值里未引号的 `;` 是命令分隔符**（sample-size 冒烟的 `--pm-args "type=b;..."` 在 Linux 被腰斩）→ 测试助手已逐参数 shQuote；其他模块若自造 system2 调用需同样处理。

**容器验证记录（2026-08-14 全量完成）**：**21/21 模块冒烟在容器内全绿**（exit 0 零残留）；期间抓出并修死同族可移植性坑第 4~6 例——network-meta/survey-design/baseline-table 测试助手的未引号 `;`（斩参数）与 `>=`（变 shell 重定向，目录里真的写出过名为 "=40" 的文件）、check() 的向量 detail 炸 sprintf——全部是**测试助手层**问题，引擎零缺陷；涉改模块（sample-size/network-meta/survey-design/baseline-table）已原生复跑确认无回归。镜像补第 4 层 **pandoc**（gt 的 docx 导出必需，缺失时表现为 docx 静默不产出——causal-mediation 容器 201/201 复验通过）。

## 5. 安装状态

`C:\Users\example-user\.claude\skills\` 下 junction 清单（2026-08-14 核对，9 模块全部装齐）：

| 链接名 | 目标 | 状态 |
|---|---|---|
| `_shared` | `src\medstat\skills\_shared` | 沿用（此前已建） |
| `rcs-analysis` | `src\medstat\skills\rcs-analysis` | 沿用（此前已建） |
| `survey-design` | `src\medstat\skills\survey-design` | 沿用（此前已建） |
| `baseline-table` | `src\medstat\skills\baseline-table` | 沿用（此前已建） |
| `assoc-workflow` | `src\medstat\skills\assoc-workflow` | 沿用（此前已建） |
| `trend-analysis` | `src\medstat\skills\trend-analysis` | 沿用（此前已建） |
| `causal-mediation` | `src\medstat\skills\causal-mediation` | 本次新建 |
| `missing-data` | `src\medstat\skills\missing-data` | 本次新建 |
| `interaction-analysis` | `src\medstat\skills\interaction-analysis` | 本次新建 |
| `competing-risks` | `src\medstat\skills\competing-risks` | 本次新建 |
| `propensity-score` | `src\medstat\skills\propensity-score` | Wave 3（2026-08-14） |
| `cpm-pipeline` | `src\medstat\skills\cpm-pipeline` | Wave 3（2026-08-14） |
| `latent-class` | `src\medstat\skills\latent-class` | Wave 3（2026-08-14） |
| `survival-nonph` | `src\medstat\skills\survival-nonph` | Wave 3（2026-08-14） |
| `longitudinal-change` | `src\medstat\skills\longitudinal-change` | Wave 3（2026-08-14） |
| `dose-response-meta` | `src\medstat\skills\dose-response-meta` | Wave 3（2026-08-14） |
| `sample-size` | `src\medstat\skills\sample-size` | Wave 3（2026-08-14） |
| `mendelian-randomization` | `src\medstat\skills\mendelian-randomization` | Wave 3（2026-08-14） |
| `meta-engine` | `src\medstat\skills\meta-engine` | Wave 4（2026-08-14） |
| `diagnostic-accuracy` | `src\medstat\skills\diagnostic-accuracy` | Wave 4（2026-08-14） |
| `its-analysis` | `src\medstat\skills\its-analysis` | Wave 4（2026-08-14） |
| `network-meta` | `src\medstat\skills\network-meta` | Wave 4（2026-08-14） |

建链命令：`cmd /c mklink /J "C:\Users\example-user\.claude\skills\<name>" "src\medstat\skills\<name>"`
（PowerShell 下用 `cmd /c mklink /J ...` 执行，Bash 里直接调用同一条 cmd 在本机环境未生效，改用
PowerShell 内联 `cmd /c mklink` 才成功——留个坑记录）。四个新链接本次用 PowerShell 内联 `cmd /c mklink /J`
一次性建好，`--help` 逐个验证 exit 0（见 §4.1）。
