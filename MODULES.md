# 模块与模型清单

2026-12-22 · Windows 本机源码快照 · 不含模型权重、账户和课题数据库

**建议先看**　需要统计分析时直接查下方模块名。只用统计、图像定量或基础绘图可以跳过全部模型。接收方按需安装依赖，包内 README.md 给出操作顺序。

## 主程序与扩展

| 目录 | 提供的功能 | 接收方准备 |
|---|---|---|
| src/engram | 5.1.0 跨项目记忆，语义、情景、程序三类检索，按日期召回，现状对账，待整理新卡清单 | 空库启动。BGE 和 Harrier 按需添加 |
| src/lab-evidence | v4 课题账本、原文引证、数值核查、参考文献、R/Python 与 medstat、omicstat 结果入账、文献进货、快照与值守 | 自有文献库和证据。E5 可选 |
| src/literature | 开放文献采集、分段、索引和检索，支持临床、组学、疫苗三个库 | 本地建库。自动抽取需外部策略与模型接口 |
| src/medstat | 1.0.0 常驻服务，医学统计、生成表图、方案执行、审查与发表检查 | R、相关包或容器 |
| src/omicstat | 12-20 公开版 v2 内核、模块注册表、管线依赖、运行记录、参考服务代码 | 独立 R/Python 分析环境、参考数据 |
| src/research-workbench | 临床研究建项、数据字典探查、小样本隐私检查 | 替换示例数据源与远程配置 |
| src/cellgemma | 本地加载和文件验证脚本 | 自备权重及兼容运行环境 |
| extras/hooks | 受限数据外发提示、Codex 调用检查、Engram 上下文恢复 | 手动审阅和启用，示例规则不能替代机构合规检查 |
| extras/medstat-runtime | R 容器构建参考 | 不含镜像 |
| clinical-skills-hub | 5 个外部仓库的 845 条技能目录及检索、重建脚本 | 本地目录在 index/catalog.tsv，第三方技能正文另取 |

## 需要另下的模型

| 代号 | 模型与下载页 | 用途 | 本机文件量 | 解压目录下的位置 |
|---|---|---|---:|---|
| e5 | [多语种 E5 Base](https://huggingface.co/Xenova/multilingual-e5-base) | 证据检索与语料向量 | 0.295 GB | `models/engram-embed` |
| bge | [BGE Reranker v2-m3](https://huggingface.co/onnx-community/bge-reranker-v2-m3-ONNX) | Engram 候选记忆重排与召回门控 | 0.588 GB | `models/bge-reranker-v2-m3-int8` |
| harrier | [Harrier 0.6B](https://huggingface.co/microsoft/harrier-oss-v1-0.6b) | Engram 语义检索，需 CUDA 环境 | 1.208 GB | `models/harrier-oss-v1-0.6b` |
| cellgemma | [CellGemma E4B](https://huggingface.co/google/cellgemma-e4b) | 单细胞模型接口，含 13 组解码器及配套资源 | 15.606 GB | `models/cellgemma-e4b` |
| Ollama | [BGE-M3](https://ollama.com/library/bge-m3) | Literature 独立向量检索，和上方重排器用途不同 | 依所选标签 | Ollama 管理 |

本机四套 Hugging Face 文件合计约 17.70 GB，其中 E5 和 BGE 合计约 883 MB。大小按十进制计算，含分词器等配套文件。包内 models/manifest.json 记录仓库、版本、文件名、字节数及 SHA-256。在线服务、模型许可和账户由接收方自行处理。

## 四个科研工作流

| 文件夹 | 用途 |
|---|---|
| clinical-skills | 临床研究选题、设计和可行性初筛 |
| ai-manuscript-review | 方法学、正文、补充材料与代码审阅 |
| no-anchor | 独立复核，减少前一轮结论的影响 |
| slidedoc | 高密度讲义与图文报告 |

## MedStat  ·  34 个临床分析模块

每项入口位于 src/medstat/skills/ 下的同名目录。另有 medstat 路由和 _shared 公共组件。

| 模块 | 用途 |
|---|---|
| agreement | 测量一致性 |
| assoc-workflow | 观察性关联分析 |
| baseline-table | 基线特征表 |
| causal-mediation | 因果中介分析 |
| competing-risks | 竞争风险 |
| corr-structure | 相关结构 |
| cpm-pipeline | 临床预测模型 |
| descriptive-distribution | 分布与描述统计 |
| diagnostic-accuracy | 诊断准确性 |
| did-analysis | 双重差分 |
| dose-response-meta | 剂量反应 Meta 分析 |
| dta-meta | 诊断试验 Meta 分析 |
| hierarchical-endpoints | 层级终点 |
| interaction-analysis | 交互效应 |
| interval-censored-survival | 区间删失生存分析 |
| its-analysis | 中断时间序列 |
| latent-class | 潜在类别分析 |
| longitudinal-change | 纵向变化 |
| mendelian-randomization | 孟德尔随机化 |
| meta-engine | 常规 Meta 分析 |
| missing-data | 缺失数据 |
| network-meta | 网络 Meta 分析 |
| ordinal-regression | 有序回归 |
| propensity-score | 倾向评分 |
| quantile-regression | 分位数回归 |
| rcs-analysis | 限制性立方样条 |
| recurrent-events | 复发事件 |
| sample-size | 样本量 |
| self-controlled | 自身对照研究 |
| survey-design | 复杂抽样 |
| survival-nonph | 非比例风险生存分析 |
| target-trial | 目标试验模拟 |
| time-dependent-exposure | 时变暴露 |
| trend-analysis | 趋势分析 |

## OmicStat  ·  62 个已验收模块

含 60 个分析或展示模块与 2 个自检工具。按注册表顺序列出，入口位于 src/omicstat/skills/ 下的同名目录。

| 模块 | 用途 | 环境 |
|---|---|---|
| omicstat-selftest | R 环境自检 | R |
| omicstat-selftest-py | Python 环境自检 | Python |
| deseq2-wald | Wald 差异分析 | R |
| deseq2-qc | RNA 测序质控 | R |
| deseq2-lrt | 似然比检验 | R |
| edger-qlf | 准似然检验 | R |
| limma-voom | RNA 测序线性建模 | R |
| limma-array | 芯片差异分析 | R |
| limma-dupcor | 重复测量相关性 | R |
| sva-batch | 批次校正 | R |
| clusterprofiler-ora | 过度富集分析 | R |
| clusterprofiler-gsea | 基因集富集 | R |
| clusterprofiler-compare | 多组富集比较 | R |
| fgsea-prerank | 预排序富集 | R |
| gsva-score | 基因集打分 | R |
| limma-camera | 竞争性基因集检验 | R |
| scanpy-qc | 单细胞质控 | Python |
| scanpy-cluster | 单细胞聚类 | Python |
| scanpy-markers | 标志基因 | Python |
| scvi-integrate | 单细胞整合 | Python |
| scanpy-annotate | 细胞注释 | Python |
| scanpy-purity | 细胞纯度 | Python |
| scanpy-ingest | 参考映射 | Python |
| scanvi-annotate | 半监督注释 | Python |
| seurat-qc | 单细胞质控 | R |
| seurat-cluster | 单细胞聚类 | R |
| seurat-integrate | 多样本整合 | R |
| seurat-markers | 标志基因 | R |
| seurat-modulescore | 模块评分 | R |
| scater-qc | 单细胞质控 | R |
| scran-cluster | 单细胞聚类 | R |
| batchelor-integrate | 批次整合 | R |
| scran-markers | 标志基因 | R |
| aucell-score | 基因集活性 | R |
| singler-annotate | 参考注释 | R |
| muscat-pseudobulk | 伪批量分析 | R |
| speckle-propeller | 细胞比例比较 | R |
| cellchat-communication | 细胞通讯 | R |
| monocle3-trajectory | 轨迹分析 | R |
| slingshot-trajectory | 轨迹分析 | R |
| wgcna-network | 共表达网络 | R |
| maftools-landscape | 突变图谱 | R |
| immunedeconv-infiltration | 免疫浸润估计 | R |
| drc-dose | 剂量反应曲线 | R |
| lme4-lmm | 线性混合模型 | R |
| emmeans-contrast | 边际均值与对比 | R |
| proda-diff | 蛋白组差异分析 | R |
| msstats-diff | 质谱差异分析 | R |
| drc-calibrate | 标准曲线校准 | R |
| nlme-dose | 非线性混合模型 | R |
| omicstat-groupcompare | 组间比较 | R |
| omicstat-ddct | 相对表达量 ΔΔCt | R |
| survival-expr | 表达量与生存 | R |
| glmnet-coxsig | 惩罚 Cox 特征模型 | R |
| reactomepa-ora | Reactome 富集 | R |
| dropletutils-emptydrops | 空液滴识别 | R |
| omicstat-samplesize | 样本量 | R |
| omicstat-agreement | 一致性 | R |
| proc-roc | ROC 曲线 | R |
| scdblfinder-doublets | 双细胞识别（新） | R |
| decontx-ambient | 环境 RNA 污染估计与校正（新） | R |
| chipseeker-chromatin | ChIP/ATAC 峰注释（新） | R |

**另附 2 个候选模块**　omicstat-intensity-diff、spatial-deconv。保留源码，未列入正式路由。

## MCP 工具名称

**Engram**　mem_recall、mem_remember、mem_supersede、mem_forget、mem_inspect、mem_audit、mem_inbox、mem_refresh、mem_stats

**Lab Evidence**　brief、find、read、stock、record、ask、note、check、calc、refs

**Literature**　reference_status、reference_search、reference_get_record、reference_advise、literature_signals、literature_ingest、literature_watch

**MedStat**　medstat_list_modules、medstat_describe、medstat_run、medstat_validate_publication、medstat_run_scheme、medstat_review、medstat_read

**OmicStat**　omicstat_create_study_contract、omicstat_list_modules、omicstat_describe、omicstat_validate_publication、omicstat_read、omicstat_run



Literature 的写入工具默认关闭。下方范围按本机能独立移交的通用组件界定。
