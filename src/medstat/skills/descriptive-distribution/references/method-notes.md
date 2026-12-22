# descriptive-distribution method notes

Algorithm and output reference (ported from the B2 delivery README; the SKILL.md is the entry point).

公共字段：

- spec_version 固定 descdist.v1；analysis 四选一；id（默认row_key）、outcome 为列名
- group、group_levels、reference_group 显式确定人群比较；所有差值为 comparison−reference；不从数据自动挑参照组或显著对照
- strata 为类别列名数组；standard_population 每行含所有类别字段和 weight；各组用同一张固定权重表，和必须在1的1e-10内
- weighted_quantiles 的 weight 为个人固定非负权重列；零权重无贡献，负权重停止；这是一般加权描述，并非复杂抽样设计
- quantile_grid 默认0.05至0.95、步长0.05；只接受预先固定且严格递增的(0,1)网格，不输出最小/最大个体值
- cdf_grid 是预先给定的原单位阈值，weighted_quantiles 必需，joint_standardization 可选；绝不导出所有观察值作为网格
- min_cell_n 最低10，可以加严，不能放宽；make_figures 默认true；unit仅为显示标签，不做数值换算
- inference.method 为 none 或 iid_stratified_bootstrap。distribution/direct默认bootstrap；joint/weighted默认none；weighted不接受本提案的bootstrap

类别按原字符串精确匹配，不猜编码。输入列不能同时承担多个角色。缺失只做显式 complete case；CSV空值/NA按缺失处理。非有限数、不能解析的文本、带不等式数值须由已审查上游处理，模块直接报错。不会猜测删失界、单位或测量含义。

## 四类算法

### distribution_comparison

一人一行，组间独立。输出组均值、固定分位数、相对指定参照的均值差、分位差，以及 SMD。SMD 分母为两组样本方差算术均值的平方根；不做小样本Hedges修正，不把SMD解释成临床重要性。零/不可估标准差时SMD为NA并给原因。

### direct_standardization

对同一组、同一目标 cell 先求均值或0/1比例，再按显式固定权重 W_s 加总。mean可为原生连续输出；proportion只是二元比例，不是发生密度、随访风险或人时率。可输出组间标准化差。

任一正权重 cell 缺失或支持不足，整组标准化结果为NA。不能删掉该格并把其余权重重归一化。目标表中零权重 cell 不属于目标；目标外记录排除会留下明确警告。

### joint_standardization

至少两个类别分层变量，仍然只有一个数值结局。每条记录权重为 W_s/n_gs，先混合 cell 内分布，再求混合分布分位数；绝不对各 cell 的分位数作加权平均冒充混合分位数。固定CDF网格可另输出表格。

### weighted_quantiles

个人权重先作等价数值缩放再归一化。加权CDF为 Σw_i·1(Y_i≤t)，分位数为其左广义逆，保留原生并列值；等权时对应经验分布逆/type1，不使用R默认type7作主分位定义。累计权重比较仅使用8个机器epsilon的浮点边界容差。输出有效样本量1/Σw_i²作为权重集中度诊断，它不是独立样本量或实际人数替代品。

主分位定义参照[R官方quantile文档](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/quantile.html)。这份文档描述算法差别，不为任何具体研究目标背书。

## 不确定性与可重复性

可选bootstrap按每个固定 group×stratum 分别有放回抽取原始人数。组、目标支持和权重不重估；不处理配对、聚类、重复行、抽样PSU/分层、估计权重或自适应选择不确定性。

默认2000次、seed=20261010；测试最少200次；均为工程预设，不是精度已保证。固定RNG为Mersenne-Twister/Inversion/Rejection，稳定输入排序，完成后恢复调用者RNG状态。参考[R官方随机数文档](https://stat.ethz.ch/R-manual/R-devel/library/base/html/Random.html)。

区间是逐点95% percentile，端点使用type7；不是同时置信带，不做多重性校正。每个统计量至少95%重抽样有效才报告区间。所有有效重抽样值完全相同时，区间留NA并注明退化，不能把零宽区间当精度保证。固定有限记录描述可显式选none，不附假想抽样CI。

## 遮蔽与导出

- 唯一人数n小于10写NA；该组/对比相关估计与CI一并遮蔽
- 标准化要求每个正权重cell至少10人；二元比例还要求每格事件与非事件均至少10，避免通过比例及分母还原小单元
- 分位节点两端原始支持均至少10；CDF节点两侧支持均至少10。顺序扫描固定网格，相邻已释放节点若隔出1–9人的正增量则遮蔽新节点；不移动阈值、不重算权重
- 权重有效样本量低于10也遮蔽；相关估计被遮蔽时连同effective_n一起遮蔽，防止借固定权重和有效样本量反解小cell。它不能替代原始人数门
- 不导出完整cell计数表、排除人数全套加减分母、记录ID、个人值、个人权重或重抽样数组。内部 helper 不应被序列化
- `dd_analyze` 只返回遮蔽后的aggregate metrics、guardrails与规格元数据。CLI只写白名单聚合工件
- 本模块的单次输出守卫不是差分隐私保证；执行端仍需检查与同一题其他表/历史版本合并后的互补恢复。不能以一个函数已遮蔽为理由取消D4/结果出口复核

图只生成分位网格曲线和分组柱图，CI用虚线/误差线，NA切断曲线；没有散点、ECDF阶梯、rug或个体轨迹。分位图不足两个可释放节点时不画，写入figures_withheld。公开标签必须来自已审规格中的非识别类别。

## 输出

- tables/<prefix>_estimates.csv：group/reference_group/statistic/grid/estimate/n/effective_n/suppression/ci_lower/ci_upper/bootstrap_valid/ci_status/unit/grid_unit
- figures/<prefix>_quantile_grid.png、figures/<prefix>_group_summary.png：manifest标注quantile_grid_curve或grouped_bar；不画的图有明确原因
- guardrails.json 的 `findings`：每个(条件码×组)一条，含 code/severity/blocking/固定文本 message/group/reference_group/statistics/grid，不含任何计数或取值；`blocking` 为阻断条数。status 不是 completed 时必有 finding；失败运行恰有一条 blocking finding；无可释放估计时追加 NO_RELEASABLE_ESTIMATES(blocking)
- <prefix>_guardrails.json、<prefix>_suppression_report.json、<prefix>_figures_withheld.json、<prefix>_manifest.json
- qc/<prefix>_conditions.csv：共享记录器，仅安全错误/警告代码，原消息、call、路径与CLI参数均不导出
- tables/<prefix>_case_flow.csv：共享记录器，仅原估计表已公开的组分母；不导出原始input/exclusion/event计数，不能当完整原始人群flow；全遮蔽时只保留表头
- 每次使用新空目录。OUTPUT_EXISTS在tryCatch内处理，旧文件与旧目录均不改动；失败guardrails写到新建同级descdist-failed-*目录，无法安全写同级时尝试临时目录，仍不可用则仅输出安全JSON到stderr。stderr给出FAILURE_GUARDRAILS路径；不得把旧目录的manifest误判成本次成功
- 最终manifest写在共享记录器关闭成功之后。失败不能发布新的成功manifest；失败后清理是best-effort，不会替换原始非零状态
- manifest记录R/jsonlite版本、源文件MD5与规范化解析输入spec的MD5。内联/文件两种传输使用相同哈希过程，不公开spec本体。MD5只用于运行溯源，不是安全签名；交付另有SHA256白名单

共享记录器使用套件的 `skills/_shared/scripts/run_record.R`，在独立环境中 source，以免其 `%||%` 覆盖数值核心的严格空值语义；写入条件记录前把原消息和 call 替换为安全代码。当前实现将输入载入内存，大表性能未评估。
