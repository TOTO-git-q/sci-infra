> 分发说明：以下保留上游开发环境示例。路径、环境和启用方式请以压缩包根目录 README.md 为准。

# lab-evidence 4

给模型（Fable / Sonnet）用的科研工具。它管两件事：**让写进稿子的每个数字、每条引文都能被机器对回出处**，以及**让模型一步就看清一个问题在文献里的位置**。
没有审批流程，没有必填表单——十个工具，每一个都是省事的，模型才会主动去用。

## 两个库，读写分开

| 文件 | 是什么 | 谁能写 |
|---|---|---|
| `state/evidence.db` | 课题账本：数值（带版本）、文献与段落、笔记、稿件核对记录 | 只有本工具；旧版本服务进程写不进去，会直接报错 |
| `state/corpus.<版本>.db` | 公共文献地形：几千篇开放论文的全文、方法块、几万条证据条（一条一句可核对的陈述；当前数目 `stock()` 里有） | 没有人。只读打开，从不挂进账本 |

地形自己跟着 GT103 走：值守每天 06:30 后、以及 `stock` 入库一篇之后，在后台起 `python -m labev.terrain follow`——在 GT103 上给三个库各拍一份一致快照，只取和本机副本不同的 256 KiB 块（xz 压缩，SHA-256 核对），库变了才重编；编完的新版本在清单换过去之前就把三根轴的向量矩阵备好，换版那一刻正在用的会话不卡、不断。重编时论文、段落、证据条的编号沿用上一版（`item:N`、`chunk:N` 在账本里引用过的永远指同一条），只有新进来的才拿新号；新版比上一版少了 2% 以上的论文或 topic 向量、5% 以上的证据条就不发布。进度在 `state/terrain.log`，最近一次结果在 `state/terrain.json`，`stock()` 和每日体检都会说。

地形由 `build_corpus.py` 从 GT103 三个文献库的快照编译，可以重跑；库里没存摘要的论文（omics 库只收了方法段），摘要由 `tools/fetch_abstracts.py` 从 PubMed / OpenAlex 按 PMID、DOI 批量取回，单独放在 `abstract_fill` 表里，和库里的原文分开，只用来补 topic 向量的空缺；库里记着版本号、每个源快照的 SHA-256、各类向量覆盖了多少论文。每次发布是一个新文件，`state/corpus.manifest.json` 指向当前这一版：Windows 上别的进程开着的数据库既换不掉也删不掉，而每个会话都开着它。正在运行的服务下一次调用时自动换到新版；没人再用的旧版在下一次发布时清掉。

## 一个课题里放三样东西

| 东西 | 是什么 | 怎么进来 |
|---|---|---|
| 数值 | 分析结果，带区间 / P 值 / 校正后 P / 样本量，每次改动自动留版本 | `record`，或脚本里用 `kit/ev.py`、`kit/ev.R` 直接写文件 |
| 文献 | 论文和文档，切成可以逐字引用的段落（`S12¶41`）。段落只增不改：重抓全文、附加私有 PDF 都是追加新的一版，旧段落号永远指向原来那句话 | `find` 找，`read` 打开 |
| 笔记 | 决定、走不通的路、待办 | `note` |

新课题默认按 DUA 受限处理（`critique.py` 拒跑、结果表里有小于 10 的格子就整批拒收）。确认没有受限数据后用 `brief(project=…, dua=false)` 解除。

## 十个工具

| 工具 | 干什么 |
|---|---|
| `brief` | 课题现在什么状态：关键数值、哪份稿子里的数字过期了、待办、决定、死路。开工先调它 |
| `find` | 一次调用同时看三处：本机地形（按“研究什么”和“怎么做的”两根轴找邻居，加证据条和原文段落）、本课题已有文献、外部索引（PubMed / Europe PMC / OpenAlex / Crossref / arXiv）。每条命中标明 `[in terrain]` / `[in project]` / `[world only]`。`module="seurat"` 给出已发表论文怎么设这个工具的参数（按论文计数，附原句）；`near=` 顺着引用找 |
| `read` | 取全文（地形里有就不联网；否则 PMC、arXiv、开放获取 PDF、本地文件），按问题返回原文段落；`quote=` 核对一句话是不是原文（不到 4 个词不算引文、不给核对结论，直接给出它出现在哪几段）；`file=` 把私有 PDF 附给一篇文献（只有本课题看得到）。本课题已有的文献也可以用作者姓或标题里的词来指（`source="Outhwaite"`） |
| `stock` | 给 GT103 三个文献库（omics / vaccine / clinical）进货，文献入库只走这一个口。不带参数：各库多少篇、最近一次爬取 / 向量化 / 入库、本机地形哪一版、最近的进货记录。`watch=` + `library=` 把一个新方向挂进每晚的爬取；`paper=` + `library=` 一次调用就入库：GT103 抓开放全文、存进库、用一次模型调用（gpt-6.2-sol，约 2 分钟）抽证据条。用户 2026-12-20 给了长期许可，入库前不用再问；库里已有的不会重复入库、不花钱。入库成功后地形自己刷新。每件事记在 `state/stock.jsonl`，带模型回执号 |
| `record` | 登记结果。整批要么全进要么全不进；同名数值变了就出新版本，公式按依赖顺序重算，并报告哪份稿子还写着旧数。`panel="Fig2B"` 按图版归组，`sweep="…"` 记同一个量在多种设定下的取值 |
| `ask` | 按名字取数（写作用的格式 + 原始精度 + 来源），或用大白话（中文也行）搜数值、笔记、原文；`panel=` 列出一个图版的全部结果 |
| `note` | 一句话记下决定 / 死路 / 待办 |
| `check` | 交稿前核对，见下 |
| `calc` | 精确计算和常用统计，可直接用登记的数值名 |
| `refs` | 用查到的记录生成参考文献表 |

写操作只落到本次会话里点过名的课题（`project="…"` 说一次即可），或者会话所在目录对应的课题。哪怕库里只有一个课题，也不会从别的目录隐式写进去。

## check 能抓到什么

- 稿子里的数字和登记值在**所示精度**上对不对；旧版本的数报“过期”，重查之后提醒不会消失
- 抄错的数：位数写反、差一位，给出最可能想写的那个登记值
- 估计值和紧跟着写的 P 必须来自同一条记录；校正后 P（q / FDR / padj）和原始 P 分开对；单位不同的不算对上
- 百分比只换算一次；能由**同一处写出来的两个计数**算出来才算“可推导”，账本里碰巧能除出来的不算
- 一句话里的统计量自相矛盾：k/N 和百分比、估计值落在区间外、区间和 P 值打架、t/χ²/F 和 P 值对不上
- 从文献里引的数字：对**这句话引用的那篇文献**的原文（`[3]`、“Zhang 等”都认），不需要另给文档
- 品系、基因和蛋白名、结构编号、段落号、稀释度、常规实验条件（`C57BL/6`、`IL−6`、`1WWC`、`S12¶100`、`1:1000`、`37 °C`）不当数字；紧挨着的实测值（`OD450 = 0.81`、`IC50 = 12.4 nM`、`n = 3`、`3.5-fold`）照常核对。`strict_bio=true` 时小计数和整数倍数也必须有出处
- 参考文献：查无此文、年份或作者不对、DOI 指向另一篇、正文引了表里没有的条目
- 带引号的引语在被引文献原文里找不找得到；数字或大于小于号和原文不一样的，不算“差不多”
- docx / pptx 里的图：先按文件内容精确比对当前版和历史版，再看长得像不像
- `against=["终稿.docx"]`：以那份文档为准。它没有的数字逐个列出（哪怕账本里有）；同一个登记值两边写的是不同版本，报矛盾。幻灯片标题里的数字也查
- `report=true`：另外写一页给人看的回执（`稿件名.receipts.html`）

## 数字不经过模型的手

分析脚本旁边放一个 `kit/ev.py`（R 用 `kit/ev.R`，都没有额外依赖）：

```python
import ev
ev.panel("Fig2B")
ev.put("or_main", 1.2893, ci=(1.1502, 1.4453), p=1.3e-5, n=5198, padj=0.004, label="每少睡一小时的 OR，模型 2")
ev.table("table1", summary_df)
ev.fig("fig2", "out/fig2.png")
```

脚本结束时写出 `evidence.json`（整份写完再替换，含脚本哈希、主机、git 提交、输入文件哈希；文件哈希一律 SHA-256）。
会话里 `record(file="evidence.json")`，远程机器上的用 `record(file="主机:路径")`。

- `kit/bio_seq.py`：确定性的序列核对（GenBank CDS 对蛋白、PDB 链对成熟肽、抗体接触位点、mRNA 尾巴），同样写 `evidence.json`。`python kit/bio_seq.py hel` 是它自带的鸡蛋溶菌酶参考算例。
- medstat 的结果：`record(file="<运行目录或运行号>")` 读运行目录里的完整结果表（先对摘要），不读响应里那份只有 20 行、4 位有效数字的预览；失败或退化的运行不入账。
- omicstat 的结果：`record(file="omicstat:<运行号>")`（或 GT103 上的运行目录 `gt103:/srv/research/omicstat-runs/…`、本机的运行目录）一次 ssh 查登记和清单、一次 tar 流取文件（不落盘，60 MB 封顶），逐个文件对 SHA-256，只认 `ready_for_manuscript_integration` / `review_required` / `completed`。差异表按对比各存一张（校正后 P 从小到大，最多 2000 行，截掉多少写进说明），`results/*.json` 里的数按点分名字入账，来源里记着运行号和引擎锚点摘要。`needs_input` 的运行会说怎么补研究合同。

## 外部盲审（不是 MCP 工具）

```
python critique.py --project <课题> --stage design|manuscript [--target 稿件.docx] [--effort high|max]
```

把课题的结果、笔记、文献清单和邻近论文的方法 / 局限原文发给另一家的模型（`gpt-6.3-astra`，档位显式传），拿回严格 JSON 的审稿意见，写到 `<课题目录>/reviews/`。DUA 受限课题直接拒绝，不组装内容，不起进程。`--dry-run` 只生成要发的内容。

## 没人看着的时候

这套工具是给会自己干一整夜的模型用的，所以凡是“得有人记着”的事都改成了机器自己验：

- **谁能看受限课题是白名单。** 服务分不清谁在调用它，只能信登记时报的名字。名单只有一份（`CLEARED_AGENTS`），不报名字的客户端看到的最少，登记写漏了只会少看、不会多看。
- **回答问题的进程报得出自己是哪一版代码。** `GET /health` 里的 `code` 是进程启动时读到的 `server.py` 和 `labev/*.py` 的摘要；和磁盘上现算的对不上，就是进程比代码旧，它写下的东西不属于任何一次提交。
- **账本随时退得回上一步。** 账本是这里唯一算不回来的文件。`labev/backup.py` 每小时在账本变过时拍一张快照，打开验过才算数；段落、数值版本、文献、笔记这些只增不减的表要是变少了，快照标成 `shrank`，在有人说明之前不清理任何旧快照。退回的步骤写在 `backup.py` 开头。
- **每天把这些承诺真做一遍。** `python tools/keeper.py check`：拿该被拒的登记去探 DUA 闸、给出口钩子喂几条编出来的调用、问守护进程跑的是哪版代码、看 medstat 引擎落后远端没有、看 GT103 有没有挂掉的服务。结果写进 `state/health.json`，不正常的那几条会出现在下一次 `brief()` 的末尾，带着怎么修。值守自己两天没动静，报的就是这件事。
- **跑过的分析要么入账，要么记成死路。** 近 30 天完成的 medstat 运行，既没 `record` 也没在笔记里提过的，体检会点名：`note(kind='dead_end', text='medstat <运行号前 8 位>: 为什么不要')` 和入账一样算交代过。

值守由计划任务“lab-evidence keeper”每 10 分钟跑一次（`python tools/keeper.py install`）；它只会把没人监听的守护进程重新拉起来、到点把地形跟随进程放到后台去（自己不连 GT103，失败后隔 6 小时再试），从不停任何进程。

## 结构

```
server.py        MCP 入口：一个常驻进程（HTTP，127.0.0.1:18933，登录时由 daemon_silent.vbs 启动）服务所有客户端；也能按 stdio 起
critique.py      外部盲审命令
build_corpus.py  编译地形：assemble（合并三库）→ embed（可断点续跑）→ finish（校验并发布新版本）
labev/
  store.py       账本的唯一入口：文件格式第 4 版、身份解析、只增不改的段落、写闸
  values.py      数值：各种输入形态归一、整批原子入账、公式按依赖顺序重算、波及报告
  numbers.py     从文字里认出数字并分清角色；Bio 名称遮罩；单位
  calc.py        安全求值 + 统计函数（纯 Python，对照 scipy 验证过）
  check.py       核对主流程；refcheck.py 管参考文献和引语；receipts.py 写给人看的回执
  corpus.py      只读地形：两根轴的邻居、证据条、段落、参数分布（原 reference_advise 的口径）
  lit.py         外部索引，一条单调时钟的截止时间贯穿每次查询；fulltext.py 取全文；textio.py 解析各种文档
  search.py      检索（FTS5 + 本地双语向量）；embed.py 复用 models\engram-embed，逐条编码
  medstat.py     medstat 运行目录的全精度读取（入账时记下是哪一版引擎算的）；omicstat.py 同样读 omicstat 的运行（本机或 GT103）
  stock.py       stock 工具：经 GT103 网关调文献库的 reference_status / literature_watch / literature_ingest
  terrain.py     地形跟随：GT103 快照、分块差量同步、按步限时重编、值守钩子和体检
  identity.py    谁是谁：获准接触受限数据的客户端名单（唯一一份）、正在回答的是哪一版代码
  backup.py      账本快照：在线备份、打开验过才算数、只增不减的表变少了就报、三级保留、第二块盘留一份
  system.py      值守查出的问题，在 brief() 里告诉下一个开工的会话
  library.py     find / read；project.py ask / note / brief / refs；cite.py 参考文献格式
kit/             ev.py、ev.R、bio_seq.py、reference/
tools/           keeper.py（值守：看护守护进程、账本快照、每日体检）、fetch_abstracts.py（给只有标题的论文取摘要）、migrate_ledger.py（v3 → v4，先备份、后逐表核对）、
                 check_diff.py（两版核对结果逐个数字比）
tests/           regress_v4（离线，分组跑）· regress_advise（对拍原版）· verify_corpus · smoke_v4_mcp（真连 MCP）
                 smoke_core / smoke_stats / smoke_kit / smoke_mcp（v3 的调用原样回放）· smoke_lit（联网）
                 test_omicstat_runs · test_stock · test_corpus_build · test_terrain_follow（离线，假 ssh / 假网关）
state/           evidence.db、corpus.<版本>.db（和它的 .f32 / .ids 矩阵）、corpus.manifest.json、backups/ledger/（快照和 snapshots.tsv）、
                 health.json（最近一次体检）、keeper.tsv（值守做过和查出的每件事）、
                 import_staging/（三个库的本机副本）、terrain.json / terrain.log（地形跟随）、stock.jsonl（进货记录）
```

## 环境变量（都可以不设）

| 变量 | 作用 |
|---|---|
| `LABEV_HOME` | 数据目录，默认是代码旁边的 `state` |
| `LABEV_CORPUS` | 指定地形文件；不设就用 `<数据目录>/corpus.manifest.json` 指向的那一版 |
| `LABEV_AGENT` | stdio 方式登记时，客户端报上自己是谁（HTTP 方式写在地址里：`…/mcp?agent=claude`）。只有 `labev/identity.py` 的 `CLEARED_AGENTS` 名单里的客户端看得见受限（DUA）课题；**不报名字、或报的名字不在名单里，一律按没获准处理** |
| `LABEV_OUTSIDE` | 设为 `1`（HTTP：`outside=1`）强制按没获准处理，不管报的是谁。对没获准的客户端，受限课题不存在：不列出、不能读写、不能解除限制；它说出一个新课题名就新建一个不受限的课题，和 Claude 一样一次调用，不用另写 `dua=false` |
| `LABEV_MIRROR` | 账本最新快照另存一份的文件夹，要放在另一块物理盘上；值守默认用 `D:\claude-workspace-保险箱\lab-evidence-ledger` |
| `LABEV_MODEL_DIR` | 向量模型目录，默认 `models\engram-embed`；没有模型时退回关键词检索 |
| `MEDSTAT_RUNS_ROOT` | medstat 运行目录的根，按运行号找运行时用 |
| `LABEV_OMICSTAT_HOST` / `LABEV_OMICSTAT_ROOT` | omicstat 运行所在的机器和运行目录的根，默认 `user@research.invalid`、`/srv/research/omicstat-runs` |
| `LABEV_LIT_URL` | GT103 文献库的 MCP 地址，默认经网关 `http://research.invalid:8900/literature/mcp` |
| `LABEV_GT103` | 地形跟随用来拍快照的 ssh 目标，默认 `user@research.invalid` |
| `OPENALEX_API_KEY` | 不设时 OpenAlex 每天约 100 次（按 IP 共享） |

## 改代码时记住

- 每个工具单次调用控制在 60 秒内；联网步骤共用一条截止时间，超时、429、5xx 一律是“没查成”，不是“查无此文”
- 向量逐条编码：这个量化模型成批推理时，同一段文字的向量会随同批内容变。每个向量旁边存着原文摘要和编码规格，对不上就当没有
- 段落不能改也不能删（数据库触发器挡着）；要换文字就追加新的一版
- Windows 下 stdio 服务**不能**在处理请求时才去加载带原生 DLL 的库（会和读 stdin 的线程互相等死），所以 `server.py` 开头统一预加载；子进程一律 `stdin=DEVNULL`
- 给模型看的输出要短、要能照着改；给人看的只有回执页
