> 分发说明：以下保留上游开发环境示例。路径、环境和启用方式请以压缩包根目录 README.md 为准。

# Engram v5 — 本机跨端共享记忆

Claude Code、Antigravity（AGY）、Codex 三端共用的一份本机记忆。不按项目分目录，`project` 只记出处。

## 三类记忆

每张卡的 `kind` 决定它属于哪一类，对应关系写死在 `engram/config.py`：

| 类 | kind | 回答的问题 |
|---|---|---|
| 语义 semantic | `fact` 环境与私有事实 · `taste` 用户原话口味 · `decision` 方案拍板 | 是什么 |
| 情景 episodic | `state` 带日期的进展、交接状态 | 发生了什么、做到哪 |
| 程序 procedural | `howto` 操作步骤/命令/流程 · `rule` 长期规矩 · `gotcha` 实证踩坑 | 怎么做 |

- 写卡时按内容选 kind。`event_date` 是事情真实发生的那天，写成未来的日期会被压回今天：到期日、计划日不算发生日。
- 召回结果按三类分组显示，情景类新的在前。只要某一类时传 `memory="procedural"` / `"episodic"` / `"semantic"`。

## 召回怎么判

1. **第一阶段**：每张卡的证据都折算成 nats（信息量），加在一起：
   - 句向量：Harrier-0.6B，在 GPU 子进程里跑，最像的一句有多突出，按句数做 Bonferroni；
   - 字面：留一卡的 MDL 节省；
   - 标题、标签、项目里的名字：idf；
   - 日期：问题里写了日期（`12-13`、`2026-12-14`、`昨天`、`上周`、`本月`），事件日期落在这段时间里的卡加上 `log(N/窗口内卡数)`。
2. **精排**：三类记忆各取第一阶段最强的 6 张，交给 CPU 上的 BGE 交叉编码器打分。每类有自己的名额，一类记忆挤不掉另一类。
3. **门槛**：都是拿 99 条和记忆无关的问题（`engram/calibration_nulls.json`）走一遍同样的流程量出来的，存在数据库 meta 里：
   - **开门**：最强候选的第一阶段证据或精排分，超过无关问题最强候选的 Gumbel 分布在 α=0.03 处的分位数（两个统计量各分一半 α）；或者问题里点名了记忆里的私有名字。
   - **放行**：开门以后，精排分超过无关问题所有候选的 97% 分位的卡才显示。问题里点了私有名字只负责开门，每张卡仍要过精排；只有精排器不可用时（音游运行中），才凭名字放行。
   - 库变大时，第一阶段门槛按 `β·log(N/N校准)` 跟着平移。
4. **显示**：按强度取前 `limit` 条（默认 8 条）。同一份源文档、同一类记忆的卡合成一行，不额外占名额。

不传 `loose` 时，无关问题回答"没有"。

## 记忆怎么保持新鲜

旧卡过时有两种来路，各有一道关：

1. **写新卡时翻旧账**（`mem_remember` / `mem_supersede` 的回执）：新卡的每一句都当成一个问题去问记忆，走和召回同一套流程（句向量 + 字面 + BGE 精排），门槛用无关问题量出的分布，再按句数做多重检验校正。回执里列出讲同一件事的现行卡，每张配一对原句（新卡这句 ↔ 旧卡那句）。被新卡推翻或更新的，写卡的那一端当场 `mem_forget(id=旧卡, replaced_by=新卡)`；仍成立就不用动。engram 自己不判断，交给手上有上下文的那一端。
2. **现状对账**（`mem_audit` / `engram audit`）：读三端的现行配置和磁盘，逐张核对现行卡提到的东西还在不在：
   - MCP：`~/.claude.json`、各项目 `.mcp.json`、`~/.codex/config.toml`、`~/.gemini/config/mcp_config.json`，再加 `_backups\*\parked-mcp.json` 里停用存档的定义。engram 记得登记过的名字，从所有登记里消失的服务算"已不登记"。名字附近要出现 "mcp" 才算指这个服务。
   - 模型：只认服务商清单（`~/.codex/models_cache.json`）。清单里已经没有的才算过时；该用哪个模型属于取舍，交给写卡时那一关。
   - 文件夹：在项目根、skill 目录或盘符根下整个不见了的算强证据；被清理清单（`E:\_trash_*\MANIFEST.tsv`）移走的会写明日期和原因；文件夹还在、只缺单个文件的只当旁证；临时目录不查。
   - 只有强证据才把卡列进清单，旁证跟着显示。规矩、步骤、拍板、事实里提到停用的 MCP 或下架的模型算强证据；进展记录和用户原话里提到的只当历史。
   - 复核后仍成立的卡用 `mem_audit(keep="id", note="为什么还成立")` 标记，以后只有出现新的对不上才会再列出来。
   - 守护进程每 6 小时自动对账一次（音游运行时跳过），结果写进 now.md 的一行"现状对账：N 张……"。

配置写在 `engram/config.py` 的 `RealitySources`：项目根可用环境变量 `ENGRAM_PROJECT_ROOTS` 覆盖（分号分隔），清理清单用 `ENGRAM_TRASH_MANIFESTS`。
已经从登记里拿掉、但 engram 开始记账之前就没了的服务，用 `engram audit --learn-registry <旧的 .claude.json / .mcp.json>` 补登。

## 日常命令

```powershell
cd src\engram
.venv\Scripts\python.exe -m engram.cli stats
.venv\Scripts\python.exe -m engram.cli recall "omicstat 部署" -m procedural
.venv\Scripts\python.exe -m engram.cli remember --title "..." --content "概要：..." -k howto -p omicstat
.venv\Scripts\python.exe -m engram.cli calibrate
.venv\Scripts\python.exe -m engram.cli correct fixes.json
.venv\Scripts\python.exe -m engram.cli audit
.venv\Scripts\python.exe -m engram.cli audit --keep em_xxx --note "为什么还成立"
```

- `calibrate`：用无关问题重新量门槛。大批导入或删除之后跑一次，约 2 分钟。
- `correct`：改正现行卡的 kind 或 event_date。正文仍然不能改。
  - 格式：`{"note": "...", "kinds": {id: kind}, "event_dates": {id: "YYYY-MM-DD"}}`。
  - 每次改动都会在 meta 的 `correction:<时间>` 里留一份前后对照。

## 服务

- 守护进程：`http://127.0.0.1:18932/mcp`（Streamable HTTP），健康检查 `/health`。登录 Windows 后由 `Startup\engram-daemon.vbs` 静默拉起。
- 手动控制：`daemon_start.bat` / `daemon_stop.bat`，按 PID 停。
- 主进程不碰 CUDA。句向量子进程闲置 300 秒自动退出；音游（MajdataPlay / Sinmai）一开，立刻让出显存，召回退回字面模式。
- 数据库：`data\engram.sqlite`，SQLite WAL。
  - 卡片正文和出处由触发器锁死。
  - 生命周期只能往前走：active → superseded / archived。
- `now.md`：最近进展加上记忆认识的名字，同步进 Codex / AGY 的 AGENTS.md 托管块。

## 测试

`tests/test_v5.py`、`tests/test_freshness.py`：不加载模型，几秒跑完（对账测试读的是 tmp 里搭的假机器）。线上回归走 `tests/verify_live_v5.py`（不写卡；`verify_http_mcp.py` 还是 v4 的 JSON 回执格式，v5 上跑不了）。
