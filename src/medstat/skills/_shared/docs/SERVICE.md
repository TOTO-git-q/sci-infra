> 分发说明：以下保留上游开发环境示例。路径、环境和启用方式请以压缩包根目录 README.md 为准。

# medstat 常驻服务（2026-12-20）

一个服务，三家（Claude / AGY / Codex）共用。前台常驻，只管收发；每一次调用都在一个新开的工作进程里跑，
所以引擎一更新，下一次调用就是新代码，任何客户端都不用重连。

## 地址与登记

| 客户端 | 地址 |
|---|---|
| Claude | `http://127.0.0.1:18934/mcp?agent=claude` |
| AGY | `http://127.0.0.1:18934/mcp?agent=agy` |
| Codex | `http://127.0.0.1:18934/mcp?agent=codex` |

- 超时：一次运行可能要几分钟到二十几分钟。Claude 的登记要带 `"timeout": 1800000`（毫秒；HTTP 服务默认 5 分钟没回音就算失败），
  Codex 的登记要带 `tool_timeout_sec = 1800`。服务这边给每次调用的上限是 2400 秒。
- 只听本机回环：`Host` / `Origin` 不是 `127.0.0.1` / `localhost` / `::1` 的请求一律 403。
- 认人只看这次请求自己带的名字：查询参数 `agent`、`outside`，或请求头 `X-Medstat-Agent`、`X-Medstat-Outside`；
  stdio 方式用环境变量 `MEDSTAT_AGENT`、`MEDSTAT_OUTSIDE`。会话号只用来计数和取消，不带身份，
  所以局外的请求拿着别人的会话号也借不到权限。
- 放行名单就是 lab-evidence 的 `CLEARED_AGENTS`（`src\lab-evidence\labev\identity.py`，可用 `MEDSTAT_CLEARANCE_FILE` 改指），
  现在只有 `claude`。没报名字、报了名单外的名字、或带 `outside=1` 的，都是局外。名单读不出来时退回只放 `claude`。
- 局外客户端 `initialize` 拿到的说明里有一句 “This client is not cleared for access-restricted (DUA) data”，
  keeper 用它探三家的门。

## 启动

`bin/medstat-service.vbs`（放进“启动”文件夹）用 `pythonw` 无窗口启动：

```
pythonw -X utf8 -B <仓库>\mcp\service.py --http --host 127.0.0.1 --port 18934
        --runs-root "D:\research\medstat-runs"
        --allowed-root "D:\research" --allowed-root "D:\dev" --allowed-root "D:\work" --allowed-root "D:\tmp"
```

- `--allowed-root`：数据和输出放在这几个文件夹下的任何地方都直接认（课题文件夹、`D:\dev`、`D:\tmp`），加上套件、运行根和临时目录。
  旧的每会话服务只认后三样，数据在课题文件夹里要先复制过去再调一次。C 盘只认临时目录。
- 端口独占绑定：已经有一个服务在 18934 上时，第二个启动直接失败，不会两份抢连接
  （Windows 默认的 `SO_REUSEADDR` 会让两份同时绑上，实测如此）。
- 其余参数：`--max-workers 4`（同时最多 4 个工具调用），`--worker-timeout 2400`（秒），`--keepalive 15`（流式回复的保活间隔）。
- `--stdio` 是同一套前台的 stdio 版本；旧入口 `python mcp/server.py`（FastMCP stdio）原样保留，用来回滚。

## 一次调用怎么走

1. 前台收到 JSON-RPC。`ping` 和通知自己答；其余每个请求开一个 `python -X utf8 -B mcp/worker.py`（不导入 FastMCP，约 0.9 秒）。
2. 工作进程先过 DUA 门（`mcp/gate.py`），再调 `server.py` 里原来的工具函数；工具名、参数、说明和旧服务逐字一致
   （`mcp/testdata/tools_reference.json` 是从旧 FastMCP 导出的，测试逐项比对）。
3. 客户端要流式（`Accept: text/event-stream`）时，`tools/call` 立刻回 SSE 头，每 15 秒发一行保活注释，算完发一条 `message`。
4. `notifications/cancelled` 按 PID 杀掉对应的工作进程树。
5. 几个运行同时跑完时，在运行登记处（`<runs root>/_registry/.publication-registry.lock`）排队提交，最多等 600 秒。
   1.0.0 之前这里会读被别的进程锁住的那个字节，在 Windows 上立刻报一句不带路径的 `[Errno 13] Permission denied`，
   旧的每会话服务偶尔也会撞上。

## 回复里有什么

- 回复超过 8000 字符时用紧凑信封（和以前一样）。紧凑信封现在多三样：
  - `effect_preview`：效应量表前 8 行（4 位有效数字），不用再另外去读 CSV 才知道结果；
  - `error`：运行失败时的一句话，取 stderr 里第一条 `MS_*` 信息（没有就取最后一行），最多 400 字；
  - `status_reason`：运行退出 0 但状态是 `blocked` 或 `needs_input` 时的一句话：哪几条规则、缺什么、怎么补
    （例如 `blocked by FT-T02, FT-T03: Supply complete labels and original-unit metadata ...`，
    或 `needs_input by PUB-CONTRACT-001: Supply study_contract ...`），从运行目录的 `publication/review.json` 里取，最多 400 字。
  这三样在完整回复里也有。
- 全精度数字只在运行目录里；lab-evidence 的 `record` 读运行目录，不读回复。
- 参数名写成下划线也认：`exposure_type` 就是 `--exposure-type`。旗标不存在、或同一个旗标两种写法都给了，照旧报错。
- 路径被拒的话改成了能照着改的一句：`... is outside the folders medstat may read (...); move or copy it under one of them.`
- `--help` 文本按模块脚本的内容哈希缓存在 `<runs root>/_cache/help/`，第二次 `medstat_describe` / 首次运行不用再起 R 读帮助。

## DUA 门

数据清单就在它们原来的地方，medstat 自己不存一份：

| 来源 | 位置 |
|---|---|
| 放行名单 | lab-evidence `labev/identity.py` 的 `CLEARED_AGENTS` |
| 受限数据集名 | AmeHarness 配置 `dua.patterns`（`src\medstat\mcp\dua_patterns.json`，有数据目录时以 `<data>\config.json` 覆盖；`MEDSTAT_DUA_PATTERNS_FILE` 可改指） |
| 受限课题目录 | lab-evidence 账本 `state\evidence.db` 里 `dua=1` 且登记了 `root` 的课题（只读打开；`MEDSTAT_DUA_LEDGER` / `LABEV_HOME` 可改指） |

局外客户端碰到下面任一条就被拒：

1. 路径落在受限课题目录里；
2. 路径里出现受限数据集名（现在是 mimic / eicu / physionet / inspire）；
3. `.csv/.tsv/.txt/.tab/.psv/.dat` 文件第一行有行级标识列（`subject_id`、`hadm_id`、`stay_id`、`icustay_id`、
   `patientunitstayid`、`patienthealthsystemstayid`、`uniquepid`、`caregiver_id`）；
4. 运行目录（或方案目录）的输入碰过上面三条：服务每跑完一次就在 `<runs root>/_access/<run_id>.json` 记下输入和结论，
   查不到记录时回到运行自己的 publication manifest 重新判断。

拒绝是一句话，说清原因和该交给谁：

```
MS_DUA_REFUSED: <路径> is access-restricted (DUA) data (its path names the restricted dataset 'mimic'); this client (agent=agy) is not cleared for it, so hand this work to Claude.
```

名单或账本读不出来时，局外客户端碰任何路径都拒（`MS_DUA_UNVERIFIABLE`），宁可多拒。
`medstat_list_modules`、`medstat_describe` 和三个资源不碰数据，谁都能用。

审稿后端另有一条，对所有客户端都适用：`medstat_review` 不是 `dry_run`、后端不是 `none`、后端配置里没写
`"dua_cleared": true`，而这次运行碰过受限数据（或判断不了），就拒，请用 `dry_run=true` 让 Claude 自己读审稿包。

门看的是路径、表头和运行记录，不看文件内容：把受限数据改个不带数据集名、去掉标识列的文件名放到受限课题目录以外，
门认不出来。

## 健康与日志

`GET /health` 返回：`version`、`pid`、`uptime_sec`、`front_code`（前台启动时的代码指纹）和 `front_code_on_disk`、
`worker_code_on_disk`（工作进程每次都用磁盘上的代码）、`engine`（仓库路径、`head`、有没有未提交改动）、`runs_root`、
`allowed_roots`、各客户端的会话数和调用数（ok / error / refused）、正在跑的调用数、最后一次调用时间、门读到的三份清单状态。

- `front_code` 和 `front_code_on_disk` 不同，说明 `service.py`（前台自己）改过，要重启服务才生效；
  `server.py`、`gate.py`、`worker.py` 和 R 引擎的改动下一次调用就生效。
- 日志在 `<runs root>/_service/`：`service.pid`、`service.log`、`calls.jsonl`（每次工具调用一行：客户端、工具、模块、
  run_id、成败、是否被拒、耗时、代码指纹、参数的 SHA-256；不记参数内容）。`service.log` 里拒绝记 INFO，
  工作进程出错才记 ERROR（带 stderr 末尾）。
