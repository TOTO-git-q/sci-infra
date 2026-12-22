# sci-infra

**A toolbox that lets any AI agent do biomedical research without making numbers up: shared memory, an evidence ledger, 34 medical-statistics modules and 62 omics modules, all over MCP.**

我是医学博士生，每天用 AI 做临床研究和组学分析。模型写出来的脚本常常长得像能跑，依据在哪却说不清；数字抄进稿子，过两天就没人知道是从哪来的。换个窗口，前面说过的话又得重讲一遍。

所以我没有做“科研 agent”，做的是一箱工具。哪家的模型来用都行，换了更强的模型，工具还在。

```mermaid
flowchart LR
    A["Claude Code<br>Codex · 其他客户端"]
    A <--> M["engram<br>跨窗口、跨课题的记忆"]
    A --> F["literature<br>采集开放论文，拆成证据条"]
    F --> L["lab-evidence<br>证据账本"]
    A --> S["medstat<br>34 个医学统计模块"]
    A --> O["omicstat<br>62 个组学模块"]
    S -- 全精度结果 --> L
    O -- 全精度结果 --> L
    L -- 逐个核对数字和引文 --> D["稿件 / 幻灯片"]
```

## 每样工具管什么

| 工具 | 管什么 | 防的是什么 |
|---|---|---|
| [engram](src/engram) | 几家 AI 共用的本机记忆，给原句，不给总结 | 不知道的时候硬编。没有就回答“没有” |
| [lab-evidence](src/lab-evidence) | 课题账本：每个数字、每条引文都能对回出处 | 凭记忆写数字。交稿前逐个核对，抄错、过期、自相矛盾的都列出来 |
| [medstat](src/medstat) | 回归、生存、倾向评分、Meta 等统计，R 内核 | 一拍脑袋写脚本。缺单位、缺研究设计就拦下来问 |
| [omicstat](src/omicstat) | 差异表达、单细胞、富集、网络等组学分析 | 方法被悄悄改掉。每个模块带参考答案和文件校验 |
| [literature](src/literature) | 采集开放论文，拆成一条一句、能核对的证据 | 只看几篇摘要就下结论 |

另有临床研究建项脚手架 `research-workbench`、四个科研工作流技能，以及一道**受限数据的门**：MIMIC、eICU 这类要签协议的数据，只有登记过的客户端能碰。

## 安装

Windows 11，Python 3.11 以上；做统计还要装 [R](https://cran.r-project.org/bin/windows/base/)。

```powershell
git clone https://github.com/TOTO-git-q/sci-infra.git
cd sci-infra
powershell -ExecutionPolicy Bypass -File .\scripts\setup.ps1 --models e5 bge --data D:\research
.\.venvs\core\Scripts\python.exe scripts\setup.py r
```

第三行建环境、下两个 CPU 模型（约 0.9 GB，核对 SHA-256）、启动服务、链接技能、登记到 Claude Code。它会改 `.claude.json`，改之前先备份。第四行装约 120 个 R 包，要等一阵子。

- `--data` 后面写放数据的文件夹，medstat 只读写这里和仓库里的 `runs`。
- 加 `--also omicstat` 登记组学模块。真正计算还要按 [omicstat 的环境说明](src/omicstat/env/README.md) 建 R/Python 环境或容器。
- 加 `--autostart` 开机自动启动。三个服务只听本机。

装完用 `claude mcp list` 看是否连上。全部模块和模型见 [MODULES.md](MODULES.md)，记忆的原理见 [ENGRAM_DEEP_DIVE.md](ENGRAM_DEEP_DIVE.md)。

## 一个课题怎么走

1. 跟 Claude 说“开新课题 my-study”。
2. `find` 查文献和别人用过的参数，`read` 取原文段落。
3. `medstat_run` 或 `omicstat_run` 跑分析，把运行编号交给 `record`，数字不经过手抄。
4. 写稿时用 `ask` 取数。
5. 交稿前 `check(target="manuscript.docx", report=true)`。

## 先知道

- 仓库里没有病人数据、课题结果、文献全文或模型权重。
- 受限数据的门看的是路径、表头和运行记录，看不出改了名字的数据，不能代替机构的合规要求。
- medstat 1.0.0 的全量验收还没跑完，重要结果请自己再核一遍。
- 各组件自带的 README 保留了我自己电脑上的环境示例，安装以本页为准。

[MIT](LICENSE)。模型、R 包和 `clinical-skills-hub` 目录里列出的第三方技能各有自己的许可证，不在这个仓库里。
