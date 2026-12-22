"""Engram v5 MCP Server: one stateless Streamable HTTP daemon on 127.0.0.1:18932 for AGY, Claude Code, and Codex."""
from __future__ import annotations

import argparse
import contextvars
import json
import logging
import os
import sys
import threading
import urllib.request
from datetime import datetime, timezone
from typing import Annotated
from urllib.parse import parse_qs, urlparse

logging.getLogger("jieba").setLevel(logging.ERROR)
logging.getLogger("httpx").setLevel(logging.WARNING)

from fastmcp import FastMCP
from fastmcp.exceptions import ToolError
from pydantic import Field
from starlette.middleware import Middleware
from starlette.requests import Request
from starlette.responses import JSONResponse
from starlette.types import ASGIApp, Receive, Scope, Send

from .config import default_config
from .render import render_recall
from .store import EngramStore

_ALLOWED_LOCAL_HOSTS = frozenset({"127.0.0.1", "localhost", "::1", "[::1]"})
_CALLER_AGENT: contextvars.ContextVar[str] = contextvars.ContextVar("engram_caller_agent", default="")

_STORE: EngramStore | None = None
_STORE_LOCK = threading.Lock()
_LOG_LOCK = threading.Lock()


def _host_without_port(raw_host: str) -> str:
    h = raw_host.strip().lower()
    if h.startswith("["):
        end = h.find("]")
        return h[: end + 1] if end != -1 else h
    return h.split(":", 1)[0]


class LocalhostAndAgentMiddleware:
    """Enforce loopback-only Host/Origin and capture `?agent=claude|agy|codex` into ContextVar."""

    def __init__(self, app: ASGIApp) -> None:
        self.app = app

    async def __call__(self, scope: Scope, receive: Receive, send: Send) -> None:
        if scope["type"] != "http":
            await self.app(scope, receive, send)
            return

        headers = {k.lower(): v.decode("latin1") for k, v in scope.get("headers", [])}
        host = headers.get(b"host", "")
        if host and _host_without_port(host) not in _ALLOWED_LOCAL_HOSTS:
            resp = JSONResponse({"error": "Forbidden host"}, status_code=403)
            await resp(scope, receive, send)
            return

        origin = headers.get(b"origin", "")
        if origin:
            ohost = (urlparse(origin).hostname or "").lower()
            if ohost not in ("127.0.0.1", "localhost", "::1"):
                resp = JSONResponse({"error": "Forbidden origin"}, status_code=403)
                await resp(scope, receive, send)
                return

        qs = parse_qs(scope.get("query_string", b"").decode("latin1"))
        agent = (qs.get("agent", [""])[0] or headers.get(b"x-engram-agent", "")).strip().lower()
        token = _CALLER_AGENT.set(agent)
        try:
            await self.app(scope, receive, send)
        finally:
            _CALLER_AGENT.reset(token)


def _get_store() -> EngramStore:
    global _STORE
    if _STORE is None:
        with _STORE_LOCK:
            if _STORE is None:
                st = EngramStore(default_config())
                st.start_background()
                _STORE = st
    return _STORE


def _effective_agent(explicit: str) -> str:
    if explicit and explicit.strip() and explicit.strip().lower() != "unknown":
        return explicit.strip().lower()
    ctx_agent = _CALLER_AGENT.get()
    if ctx_agent:
        return ctx_agent
    return os.environ.get("ENGRAM_DEFAULT_AGENT", "unknown").strip().lower() or "unknown"


def _log_recall(entry: dict) -> None:
    path = default_config().recall_log_path
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        with _LOG_LOCK, open(path, "a", encoding="utf-8", newline="\n") as f:
            f.write(json.dumps(entry, ensure_ascii=False) + "\n")
    except OSError:
        pass


def _tool_err(exc: Exception) -> ToolError:
    return ToolError(str(exc.args[0]) if exc.args else repr(exc))


mcp = FastMCP(
    "engram",
    instructions=(
        "engram 是 Antigravity、Claude Code、Codex 三端共用的本机跨项目认知记忆（无目录分区，project 仅记录出处）。"
        "查：遇到记忆认识的名字（见 now.md）、拿不准的用户口味、跨项目约定或本机踩坑时，先 mem_recall(query)；"
        "无匹配事实会直接回答“没有”；命中按三类记忆分组给原句证据：语义（是什么）、情景（发生了什么、做到哪）、"
        "程序（怎么做：步骤 / 规矩 / 踩坑），只要某一类可传 memory=。看全文用 mem_inspect(id)，看全景雷达用 mem_inspect()。"
        "写：拿到一个月后仍成立、代码/git 查不到的用户原话口味、拍板决定、操作步骤、实证踩坑或重大状态交接时，"
        "直接 mem_remember（立即生效并刷新 now.md），按内容选对 kind；旧卡过时传 supersedes=旧卡id 或用 mem_forget 归档。"
        "写完看回执：它会列出记忆里讲同一件事的现行卡，被新卡推翻或更新的当场 mem_forget(replaced_by=新卡)。"
        "清理记忆时先 mem_audit()：它对照三端现行配置和磁盘，列出提到的文件夹 / MCP / 模型已经对不上的卡。"
    ),
)

KINDS_DESC = (
    "语义（是什么）：fact 环境与私有事实 | taste 用户原话口味 | decision 架构/方案拍板；"
    "情景（发生了什么）：state 带日期的进展、交接状态；"
    "程序（怎么做）：howto 操作步骤/命令/流程 | rule 长期规矩 | gotcha 实证踩坑"
)
MEMORY_DESC = "semantic（语义：是什么）| episodic（情景：发生了什么、做到哪）| procedural（程序：怎么做、规矩、踩坑）"


@mcp.custom_route("/health", methods=["GET"])
async def health_check(request: Request) -> JSONResponse:
    return JSONResponse(_get_store().health())


@mcp.tool(output_schema=None)
def mem_recall(
    query: Annotated[str, Field(description="自然语言问题、项目私有词、报错关键词或架构议题（中英皆可）；写日期（12-13、昨天、上周）会按事件日期找。")],
    limit: Annotated[int, Field(description="最多返回几张卡（默认 8，上限 25；三类记忆轮流分配）。")] = 8,
    history: Annotated[bool, Field(description="是否连同已归档/已被取代的历史旧卡一起检索（默认 false）。")] = False,
    loose: Annotated[bool, Field(description="关闭保形静默门控，强制看语义近邻（默认 false）。")] = False,
    kind: Annotated[str | None, Field(description="可选类别过滤：" + KINDS_DESC)] = None,
    memory: Annotated[str | None, Field(description="可选：只要某一类记忆：" + MEMORY_DESC)] = None,
    project: Annotated[str | None, Field(description="仅在 strict_project=true 时按出处硬过滤；平时勿传。")] = None,
    strict_project: Annotated[bool, Field(description="是否仅限该 project 出处的卡（默认 false）。")] = False,
    include_archived: Annotated[bool, Field(description="兼容旧别名，等同 history。")] = False,
) -> str:
    """跨项目检索三类记忆（Harrier 句向量 + 留一卡 MDL 字面 + 日期 + BGE 校验，按无关问题标定的门槛放行）。无关话题安静返回“没有”。"""
    eff_history = bool(history or include_archived)
    try:
        res = _get_store().recall(
            query,
            limit=limit,
            history=eff_history,
            loose=loose,
            kind=kind,
            memory=memory,
            project=project,
            strict_project=strict_project,
        )
    except (KeyError, ValueError) as exc:
        raise _tool_err(exc) from exc

    _log_recall(
        {
            "t": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "agent": _effective_agent("unknown"),
            "q": query,
            "mode": res.mode,
            "gated_shut": res.gated_shut,
            "loose": loose,
            "history": eff_history,
            "memory": memory,
            "hits": [
                {
                    "id": res.ix.ids[h.i],
                    "m": h.system,
                    "e": h.gate_e,
                    "z": round(h.gate_z, 3) if h.gate_z is not None else None,
                    "t1": round(h.t1, 3),
                    "s": round(h.score, 3),
                }
                for h in res.hits
            ],
        }
    )
    return render_recall(res)


@mcp.tool(output_schema=None)
def mem_remember(
    title: Annotated[str, Field(description="一行清晰标题，点明私有实体、机制或结论。")],
    content: Annotated[str, Field(description="高信噪比正文（建议首行 `概要：...`，含用户原话、路径、数字与原因）。")],
    kind: Annotated[str, Field(description="按内容选：" + KINDS_DESC)] = "fact",
    project: Annotated[str, Field(description="出处标签（如 engram、ameharness、global）；仅作溯源，绝不限制跨项目召回。")] = "global",
    tags: Annotated[list[str] | None, Field(description="可选短标签列表。")] = None,
    supersedes: Annotated[str | None, Field(description="若本卡取代某张旧卡，填旧卡 id（em_...），原子完成新老交替。")] = None,
    source_agent: Annotated[str, Field(description="写入端标识（claude | agy | codex；未传时自动取连接身份）。")] = "unknown",
    event_date: Annotated[str | None, Field(description="事件真实发生日期 YYYY-MM-DD（默认今天）。")] = None,
    pinned: Annotated[bool, Field(description="兼容旧参数（v4 由 now.md 自动生成全景雷达，无需手动置顶）。")] = False,

    quiet: Annotated[bool, Field(description="批量整理用：不刷新 now.md 和各家 AGENTS.md，最后调一次 mem_refresh。平时不要用。")] = False,
) -> str:
    """立即写入一条高信噪比长期记忆（自动去重、后台补句向量、原子刷新 now.md）。"""
    del pinned  # accepted harmlessly for hot-cutover compatibility
    try:
        return _get_store().remember(
            title=title,
            content=content,
            kind=kind,
            project=project,
            tags=tags,
            supersedes=supersedes,
            source_agent=_effective_agent(source_agent),
            event_date=event_date,
            quiet=quiet,
        )
    except (KeyError, ValueError) as exc:
        raise _tool_err(exc) from exc


@mcp.tool(output_schema=None)
def mem_supersede(
    old_id: Annotated[str, Field(description="要被取代的旧卡 id（em_...）。")],
    title: Annotated[str, Field(description="新卡标题。")],
    content: Annotated[str, Field(description="完整的新卡正文。")],
    reason: Annotated[str, Field(description="取代原因。")] = "",
    kind: Annotated[str | None, Field(description="可选类别（默认继承旧卡）。")] = None,
    project: Annotated[str | None, Field(description="可选出处（默认继承旧卡）。")] = None,
    source_agent: Annotated[str, Field(description="写入端标识（claude | agy | codex）。")] = "unknown",
    event_date: Annotated[str | None, Field(description="新状态真实发生日期 YYYY-MM-DD（默认今天）。")] = None,

    quiet: Annotated[bool, Field(description="批量整理用：不刷新 now.md 和各家 AGENTS.md，最后调一次 mem_refresh。平时不要用。")] = False,
) -> str:
    """用新卡原子取代过时旧卡（等同 mem_remember(..., supersedes=old_id)）。"""
    try:
        return _get_store().supersede(
            old_id=old_id,
            title=title,
            content=content,
            reason=reason,
            kind=kind,
            project=project,
            source_agent=_effective_agent(source_agent),
            event_date=event_date,
            quiet=quiet,
        )
    except (KeyError, ValueError) as exc:
        raise _tool_err(exc) from exc


@mcp.tool(output_schema=None)
def mem_forget(
    id: Annotated[str, Field(description="要退役的一个或多个卡 id（em_...，可空格或逗号分隔）。")],
    reason: Annotated[str, Field(description="归档或退役原因（记录在 retire_note，不篡改原文）。")] = "",
    replaced_by: Annotated[str | None, Field(description="若该卡已被另一张现行卡取代，填现行卡 id（em_...）。")] = None,
    hard: Annotated[bool, Field(description="兼容旧参数（v4 严格只归档不物理删卡，确保引用链不断）。")] = False,

    quiet: Annotated[bool, Field(description="批量整理用：不刷新 now.md 和各家 AGENTS.md，最后调一次 mem_refresh。平时不要用。")] = False,
) -> str:
    """将过时或错误记忆归档（或指向取代它的现行卡），立即退出召回并刷新 now.md。"""
    del hard
    try:
        return _get_store().forget(id, reason=reason, replaced_by=replaced_by, quiet=quiet)
    except (KeyError, ValueError) as exc:
        raise _tool_err(exc) from exc


@mcp.tool(output_schema=None)
def mem_inspect(
    id: Annotated[str | None, Field(description="一个或多个卡 id（em_...）查看全文与取代链；不传则返回最新 now.md 全景雷达。")] = None,
    project: Annotated[str | None, Field(description="按出处浏览卡片列表。")] = None,
    kind: Annotated[str | None, Field(description="按类别浏览卡片列表。")] = None,
    status: Annotated[str, Field(description="active | archived | superseded | all（默认 active）。")] = "active",
    limit: Annotated[int, Field(description="列表最大条数（1-100，默认 20）。")] = 20,
) -> str:
    """不传参数返回最新 now.md 全景雷达；传 id 看单卡/多卡完整原文与前后演进链；传过滤条件列卡。"""
    try:
        return _get_store().inspect(id=id, project=project, kind=kind, status=status, limit=limit)
    except (KeyError, ValueError) as exc:
        raise _tool_err(exc) from exc


@mcp.tool(output_schema=None)
def mem_audit(
    keep: Annotated[str | None, Field(description="复核后仍然成立的卡 id（em_...，可多个）：标为已复核，以后只有出现新的对不上才会再列出来。")] = None,
    note: Annotated[str, Field(description="为什么还成立（记进复核记录）。")] = "",
    limit: Annotated[int, Field(description="最多列几张（默认 40）。")] = 40,
) -> str:
    """现状对账：读三端现行配置（MCP 登记、模型清单、skill 目录）和磁盘（文件夹在不在、是不是被清理移走），列出提到的东西已经对不上的现行卡和证据。只给证据、不下结论：过时的用 mem_forget，仍成立的传 keep。"""
    try:
        return _get_store().audit(keep=keep, note=note, agent=_effective_agent("unknown"), limit=limit)
    except (KeyError, ValueError) as exc:
        raise _tool_err(exc) from exc


@mcp.tool(output_schema=None)
def mem_inbox(
    format: Annotated[str, Field(description="text（默认，给人看）| json（给整理程序用）。")] = "text",
) -> str:
    """列出笔记本页还没消化的新卡：按它们该进的页分好，认不出的单列。页是带 notebook 和 page:<页名> 标签的现行卡。只读。"""
    return _get_store().inbox(fmt="json" if format == "json" else "text")


@mcp.tool(output_schema=None)
def mem_refresh() -> str:
    """批量整理（quiet 写入）结束后调一次：重建索引，重写 now.md 和各家 AGENTS.md 里的近况块。"""
    return _get_store().refresh()


@mcp.tool(output_schema=None)
def mem_stats() -> str:
    """查看记忆库规模、三类记忆分布、召回门槛校准时间、主进程 0-VRAM 状态、GPU 子进程与音游避让状态。"""
    return _get_store().stats_text()


def _daemon_already_healthy(host: str, port: int) -> bool:
    try:
        opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
        with opener.open(f"http://{host}:{port}/health", timeout=1.5) as resp:
            if resp.status != 200:
                return False
            data = json.loads(resp.read().decode("utf-8"))
            return data.get("service") == "engram" and data.get("status") == "ok"
    except Exception:
        return False


def main(argv: list[str] | None = None) -> None:
    os.environ.setdefault("PYTHONUTF8", "1")
    parser = argparse.ArgumentParser(prog="engram-mcp", description="Engram v5 MCP Server")
    parser.add_argument("--transport", choices=("stdio", "http"), default=os.environ.get("ENGRAM_TRANSPORT", "stdio"))
    parser.add_argument("--host", default=os.environ.get("ENGRAM_HOST", "127.0.0.1"))
    parser.add_argument("--port", type=int, default=int(os.environ.get("ENGRAM_PORT", "18932")))
    parser.add_argument("--path", default="/mcp")
    parser.add_argument("--prewarm", action="store_true", help="Preload index and CPU ONNX reranker on boot")
    args = parser.parse_args(argv)

    if args.transport == "stdio":
        _get_store()
        mcp.run(transport="stdio", show_banner=False)
        return

    for stream_name in ("stdout", "stderr"):
        if getattr(sys, stream_name) is None:
            setattr(sys, stream_name, open(os.devnull, "w", encoding="utf-8"))

    if _daemon_already_healthy(args.host, args.port):
        return

    cfg = default_config()
    pid_file = cfg.db_path.parent / "daemon.pid"
    pid_file.parent.mkdir(parents=True, exist_ok=True)
    pid_file.write_text(str(os.getpid()), encoding="utf-8")

    st = _get_store()
    if args.prewarm and st.reranker is not None:
        st.reranker._ensure_loaded()

    try:
        mcp.run(
            transport="http",
            host=args.host,
            port=args.port,
            path=args.path,
            show_banner=False,
            stateless_http=True,
            log_level="warning",
            middleware=[Middleware(LocalhostAndAgentMiddleware)],
        )
    finally:
        st.close()
        try:
            if pid_file.is_file() and pid_file.read_text(encoding="utf-8").strip() == str(os.getpid()):
                pid_file.unlink()
        except OSError:
            pass


if __name__ == "__main__":
    main()
