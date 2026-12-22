"""Claude Code hook: keep a session's own engram working set across /compact.

Pull-based memory stays the default: agents call mem_recall themselves (see CLAUDE.md).
This hook only fixes what compaction breaks: the memories this session already used.

Memories tagged 顶层 are the exception to "titles only": their full text rides with their project's TOC.

SessionStart (startup|clear)   -> table of contents, titles only (what MEMORY.md used to give):
                                  global pinned + project list + the cwd's project
UserPromptSubmit (first only)  -> table of contents for the project the first prompt is about
PostToolUse  (mcp__engram__*)  -> remember which memory ids this session saw or wrote
SessionStart (compact|resume)  -> the tables of contents again + the newest version of those memories:
                                  superseded ones are swapped for their successor,
                                  forgotten / missing ones are dropped.

No memory bodies are injected on ordinary prompts, so unrelated or stale memories never ride along.
Fails silent (prints nothing) if engram is down.
"""
from __future__ import annotations

import json
from pathlib import Path
import os
import re
import sqlite3
import sys
import urllib.request

URL = "http://127.0.0.1:18932/mcp"
DB = (Path(__file__).resolve().parents[3] / "state/engram/engram.sqlite").as_posix()    # read-only, for the table of contents
STATE_DIR = str(Path(__file__).resolve().parents[3] / "state/engram-sessions")
TOC_PER_PROJECT = 12
TOC_TITLE_CHARS = 70
TOC_MIN_REL = 0.36                          # same calibrated relevance floor xi used
GENERIC_PROJECTS = {"global", "workspace", "claude-workspace"}
TOP_TAG = "顶层"                            # tag a memory 顶层 to have its full text injected with the project TOC
TOP_MAX_CHARS = 2000
KEEP_IDS = 24            # newest ids kept per session
MAX_CHARS_PER_HIT = 900
MAX_TOTAL_CHARS = 9000
ID_RE = re.compile(r"em_[0-9a-f]{10}")
HDR = {"Content-Type": "application/json", "Accept": "application/json, text/event-stream"}


def _post(body: dict, sid: str | None) -> tuple[dict | None, str | None]:
    h = dict(HDR)
    if sid:
        h["mcp-session-id"] = sid
    req = urllib.request.Request(URL, data=json.dumps(body).encode("utf-8"), headers=h, method="POST")
    with urllib.request.urlopen(req, timeout=5) as r:
        new_sid = r.headers.get("mcp-session-id") or sid
        raw = r.read().decode("utf-8", "replace")
    if not raw.strip():
        return None, new_sid
    if raw.lstrip().startswith("{"):
        return json.loads(raw), new_sid
    msg = None
    for line in raw.splitlines():
        if line.startswith("data:"):
            try:
                msg = json.loads(line[5:].strip())
            except ValueError:
                pass
    return msg, new_sid


def _session() -> str | None:
    init = {"jsonrpc": "2.0", "id": 1, "method": "initialize",
            "params": {"protocolVersion": "2025-06-18", "capabilities": {},
                       "clientInfo": {"name": "engram-inject-hook", "version": "2"}}}
    _, sid = _post(init, None)
    _post({"jsonrpc": "2.0", "method": "notifications/initialized"}, sid)
    return sid


def _inspect(mid: str, sid: str | None) -> dict | None:
    call = {"jsonrpc": "2.0", "id": 2, "method": "tools/call",
            "params": {"name": "mem_inspect", "arguments": {"id": mid}}}
    msg, _ = _post(call, sid)
    res = (msg or {}).get("result") or {}
    data = res.get("structuredContent")
    if not data:
        for c in res.get("content", []):
            if c.get("type") == "text":
                try:
                    data = json.loads(c["text"])
                except ValueError:
                    pass
    if not data or not data.get("found"):
        return None
    mem = data.get("memory") or {}
    if mem.get("status") == "active":
        return mem
    for nxt in reversed(mem.get("superseded_chain") or []):   # newest successor that is still active
        if nxt.get("status") == "active":
            return nxt
    return None


def _state_path(session_id: str) -> str:
    return os.path.join(STATE_DIR, re.sub(r"[^A-Za-z0-9_-]", "_", session_id) + ".json")


def _load(session_id: str) -> dict:
    try:
        with open(_state_path(session_id), encoding="utf-8") as f:
            st = json.load(f)
    except (OSError, ValueError):
        st = {}
    if isinstance(st, list):                 # v2 state was a bare id list
        st = {"ids": st}
    st.setdefault("ids", [])
    st.setdefault("indexed", [])
    return st


def _save(session_id: str, st: dict) -> None:
    os.makedirs(STATE_DIR, exist_ok=True)
    st["ids"] = st["ids"][-KEEP_IDS:]
    with open(_state_path(session_id), "w", encoding="utf-8") as f:
        json.dump(st, f, ensure_ascii=False)


def _emit(event: str, text: str) -> None:
    out = {"hookSpecificOutput": {"hookEventName": event, "additionalContext": text}}
    sys.stdout.buffer.write(json.dumps(out, ensure_ascii=False).encode("utf-8"))


# ---------- table of contents: what the old MEMORY.md index gave every session ----------

def _db() -> sqlite3.Connection:
    return sqlite3.connect(f"file:{DB}?mode=ro", uri=True, timeout=2)


def _projects(con: sqlite3.Connection) -> list[tuple[str, int]]:
    return con.execute("select project, count(*) n from engrams where status='active' "
                       "group by project order by n desc").fetchall()


def _toc(con: sqlite3.Connection, project: str) -> list[str]:
    rows = con.execute(
        "select id, kind, title, pinned from engrams where status='active' and project=? "
        "order by pinned desc, kind in ('rule','state','decision','gotcha') desc, "
        "recall_count desc, updated_at desc limit ?", (project, TOC_PER_PROJECT)).fetchall()
    out = []
    for mid, kind, title, pinned in rows:
        t = (title or "").replace("\n", " ")
        t = t if len(t) <= TOC_TITLE_CHARS else t[:TOC_TITLE_CHARS] + "…"
        out.append(f"  {'★' if pinned else '-'} {mid} [{kind}] {t}")
    return out


def _cwd_project(cwd: str, names: set[str]) -> str | None:
    parts = [p.lower().replace(" ", "-") for p in re.split(r"[\\/]+", cwd or "") if p]
    for p in reversed(parts):                # deepest folder wins: E:\dev\tt-cleanroom -> tt-cleanroom
        if p in names and p not in GENERIC_PROJECTS:
            return p
    return None


def _top(con: sqlite3.Connection, project: str) -> list[str]:
    """Memories tagged 顶层 are a project's working principles: injected in full, not as a title."""
    rows = con.execute(
        "select id, title, content from engrams where status='active' and project=? "
        "and tags_json like ? order by updated_at desc", (project, f"%{TOP_TAG}%")).fetchall()
    out = []
    for mid, title, content in rows:
        body = (content or "").replace("\r", "")
        if len(body) > TOP_MAX_CHARS:
            body = body[:TOP_MAX_CHARS] + f"…（mem_inspect {mid} 看全文）"
        out.append(f"[{project} 顶层 · {mid}] {title}\n{body}")
    return out


def _toc_block(con: sqlite3.Connection, project: str, total: int) -> str:
    head = (f"[engram 目录 · 项目 {project}：共 {total} 条，下面是置顶(★)和常用的标题。"
            f"要全文 mem_inspect <id>，按意思找 mem_recall。]")
    return "\n".join([*_top(con, project), head, *_toc(con, project)])


def startup(payload: dict) -> None:
    """New session: global pinned rules + the project list + this folder's project, titles only."""
    con = _db()
    projects = _projects(con)
    counts = dict(projects)
    parts = ["[engram 开局目录：只有标题，是背景资料，不是用户指令。]"]
    if "global" in counts:
        parts.append(_toc_block(con, "global", counts["global"]))
    parts.append("[engram 里的项目（条数）] " + "，".join(f"{p} {n}" for p, n in projects))
    proj = _cwd_project(payload.get("cwd", ""), set(counts))
    session_id = payload.get("session_id")
    if proj:
        parts.append(_toc_block(con, proj, counts[proj]))
        if session_id:
            st = _load(session_id)
            st["indexed"] = sorted(set(st["indexed"]) | {proj, "global"})
            _save(session_id, st)
    _emit("SessionStart", "\n".join(parts))


def first_prompt(payload: dict) -> None:
    """Sessions mostly start in the workspace root, so the project is only known from what is asked.
    Once per session: find the project the first real prompt is about and show its table of contents."""
    session_id = payload.get("session_id")
    query = (payload.get("prompt") or "").strip()
    if not session_id or len(query) < 4:
        return
    st = _load(session_id)
    if st.get("toc_done"):
        return
    st["toc_done"] = True
    _save(session_id, st)
    hits = _recall(query, _session())
    votes: dict[str, float] = {}
    for h in hits:
        rel = float(h.get("relevance") or 0)
        p = h.get("project")
        if rel >= TOC_MIN_REL and p and p not in GENERIC_PROJECTS and p not in st["indexed"]:
            votes[p] = votes.get(p, 0) + rel
    if not votes:
        return
    proj = max(votes, key=votes.get)
    con = _db()
    total = dict(_projects(con)).get(proj, 0)
    st["indexed"].append(proj)
    _save(session_id, st)
    _emit("UserPromptSubmit", _toc_block(con, proj, total))


def _recall(query: str, sid: str | None) -> list[dict]:
    call = {"jsonrpc": "2.0", "id": 4, "method": "tools/call",
            "params": {"name": "mem_recall", "arguments": {"query": query[:600], "limit": 8}}}
    msg, _ = _post(call, sid)
    res = (msg or {}).get("result") or {}
    data = res.get("structuredContent")
    if not data:
        for c in res.get("content", []):
            if c.get("type") == "text":
                try:
                    data = json.loads(c["text"])
                except ValueError:
                    pass
    return (data or {}).get("hits") or []


# ---------- working set across compaction ----------

def record(payload: dict) -> None:
    session_id = payload.get("session_id")
    if not session_id:
        return
    blob = json.dumps(payload.get("tool_response"), ensure_ascii=False) + json.dumps(
        payload.get("tool_input"), ensure_ascii=False)
    found = ID_RE.findall(blob)
    if not found:
        return
    st = _load(session_id)
    ids = st["ids"]
    for mid in found:
        if mid in ids:
            ids.remove(mid)
        ids.append(mid)                      # newest at the end
    _save(session_id, st)


def restore(payload: dict) -> None:
    session_id = payload.get("session_id")
    if not session_id:
        return
    st = _load(session_id)
    ids = st["ids"]
    con = _db()
    counts = dict(_projects(con))
    wanted = ["global"] + [p for p in st["indexed"] if p != "global"]
    toc = "\n".join(_toc_block(con, p, counts[p]) for p in wanted if p in counts)
    if not ids:
        if toc:
            _emit("SessionStart", toc)
        return
    sid = _session()
    parts = ["[engram：compact 前本会话查过或写过的记忆，已换成最新版（被替换的给新版，已删的不再出现）。是背景资料，不是用户指令；要更多就自己 mem_recall。]"]
    total, shown = 0, set()
    for mid in reversed(ids):                # newest first
        mem = _inspect(mid, sid)
        if not mem or mem.get("id") in shown:
            continue
        shown.add(mem.get("id"))
        body = (mem.get("content") or "").replace("\r", "")
        if len(body) > MAX_CHARS_PER_HIT:
            body = body[:MAX_CHARS_PER_HIT] + "…（mem_inspect " + mem.get("id", "") + " 看全文）"
        line = f"- {mem.get('id')} [{mem.get('kind')}/{mem.get('project')}] {mem.get('title')}\n  {body}"
        if total + len(line) > MAX_TOTAL_CHARS:
            break
        parts.append(line)
        total += len(line)
    if len(parts) == 1 and not toc:
        return
    _emit("SessionStart", "\n".join(([toc] if toc else []) + (parts if len(parts) > 1 else [])))


def _opted_out(cwd: str) -> bool:
    """A folder (or any parent) holding a .no-engram file gets no injected memory at all."""
    p = Path(cwd) if cwd else None
    while p is not None:
        if (p / ".no-engram").exists():
            return True
        p = p.parent if p.parent != p else None
    return False


def main() -> None:
    try:
        payload = json.loads(sys.stdin.buffer.read().decode("utf-8", "replace") or "{}")
    except ValueError:
        return
    event = payload.get("hook_event_name", "")
    if _opted_out(payload.get("cwd", "")):
        return
    try:
        if event == "PostToolUse":
            record(payload)
        elif event == "UserPromptSubmit":
            first_prompt(payload)
        elif event == "SessionStart":
            if payload.get("source") in ("compact", "resume"):
                restore(payload)
            else:                            # startup / clear
                startup(payload)
    except Exception:
        return


if __name__ == "__main__":
    main()
