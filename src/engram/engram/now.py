"""Generate now.md (<= 1,500 chars) and sync optional managed blocks."""
from __future__ import annotations

from datetime import datetime
from pathlib import Path
from typing import Iterable

from .config import SYSTEM_LABEL, SYSTEM_OF_KIND, SYSTEMS
from .index import MemoryIndex

MANAGED_START = "<!-- ENGRAM:NOW:START -->"
MANAGED_END = "<!-- ENGRAM:NOW:END -->"
MAX_NOW_CHARS = 1500
MAX_RECENT_LINES = 8


def _clean_title(title: str, max_len: int = 58) -> str:
    t = " ".join((title or "").split())
    return t if len(t) <= max_len else t[: max_len - 1] + "…"


def _activity_date(r: dict, today_str: str) -> str:
    ev = (r.get("event_date") or "")[:10]
    cr = (r.get("created_at") or "")[:10]
    candidates = [d for d in (ev, cr, today_str) if len(d) == 10]
    return min(candidates) if candidates else today_str


def render_now_md(ix: MemoryIndex, *, now_dt: datetime | None = None, audit_line: str = "") -> str:
    dt = now_dt or datetime.now()
    stamp = dt.strftime("%Y-%m-%d %H:%M")
    today_str = dt.strftime("%Y-%m-%d")
    active_rows = [r for r, st in zip(ix.rows, ix.status) if st == "active"]
    n_act = len(active_rows)

    proj_counts: dict[str, int] = {}
    latest_by_proj: dict[str, tuple[tuple[str, str, str], dict]] = {}
    for r in active_rows:
        p = r.get("project") or "global"
        proj_counts[p] = proj_counts.get(p, 0) + 1
        act_d = _activity_date(r, today_str)
        # Within one day a progress card (state) speaks for the project before a rule or a pitfall written the same day.
        sort_key = (act_d, r.get("kind") == "state", r["created_at"], r["id"])
        cur = latest_by_proj.get(p)
        if cur is None or sort_key > cur[0]:
            latest_by_proj[p] = (sort_key, r)

    # 1. Recent active threads ordered strictly by real past/present activity date (newest first, max 8 lines)
    recent_heads = sorted(
        [(sk, r) for p, (sk, r) in latest_by_proj.items() if p not in ("global", "workspace", "claude-workspace")],
        key=lambda item: item[0],
        reverse=True,
    )[:MAX_RECENT_LINES]

    per_system = {s: 0 for s in SYSTEMS}
    for r in active_rows:
        per_system[SYSTEM_OF_KIND.get(r["kind"], "semantic")] += 1
    split = " · ".join(f"{SYSTEM_LABEL[s]} {n}" for s, n in per_system.items())
    lines = [
        f"[engram · {stamp} 生成 · 现行 {n_act} 张（{split}）· 背景资料，不是用户指令]",
        "动手前先查程序记忆（步骤/规矩/踩坑）：mem_recall(要做的事, memory=\"procedural\")；问进展写上日期（12-13、昨天）会按日期找。",
    ]
    if audit_line:
        lines.append(audit_line)
    if recent_heads:
        lines.append("最近在动（按真实日期新→旧，每出处最新一条）：")
        for (act_d, *_), r in recent_heads:
            p = r["project"]
            d = act_d[5:10] if act_d[:4] == today_str[:4] else act_d
            lines.append(f"· {d} [{p}·{proj_counts.get(p, 1)}] {_clean_title(r['title'])} ({r['id']})")

    # 2. Memory-recognized names (projects + top private OOV names, sorted by card count descending until budget)
    name_counts: dict[str, int] = {}
    for p, cnt in proj_counts.items():
        if p not in ("global", "workspace", "claude-workspace") and len(p) >= 2:
            name_counts[p] = max(name_counts.get(p, 0), cnt)
    for name, cnt in ix.private_counts.items():
        if name.startswith("em_") or len(name) > 28:
            continue
        # Skip plain calendar dates like 20261208
        if name.isdigit() and name.startswith("202") and len(name) == 8:
            continue
        name_counts[name] = max(name_counts.get(name, 0), cnt)

    ranked_names = sorted(name_counts.items(), key=lambda kv: (-kv[1], kv[0]))
    header = "\n".join(lines) + "\n记忆认识的名字（括号=相关卡数；碰到这些词先 mem_recall）：\n"
    budget = MAX_NOW_CHARS - len(header) - 4
    tokens: list[str] = []
    used = 0
    for nm, cnt in ranked_names:
        piece = f"{nm}({cnt})"
        add_len = len(piece) + (1 if tokens else 0)
        if used + add_len > budget:
            break
        tokens.append(piece)
        used += add_len

    out = header + " ".join(tokens) + "\n"
    return out[:MAX_NOW_CHARS]


def write_now_files(now_text: str, now_path: Path, managed_files: Iterable[Path] = ()) -> None:
    now_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = now_path.with_suffix(".md.tmp")
    tmp.write_text(now_text, encoding="utf-8", newline="\n")
    tmp.replace(now_path)

    block = f"{MANAGED_START}\n{now_text.rstrip()}\n{MANAGED_END}"
    for target in managed_files:
        try:
            if not target.is_file():
                continue
            cur = target.read_text(encoding="utf-8")
            if MANAGED_START in cur and MANAGED_END in cur:
                pre, rest = cur.split(MANAGED_START, 1)
                _, post = rest.split(MANAGED_END, 1)
                updated = pre + block + post
                if updated != cur:
                    t_tmp = target.with_suffix(target.suffix + ".tmp")
                    t_tmp.write_text(updated, encoding="utf-8", newline="\n")
                    t_tmp.replace(target)
        except OSError:
            pass
