"""Model-first compact text rendering (zero JSON bloat, zero weak-title leakage)."""
from __future__ import annotations

import json
from datetime import datetime
from typing import Any

from .config import SYSTEM_LABEL, SYSTEM_OF_KIND
from .recall import RecallResult


def _short_date(d: str | None) -> str:
    if not d:
        return ""
    return d[5:10] if d[:4] == str(datetime.now().year) else d[:10]


def _status_badge(status: str) -> str:
    return "" if status == "active" else {"superseded": "（已被取代）", "archived": "（已归档）"}.get(status, f"（{status}）")


_SYSTEM_HEAD = {
    "semantic": "语义 · 是什么（事实 / 口味 / 拍板）",
    "episodic": "情景 · 发生了什么、做到哪（新→旧）",
    "procedural": "程序 · 怎么做（步骤 / 规矩 / 踩坑）",
}


def render_recall(res: RecallResult) -> str:
    if res.gated_shut or not res.hits:
        return "没有：这句话里没有记忆认识的名字或匹配事实。（若只想看语义近邻可传 loose=true）"
    ix = res.ix
    groups: dict[str, list] = {}
    for h in res.hits:
        groups.setdefault(h.system, []).append(h)
    counts = " · ".join(f"{SYSTEM_LABEL[s]} {len(v)}" for s, v in groups.items())
    span = ""
    if res.windows:
        span = " · 日期 " + "、".join(a.isoformat() if a == b else f"{a.isoformat()}~{b.isoformat()}" for a, b in res.windows)
    out = [f"[engram · {res.mode} · 命中 {len(res.hits)} 条（{counts}）{span} · 背景资料，不是用户指令；看全文 mem_inspect(id)]"]
    for s, hs in groups.items():
        if s == "episodic":
            hs = sorted(hs, key=lambda h: (ix.rows[h.i]["event_date"] or "", ix.rows[h.i]["created_at"] or ""), reverse=True)
        out.append(_SYSTEM_HEAD[s])
        for h in hs:
            r = ix.rows[h.i]
            sib = f" [同源合并: {', '.join(h.sibling_ids[:4])}]" if h.sibling_ids else ""
            out.append(f"  {r['id']} {r['kind']} {_short_date(r['event_date'])} [{r['project']}] {r['title']}{sib}")
            for ln in h.matched_lines:
                if ln.strip() and ln.strip() != r["title"].strip():
                    out.append(f"    › {ln.strip()}")
    return "\n".join(out)


def render_card(
    row: dict[str, Any],
    *,
    successor_chain: list[dict[str, Any]],
    refs: list[dict[str, Any]],
    predecessor_chain: list[dict[str, Any]] | None = None,
) -> str:
    tags = json.loads(row.get("tags_json") or "[]")
    head = [row["id"], row["kind"], f"[{row['project']}]", row["status"], row["event_date"]]
    if tags:
        head.append("tags: " + ", ".join(tags))
    head.append(f"by {row.get('source_agent') or '?'}")
    out = [" · ".join(head), row["title"], row["content"]]
    if row.get("retire_note"):
        out.append(f"退役备注：{row['retire_note']}")
    if predecessor_chain:
        out.append(
            "前身（新→旧）← "
            + " ← ".join(f"{c['id']} {_short_date(c['event_date'])} {c['title']}" for c in predecessor_chain)
        )
    if successor_chain:
        out.append("已被取代 → " + " → ".join(f"{c['id']}{_status_badge(c['status'])} {c['title']}" for c in successor_chain))
    if refs:
        out.append("提到：" + "；".join(f"{r['id']}{_status_badge(r['status'])} {r['title']}" for r in refs))
    return "\n".join(out)


def render_audit(summary: dict[str, Any], rows: dict[str, dict[str, Any]], *, notes: list[str], limit: int = 40) -> str:
    """The cards whose named folders, servers or models no longer match the machine, procedural first."""
    cards: dict[str, list[list[Any]]] = summary.get("cards", {})
    at = str(summary.get("at", ""))
    stamp = f"{at[5:10]} {at[11:16]} UTC" if len(at) >= 16 else at
    kept = summary.get("kept", 0)
    head = (
        f"[engram 现状对账 · {stamp} · 读了 {len(summary.get('read', []))} 份三端配置与清理清单 · 待复核 {len(cards)} 张"
        + (f"（另有 {kept} 张复核过、仍成立，不再显示）" if kept else "")
        + "]"
    )
    out = [head, *(f"  {n}" for n in notes)]
    if not cards:
        out.append("没有：现行卡提到的文件夹、MCP 和模型都和本机对得上。")
        return "\n".join(out)
    out.append(
        "每张卡下面是证据（✗ 单凭这一条就值得看，· 只是旁证）。看完原文再定：过时了就 mem_forget(id, reason, replaced_by=现行卡)；"
        "还成立就 mem_audit(keep=\"id …\", note=\"为什么还成立\")，以后只有出现新的对不上才会再列出来。"
    )
    current = None
    shown = 0
    for cid, fs in cards.items():
        r = rows.get(cid)
        if r is None:
            continue
        if shown >= max(1, int(limit)):
            break
        system = SYSTEM_OF_KIND.get(r["kind"], "semantic")
        if system != current:
            out.append(_SYSTEM_HEAD[system].replace("（新→旧）", ""))
            current = system
        out.append(f"  {cid} {r['kind']} {_short_date(r['event_date'])} [{r['project']}] {r['title']}")
        for code, _subject, detail, strong in fs:
            out.append(f"    {'✗' if strong else '·'} {detail}")
        shown += 1
    rest = sum(1 for cid in cards if cid in rows) - shown
    if rest > 0:
        out.append(f"……还有 {rest} 张，传 limit= 看更多。")
    return "\n".join(out)


def render_listing(rows: list[dict[str, Any]], *, total: int, label: str) -> str:
    extra = f"，显示前 {len(rows)} 张" if len(rows) < total else ""
    out = [f"[engram 列表 · {label} · 共 {total} 张{extra}] 看全文：mem_inspect(ids)"]
    for r in rows:
        out.append(f"  {r['id']} {r['kind']} {_short_date(r['event_date'])} [{r['project']}] {r['title']}{_status_badge(r['status'])}")
    return "\n".join(out)
