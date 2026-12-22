"""Inbox: the active cards that no notebook page has digested yet, grouped by the page they belong to.

A notebook page is a set of active cards tagged "notebook" and "page:<name>", titled "<page> · <section>". Which page a new card belongs to is read
from the data, not from a table someone keeps: every old card a page absorbed points at it through superseded_by, so a
project tag belongs to the page that absorbed most of the cards carrying it. A tag spread over several pages (global,
workspace...) belongs to none of them, and its new cards are listed as unassigned for whoever digests to place.
"""
from __future__ import annotations

import json
import sqlite3
from collections import Counter, defaultdict
from typing import Any

NOTEBOOK = "notebook"
PAGE_PREFIX = "page:"
# A tag belongs to a page when that page absorbed at least this share of the cards carrying it, and at least two of them.
OWN_SHARE = 0.7
OWN_MIN = 2


def _tags(raw: str | None) -> list[str]:
    try:
        tags = json.loads(raw or "[]")
    except ValueError:
        return []
    return [str(t) for t in tags] if isinstance(tags, list) else []


def page_of_tags(tags: list[str]) -> str | None:
    if NOTEBOOK not in tags:
        return None
    for t in tags:
        if t.startswith(PAGE_PREFIX) and t[len(PAGE_PREFIX):].strip():
            return t[len(PAGE_PREFIX):].strip()
    return None


def collect(con: sqlite3.Connection) -> dict[str, Any]:
    rows = con.execute(
        "SELECT id, kind, title, project, tags_json, status, superseded_by, event_date, created_at, length(content) FROM engrams"
    ).fetchall()
    card = {r[0]: r for r in rows}
    page_of: dict[str, str] = {}
    pages: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in rows:
        name = page_of_tags(_tags(r[4]))
        if name and r[5] == "active":
            # Tags are stored lower-cased; the page's own spelling is the part of its title before " · ".
            name = r[2].split(" · ", 1)[0].strip() if " · " in (r[2] or "") else name
            page_of[r[0]] = name
            pages[name].append({"id": r[0], "title": r[2], "kind": r[1], "project": r[3], "chars": r[9], "event_date": r[7]})

    def landing(cid: str) -> str | None:
        """Follow superseded_by to the active card at the end of the chain."""
        seen: set[str] = set()
        cur = cid
        while cur and cur not in seen:
            seen.add(cur)
            row = card.get(cur)
            if row is None:
                return None
            if row[5] == "active":
                return cur
            cur = row[6]
        return None

    absorbed: dict[str, Counter] = defaultdict(Counter)
    for r in rows:
        if r[5] == "active" or not r[6]:
            continue
        end = landing(r[6])
        if end in page_of:
            absorbed[r[3]][page_of[end]] += 1
    owner: dict[str, str] = {}
    for project, counts in absorbed.items():
        page, n = counts.most_common(1)[0]
        if n >= OWN_MIN and n / sum(counts.values()) >= OWN_SHARE:
            owner[project] = page

    new: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in rows:
        if r[5] != "active" or r[0] in page_of:
            continue
        item = {"id": r[0], "kind": r[1], "title": r[2], "project": r[3], "event_date": r[7], "created_at": r[8], "chars": r[9]}
        new[owner.get(r[3], "")].append(item)
    for items in new.values():
        items.sort(key=lambda x: (x["created_at"] or "", x["id"]))
    return {
        "pages": {name: sorted(cards, key=lambda c: c["title"]) for name, cards in sorted(pages.items())},
        "new": {name: items for name, items in sorted(new.items()) if name},
        "unassigned": new.get("", []),
        "owners": dict(sorted(owner.items())),
    }


def render(data: dict[str, Any], fmt: str = "text") -> str:
    if fmt == "json":
        return json.dumps(data, ensure_ascii=False)
    waiting = sum(len(v) for v in data["new"].values()) + len(data["unassigned"])
    lines = [f"[engram] 笔记本 {len(data['pages'])} 页；还没消化的新卡 {waiting} 张。"]
    if not data["pages"]:
        lines.append("还没有笔记本页（没有带 notebook 和 page: 标签的现行卡）。")
    for name, items in data["new"].items():
        lines.append(f"\n「{name}」新卡 {len(items)} 张（页卡：{'、'.join(c['id'] for c in data['pages'].get(name, []))}）")
        lines += [f"  {c['id']} {c['kind']} {str(c['event_date'] or '')[:10]} [{c['project']}] {c['title']}" for c in items]
    if data["unassigned"]:
        lines.append(f"\n认不出属于哪一页的新卡 {len(data['unassigned'])} 张：")
        lines += [f"  {c['id']} {c['kind']} {str(c['event_date'] or '')[:10]} [{c['project']}] {c['title']}" for c in data["unassigned"]]
    return "\n".join(lines)
