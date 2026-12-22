"""Audit: every active card checked against what the machine runs today (reality.py).

Findings are evidence for a reviewer with context (an agent, or the user), never a verdict: engram retires nothing on
its own. A card is listed when one finding alone says the world it describes has moved on: a folder it relies on is
gone, or a rule, step or decision names a model or MCP server no harness runs any more. Weaker hints (a single
missing file, an old model in a progress note) ride along as context but never list a card by themselves."""
from __future__ import annotations

import hashlib
import os
import re
from dataclasses import dataclass
from typing import Any

from .config import SYSTEM_OF_KIND, SYSTEMS
from .reality import MODEL_RE, Reality, find_paths, model_family
from .text import is_private_core_name

# Kinds that tell an agent what to do or what holds: an outdated model or server in them misleads the next action.
# Progress notes (state) and the user's own words (taste) keep old names as history.
DIRECTIVE_KINDS = frozenset({"howto", "rule", "gotcha", "decision", "fact"})
_MCP_CONTEXT = 40  # characters around a server name in which "mcp" must appear for the name to mean the server


@dataclass(frozen=True)
class Finding:
    code: str  # path_trashed | path_gone | path_missing | skill_moved | model | mcp_off | mcp_parked | mcp_gone
    subject: str  # the path, model id or server name as the card writes it
    detail: str  # one plain line for the reviewer
    strong: bool  # whether this alone puts the card on the list

    @property
    def key(self) -> str:
        return f"{self.code}:{self.subject.lower()}"

    def to_list(self) -> list[Any]:
        return [self.code, self.subject, self.detail, self.strong]

    @classmethod
    def from_list(cls, x: list[Any]) -> "Finding":
        return cls(str(x[0]), str(x[1]), str(x[2]), bool(x[3]))


def fingerprint(findings: list[Finding]) -> str:
    """What a reviewer saw when keeping a card: a new strong finding later brings the card back."""
    keys = sorted({f.key for f in findings if f.strong})
    return hashlib.sha1("\n".join(keys).encode("utf-8")).hexdigest()[:16]


def _split(p: str) -> list[str]:
    return [x for x in p.rstrip("\\").split("\\") if x != ""]


_FILE_NAME = re.compile(r".+\.[A-Za-z0-9]{1,8}$")


def _path_findings(text: str, rl: Reality) -> list[Finding]:
    """A missing folder that sat among projects, skills or top-level folders means the thing itself is gone (strong);
    a missing file inside a folder that still exists is churn (context only). One finding per missing thing, however
    many of its files the card names."""
    found: dict[str, Finding] = {}
    skill_dirs = {os.path.normcase(d) for d in rl.skill_dirs}
    for raw in find_paths(text, lambda q: rl.exists(rl.expand(q) or q)):
        p = rl.expand(raw)
        if p is None or not re.match(r"[A-Za-z]:\\", p) or ":" in p[2:] or not rl.exists(p[:3]) or rl.exists(p):
            continue
        parts = _split(p)
        k = len(parts) - 1
        while k > 1 and not rl.exists("\\".join(parts[:k])):
            k -= 1
        anc = "\\".join(parts[:k]) if k > 1 else parts[0] + "\\"
        name = parts[k]  # the first component that is not there
        if rl.is_ephemeral(anc):
            continue
        if k == 1 and not is_private_core_name(name.lower()):
            continue  # "C:\path\x.bat", "E:\Y": an example in prose, not a folder anyone had
        is_file = k == len(parts) - 1 and bool(_FILE_NAME.fullmatch(name))
        gone = os.path.join(anc, name)
        moved = rl.trashed_as(p)
        if moved:
            moved_key, day, why, was_dir = moved
            what = p.rstrip("\\")[: len(moved_key)]  # the item the cleanup moved, spelled as the card spells it
            f = Finding("path_trashed", what, f"{what} 已不在：{day} 清理时移走（{why or '见清理清单'}）", was_dir)
        elif os.path.normcase(anc) in skill_dirs:
            homes = rl.skills.get(name.lower())
            f = (Finding("skill_moved", gone, f"{gone} 不存在；同名 skill 现在在 {'、'.join(homes)}", True) if homes
                 else Finding("path_gone", gone, f"skill {name} 在三端的 skill 目录里都找不到了", True))
        elif rl.is_container(anc) and not is_file:
            f = Finding("path_gone", gone, f"{gone} 整个不在了（{anc} 还在）", True)
        else:
            f = Finding("path_missing", raw, f"{raw} 不存在（{anc} 还在）", False)
        found.setdefault(f.key, f)
    return list(found.values())


def _model_findings(text: str, rl: Reality, directive: bool) -> list[Finding]:
    out: list[Finding] = []
    for m in dict.fromkeys(x.lower() for x in MODEL_RE.findall(text)):
        if rl.model_is_listed(m) is False:
            out.append(Finding("model", m, f"模型 {m} 已不在服务商的模型清单里（{model_family(m)} 系现在共 "
                               f"{len(rl.models[model_family(m)])} 个）", directive))
    return out


def _mcp_pattern(names: set[str]) -> re.Pattern[str] | None:
    if not names:
        return None
    alt = "|".join(re.escape(n) for n in sorted(names, key=len, reverse=True))
    return re.compile(rf"(?<![\w-])(?:mcp__)?({alt})(?![\w-])", re.IGNORECASE)


def _mcp_findings(text: str, rl: Reality, pat: re.Pattern[str] | None, directive: bool) -> list[Finding]:
    if pat is None:
        return []
    canon = {n.lower(): n for n in rl.mcp_names()}
    out: dict[str, Finding] = {}
    low = text.lower()
    for m in pat.finditer(text):
        name = canon.get(m.group(1).lower(), m.group(1))
        if name in out:
            continue
        around = low[max(0, m.start() - _MCP_CONTEXT) : m.end() + _MCP_CONTEXT]
        if "mcp" not in around:
            continue  # the word, not the server ("literature review", "tablet")
        state, where = rl.mcp_state(name)
        if state == "on":
            continue
        detail = {
            "off": f"MCP {name} 三端都没开（{where} 里登记了但停用）",
            "parked": f"MCP {name} 已停用，定义存放在 {where}",
            "gone": f"MCP {name} 三端都已不登记",
        }[state]
        out[name] = Finding(f"mcp_{state}", name, detail, directive)
    return list(out.values())


def scan_cards(rows: list[dict[str, Any]], rl: Reality) -> dict[str, list[Finding]]:
    """Findings per active card id (cards without findings are left out)."""
    pat = _mcp_pattern(rl.mcp_names())
    out: dict[str, list[Finding]] = {}
    for r in rows:
        text = f"{r['title']}\n{r['content']}"
        directive = r["kind"] in DIRECTIVE_KINDS
        fs = [*_path_findings(text, rl), *_model_findings(text, rl, directive), *_mcp_findings(text, rl, pat, directive)]
        if fs:
            out[r["id"]] = fs
    return out


def listed(findings: dict[str, list[Finding]]) -> dict[str, list[Finding]]:
    return {cid: fs for cid, fs in findings.items() if any(f.strong for f in fs)}


def order(rows_by_id: dict[str, dict[str, Any]], cards: dict[str, list[Finding]]) -> list[str]:
    """Procedural first (it drives the next action), then semantic, then episodic; most strong findings, oldest first."""
    rank = {s: i for i, s in enumerate(("procedural", "semantic", "episodic"))}
    assert set(rank) == set(SYSTEMS)

    def key(cid: str) -> tuple:
        r = rows_by_id[cid]
        return (
            rank[SYSTEM_OF_KIND.get(r["kind"], "semantic")],
            -sum(f.strong for f in cards[cid]),
            r.get("event_date") or "",
            cid,
        )

    return sorted(cards, key=key)
