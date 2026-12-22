"""What the three harnesses run today, read from their own files, and whether the places cards name still exist.

Nothing here judges a card. It answers narrow questions against the machine: is this MCP server on anywhere,
does the provider still list this model, does this path exist and, if not, did a cleanup move it."""
from __future__ import annotations

import fnmatch
import glob
import json
import os
import re
import tomllib
from dataclasses import dataclass, field
from pathlib import Path

from .config import RealitySources

# Model ids with a family and a tier or size: gpt-6.2-sol, claude-opus-5-5, gemini-4-carbon. Bare "gpt-6" is a
# generation, not a model anyone can be told to use, so it is never read as one.
MODEL_RE = re.compile(
    r"(?<![\w.-])(gpt-\d+(?:\.\d+)?-[a-z]+|claude-(?:opus|sonnet|haiku|fable)-\d+(?:[.-]\d+)*|gemini-\d+(?:\.\d+)?(?:-[a-z]+)+)(?![\w.])",
    re.IGNORECASE,
)

# A path starts at a drive, a home folder or a Windows variable, and runs to whitespace or punctuation. Folder
# names with a space ("D:\my workspace") are followed only as far as the disk confirms them.
_PATH_START = re.compile(r"(?<![\w%~])(?:[A-Za-z]:[\\/]|~[\\/]|%[A-Za-z_]+%[\\/])")
_PATH_CHARS = re.compile(r"[^\s`'\"，。；：、（）()\[\]<>|*?！？「」『』【】《》]*")
_TRAIL = ".,;:)》」』*_~-"
_PLACEHOLDER = re.compile(r"[<>{}…]|\.\.\.|xxx|XXX|\$\{|\$[A-Za-z]")
_SPACED_WORDS = 8  # how many space-separated words one folder name may hold
# Home folders a card can only mean on this machine; other "~/..." paths in memory live on remote hosts.
_LOCAL_HOME_DIRS = (".claude", ".codex", ".gemini")


def model_family(model_id: str) -> str:
    return model_id.split("-", 1)[0].lower()


def _expand_globs(patterns: tuple[str, ...]) -> list[Path]:
    seen: dict[str, Path] = {}
    for pat in patterns:
        for hit in sorted(glob.glob(pat)) if any(c in pat for c in "*?[") else ([pat] if os.path.exists(pat) else []):
            seen.setdefault(os.path.normcase(os.path.abspath(hit)), Path(hit))
    return list(seen.values())


def _read_text(path: Path) -> str | None:
    try:
        return path.read_text(encoding="utf-8-sig")
    except (OSError, UnicodeDecodeError):
        return None


def _read_json(path: Path) -> dict | None:
    raw = _read_text(path)
    if raw is None:
        return None
    try:
        data = json.loads(raw)
    except json.JSONDecodeError:
        return None
    return data if isinstance(data, dict) else None


def registry_names(path: Path) -> dict[str, bool]:
    """MCP server names a registry file defines, with whether each is switched on (Claude JSON, AGY JSON, Codex TOML,
    or a parked-definition JSON whose top-level scopes each hold servers)."""
    out: dict[str, bool] = {}
    if path.suffix.lower() == ".toml":
        raw = _read_text(path)
        try:
            data = tomllib.loads(raw) if raw is not None else {}
        except tomllib.TOMLDecodeError:
            data = {}
        for name, spec in (data.get("mcp_servers") or {}).items():
            out[name] = bool(spec.get("enabled", True)) if isinstance(spec, dict) else True
        return out
    data = _read_json(path) or {}
    pools = [data.get("mcpServers")] if isinstance(data.get("mcpServers"), dict) else [
        v.get("mcpServers", v) for v in data.values() if isinstance(v, dict)
    ]
    # A .claude.json also registers servers per project folder.
    pools += [v.get("mcpServers") for v in (data.get("projects") or {}).values() if isinstance(v, dict)]
    for pool in pools:
        for name, spec in (pool or {}).items():
            # A server definition says how to reach it; anything else in such a file is not a server.
            if isinstance(spec, dict) and _SERVER_KEYS & set(spec):
                out[name] = not bool(spec.get("disabled", False))
    return out


_SERVER_KEYS = frozenset({"command", "url", "serverUrl", "httpUrl", "type"})


@dataclass
class Reality:
    """One reading of the machine. `mcp[name]` maps where the server is registered to whether it is on there."""

    mcp: dict[str, dict[str, bool]] = field(default_factory=dict)
    parked: dict[str, str] = field(default_factory=dict)  # name -> file that keeps its definition
    models: dict[str, set[str]] = field(default_factory=dict)  # family -> ids the provider still lists
    skills: dict[str, list[str]] = field(default_factory=dict)  # skill name -> folders that hold it
    skill_dirs: list[str] = field(default_factory=list)
    project_roots: list[str] = field(default_factory=list)
    ephemeral_globs: list[str] = field(default_factory=list)
    trashed: dict[str, tuple[str, str, str, str]] = field(default_factory=dict)  # normcased src -> (date, why, dst, files)
    seen: set[str] = field(default_factory=set)  # servers some registry held before (engram keeps this history)
    read: list[str] = field(default_factory=list)
    _exists: dict[str, bool] = field(default_factory=dict, repr=False)

    # ---------- MCP ----------

    def mcp_names(self) -> set[str]:
        """Every server name memory can be checked against: registered now, parked, or registered before."""
        return set(self.mcp) | set(self.parked) | self.seen

    def mcp_state(self, name: str) -> tuple[str, str]:
        """('on' | 'off' | 'parked' | 'gone', where): on anywhere wins; off = registered but switched off."""
        where = self.mcp.get(name, {})
        on = sorted(w for w, enabled in where.items() if enabled)
        if on:
            return "on", "、".join(on)
        if where:
            return "off", "、".join(sorted(where))
        if name in self.parked:
            return "parked", self.parked[name]
        return "gone", ""

    # ---------- models ----------

    def model_is_listed(self, model_id: str) -> bool | None:
        """None when no catalog covers this family (nothing to compare with)."""
        cur = self.models.get(model_family(model_id))
        return None if not cur else model_id.lower() in cur

    # ---------- paths ----------

    def exists(self, p: str) -> bool:
        key = os.path.normcase(p)
        hit = self._exists.get(key)
        if hit is None:
            hit = self._exists[key] = os.path.exists(p)
        return hit

    def expand(self, raw: str) -> str | None:
        """A card's path as a local path, or None when it cannot mean this machine (remote home, unknown variable)."""
        p = raw.replace("/", "\\")
        if p.startswith("~\\"):
            first = p[2:].split("\\", 1)[0]
            if first not in _LOCAL_HOME_DIRS:
                return None
            p = str(Path.home()) + p[1:]
        elif p.startswith("%"):
            p = os.path.expandvars(p)
            if "%" in p:
                return None
        return p

    def trashed_as(self, p: str) -> tuple[str, str, str, bool] | None:
        """(moved path, date, why, was a folder) when a cleanup manifest moved this path or one of its folders away."""
        cur = os.path.normcase(p.rstrip("\\"))
        while True:
            hit = self.trashed.get(cur)
            if hit:
                day, why, dst, files = hit
                was_dir = os.path.isdir(dst) if dst and os.path.exists(dst) else (files.isdigit() and int(files) > 1)
                return cur, day, why, was_dir
            parent = os.path.dirname(cur)
            if parent == cur or not parent:
                return None
            cur = parent

    def is_container(self, folder: str) -> bool:
        """A folder whose children are separate things (projects, skills, top-level folders of a drive)."""
        f = os.path.normcase(os.path.abspath(folder)).rstrip("\\")
        if re.fullmatch(r"[a-z]:", f):
            return True
        return f in {os.path.normcase(x).rstrip("\\") for x in (*self.project_roots, *self.skill_dirs, str(Path.home()))}

    def is_ephemeral(self, folder: str) -> bool:
        """Scratch space (the configured globs, e.g. the system temp folder or X:\\tmp), or anything inside it."""
        f = os.path.normcase(os.path.abspath(folder)).rstrip("\\")
        parts = f.split("\\")
        prefixes = ["\\".join(parts[:i]) for i in range(2, len(parts) + 1)]
        return any(fnmatch.fnmatch(p, os.path.normcase(g).rstrip("\\")) for g in self.ephemeral_globs for p in prefixes)


def _spaced_name(text: str, p: str, end: int, exists) -> tuple[str, int] | None:
    """The path continued past the space at `end`, when the disk confirms a folder or file name that holds one or more
    spaces ("9DM NEEDY GIRL OVERDOSE_v2"); None when the space ends the path."""
    name, at = p, end
    for _ in range(_SPACED_WORDS):
        if at >= len(text) or text[at] != " ":
            return None
        tail_end = _PATH_CHARS.match(text, at + 1).end()
        tail = text[at + 1 : tail_end]
        seg = re.split(r"[\\/]", tail, maxsplit=1)[0]
        if not seg:
            return None
        if exists(name + " " + seg):
            return name + " " + tail, tail_end
        if seg != tail:
            return None  # this word already goes on into a sub-folder, so the name cannot run past it
        name, at = name + " " + tail, tail_end
    return None


def find_paths(text: str, exists) -> list[str]:
    """Local-looking paths in a card, with folder names that contain spaces followed as far as the disk confirms."""
    out: list[str] = []
    for m in _PATH_START.finditer(text):
        end = _PATH_CHARS.match(text, m.end()).end()
        p = text[m.start() : end]
        while end < len(text) and text[end] == " ":
            more = _spaced_name(text, p, end, exists)
            if more is None:
                break
            p, end = more
        if end < len(text) and text[end] in "*?<":
            # A wildcard or a placeholder goes on here (no Windows name holds these): only the folders before it are real.
            cut = max(p.rfind("\\"), p.rfind("/"))
            p = p[: cut + 1] if cut >= 0 else ""
        p = p.rstrip(_TRAIL)
        if len(p) > 3 and not _PLACEHOLDER.search(p):
            out.append(p)
    return list(dict.fromkeys(out))


def read_reality(src: RealitySources, *, seen_mcp: dict[str, str] | None = None) -> Reality:
    """Read every harness file once. `seen_mcp` (name -> first seen) lets servers that left every registry count as gone."""
    rl = Reality(project_roots=[str(r) for r in src.project_roots], ephemeral_globs=list(src.ephemeral_globs))

    def take(where: str, path: Path) -> None:
        if not path.is_file():
            return
        names = registry_names(path)
        rl.read.append(str(path))
        for name, enabled in names.items():
            rl.mcp.setdefault(name, {})[where] = rl.mcp.get(name, {}).get(where, False) or enabled

    data = _read_json(src.claude_json) or {}
    if data:
        rl.read.append(str(src.claude_json))
    for name, spec in (data.get("mcpServers") or {}).items():
        rl.mcp.setdefault(name, {})["claude"] = True
    for proj, pdata in (data.get("projects") or {}).items():
        for name in (pdata or {}).get("mcpServers") or {}:
            rl.mcp.setdefault(name, {})[f"claude:{Path(proj).name}"] = True
    for root in src.project_roots:
        for f in [root / ".mcp.json", *sorted(root.glob("*/.mcp.json"))]:
            take("claude" if f.parent == root else f"claude:{f.parent.name}", f)
    take("codex", src.codex_config)
    take("agy", src.agy_mcp)
    for f in _expand_globs(src.parked_mcp_globs):
        for name in registry_names(f):
            rl.parked.setdefault(name, str(f))
        rl.read.append(str(f))
    rl.seen = set(seen_mcp or {})

    # Models a provider still serves, from the catalogs the harnesses fetch (hidden ones still run when named).
    # Which model a rule should pick is a choice, not a fact of the machine: write-time review covers that.
    for f in _expand_globs(src.model_catalogs):
        cat = _read_json(f) or {}
        slugs = [m.get("slug") or m.get("id") for m in cat.get("models") or [] if isinstance(m, dict)]
        for s in slugs:
            if isinstance(s, str) and s:
                rl.models.setdefault(model_family(s), set()).add(s.lower())
        if slugs:
            rl.read.append(str(f))

    for d in _expand_globs(src.skill_globs):
        if not d.is_dir():
            continue
        rl.skill_dirs.append(str(d))
        for child in d.iterdir():
            if child.is_dir() and not child.name.startswith("."):
                rl.skills.setdefault(child.name.lower(), []).append(str(d))

    for f in _expand_globs(src.trash_globs):
        raw = _read_text(f)
        if not raw:
            continue
        rl.read.append(str(f))
        lines = raw.splitlines()
        head = [h.strip().lower() for h in lines[0].split("\t")] if lines else []
        col = {h: i for i, h in enumerate(head)}
        if not {"src", "time"} <= set(col):
            continue
        def cell(cells: list[str], name: str) -> str:
            i = col.get(name)
            return cells[i].strip() if i is not None and i < len(cells) else ""

        for line in lines[1:]:
            cells = line.split("\t")
            src_path = cell(cells, "src").rstrip("\\")
            if not src_path:
                continue
            why = " · ".join(x for x in (cell(cells, "note"), cell(cells, "group")) if x)
            rl.trashed.setdefault(
                os.path.normcase(src_path), (cell(cells, "time")[:10], why, cell(cells, "dst"), cell(cells, "files"))
            )
    return rl
