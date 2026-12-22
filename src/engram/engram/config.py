"""Configuration and locked constants (all storage strictly on E:\\)."""
from __future__ import annotations

import os
import sys
import tempfile
from dataclasses import dataclass, field
from pathlib import Path

# Three memory systems, each a fixed set of kinds (a card's system is a pure function of its kind):
#   semantic   = what is true      (fact, taste, decision)
#   episodic   = what happened     (state: dated progress / handoff)
#   procedural = how to act        (howto: steps & commands, rule: standing orders, gotcha: proven pitfalls)
SYSTEM_KINDS: dict[str, tuple[str, ...]] = {
    "semantic": ("fact", "taste", "decision"),
    "episodic": ("state",),
    "procedural": ("howto", "rule", "gotcha"),
}
SYSTEMS = tuple(SYSTEM_KINDS)
SYSTEM_OF_KIND = {k: s for s, ks in SYSTEM_KINDS.items() for k in ks}
SYSTEM_LABEL = {"semantic": "语义", "episodic": "情景", "procedural": "程序"}
VALID_KINDS = tuple(k for ks in SYSTEM_KINDS.values() for k in ks)
VALID_STATUSES = ("active", "superseded", "archived")

# Family-wise rate at which an unrelated question may open recall (the v4 locked conformal level).
RECALL_ALPHA = 0.03

GAME_PROCESSES = ("majdataplay.exe", "sinmai.exe")


@dataclass(frozen=True)
class RealitySources:
    """Where the audit reads what the three harnesses run today. Everything here is read, never written.

    Globs are expanded at read time, so a project or skill folder added later is picked up without a restart."""

    claude_json: Path  # ~/.claude.json: user-level MCP servers (and per-project ones)
    claude_settings: Path  # ~/.claude/settings.json: the model Claude Code runs
    codex_config: Path  # ~/.codex/config.toml: Codex model and [mcp_servers.*] (enabled = false counts as off)
    agy_mcp: Path  # ~/.gemini/config/mcp_config.json: AGY MCP servers ("disabled": true counts as off)
    project_roots: tuple[Path, ...]  # folders holding projects: <root>/.mcp.json and <root>/*/.mcp.json count as Claude
    model_catalogs: tuple[str, ...]  # model lists a harness fetched from its provider ({"models": [{"slug": ...}]})
    skill_globs: tuple[str, ...]  # folders whose subfolders are skills
    parked_mcp_globs: tuple[str, ...]  # MCP definitions taken out of service but kept for restore
    trash_globs: tuple[str, ...]  # cleanup manifests: TSV with time, group, src, dst, ..., note columns
    ephemeral_globs: tuple[str, ...] = ()  # scratch folders (fnmatch on the folder path): files there come and go


def default_reality_sources() -> RealitySources:
    home = Path.home()
    roots_raw = os.environ.get("ENGRAM_PROJECT_ROOTS", "")
    roots = tuple(Path(p.strip()) for p in roots_raw.split(";") if p.strip()) or (
        Path(__file__).resolve().parents[3],
        Path(__file__).resolve().parents[2],
    )
    skill_globs = (
        str(home / ".claude" / "skills"),
        str(home / ".codex" / "skills"),
        str(home / ".gemini" / "config" / "skills"),
        *(str(r / ".claude" / "skills") for r in roots),
        *(str(r / "*" / ".claude" / "skills") for r in roots),
    )
    return RealitySources(
        claude_json=home / ".claude.json",
        claude_settings=home / ".claude" / "settings.json",
        codex_config=home / ".codex" / "config.toml",
        agy_mcp=home / ".gemini" / "config" / "mcp_config.json",
        project_roots=roots,
        model_catalogs=(str(home / ".codex" / "models_cache.json"),),
        skill_globs=skill_globs,
        parked_mcp_globs=tuple(str(r / "_backups" / "*" / "parked-mcp.json") for r in roots),
        trash_globs=(os.environ.get("ENGRAM_TRASH_MANIFESTS", r"E:\_trash_*\MANIFEST.tsv"),),
        ephemeral_globs=(tempfile.gettempdir(), r"?:\tmp", r"?:\temp"),
    )


@dataclass(frozen=True)
class EngramConfig:
    home_dir: Path
    db_path: Path
    now_md_path: Path
    recall_log_path: Path
    harrier_dir: Path
    reranker_dir: Path
    worker_python: Path
    worker_idle_sec: float = 300.0
    # Cross-encoder threads: half the logical cores (the same half-the-machine rule as the VRAM budget).
    rerank_threads: int = field(default_factory=lambda: max(1, (os.cpu_count() or 2) // 2))
    managed_agent_files: tuple[Path, ...] = field(default_factory=tuple)
    reality: RealitySources = field(default_factory=default_reality_sources)
    # The daemon re-reads the harnesses this often (seconds); an explicit mem_audit always reads them live.
    audit_every_sec: float = 6 * 3600.0


def _default_worker_python(home: Path) -> Path:
    venv_py = home / ".venv" / "Scripts" / "python.exe"
    if venv_py.is_file():
        return venv_py
    v2_venv = home / ".venv" / "bin" / "python"
    if v2_venv.is_file():
        return v2_venv
    return Path(sys.executable)


def default_config() -> EngramConfig:
    home = Path(os.environ.get("ENGRAM_HOME", str(Path(__file__).resolve().parents[1])))
    db = Path(os.environ.get("ENGRAM_DB_PATH", str(home / "data" / "engram.sqlite")))
    data_dir = db.parent
    now_md = Path(os.environ.get("ENGRAM_NOW_PATH", str(data_dir / "now.md")))
    recall_log = data_dir / "recall_log.jsonl"
    harrier_dir = Path(os.environ.get("ENGRAM_HARRIER_DIR", str(Path(__file__).resolve().parents[3] / "models/harrier-oss-v1-0.6b")))
    reranker_dir = Path(os.environ.get("ENGRAM_RERANKER_DIR", str(Path(__file__).resolve().parents[3] / "models/bge-reranker-v2-m3-int8")))
    worker_py = Path(os.environ.get("ENGRAM_WORKER_PYTHON", str(_default_worker_python(home))))

    managed_raw = os.environ.get("ENGRAM_MANAGED_FILES", "")
    if managed_raw.strip():
        managed = tuple(Path(p.strip()) for p in managed_raw.split(";") if p.strip())
    else:
        managed = ()  # portable edition: opt in via ENGRAM_MANAGED_FILES

    return EngramConfig(
        home_dir=home,
        db_path=db,
        now_md_path=now_md,
        recall_log_path=recall_log,
        harrier_dir=harrier_dir,
        reranker_dir=reranker_dir,
        worker_python=worker_py,
        managed_agent_files=managed,
    )
