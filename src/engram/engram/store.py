"""Engram v5 Store: immutable cards in three memory systems, forward-only lifecycle, conformal recall, now.md sync."""
from __future__ import annotations

import hashlib
import json
import os
import re
import sqlite3
import sys
import threading
import uuid
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable, Sequence

import numpy as np

from . import __version__
from .audit import Finding, fingerprint, listed, order, scan_cards
from .config import RECALL_ALPHA, SYSTEM_KINDS, SYSTEM_LABEL, SYSTEM_OF_KIND, SYSTEMS, VALID_KINDS, VALID_STATUSES, EngramConfig, default_config
from .game_guard import active_rhythm_game
from .gpu_worker import HarrierWorkerClient
from .index import CARD_FIELDS, UNITS_SQL, MemoryIndex, build, embed_text
from .now import render_now_md, write_now_files
from .reality import read_reality, registry_names
from .recall import VERIFY_PER_SYSTEM, BgeRerankerOnnx, Calibration, RecallResult, null_statistics, score_recall
from .render import render_audit, render_card, render_listing
from .text import card_units, norm

CARD_ID_RE = re.compile(r"em_[0-9a-f]{10}")

_KIND_CHECK = ",".join(f"'{k}'" for k in VALID_KINDS)


def _engrams_table_sql(name: str = "engrams") -> str:
    return f"""
CREATE TABLE IF NOT EXISTS {name} (
    id TEXT PRIMARY KEY,
    kind TEXT NOT NULL CHECK(kind IN ({_KIND_CHECK})),
    title TEXT NOT NULL,
    content TEXT NOT NULL,
    project TEXT NOT NULL DEFAULT 'global',
    tags_json TEXT NOT NULL DEFAULT '[]',
    source_agent TEXT NOT NULL DEFAULT 'unknown',
    source_ref TEXT NOT NULL DEFAULT '',
    event_date TEXT NOT NULL,
    created_at TEXT NOT NULL,
    content_hash TEXT NOT NULL,
    status TEXT NOT NULL DEFAULT 'active' CHECK(status IN ('active','superseded','archived')),
    superseded_by TEXT REFERENCES {name}(id),
    retired_at TEXT,
    retire_note TEXT NOT NULL DEFAULT '',
    CHECK ((status = 'superseded') = (superseded_by IS NOT NULL)),
    CHECK (superseded_by IS NULL OR superseded_by <> id)
)"""


TRIGGER_IMMUTABLE_SQL = """
CREATE TRIGGER IF NOT EXISTS trg_engrams_immutable_body
BEFORE UPDATE ON engrams
WHEN NEW.id IS NOT OLD.id
  OR NEW.kind IS NOT OLD.kind
  OR NEW.title IS NOT OLD.title
  OR NEW.content IS NOT OLD.content
  OR NEW.project IS NOT OLD.project
  OR NEW.tags_json IS NOT OLD.tags_json
  OR NEW.source_agent IS NOT OLD.source_agent
  OR NEW.source_ref IS NOT OLD.source_ref
  OR NEW.event_date IS NOT OLD.event_date
  OR NEW.created_at IS NOT OLD.created_at
  OR NEW.content_hash IS NOT OLD.content_hash
BEGIN
    SELECT RAISE(ABORT, 'engram card body and provenance are immutable; write a new card with supersedes');
END"""

TRIGGER_FORWARD_SQL = """
CREATE TRIGGER IF NOT EXISTS trg_engrams_forward_only
BEFORE UPDATE ON engrams
WHEN OLD.status <> 'active'
BEGIN
    SELECT RAISE(ABORT, 'retired engram cards are immutable (forward-only lifecycle)');
END"""

SCHEMA_VERSION = "5"
SCHEMA_STATEMENTS = (
    _engrams_table_sql(),
    "CREATE INDEX IF NOT EXISTS idx_engrams_status ON engrams(status)",
    "CREATE INDEX IF NOT EXISTS idx_engrams_hash ON engrams(content_hash)",
    "CREATE TABLE IF NOT EXISTS meta (key TEXT PRIMARY KEY, value TEXT NOT NULL)",
    UNITS_SQL.strip().rstrip(";"),
    TRIGGER_IMMUTABLE_SQL,
    TRIGGER_FORWARD_SQL,
)


def _apply_schema(con: sqlite3.Connection) -> None:
    for stmt in SCHEMA_STATEMENTS:
        con.execute(stmt)


def _now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _today_str() -> str:
    return datetime.now().strftime("%Y-%m-%d")


def _content_hash(title: str, content: str) -> str:
    return hashlib.sha256(f"{title.strip()}\n{content.strip()}".encode("utf-8")).hexdigest()[:24]


class _Skip(Exception):
    """Internal: skip an advisory step."""


def _normalize_project(name: str | None) -> str:
    return re.sub(r"\s+", "-", norm((name or "").strip())) or "global"


def _normalize_tags(tags: Sequence[str] | None) -> str:
    cleaned = sorted({str(t).strip().lower() for t in (tags or []) if str(t).strip()})
    return json.dumps(cleaned, ensure_ascii=False)


def _valid_date(raw: str | None) -> str:
    """The day the event happened: YYYY-MM-DD, never later than today (a plan is not yet an event)."""
    today = _today_str()
    if raw:
        s = raw.strip()[:10]
        if re.fullmatch(r"\d{4}-\d{2}-\d{2}", s):
            try:
                datetime.strptime(s, "%Y-%m-%d")
            except ValueError:
                return today
            return min(s, today)
    return today


def migrate_db(con: sqlite3.Connection, *, archive_linshu: bool = True) -> list[str]:
    """Idempotently migrate a v2/v3/v4 or fresh SQLite database to the current schema (CHECKs & triggers).

    The engrams table is rebuilt whenever its CHECK set must change (SQLite cannot alter a CHECK in place);
    every row, id and unit vector is carried over unchanged."""
    done: list[str] = []
    from_version = 0
    has_meta = con.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='meta'").fetchone() is not None
    if has_meta:
        row = con.execute("SELECT value FROM meta WHERE key='schema'").fetchone()
        if row and row[0] == SCHEMA_VERSION:
            _apply_schema(con)
            return done
        from_version = int(row[0]) if row and str(row[0]).isdigit() else 0
    # The linshu worldbook dump was archived once, on the way into v4; later schemas never touch card status.
    archive_linshu = archive_linshu and from_version < 4

    has_engrams = con.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='engrams'").fetchone() is not None
    if not has_engrams:
        _apply_schema(con)
        con.execute("INSERT OR REPLACE INTO meta (key, value) VALUES ('schema', ?)", (SCHEMA_VERSION,))
        done.append(f"initialized fresh schema v{SCHEMA_VERSION}")
        return done

    now = _now_iso()
    cols = {r[1] for r in con.execute("PRAGMA table_info(engrams)")}
    has_units = con.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='units'").fetchone() is not None

    con.execute("PRAGMA foreign_keys=OFF")
    try:
        con.execute("BEGIN IMMEDIATE")
        for legacy_tbl in ("engrams_fts", "proposals", "projects"):
            if con.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name=?", (legacy_tbl,)).fetchone():
                con.execute(f"DROP TABLE {legacy_tbl}")
                done.append(f"dropped table {legacy_tbl}")

        for legacy_trg in ("trg_engrams_immutable_body", "trg_engrams_forward_only", "engrams_ai", "engrams_ad", "engrams_au"):
            if con.execute("SELECT 1 FROM sqlite_master WHERE type='trigger' AND name=?", (legacy_trg,)).fetchone():
                con.execute(f"DROP TRIGGER {legacy_trg}")

        if has_units:
            con.execute(
                "CREATE TEMP TABLE _units_backup AS SELECT model, card_id, ord, text, vec FROM units"
            )
            con.execute("DROP TABLE units")

        con.execute("DROP TABLE IF EXISTS engrams_new")
        con.execute(_engrams_table_sql("engrams_new"))

        select_cols = [
            "id",
            "kind",
            "title",
            "content",
            "project",
            "tags_json" if "tags_json" in cols else "'[]'",
            "source_agent" if "source_agent" in cols else "'unknown'",
            "source_ref" if "source_ref" in cols else "''",
            "event_date",
            "created_at",
            "content_hash" if "content_hash" in cols else "''",
            "status",
            "superseded_by" if "superseded_by" in cols else "NULL",
            "retired_at" if "retired_at" in cols else ("updated_at" if "updated_at" in cols else "NULL"),
            "retire_note" if "retire_note" in cols else "''",
        ]
        raw_rows = con.execute(f"SELECT {', '.join(select_cols)} FROM engrams ORDER BY created_at, id").fetchall()
        all_ids = {r[0] for r in raw_rows}

        linshu_archived = 0
        dangling_fixed = 0
        out_rows = []
        for r in raw_rows:
            (
                cid,
                kind,
                title,
                content,
                project,
                tags_json,
                source_agent,
                source_ref,
                event_date,
                created_at,
                chash,
                status,
                sup_by,
                retired_at,
                retire_note,
            ) = r
            kind = kind if kind in VALID_KINDS else "fact"
            status = status if status in VALID_STATUSES else "archived"
            chash = chash or _content_hash(title, content)
            retire_note = retire_note or ""

            if status == "superseded":
                if not sup_by or sup_by == cid or sup_by not in all_ids:
                    status = "archived"
                    sup_by = None
                    dangling_fixed += 1
            else:
                sup_by = None

            if archive_linshu and status == "active" and (
                source_agent == "migrated-linshu" or _normalize_project(project) == "linshu"
            ):
                status = "archived"
                sup_by = None
                retired_at = now
                retire_note = "v4 migration: archived linshu worldbook dump"
                linshu_archived += 1

            if status == "active":
                retired_at = None
            elif not retired_at:
                retired_at = created_at

            out_rows.append(
                (
                    cid,
                    kind,
                    title,
                    content,
                    _normalize_project(project),
                    tags_json or "[]",
                    source_agent or "unknown",
                    source_ref or "",
                    (event_date or created_at[:10] or _today_str())[:10],
                    created_at,
                    chash,
                    status,
                    sup_by,
                    retired_at,
                    retire_note,
                )
            )

        con.executemany(
            "INSERT INTO engrams_new VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
            out_rows,
        )
        con.execute("DROP TABLE engrams")
        con.execute("ALTER TABLE engrams_new RENAME TO engrams")
        _apply_schema(con)

        if has_units:
            con.execute(
                """
                INSERT OR REPLACE INTO units (model, card_id, ord, text, vec)
                SELECT u.model, u.card_id, u.ord, u.text, u.vec
                FROM _units_backup u
                JOIN engrams e ON e.id = u.card_id
                """
            )
            con.execute("DROP TABLE _units_backup")

        con.execute("INSERT OR REPLACE INTO meta (key, value) VALUES ('schema', ?)", (SCHEMA_VERSION,))
        con.execute("COMMIT")
        done.append(f"rebuilt engrams to schema v{SCHEMA_VERSION} ({len(out_rows)} cards)")
        if linshu_archived:
            done.append(f"archived {linshu_archived} linshu worldbook cards")
        if dangling_fixed:
            done.append(f"repaired {dangling_fixed} dangling superseded rows to archived")
    except Exception:
        con.execute("ROLLBACK")
        raise
    finally:
        con.execute("PRAGMA foreign_keys=ON")

    fk_issues = con.execute("PRAGMA foreign_key_check").fetchall()
    if fk_issues:
        raise RuntimeError(f"foreign_key_check failed after schema migration: {fk_issues[:5]}")
    return done


def open_db(path: Path) -> sqlite3.Connection:
    path.parent.mkdir(parents=True, exist_ok=True)
    con = sqlite3.connect(str(path), timeout=15.0, check_same_thread=False, isolation_level=None)
    con.execute("PRAGMA journal_mode=WAL")
    con.execute("PRAGMA synchronous=NORMAL")
    con.execute("PRAGMA busy_timeout=10000")
    con.execute("PRAGMA foreign_keys=ON")
    migrate_db(con)
    return con


@dataclass
class Related:
    """An active card that speaks about what a new card says: the writer decides whether the new card retires it."""

    id: str
    kind: str
    event_date: str
    project: str
    title: str
    line: str
    siblings: list[str] = field(default_factory=list)


# How many related cards a write receipt shows: the strongest few are what a writer can actually weigh.
RELATED_LIMIT = 5


@dataclass
class WriteReceipt:
    card_id: str
    dedup_existing: bool = False
    superseded_old: str | None = None
    supersede_conflict_note: str = ""
    related: list[Related] = field(default_factory=list)
    related_note: str = ""

    def render(self, project: str, kind: str) -> str:
        if self.dedup_existing:
            return f"[engram] 已存在完全相同的现行卡 {self.card_id}（未重复写入）。"
        msg = f"[engram] 已写入 {self.card_id}（{project} · {kind}，已立即生效并刷新 now.md）"
        if self.superseded_old:
            msg += f"，已取代 {self.superseded_old}"
        msg += "。"
        if self.supersede_conflict_note:
            msg += f"\n  注：{self.supersede_conflict_note}"
        if self.related:
            msg += (
                f"\n  记忆里讲同一件事的现行卡（被本卡推翻或更新的，当场 mem_forget(id=旧卡, replaced_by=\"{self.card_id}\")；"
                "仍成立就不用动）："
            )
            for r in self.related:
                sib = f"（同源还有 {', '.join(r.siblings[:4])}）" if r.siblings else ""
                msg += f"\n  · {r.id} {r.kind} {r.event_date[5:10]} [{r.project}] {r.title}{sib}"
                if r.line and r.line.strip() != r.title.strip():
                    msg += f"\n      › {r.line.strip()[:160]}"
        if self.related_note:
            msg += f"\n  注：{self.related_note}"
        return msg


def write_query(title: str, content: str) -> str:
    """What a new card is about, as one question to memory: its title and its first statement (the hook, if any)."""
    units = card_units(title, content)
    first = units[1] if len(units) > 1 else ""
    if first.startswith("概要："):
        first = first[3:]
    return f"{title.strip()} {first.strip()}".strip()


class EngramStore:
    """Thread-safe + cross-process safe store with disposable GPU worker and CPU ONNX conformal gate."""

    def __init__(
        self,
        config: EngramConfig | None = None,
        *,
        enable_gpu_worker: bool = True,
        enable_reranker: bool = True,
    ) -> None:
        self.config = config or default_config()
        self._con = open_db(self.config.db_path)
        self._lock = threading.RLock()
        self.worker = (
            HarrierWorkerClient(
                self.config.harrier_dir,
                self.config.worker_python,
                idle_sec=self.config.worker_idle_sec,
            )
            if enable_gpu_worker
            else None
        )
        self.reranker = (
            BgeRerankerOnnx(self.config.reranker_dir, threads=self.config.rerank_threads)
            if enable_reranker
            else None
        )
        self._ix: MemoryIndex | None = None
        self._ix_version = -1
        self._calib: Calibration | None = self._load_calibration()
        self._embed_event = threading.Event()
        self._closed = False
        self._bg_thread: threading.Thread | None = None

        # Build initial index and ensure now.md exists immediately on boot
        with self._lock:
            ix = self._index_locked()
            if not self.config.now_md_path.is_file():
                self._sync_now_locked(ix)

    def _load_calibration(self) -> Calibration | None:
        row = self._con.execute("SELECT value FROM meta WHERE key='recall_calibration'").fetchone()
        if not row:
            return None
        try:
            cal = Calibration.from_json(row[0])
        except (ValueError, TypeError, KeyError):
            return None
        return cal if cal.model == self.model_id else None

    def calibrate(self, questions: Sequence[str] | None = None) -> Calibration:
        """Measure the null law of both statistics on unrelated questions against the live corpus (GPU + CPU)."""
        if self.worker is None or self.reranker is None:
            raise RuntimeError("calibrate 需要 GPU 句向量子进程和 CPU 精排器")
        if active_rhythm_game() is not None:
            raise RuntimeError("音游运行中，校准推迟")
        qs = list(questions) if questions else json.loads(
            (Path(__file__).with_name("calibration_nulls.json")).read_text(encoding="utf-8")
        )
        vecs = self.worker.encode(qs, query=True)
        if vecs is None:
            raise RuntimeError(f"句向量子进程不可用：{self.worker.error}")
        with self._lock:
            ix = self._index_locked()
            allowed = np.fromiter((st == "active" for st in ix.status), dtype=bool, count=len(ix))
            ns = null_statistics(ix, qs, list(vecs), self.reranker, allowed, VERIFY_PER_SYSTEM)
            cal = Calibration.fit(
                ns,
                alpha=RECALL_ALPHA,
                n_ref=int(allowed.sum()),
                per_system=VERIFY_PER_SYSTEM,
                model=self.model_id,
                computed_at=_now_iso(),
            )
            self._con.execute(
                "INSERT OR REPLACE INTO meta (key, value) VALUES ('recall_calibration', ?)", (cal.to_json(),)
            )
            self._con.execute(
                "INSERT OR REPLACE INTO meta (key, value) VALUES ('recall_calibration_nulls', ?)", (json.dumps(ns),)
            )
            self._calib = cal
        return cal

    def close(self) -> None:
        self._closed = True
        self._embed_event.set()
        if self.worker is not None:
            self.worker.evict("store_close")
        with self._lock:
            self._con.close()

    @property
    def model_id(self) -> str:
        return self.worker.model_id if self.worker is not None else HarrierWorkerClient.model_id

    @property
    def model_dim(self) -> int:
        return self.worker.dim if self.worker is not None else HarrierWorkerClient.dim

    def start_background(self) -> None:
        if self.worker is None or self._bg_thread is not None:
            return
        self._bg_thread = threading.Thread(target=self._bg_embed_loop, name="engram-bg-embed", daemon=True)
        self._bg_thread.start()
        self._embed_event.set()

    def _bg_embed_loop(self) -> None:
        while not self._closed:
            self._embed_event.wait(timeout=15.0)
            self._embed_event.clear()
            if self._closed:
                return
            if active_rhythm_game() is not None:
                if self.worker is not None:
                    self.worker.evict("rhythm_game_active")
                continue
            try:
                with self._lock:
                    has_missing = bool(self._index_locked().missing)
                if has_missing:
                    self.embed_missing(batch=24)
            except Exception:
                pass
            try:
                if self._audit_due():
                    self.run_audit()
                    with self._lock:
                        self._sync_now_locked()
            except Exception:
                pass

    def _index_locked(self) -> MemoryIndex:
        ver = self._con.execute("PRAGMA data_version").fetchone()[0]
        if self._ix is None or ver != self._ix_version:
            self._ix = build(self._con, self.model_id, self.model_dim)
            self._ix_version = ver
            # Another process (e.g. `engram calibrate`) may have re-measured the thresholds: take them live.
            self._calib = self._load_calibration()
            if self._ix.missing:
                self._embed_event.set()
        return self._ix

    def _sync_now_locked(self, ix: MemoryIndex | None = None) -> str:
        target_ix = ix if ix is not None else self._index_locked()
        txt = render_now_md(target_ix, audit_line=self._audit_line_locked(target_ix))
        write_now_files(txt, self.config.now_md_path, self.config.managed_agent_files)
        return txt

    # ------------------------------------------------------------------ Reality audit

    def _meta_json(self, key: str, default: Any) -> Any:
        row = self._con.execute("SELECT value FROM meta WHERE key=?", (key,)).fetchone()
        if not row:
            return default
        try:
            return json.loads(row[0])
        except (TypeError, ValueError):
            return default

    def _set_meta_json(self, key: str, value: Any) -> None:
        self._con.execute(
            "INSERT OR REPLACE INTO meta (key, value) VALUES (?, ?)", (key, json.dumps(value, ensure_ascii=False))
        )

    def _audit_line_locked(self, ix: MemoryIndex) -> str:
        last = self._meta_json("audit:last", None)
        if not last:
            return ""
        n = sum(1 for cid in last.get("cards", {}) if cid in ix.pos and ix.status[ix.pos[cid]] == "active")
        if not n:
            return ""
        return f"现状对账（{str(last.get('at', ''))[5:10]}）：{n} 张现行卡提到的文件夹 / MCP / 模型和本机对不上 → mem_audit() 看证据再定去留。"

    def _audit_due(self) -> bool:
        if active_rhythm_game() is not None:
            return False  # a 2-second CPU scan is not worth one dropped frame
        with self._lock:
            last = self._meta_json("audit:last", None)
        if not last or not last.get("at"):
            return True
        try:
            at = datetime.strptime(last["at"], "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=timezone.utc)
        except ValueError:
            return True
        return (datetime.now(timezone.utc) - at).total_seconds() >= self.config.audit_every_sec

    def learn_registry(self, paths: Sequence[str | Path]) -> list[str]:
        """Remember the MCP servers an old registry file defined, so cards about the ones since removed get checked."""
        with self._lock:
            seen = self._meta_json("audit:mcp_seen", {})
            added: list[str] = []
            for p in paths:
                path = Path(p)
                day = datetime.fromtimestamp(path.stat().st_mtime).strftime("%Y-%m-%d")
                for name in registry_names(path):
                    if name not in seen:
                        seen[name] = day
                        added.append(name)
            self._set_meta_json("audit:mcp_seen", seen)
        return added

    def run_audit(self) -> tuple[dict[str, list[Finding]], dict[str, dict[str, Any]], dict[str, Any]]:
        """Read the harnesses and the disk, check every active card, keep the result in meta for now.md.

        Returns (listed cards -> findings, active rows by id, the stored summary)."""
        with self._lock:
            seen = self._meta_json("audit:mcp_seen", {})
        rl = read_reality(self.config.reality, seen_mcp=seen)
        today = _today_str()
        new_names = {n: today for n in (set(rl.mcp) | set(rl.parked)) if n not in seen}
        with self._lock:
            if new_names:
                seen.update(new_names)
                self._set_meta_json("audit:mcp_seen", seen)
            ix = self._index_locked()
            rows = {r["id"]: r for r, st in zip(ix.rows, ix.status) if st == "active"}
        cards = listed(scan_cards(list(rows.values()), rl))
        with self._lock:
            kept = self._kept_locked()
            shown = {cid: fs for cid, fs in cards.items() if kept.get(cid, {}).get("fp") != fingerprint(fs)}
            summary = {
                "at": _now_iso(),
                "read": rl.read,
                "kept": len(cards) - len(shown),
                "cards": {cid: [f.to_list() for f in shown[cid]] for cid in order(rows, shown)},
            }
            self._set_meta_json("audit:last", summary)
        return shown, rows, summary

    def _audit_note_locked(self, cid: str, status: str) -> str:
        """What the last audit found about one active card, and any review that kept it."""
        if status != "active":
            return ""
        last = self._meta_json("audit:last", {}) or {}
        found = [Finding.from_list(f) for f in (last.get("cards") or {}).get(cid, [])]
        kept = self._meta_json(f"audit_keep:{cid}", None)
        lines: list[str] = []
        if found:
            lines.append(f"现状对账（{str(last.get('at', ''))[5:10]}）对不上：")
            lines += [f"  {'✗' if f.strong else '·'} {f.detail}" for f in found]
        if kept:
            lines.append(
                f"复核后保留（{str(kept.get('at', ''))[5:10]} · {kept.get('agent') or '?'}）：{kept.get('note') or '未写理由'}"
            )
        return "\n" + "\n".join(lines) if lines else ""

    def _kept_locked(self) -> dict[str, dict[str, Any]]:
        out: dict[str, dict[str, Any]] = {}
        for key, value in self._con.execute("SELECT key, value FROM meta WHERE key LIKE 'audit_keep:%'"):
            try:
                out[key.split(":", 1)[1]] = json.loads(value)
            except (TypeError, ValueError):
                continue
        return out

    def audit(self, *, keep: str | Sequence[str] | None = None, note: str = "", agent: str = "unknown", limit: int = 40) -> str:
        """Live audit; `keep` marks listed cards as reviewed and still true until what they are flagged for changes."""
        shown, rows, summary = self.run_audit()
        notes: list[str] = []
        ids = (CARD_ID_RE.findall(keep) if isinstance(keep, str) else [str(k).strip() for k in keep]) if keep else []
        with self._lock:
            for cid in dict.fromkeys(ids):
                if cid not in shown:
                    notes.append(f"{cid}：不在待复核清单上，无需标记")
                    continue
                self._set_meta_json(
                    f"audit_keep:{cid}",
                    {"fp": fingerprint(shown[cid]), "note": note.strip(), "at": _now_iso(), "agent": agent},
                )
                summary["cards"].pop(cid, None)
                summary["kept"] += 1
                notes.append(f"{cid}：已标为复核后保留（{note.strip() or '未写理由'}）")
            if ids:
                self._set_meta_json("audit:last", summary)
            self._sync_now_locked()
        return render_audit(summary, rows, notes=notes, limit=limit)

    def _card_locked(self, cid: str) -> dict[str, Any] | None:
        cols = ", ".join(CARD_FIELDS)
        r = self._con.execute(f"SELECT {cols} FROM engrams WHERE id=?", (cid,)).fetchone()
        return dict(zip(CARD_FIELDS, r)) if r else None

    def _latest_locked(self, cid: str) -> str:
        seen = {cid}
        cur = cid
        while True:
            row = self._con.execute("SELECT superseded_by FROM engrams WHERE id=?", (cur,)).fetchone()
            if not row or not row[0] or row[0] in seen:
                return cur
            cur = row[0]
            seen.add(cur)

    def _write_units_locked(self, cid: str, texts: Sequence[str], vecs: np.ndarray) -> None:
        self._con.execute("DELETE FROM units WHERE model=? AND card_id=?", (self.model_id, cid))
        self._con.executemany(
            "INSERT INTO units (model, card_id, ord, text, vec) VALUES (?,?,?,?,?)",
            [(self.model_id, cid, k, t, v.astype(np.float16).tobytes()) for k, (t, v) in enumerate(zip(texts, vecs))],
        )

    def embed_missing(self, *, batch: int = 32, progress: Callable[[int, int], None] | None = None) -> int:
        if self.worker is None or active_rhythm_game() is not None:
            return 0
        embedded_cards = 0
        while not self._closed:
            with self._lock:
                ix = self._index_locked()
                todo = [
                    (cid, ix.rows[ix.pos[cid]]["title"], ix.rows[ix.pos[cid]]["content"])
                    for cid in ix.missing
                ]
            if not todo:
                return embedded_cards
            for s in range(0, len(todo), batch):
                if active_rhythm_game() is not None:
                    self.worker.evict("rhythm_game_active")
                    return embedded_cards
                chunk = todo[s : s + batch]
                texts: list[str] = []
                spans: list[tuple[str, int, int]] = []
                for cid, title, content in chunk:
                    units = card_units(title, content)
                    spans.append((cid, len(texts), len(units)))
                    texts.extend(embed_text(title, u, k) for k, u in enumerate(units))
                vecs = self.worker.encode(texts, query=False)
                if vecs is None:
                    return embedded_cards
                with self._lock:
                    self._con.execute("BEGIN IMMEDIATE")
                    try:
                        for cid, start, count in spans:
                            row = self._con.execute("SELECT status FROM engrams WHERE id=?", (cid,)).fetchone()
                            if row is not None:
                                self._write_units_locked(cid, texts[start : start + count], vecs[start : start + count])
                        self._con.execute("COMMIT")
                    except Exception:
                        self._con.execute("ROLLBACK")
                        raise
                    self._ix = None
                embedded_cards += len(spans)
                if progress:
                    progress(embedded_cards, len(todo))
            with self._lock:
                self._ix = None
        return embedded_cards

    # ------------------------------------------------------------------ Core Operations

    def _query_vector(self, q: str) -> tuple[np.ndarray | None, str, bool]:
        """Encode one question outside the store lock: (vector or None, recall mode note, rhythm game running)."""
        game = active_rhythm_game()
        if game is not None:
            if self.worker is not None:
                self.worker.evict("rhythm_game_active")
            return None, f"game:{game}", True
        if q and self.worker is not None:
            enc = self.worker.encode([q], query=True)
            if enc is not None and len(enc) == 1:
                return enc[0], "", False
            return None, "bge_literal", False
        return None, "", False

    def recall(
        self,
        query: str,
        *,
        limit: int = 8,
        history: bool = False,
        loose: bool = False,
        kind: str | None = None,
        memory: str | None = None,
        project: str | None = None,
        strict_project: bool = False,
    ) -> RecallResult:
        """Two-stage conformal recall. Never boosts or routes by project; project only filters when strict_project=True."""
        q_clean = (query or "").strip()
        limit = max(1, min(int(limit), 25))
        qvec, mode_reason, game_on = self._query_vector(q_clean)
        reranker_to_use = None if game_on else self.reranker

        with self._lock:
            ix = self._index_locked()
            if history:
                allowed = np.ones(len(ix), dtype=bool)
            else:
                allowed = np.fromiter((st == "active" for st in ix.status), dtype=bool, count=len(ix))
            if kind:
                if kind not in VALID_KINDS:
                    raise ValueError(f"kind 必须是 {' | '.join(VALID_KINDS)}")
                allowed &= np.fromiter((r["kind"] == kind for r in ix.rows), dtype=bool, count=len(ix))
            if memory:
                if memory not in SYSTEMS:
                    raise ValueError(f"memory 必须是 {' | '.join(SYSTEMS)}")
                allowed &= np.fromiter((SYSTEM_OF_KIND.get(r["kind"]) == memory for r in ix.rows), dtype=bool, count=len(ix))
            if strict_project and project:
                p_lbl = _normalize_project(project)
                allowed &= np.fromiter((r["project"] == p_lbl for r in ix.rows), dtype=bool, count=len(ix))

            return score_recall(
                ix,
                q_clean,
                qvec,
                reranker_to_use,
                allowed,
                calib=self._calib,
                limit=limit,
                loose=loose,
                mode_reason=mode_reason,
            )

    def remember(
        self,
        title: str,
        content: str,
        *,
        kind: str = "fact",
        project: str = "global",
        tags: Sequence[str] | None = None,
        supersedes: str | None = None,
        source_agent: str = "unknown",
        source_ref: str = "",
        event_date: str | None = None,
        reason: str = "",
        quiet: bool = False,
    ) -> str:
        """Immediate, race-safe write (`BEGIN IMMEDIATE`). Never fails on stale/raced supersedes; updates now.md.

        quiet=True is for bulk writers (the notebook digest): no related-card lookup and no now.md / AGENTS.md rewrite;
        the index is rebuilt lazily on the next read, and refresh() (mem_refresh) rewrites now.md once at the end."""
        title_c = (title or "").strip()
        content_c = (content or "").strip()
        if not title_c or not content_c:
            raise ValueError("title 和 content 不能为空")
        if kind not in VALID_KINDS:
            raise ValueError(f"kind 必须是 {' | '.join(VALID_KINDS)}")

        proj_c = _normalize_project(project)
        tags_j = _normalize_tags(tags)
        chash = _content_hash(title_c, content_c)
        sup_target = (supersedes or "").strip() or None
        agent_c = (source_agent or "").strip() or "unknown"
        ev_date = _valid_date(event_date)
        now = _now_iso()
        rq = write_query(title_c, content_c)
        rvec, r_mode, r_game = (None, "", False) if quiet else self._query_vector(rq)

        with self._lock:
            # Asked before the card exists, like any question: once written, the card's own words would explain the
            # question away and leave no literal evidence for the cards it speaks about.
            related, related_note = [], ""
            try:
                if quiet:
                    raise _Skip
                related = self._related_locked(
                    self._index_locked(), rq, rvec, r_mode, r_game, exclude={sup_target} if sup_target else set()
                )
            except _Skip:
                pass
            except Exception as e:  # advisory: it must never stop or fail the write
                related_note = f"翻旧账没跑成（{type(e).__name__}: {e}），写入本身照常生效。"
            self._con.execute("BEGIN IMMEDIATE")
            try:
                same = self._con.execute(
                    "SELECT id FROM engrams WHERE content_hash=? AND status='active' LIMIT 1",
                    (chash,),
                ).fetchone()
                if same and not sup_target:
                    self._con.execute("COMMIT")
                    return WriteReceipt(card_id=same[0], dedup_existing=True).render(proj_c, kind)

                cid = f"em_{uuid.uuid4().hex[:10]}"
                sup_done: str | None = None
                conflict_note = ""
                inherited_ref = (source_ref or "").strip()

                if sup_target:
                    old = self._card_locked(sup_target)
                    if old is None:
                        conflict_note = f"指定的旧卡 {sup_target} 不存在，本卡已独立生效。"
                    else:
                        if not inherited_ref:
                            inherited_ref = old.get("source_ref") or ""
                        if old["status"] == "active" and old["id"] != cid:
                            pass  # will retire right after inserting cid so FK engrams(id) is satisfied
                        elif old["status"] == "superseded":
                            latest = self._latest_locked(sup_target)
                            conflict_note = (
                                f"{sup_target} 已被 {old['superseded_by']}（当前链尾 {latest}）取代；"
                                f"本卡未回改旧卡，已作为现行卡独立生效。"
                            )
                        else:
                            conflict_note = f"{sup_target} 已处于 {old['status']} 状态；本卡已独立生效。"

                self._con.execute(
                    """
                    INSERT INTO engrams (
                        id, kind, title, content, project, tags_json, source_agent, source_ref,
                        event_date, created_at, content_hash, status, superseded_by, retired_at, retire_note
                    ) VALUES (?,?,?,?,?,?,?,?,?,?,?,'active',NULL,NULL,'')
                    """,
                    (cid, kind, title_c, content_c, proj_c, tags_j, agent_c, inherited_ref, ev_date, now, chash),
                )

                if sup_target and not conflict_note:
                    note = (reason or "").strip() or f"superseded by {cid}"
                    cur = self._con.execute(
                        """
                        UPDATE engrams
                        SET status='superseded', superseded_by=?, retired_at=?, retire_note=?
                        WHERE id=? AND status='active' AND id<>?
                        """,
                        (cid, now, note, sup_target, cid),
                    )
                    if cur.rowcount == 1:
                        sup_done = sup_target
                    else:
                        latest = self._latest_locked(sup_target)
                        conflict_note = f"{sup_target} 并发状态已变更（链尾 {latest}），本卡已独立生效。"

                self._con.execute("COMMIT")
            except Exception:
                self._con.execute("ROLLBACK")
                raise

            self._ix = None
            if not quiet:
                ix = self._index_locked()
                self._sync_now_locked(ix)
            self._embed_event.set()

        return WriteReceipt(
            card_id=cid,
            superseded_old=sup_done,
            supersede_conflict_note=conflict_note,
            related=related,
            related_note=related_note,
        ).render(proj_c, kind)

    def _related_locked(
        self, ix: MemoryIndex, query: str, qvec: np.ndarray | None, mode: str, game_on: bool, *, exclude: set[str]
    ) -> list[Related]:
        """Active cards memory would answer with if asked about the new card: the calibrated recall a question gets,
        minus date matching (a card's own dates say when it happened, not what it is about)."""
        allowed = np.fromiter(
            (st == "active" and cid not in exclude for st, cid in zip(ix.status, ix.ids)), dtype=bool, count=len(ix)
        )
        res = score_recall(
            ix,
            query,
            qvec,
            None if game_on else self.reranker,
            allowed,
            calib=self._calib,
            limit=RELATED_LIMIT,
            mode_reason=mode,
            dates=False,
        )
        out: list[Related] = []
        for h in res.hits:
            r = ix.rows[h.i]
            line = h.matched_lines[0] if h.matched_lines else ""
            out.append(Related(r["id"], r["kind"], r["event_date"] or "", r["project"], r["title"], line, list(h.sibling_ids)))
        return out

    def supersede(
        self,
        old_id: str,
        title: str,
        content: str,
        *,
        reason: str = "",
        kind: str | None = None,
        project: str | None = None,
        source_agent: str = "unknown",
        event_date: str | None = None,
        quiet: bool = False,
    ) -> str:
        """Thin wrapper over remember(supersedes=old_id), inheriting kind/project/tags from old_id when omitted."""
        old_c = (old_id or "").strip()
        with self._lock:
            old = self._card_locked(old_c)
        eff_kind = kind or (old["kind"] if old else "fact")
        eff_proj = project or (old["project"] if old else "global")
        eff_tags = json.loads(old["tags_json"] or "[]") if old else None
        eff_title = (title or "").strip() or (old["title"] if old else "")
        return self.remember(
            eff_title,
            content,
            kind=eff_kind,
            project=eff_proj,
            tags=eff_tags,
            supersedes=old_c,
            source_agent=source_agent,
            event_date=event_date,
            reason=reason,
            quiet=quiet,
        )

    def forget(
        self,
        ids: str | Sequence[str],
        *,
        reason: str = "",
        replaced_by: str | None = None,
        quiet: bool = False,
    ) -> str:
        """Archive one or more active cards (or mark them superseded when replaced_by points to an active card).
        quiet=True: no now.md rewrite (see remember)."""
        if isinstance(ids, str):
            targets = CARD_ID_RE.findall(ids) or [s.strip() for s in re.split(r"[\s,;]+", ids) if s.strip()]
        else:
            targets = [str(s).strip() for s in ids if str(s).strip()]
        if not targets:
            raise ValueError("必须提供至少一个卡 id（em_...）")

        rep = (replaced_by or "").strip() or None
        note = (reason or "").strip()
        now = _now_iso()
        reports: list[str] = []
        changed = False

        with self._lock:
            self._con.execute("BEGIN IMMEDIATE")
            try:
                if rep:
                    rep_card = self._card_locked(rep)
                    if rep_card is None:
                        raise KeyError(f"replaced_by 指定的卡 {rep} 不存在")
                    if rep_card["status"] != "active":
                        latest = self._latest_locked(rep)
                        latest_card = self._card_locked(latest)
                        if latest_card and latest_card["status"] == "active":
                            rep = latest
                        else:
                            raise ValueError(f"replaced_by 指定的卡 {rep} 不是现行卡（status={rep_card['status']}）")

                for cid in dict.fromkeys(targets):
                    if rep and cid == rep:
                        reports.append(f"{cid}：不能把卡标为被自身取代（跳过）")
                        continue
                    row = self._card_locked(cid)
                    if row is None:
                        reports.append(f"{cid}：不存在")
                        continue
                    if row["status"] == "superseded":
                        reports.append(f"{cid}：已被 {self._latest_locked(cid)} 取代（无需重复操作）")
                        continue
                    if row["status"] == "archived":
                        reports.append(f"{cid}：已处于归档状态")
                        continue

                    if rep:
                        self._con.execute(
                            """
                            UPDATE engrams
                            SET status='superseded', superseded_by=?, retired_at=?, retire_note=?
                            WHERE id=? AND status='active'
                            """,
                            (rep, now, note or f"replaced by {rep}", cid),
                        )
                        reports.append(f"{cid}：已标为被 {rep} 取代")
                    else:
                        self._con.execute(
                            """
                            UPDATE engrams
                            SET status='archived', retired_at=?, retire_note=?
                            WHERE id=? AND status='active'
                            """,
                            (now, note or "archived via mem_forget", cid),
                        )
                        reports.append(f"{cid}：已归档")
                    changed = True

                self._con.execute("COMMIT")
            except Exception:
                self._con.execute("ROLLBACK")
                raise

            if changed:
                self._ix = None
                if not quiet:
                    ix = self._index_locked()
                    self._sync_now_locked(ix)

        return "[engram] " + "；".join(reports)

    def refresh(self) -> str:
        """Rebuild the index and rewrite now.md and the managed AGENTS.md blocks once (after quiet bulk writes)."""
        with self._lock:
            self._ix = None
            ix = self._index_locked()
            self._sync_now_locked(ix)
            n = sum(1 for st in ix.status if st == "active")
        return f"[engram] 已刷新：现行 {n} 张，now.md 和各家 AGENTS.md 已重写。"

    def apply_corrections(
        self,
        *,
        kinds: dict[str, str] | None = None,
        event_dates: dict[str, str] | None = None,
        note: str,
    ) -> dict[str, Any]:
        """Audited one-transaction fix of classification metadata (kind, event_date) on active cards.

        Text, ids, vectors and lifecycle stay untouched; the immutable-body trigger is lifted only inside this
        transaction, and every change is recorded in meta under `correction:<UTC time>`."""
        kinds = dict(kinds or {})
        event_dates = dict(event_dates or {})
        for cid, k in kinds.items():
            if k not in VALID_KINDS:
                raise ValueError(f"{cid}: kind {k!r} 不在 {VALID_KINDS}")
        for cid, d in event_dates.items():
            if not re.fullmatch(r"\d{4}-\d{2}-\d{2}", d or ""):
                raise ValueError(f"{cid}: event_date {d!r} 不是 YYYY-MM-DD")
        now = _now_iso()
        audit: dict[str, Any] = {"at": now, "note": note, "kind": {}, "event_date": {}, "skipped": {}}
        with self._lock:
            self._con.execute("BEGIN IMMEDIATE")
            try:
                self._con.execute("DROP TRIGGER IF EXISTS trg_engrams_immutable_body")
                for field_name, changes in (("kind", kinds), ("event_date", event_dates)):
                    for cid, val in changes.items():
                        row = self._con.execute(f"SELECT {field_name}, status FROM engrams WHERE id=?", (cid,)).fetchone()
                        if row is None or row[1] != "active":
                            audit["skipped"][cid] = "missing" if row is None else row[1]
                            continue
                        if row[0] == val:
                            continue
                        self._con.execute(f"UPDATE engrams SET {field_name}=? WHERE id=? AND status='active'", (val, cid))
                        audit[field_name][cid] = [row[0], val]
                self._con.execute(TRIGGER_IMMUTABLE_SQL)
                self._con.execute(
                    "INSERT INTO meta (key, value) VALUES (?, ?)", (f"correction:{now}", json.dumps(audit, ensure_ascii=False))
                )
                self._con.execute("COMMIT")
            except Exception:
                self._con.execute("ROLLBACK")
                raise
            self._ix = None
            self._sync_now_locked(self._index_locked())
        return audit

    def inbox(self, *, fmt: str = "text") -> str:
        """Active cards no notebook page has digested yet, grouped by the page they belong to (see inbox.py)."""
        from . import inbox as _inbox

        with self._lock:
            data = _inbox.collect(self._con)
        return _inbox.render(data, fmt)

    def inspect(
        self,
        *,
        id: str | None = None,
        project: str | None = None,
        kind: str | None = None,
        status: str = "active",
        limit: int = 20,
    ) -> str:
        """No args -> live now.md orientation radar. id -> full card(s) + supersession chain. Filters -> card listing."""
        with self._lock:
            if id and id.strip():
                ids = CARD_ID_RE.findall(id) or [id.strip()]
                views: list[str] = []
                for cid in dict.fromkeys(ids):
                    row = self._card_locked(cid)
                    if row is None:
                        views.append(f"[engram] 没有找到 {cid}")
                        continue
                    chain: list[dict[str, Any]] = []
                    cur = row["superseded_by"]
                    seen = {cid}
                    while cur and cur not in seen:
                        seen.add(cur)
                        nxt = self._card_locked(cur)
                        if nxt is None:
                            break
                        chain.append(nxt)
                        cur = nxt["superseded_by"]
                    preds: list[dict[str, Any]] = []
                    cur = cid
                    seen_p = {cid}
                    while True:
                        prev = self._con.execute(
                            "SELECT id FROM engrams WHERE superseded_by=? ORDER BY retired_at DESC, id LIMIT 1", (cur,)
                        ).fetchone()
                        if not prev or prev[0] in seen_p:
                            break
                        seen_p.add(prev[0])
                        pc = self._card_locked(prev[0])
                        if pc is None:
                            break
                        preds.append(pc)
                        cur = prev[0]
                    refs = [
                        r
                        for m in dict.fromkeys(CARD_ID_RE.findall(row["content"]))
                        if m != cid and (r := self._card_locked(m)) is not None
                    ]
                    views.append(
                        render_card(row, successor_chain=chain, predecessor_chain=preds, refs=refs)
                        + self._audit_note_locked(cid, row["status"])
                    )
                return "\n\n".join(views)

            if status not in (*VALID_STATUSES, "all"):
                raise ValueError(f"status 必须是 {' | '.join(VALID_STATUSES)} | all")

            if not project and not kind and status == "active":
                ix = self._index_locked()
                now_txt = self._sync_now_locked(ix)
                return now_txt.rstrip() + "\n（按出处/类别浏览可传 project=... 或 kind=...；看单卡全文传 id=\"em_...\"）"

            limit = max(1, min(int(limit), 100))
            where: list[str] = []
            args: list[Any] = []
            if project:
                where.append("project=?")
                args.append(_normalize_project(project))
            if kind:
                where.append("kind=?")
                args.append(kind)
            if status != "all":
                where.append("status=?")
                args.append(status)
            cond = " AND ".join(where) or "1=1"
            total = self._con.execute(f"SELECT COUNT(*) FROM engrams WHERE {cond}", args).fetchone()[0]
            cols = ", ".join(CARD_FIELDS)
            rows = self._con.execute(
                f"SELECT {cols} FROM engrams WHERE {cond} ORDER BY event_date DESC, created_at DESC, id DESC LIMIT ?",
                (*args, limit),
            ).fetchall()
            label = " · ".join(x for x in (_normalize_project(project) if project else None, kind, status) if x)
            return render_listing([dict(zip(CARD_FIELDS, r)) for r in rows], total=total, label=label)

    def stats_text(self) -> str:
        h = self.health()
        w = h["worker"]
        size_mb = h["db_size_mb"]
        return "\n".join(
            [
                f"[engram v{__version__}] 现行 {h['active']} · 归档 {h['archived']} · 已取代 {h['superseded']}（总 {h['total']} 张）",
                f"句向量索引：{h['indexed_units']} 句 · 待补向量的现行卡 {h['missing_vectors']} 张",
                f"守护进程 CUDA：{h['daemon_cuda']}（主进程永驻 0 MB VRAM）",
                f"GPU 子进程：{w['model']} · alive={w['worker_alive']} · pid={w['worker_pid']} · {w['vram_mb']} MB VRAM · game={w['rhythm_game'] or 'none'}",
                f"CPU 精排门控：bge-reranker-v2-m3-int8 · available={h['reranker_available']}",
                "三类记忆：" + " · ".join(
                    f"{SYSTEM_LABEL[s]} {v['total']}（" + " ".join(f"{k} {n}" for k, n in v["kinds"].items()) + "）"
                    for s, v in h["systems"].items()
                ),
                (
                    f"召回门槛：{h['calibration']['computed_at']} 用 {h['calibration']['n_questions']} 条无关问题校准"
                    f"（当时现行 {h['calibration']['n_ref']} 张，α={h['calibration']['alpha']}）"
                    if h["calibration"]
                    else "召回门槛：未校准，沿用 v4 锁定门槛（运行 engram calibrate）"
                ),
                f"存储路径：{self.config.db_path}（{size_mb:.1f} MB）· now.md={self.config.now_md_path}",
            ]
        )

    def health(self) -> dict[str, Any]:
        with self._lock:
            counts = dict(self._con.execute("SELECT status, COUNT(*) FROM engrams GROUP BY status").fetchall())
            by_kind = dict(self._con.execute("SELECT kind, COUNT(*) FROM engrams WHERE status='active' GROUP BY kind").fetchall())
            ix = self._ix
            calib = self._calib
        active = counts.get("active", 0)
        archived = counts.get("archived", 0)
        superseded = counts.get("superseded", 0)
        size_bytes = sum(
            p.stat().st_size for p in self.config.db_path.parent.glob(self.config.db_path.name + "*") if p.is_file()
        )
        return {
            "service": "engram",
            "version": __version__,
            "schema": int(SCHEMA_VERSION),
            "status": "ok",
            "pid": os.getpid(),
            "active": active,
            "archived": archived,
            "superseded": superseded,
            "total": active + archived + superseded,
            "indexed_units": len(ix.unit_texts) if ix is not None else 0,
            "missing_vectors": len(ix.missing) if ix is not None else None,
            "daemon_cuda": "torch" in sys.modules,
            "reranker_available": self.reranker.available if self.reranker is not None else False,
            "worker": (
                self.worker.status()
                if self.worker is not None
                else {
                    "model": HarrierWorkerClient.model_id,
                    "worker_alive": False,
                    "worker_pid": None,
                    "vram_mb": 0,
                    "rhythm_game": active_rhythm_game(),
                }
            ),
            "db_size_mb": round(size_bytes / (1024 * 1024), 2),
            "systems": {
                s: {"total": sum(by_kind.get(k, 0) for k in ks), "kinds": {k: by_kind.get(k, 0) for k in ks}}
                for s, ks in SYSTEM_KINDS.items()
            },
            "calibration": (
                {"computed_at": calib.computed_at, "n_ref": calib.n_ref, "n_questions": calib.n_questions, "alpha": calib.alpha}
                if calib
                else None
            ),
        }
