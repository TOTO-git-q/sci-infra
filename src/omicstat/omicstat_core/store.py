"""RunStore: the persistent run registry in SQLite (WAL), standard library only.

Tables
  runs              one row per run UUID: module, outdir, status, manifest digests
  run_artifacts     the hashed output inventory of the committed manifest
  review_decisions  the reviewer decisions bound into the committed manifest

Writers serialize with BEGIN IMMEDIATE (SQLite's own cross-process write lock),
which replaces the former hand-rolled thread lock + flock + JSON CAS.  The
compare-and-set rule is unchanged: a run anchor is immutable and an update must
name the verified previous manifest digest.

Legacy compatibility: <root>/<run_id>.json records written by earlier servers
are imported on first sight, and every commit still exports that JSON record
(inside the same transaction) for readers that only understand the old layout.
A v1 server still writing to the same registry updates only the JSON record; when
that record names another manifest digest than SQLite and the manifest on disk
hashes to the JSON digest, the JSON is the committed state and is re-imported, so
a lingering v1 writer cannot leave a run behind a stale row no CAS can match.
"""
from __future__ import annotations

import hashlib
import json
import os
import sqlite3
from contextlib import contextmanager
from typing import Any, Dict, Iterator, List, Optional

DB_NAME = "runs.sqlite3"
RECORD_SCHEMA = "omicstat.run-registry.v1"
_RUN_COLUMNS = ("run_id", "module", "outdir", "manifest_path", "status", "manifest_digest",
                "initial_manifest_digest", "engine_anchor_digest", "updated_at")
_DDL = (
    "CREATE TABLE IF NOT EXISTS runs (run_id TEXT PRIMARY KEY, module TEXT NOT NULL,"
    " outdir TEXT NOT NULL, manifest_path TEXT NOT NULL, status TEXT NOT NULL,"
    " manifest_digest TEXT NOT NULL, initial_manifest_digest TEXT NOT NULL,"
    " engine_anchor_digest TEXT, updated_at TEXT NOT NULL, created_at TEXT NOT NULL)",
    "CREATE TABLE IF NOT EXISTS run_artifacts (run_id TEXT NOT NULL REFERENCES runs(run_id),"
    " path TEXT NOT NULL, sha256 TEXT, bytes INTEGER, category TEXT, PRIMARY KEY (run_id, path))",
    "CREATE TABLE IF NOT EXISTS review_decisions (run_id TEXT NOT NULL REFERENCES runs(run_id),"
    " rule_id TEXT NOT NULL, decision TEXT NOT NULL, reviewer TEXT, decided_at TEXT,"
    " evidence_json TEXT, PRIMARY KEY (run_id, rule_id))",
)


class RunStore:
    def __init__(self, root: str):
        self.root = os.path.abspath(root)
        self.path = os.path.join(self.root, DB_NAME)

    def _connect(self) -> sqlite3.Connection:
        os.makedirs(self.root, exist_ok=True)
        conn = sqlite3.connect(self.path, timeout=60, isolation_level=None)
        conn.row_factory = sqlite3.Row
        conn.execute("PRAGMA journal_mode=WAL")
        conn.execute("PRAGMA synchronous=FULL")
        conn.execute("PRAGMA foreign_keys=ON")
        for statement in _DDL:
            conn.execute(statement)
        return conn

    def legacy_path(self, run_id: str) -> str:
        return os.path.join(self.root, run_id + ".json")

    @contextmanager
    def transaction(self) -> Iterator[sqlite3.Connection]:
        """One serialized write transaction; any exception rolls everything back."""
        conn = self._connect()
        try:
            conn.execute("BEGIN IMMEDIATE")
            try:
                yield conn
            except BaseException:
                conn.execute("ROLLBACK")
                raise
            conn.execute("COMMIT")
        finally:
            conn.close()

    @staticmethod
    def _row_to_record(row: sqlite3.Row) -> Dict[str, Any]:
        record = dict(schema_version=RECORD_SCHEMA)
        for column in _RUN_COLUMNS:
            record[column] = row[column]
        return record

    def _select(self, conn: sqlite3.Connection, run_id: str) -> Optional[Dict[str, Any]]:
        row = conn.execute("SELECT * FROM runs WHERE run_id = ?", (run_id,)).fetchone()
        return self._row_to_record(row) if row is not None else None

    def _import_legacy(self, conn: sqlite3.Connection, run_id: str) -> Optional[Dict[str, Any]]:
        path = self.legacy_path(run_id)
        if not os.path.isfile(path):
            return None
        with open(path, encoding="utf-8") as fh:
            record = json.load(fh)
        if not isinstance(record, dict) or record.get("run_id") != run_id:
            raise ValueError("registry run_id mismatch")
        record.setdefault("initial_manifest_digest", record.get("manifest_digest"))
        self._write_run(conn, record)
        return self._select(conn, run_id)

    def _read_legacy(self, run_id: str) -> Optional[Dict[str, Any]]:
        try:
            with open(self.legacy_path(run_id), encoding="utf-8") as fh:
                record = json.load(fh)
        except (OSError, ValueError):
            return None
        return record if isinstance(record, dict) and record.get("run_id") == run_id else None

    @staticmethod
    def _file_sha256(path: Any) -> Optional[str]:
        if not isinstance(path, str) or not path:
            return None
        digest = hashlib.sha256()
        try:
            with open(path, "rb") as fh:
                for block in iter(lambda: fh.read(1 << 20), b""):
                    digest.update(block)
        except OSError:
            return None
        return digest.hexdigest()

    def _reconcile_legacy(self, conn: sqlite3.Connection, record: Dict[str, Any]) -> Dict[str, Any]:
        """Re-import a newer legacy JSON record that the manifest on disk confirms.

        The run anchor and the manifest path must be unchanged; a JSON digest the
        disk does not confirm (a half-written or rolled-back export) is ignored."""
        legacy = self._read_legacy(record["run_id"])
        digest = (legacy or dict()).get("manifest_digest")
        if (not digest or digest == record.get("manifest_digest")
                or legacy.get("engine_anchor_digest") != record.get("engine_anchor_digest")
                or legacy.get("manifest_path") != record.get("manifest_path")
                or self._file_sha256(record.get("manifest_path")) != digest):
            return record
        merged = dict(legacy, initial_manifest_digest=record.get("initial_manifest_digest") or digest)
        try:
            with open(record["manifest_path"], encoding="utf-8") as fh:
                manifest = json.load(fh)
        except (OSError, ValueError):
            manifest = None
        if isinstance(manifest, dict) and manifest.get("run_id") == record["run_id"]:
            self.save(conn, merged, manifest)  # also refresh its artifact inventory and decisions
        else:
            self._write_run(conn, merged)
        return self._select(conn, record["run_id"])

    def _write_run(self, conn: sqlite3.Connection, record: Dict[str, Any]) -> None:
        values = [record.get(column) for column in _RUN_COLUMNS]
        conn.execute(
            "INSERT INTO runs (%s, created_at) VALUES (%s, ?) ON CONFLICT(run_id) DO UPDATE SET %s"
            % (", ".join(_RUN_COLUMNS), ", ".join("?" * len(_RUN_COLUMNS)),
               ", ".join("%s = excluded.%s" % (c, c) for c in _RUN_COLUMNS if c != "run_id")),
            values + [record.get("updated_at")])

    def current(self, conn: sqlite3.Connection, run_id: str) -> Optional[Dict[str, Any]]:
        """The committed record, importing a legacy JSON record when needed."""
        record = self._select(conn, run_id)
        if record is None:
            return self._import_legacy(conn, run_id)
        return self._reconcile_legacy(conn, record)

    def get(self, run_id: str) -> Optional[Dict[str, Any]]:
        with self.transaction() as conn:
            return self.current(conn, run_id)

    def check_cas(self, conn: sqlite3.Connection, manifest: Dict[str, Any],
                  expected_previous_digest: Optional[str]) -> Optional[Dict[str, Any]]:
        previous = self.current(conn, manifest["run_id"])
        if previous is None:
            return None
        if (previous.get("run_id") != manifest["run_id"]
                or previous.get("engine_anchor_digest") != manifest.get("engine_anchor_digest")):
            raise ValueError("registry baseline conflict; refusing to replace run anchor")
        if not expected_previous_digest or previous.get("manifest_digest") != expected_previous_digest:
            raise ValueError("registry update requires the verified previous manifest digest")
        return previous

    def save(self, conn: sqlite3.Connection, record: Dict[str, Any], manifest: Dict[str, Any]) -> None:
        """Upsert the run row and replace its artifact inventory and decisions."""
        run_id = record["run_id"]
        self._write_run(conn, record)
        conn.execute("DELETE FROM run_artifacts WHERE run_id = ?", (run_id,))
        conn.executemany(
            "INSERT OR REPLACE INTO run_artifacts (run_id, path, sha256, bytes, category) VALUES (?, ?, ?, ?, ?)",
            [(run_id, str(item.get("path")), item.get("sha256"), item.get("bytes"), item.get("category"))
             for item in manifest.get("outputs", []) or [] if isinstance(item, dict) and item.get("path")])
        conn.execute("DELETE FROM review_decisions WHERE run_id = ?", (run_id,))
        decisions = manifest.get("reviewer_decisions") or dict()
        conn.executemany(
            "INSERT INTO review_decisions (run_id, rule_id, decision, reviewer, decided_at, evidence_json)"
            " VALUES (?, ?, ?, ?, ?, ?)",
            [(run_id, str(rule_id), str(item.get("decision")), item.get("reviewer"), item.get("decided_at"),
              json.dumps(dict(locations=item.get("evidence_locations"), sha256=item.get("evidence_sha256")),
                         sort_keys=True))
             for rule_id, item in decisions.items() if isinstance(item, dict)])

    def decisions(self, run_id: str) -> List[Dict[str, Any]]:
        with self.transaction() as conn:
            rows = conn.execute("SELECT * FROM review_decisions WHERE run_id = ? ORDER BY rule_id",
                                (run_id,)).fetchall()
        return [dict(row) for row in rows]
