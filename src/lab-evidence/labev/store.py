"""The ledger: one writable SQLite file per installation (projects, sources + passages, versioned values, notes,
draft bindings, the ledger's own vectors).

Every other module goes through Store; nothing else opens this file.  The public literature terrain lives in a
separate read-only file (labev/corpus.py) and is never attached here.

Version 4 of the file format:
  * a project is DUA-restricted unless it was explicitly cleared (project.dua, default 1);
  * passages are never changed or deleted.  New text for a source is appended as a new edition (optionally private
    to one project) with fresh passage numbers, so S12¶41 means the same words for ever;
  * a source is identified by all of its strong identifiers at once; two identifiers that already belong to
    different sources are a conflict, never a merge;
  * exactly one current version per (project, name), enforced by the database;
  * every write passes a guard that only a version-4 connection satisfies, so an older server process that still
    has this file open fails loudly instead of writing by the old rules.
"""
from __future__ import annotations

import datetime as _dt
import hashlib
import json
import math
import os
import re
import sqlite3
import threading
from pathlib import Path

HOME = Path(os.environ.get("LABEV_HOME") or Path(__file__).resolve().parents[1] / "state")
SCHEMA_VERSION = 4
GUARD = "labev_v4_ledger_needs_a_v4_server"     # the name is the error message an old writer sees

_TABLES = """
CREATE TABLE IF NOT EXISTS project(
  id TEXT PRIMARY KEY, question TEXT DEFAULT '', root TEXT DEFAULT '', created TEXT, updated TEXT);
CREATE TABLE IF NOT EXISTS source(
  id INTEGER PRIMARY KEY, doi TEXT, pmid TEXT, pmcid TEXT, arxiv TEXT, url TEXT, path TEXT, sha TEXT,
  title TEXT, authors TEXT, year INTEGER, venue TEXT, volume TEXT, issue TEXT, pages TEXT, kind TEXT,
  abstract TEXT, cited_by INTEGER, oa_url TEXT, text_status TEXT DEFAULT 'none', text_origin TEXT,
  fetched TEXT, meta TEXT);
CREATE TABLE IF NOT EXISTS project_source(
  project TEXT, source_id INTEGER, added TEXT, PRIMARY KEY(project, source_id));
CREATE TABLE IF NOT EXISTS passage(
  id INTEGER PRIMARY KEY, source_id INTEGER, idx INTEGER, section TEXT, kind TEXT, text TEXT);
CREATE VIRTUAL TABLE IF NOT EXISTS passage_fts USING fts5(
  text, content='passage', content_rowid='id', tokenize='porter unicode61 remove_diacritics 2');
CREATE TRIGGER IF NOT EXISTS passage_ai AFTER INSERT ON passage BEGIN
  INSERT INTO passage_fts(rowid, text) VALUES (new.id, new.text); END;
CREATE TRIGGER IF NOT EXISTS passage_ad AFTER DELETE ON passage BEGIN
  INSERT INTO passage_fts(passage_fts, rowid, text) VALUES ('delete', old.id, old.text); END;
CREATE TABLE IF NOT EXISTS vec(kind TEXT, ref INTEGER, v BLOB, PRIMARY KEY(kind, ref));
CREATE TABLE IF NOT EXISTS value(
  id INTEGER PRIMARY KEY, project TEXT, name TEXT COLLATE NOCASE, ver INTEGER, current INTEGER DEFAULT 1,
  kind TEXT, num REAL, lo REAL, hi REAL, p REAL, n REAL, extra TEXT, unit TEXT, label TEXT, body TEXT,
  formula TEXT, origin TEXT, created TEXT, session TEXT);
CREATE UNIQUE INDEX IF NOT EXISTS value_pnv ON value(project, name, ver);
CREATE INDEX IF NOT EXISTS value_cur ON value(project, current);
CREATE TABLE IF NOT EXISTS note(
  id INTEGER PRIMARY KEY, project TEXT, kind TEXT, text TEXT, status TEXT DEFAULT 'open',
  created TEXT, closed TEXT, session TEXT);
CREATE TABLE IF NOT EXISTS event(id INTEGER PRIMARY KEY, project TEXT, ts TEXT, kind TEXT, text TEXT);
CREATE TABLE IF NOT EXISTS draft(
  project TEXT, path TEXT, checked TEXT, sha TEXT, summary TEXT, PRIMARY KEY(project, path));
CREATE TABLE IF NOT EXISTS binding(
  project TEXT, path TEXT, loc TEXT, shown TEXT, name TEXT COLLATE NOCASE, facet TEXT, ver INTEGER);
CREATE INDEX IF NOT EXISTS binding_pn ON binding(project, name);
CREATE TABLE IF NOT EXISTS cache(key TEXT PRIMARY KEY, data TEXT, ts TEXT);
"""
# The tables above are the version-3 layout; _UPGRADE turns it into version 4.  A new file goes through the same two
# steps, so a migrated ledger and a new one cannot drift apart.

GUARDED = ("project", "source", "project_source", "passage", "edition", "vec", "value", "note", "event", "draft",
           "binding", "cache", "meta")
STRONG_IDS = ("doi", "pmid", "pmcid", "arxiv", "sha")
SOURCE_IDS = STRONG_IDS
SOURCE_FIELDS = ("doi", "pmid", "pmcid", "arxiv", "url", "path", "sha", "title", "authors", "year", "venue",
                 "volume", "issue", "pages", "kind", "abstract", "cited_by", "oa_url", "meta")
NUM_FACETS = ("num", "lo", "hi", "p", "n")


class LedgerVersionError(RuntimeError):
    """The file is an older or newer ledger than this code writes."""


class SourceConflict(ValueError):
    """One record carries identifiers that already belong to different sources."""

    def __init__(self, hits: dict[str, tuple[str, int]]):
        self.hits = hits
        parts = ", ".join(f"{k} {v} is S{sid}" for k, (v, sid) in hits.items())
        super().__init__(f"identity conflict, nothing merged: {parts}")


def now() -> str:
    return _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def ago(ts: str | None) -> str:
    if not ts:
        return "?"
    try:
        t = _dt.datetime.strptime(ts, "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=_dt.timezone.utc)
    except ValueError:
        return ts
    s = (_dt.datetime.now(_dt.timezone.utc) - t).total_seconds()
    if s < 90:
        return "just now"
    if s < 5400:
        return f"{round(s / 60)}m ago"
    if s < 129600:
        return f"{round(s / 3600)}h ago"
    if s < 86400 * 45:
        return f"{round(s / 86400)}d ago"
    return ts[:10]


def sha256_file(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def sha256_text(text: str) -> str:
    return hashlib.sha256((text or "").encode("utf-8")).hexdigest()


def _jload(s, default):
    if not s:
        return default
    try:
        return json.loads(s)
    except (TypeError, ValueError):
        return default


def _feq(a, b) -> bool:
    if a is None or b is None:
        return a is None and b is None
    return a == b or math.isclose(a, b, rel_tol=1e-12, abs_tol=1e-300)


# ---------------------------------------------------------------- identifiers
_DOI_PREFIX = re.compile(r"^(?:https?://(?:dx\.)?doi\.org/|doi:\s*)", re.I)


def norm_id(kind: str, value) -> str | None:
    """Canonical spelling of one identifier, or None when it is not one."""
    if value is None:
        return None
    s = str(value).strip()
    if not s:
        return None
    if kind == "doi":
        s = _DOI_PREFIX.sub("", s).strip().rstrip(".,;)]}>\"'").lower()
        return s if s.startswith("10.") and "/" in s else None
    if kind == "pmid":
        s = re.sub(r"^pmid:?\s*", "", s, flags=re.I)
        if s.endswith(".0") and s[:-2].isdigit():
            s = s[:-2]
        return s if s.isdigit() and int(s) > 0 else None
    if kind == "pmcid":
        s = re.sub(r"^pmcid:?\s*", "", s, flags=re.I).upper()
        if s.isdigit():
            s = "PMC" + s
        return s if re.fullmatch(r"PMC\d+", s) else None
    if kind == "arxiv":
        s = re.sub(r"^arxiv:?\s*", "", s, flags=re.I)
        s = re.sub(r"v\d+$", "", s)
        return s.lower() if re.fullmatch(r"\d{4}\.\d{4,5}|[A-Za-z-]+(?:\.[A-Za-z]{2})?/\d{7}", s) else None
    if kind == "sha":
        s = s.lower()
        return s if re.fullmatch(r"[0-9a-f]{64}", s) else None
    return s


def norm_url(url) -> str | None:
    """A URL as a weak key for "the same page": host lower-cased without a leading www., no scheme (http and https
    serve the same page), no default port, no fragment, no trailing slash."""
    if not url:
        return None
    s = str(url).strip()
    m = re.match(r"^https?://([^/?#]+)(.*)$", s, re.I)
    if not m:
        return s or None
    host = re.sub(r":(?:80|443)$", "", m.group(1).lower())
    host = host[4:] if host.startswith("www.") else host
    rest = m.group(2).split("#", 1)[0]
    if rest.endswith("/") and "?" not in rest:
        rest = rest.rstrip("/")
    return f"{host}{rest}"


def strong_ids(rec: dict) -> dict[str, str]:
    out = {}
    for k in STRONG_IDS:
        v = norm_id(k, rec.get(k))
        if v:
            out[k] = v
    return out


class Store:
    def __init__(self, path: str | Path | None = None):
        self.path = Path(path) if path else HOME / "evidence.db"
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self._local = threading.local()
        c = self.db
        version = c.execute("PRAGMA user_version").fetchone()[0]
        has_tables = c.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='project'").fetchone()
        if version == SCHEMA_VERSION:
            return
        if version > SCHEMA_VERSION:
            raise LedgerVersionError(f"{self.path} is ledger version {version}; this code writes version {SCHEMA_VERSION}")
        if has_tables:
            raise LedgerVersionError(
                f"{self.path} is a version-{version or 3} ledger. Migrate it once with "
                f"`python tools/migrate_ledger.py \"{self.path}\"` (it backs the file up and verifies the result).")
        c.executescript(_TABLES)
        upgrade(c)

    # ---- connection -------------------------------------------------------
    @property
    def db(self) -> sqlite3.Connection:
        c = getattr(self._local, "c", None)
        if c is None:
            c = connect(self.path)
            self._local.c = c
        return c

    def close(self) -> None:
        c = getattr(self._local, "c", None)
        if c is not None:
            c.close()
            self._local.c = None

    class _Tx:
        """BEGIN IMMEDIATE … COMMIT on this thread's connection.  Re-entrant: an inner tx() joins the outer one."""

        def __init__(self, c):
            self.c = c
            self.owner = False

        def __enter__(self):
            if not self.c.in_transaction:
                self.c.execute("BEGIN IMMEDIATE")
                self.owner = True
            return self.c

        def __exit__(self, et, ev, tb):
            if not self.owner:
                return False
            if et is not None:
                if self.c.in_transaction:
                    self.c.execute("ROLLBACK")
                return False
            try:
                self.c.execute("COMMIT")
            except BaseException:
                if self.c.in_transaction:      # a failed COMMIT leaves the transaction open: close it ourselves
                    self.c.execute("ROLLBACK")
                raise
            return False

    def tx(self):
        return Store._Tx(self.db)

    def q(self, sql: str, args=()) -> list[sqlite3.Row]:
        return self.db.execute(sql, args).fetchall()

    def q1(self, sql: str, args=()):
        return self.db.execute(sql, args).fetchone()

    def meta_get(self, key: str, default=None):
        r = self.q1("SELECT value FROM meta WHERE key=?", (key,))
        return r["value"] if r else default

    def meta_put(self, key: str, value) -> None:
        self.db.execute("INSERT OR REPLACE INTO meta(key,value) VALUES(?,?)", (key, str(value)))

    # ---- projects ---------------------------------------------------------
    def projects(self) -> list[dict]:
        return [dict(r) for r in self.q("SELECT * FROM project ORDER BY updated DESC")]

    def project(self, pid: str) -> dict | None:
        r = self.q1("SELECT * FROM project WHERE id=? COLLATE NOCASE", (pid,))
        return dict(r) if r else None

    def ensure_project(self, pid: str, question: str = "", root: str = "", dua: bool | None = None) -> dict:
        """Create or update a project.  A new project is DUA-restricted unless dua=False is passed explicitly."""
        with self.tx() as c:
            p = self.project(pid)
            t = now()
            if p is None:
                flag = 0 if dua is False else 1
                c.execute("INSERT INTO project(id,question,root,created,updated,dua) VALUES(?,?,?,?,?,?)",
                          (pid, question or "", root or "", t, t, flag))
                self.event(pid, "project", f"created{': ' + question if question else ''}"
                           + (" (DUA-restricted by default)" if flag else " (not DUA-restricted)"))
            else:
                if (question and question != p["question"]) or (root and root != p["root"]):
                    c.execute("UPDATE project SET question=?, root=?, updated=? WHERE id=?",
                              (question or p["question"], root or p["root"], t, p["id"]))
                if dua is not None and int(bool(dua)) != p["dua"]:
                    c.execute("UPDATE project SET dua=?, updated=? WHERE id=?", (int(bool(dua)), t, p["id"]))
                    self.event(p["id"], "project", "marked DUA-restricted" if dua else "cleared: not DUA-restricted")
        return self.project(pid)

    def is_dua(self, pid: str) -> bool:
        p = self.project(pid)
        return True if p is None else bool(p.get("dua", 1))

    def event(self, pid: str, kind: str, text: str) -> None:
        t = now()
        with self.tx() as c:
            c.execute("INSERT INTO event(project,ts,kind,text) VALUES(?,?,?,?)", (pid, t, kind, text[:600]))
            c.execute("UPDATE project SET updated=? WHERE id=?", (t, pid))

    def events(self, pid: str, limit: int = 12, since: str = "") -> list[dict]:
        if since:
            rows = self.q("SELECT * FROM event WHERE project=? AND ts>=? ORDER BY id DESC LIMIT ?", (pid, since, limit))
        else:
            rows = self.q("SELECT * FROM event WHERE project=? ORDER BY id DESC LIMIT ?", (pid, limit))
        return [dict(r) for r in rows]

    # ---- sources ----------------------------------------------------------
    @staticmethod
    def _src(r) -> dict | None:
        if r is None:
            return None
        d = dict(r)
        d["authors"] = _jload(d.get("authors"), [])
        d["meta"] = _jload(d.get("meta"), {})
        return d

    def source(self, sid: int) -> dict | None:
        return self._src(self.q1("SELECT * FROM source WHERE id=?", (sid,)))

    def identify(self, rec: dict) -> tuple[int | None, dict[str, tuple[str, int]]]:
        """Which source is this record?  -> (source id or None, {id kind: (value, source id)} for every strong hit).
        Raises SourceConflict when its strong identifiers already belong to different sources.  A record with no
        strong identifier is recognised by its URL or path, but only as a source that has none either."""
        ids = strong_ids(rec)
        hits: dict[str, tuple[str, int]] = {}
        for k, v in ids.items():
            r = self.q1(f"SELECT id FROM source WHERE {k}=?", (v,))
            if r:
                hits[k] = (v, r["id"])
        owners = {sid for _, sid in hits.values()}
        if len(owners) > 1:
            raise SourceConflict(hits)
        if owners:
            return owners.pop(), hits
        bare = "NOT EXISTS (SELECT 1 WHERE " + " OR ".join(f"coalesce(s.{k},'')<>''" for k in STRONG_IDS) + ")"
        url = norm_url(rec.get("url"))
        if url:
            for r in self.q(f"SELECT s.id, s.url FROM source s WHERE s.url IS NOT NULL AND {bare}"):
                if norm_url(r["url"]) == url:
                    return r["id"], hits
        path = rec.get("path")
        if path and not ids:
            r = self.q1(f"SELECT s.id FROM source s WHERE s.path=? COLLATE NOCASE AND {bare}", (str(path),))
            if r:
                return r["id"], hits
        return None, hits

    def find_source(self, **ids) -> dict | None:
        sid, _ = self.identify(ids)
        return self.source(sid) if sid is not None else None

    def upsert_source(self, rec: dict) -> int:
        """Merge a metadata record into the source table.  New sources get an id above every id ever used."""
        rec = {k: v for k, v in rec.items() if k in SOURCE_FIELDS and v not in (None, "", [], {})}
        for k in STRONG_IDS:
            if k in rec:
                v = norm_id(k, rec[k])
                if v is None:
                    rec.pop(k)
                else:
                    rec[k] = v
        if "authors" in rec:            # one shape in the ledger: a bare name becomes {"name": ...}
            rec["authors"] = [a if isinstance(a, dict) else {"name": str(a).strip()} for a in rec["authors"] if a]
        enc = dict(rec)
        for k in ("authors", "meta"):
            if k in enc:
                enc[k] = json.dumps(enc[k], ensure_ascii=False)
        with self.tx() as c:
            sid, _ = self.identify(rec)
            if sid is None:
                top = c.execute("SELECT coalesce(max(id),0) FROM source").fetchone()[0]
                sid = max(top, int(self.meta_get("source_hwm", 0) or 0)) + 1
                cols = list(enc)
                c.execute(f"INSERT INTO source(id,{','.join(cols)},fetched) VALUES(?,{','.join('?' * len(cols))},?)",
                          [sid] + [enc[k] for k in cols] + [now()])
                self.meta_put("source_hwm", sid)
                return sid
            old = self.source(sid)
            upd = {}
            for k, v in enc.items():
                cur_v = old.get(k)
                if k in STRONG_IDS:
                    if cur_v in (None, ""):
                        upd[k] = v          # identify() proved no other source owns it
                    continue                 # an identifier already on the source is never overwritten
                if k == "cited_by":
                    if v != cur_v:
                        upd[k] = v
                elif cur_v in (None, "", [], {}):
                    upd[k] = v
                elif k == "abstract" and len(str(v)) > len(str(cur_v)) * 1.2:
                    upd[k] = v
            if upd:
                c.execute(f"UPDATE source SET {','.join(k + '=?' for k in upd)} WHERE id=?",
                          list(upd.values()) + [sid])
            return sid

    def link_source(self, pid: str, sid: int) -> bool:
        cur = self.db.execute("INSERT OR IGNORE INTO project_source(project,source_id,added) VALUES(?,?,?)",
                              (pid, sid, now()))
        return cur.rowcount > 0

    def project_sources(self, pid: str) -> list[dict]:
        rows = self.q("SELECT s.* FROM source s JOIN project_source ps ON ps.source_id=s.id "
                      "WHERE ps.project=? ORDER BY ps.added", (pid,))
        return [self._src(r) for r in rows]

    # ---- passages: append-only editions -------------------------------------
    def add_edition(self, sid: int, passages: list[dict], status: str, origin: str, scope: str = "",
                    path: str = "", file_sha: str = "") -> dict:
        """Append a text edition of a source.  scope='' is shared; scope=<project id> is that project's private
        attachment.  Existing passages are untouched; the new ones continue the source's numbering.  The same text
        offered twice for the same scope is recognised and nothing is added.  -> the edition row (+ 'added')."""
        text_sha = sha256_text("\n".join(p["text"] for p in passages))
        with self.tx() as c:
            same = c.execute("SELECT * FROM edition WHERE source_id=? AND scope=? AND text_sha=?",
                             (sid, scope, text_sha)).fetchone()
            if same:
                return {**dict(same), "added": False}
            rev = c.execute("SELECT coalesce(max(rev),-1)+1 FROM edition WHERE source_id=? AND scope=?",
                            (sid, scope)).fetchone()[0]
            first = c.execute("SELECT coalesce(max(idx),-1)+1 FROM passage WHERE source_id=?", (sid,)).fetchone()[0]
            c.executemany("INSERT INTO passage(source_id,idx,section,kind,text,rev,scope) VALUES(?,?,?,?,?,?,?)",
                          [(sid, first + i, p.get("section", ""), p.get("kind", "p"), p["text"], rev, scope)
                           for i, p in enumerate(passages)])
            t = now()
            c.execute("INSERT INTO edition(source_id,scope,rev,status,origin,text_sha,n,first_idx,last_idx,path,"
                      "file_sha,created) VALUES(?,?,?,?,?,?,?,?,?,?,?,?)",
                      (sid, scope, rev, status, origin, text_sha, len(passages), first, first + len(passages) - 1,
                       path or None, file_sha or None, t))
            if not scope:
                c.execute("UPDATE source SET text_status=?, text_origin=?, fetched=? WHERE id=?", (status, origin, t, sid))
            row = c.execute("SELECT * FROM edition WHERE source_id=? AND scope=? AND rev=?", (sid, scope, rev)).fetchone()
            return {**dict(row), "added": True}

    def editions(self, sid: int, pid: str = "") -> list[dict]:
        """Editions of a source this project may see, oldest first."""
        return [dict(r) for r in self.q("SELECT * FROM edition WHERE source_id=? AND scope IN ('', ?) ORDER BY created, rev",
                                        (sid, pid or ""))]

    def active_editions(self, sids: list[int], pid: str = "") -> dict[int, dict]:
        """The edition a project reads for each source: its own newest attachment, else the newest shared text."""
        out: dict[int, dict] = {}
        for i in range(0, len(sids), 500):
            part = sids[i:i + 500]
            rows = self.q(f"SELECT * FROM edition WHERE source_id IN ({','.join('?' * len(part))}) AND scope IN ('', ?) "
                          "ORDER BY source_id, (scope<>''), rev", part + [pid or ""])
            for r in rows:
                out[r["source_id"]] = dict(r)       # the last row per source wins: private over shared, newest rev
        return out

    def text_status(self, sid: int, pid: str = "") -> tuple[str, str]:
        e = self.active_editions([sid], pid).get(sid)
        return (e["status"] or "none", e["origin"] or "") if e else ("none", "")

    def passages(self, sid: int, lo: int | None = None, hi: int | None = None, pid: str = "") -> list[dict]:
        """Passages of the edition this project reads.  With lo/hi: that numbered range from ANY edition the project
        may see, because a locator written earlier keeps pointing into the edition it was taken from."""
        if lo is not None or hi is not None:
            sql, args = "SELECT * FROM passage WHERE source_id=? AND scope IN ('', ?)", [sid, pid or ""]
            if lo is not None:
                sql += " AND idx>=?"
                args.append(lo)
            if hi is not None:
                sql += " AND idx<=?"
                args.append(hi)
            return [dict(r) for r in self.q(sql + " ORDER BY idx", args)]
        e = self.active_editions([sid], pid).get(sid)
        if e is None:
            return []
        return [dict(r) for r in self.q("SELECT * FROM passage WHERE source_id=? AND scope=? AND rev=? ORDER BY idx",
                                        (sid, e["scope"], e["rev"]))]

    def passage_at(self, sid: int, idx: int, pid: str = "") -> dict | None:
        r = self.q1("SELECT * FROM passage WHERE source_id=? AND idx=? AND scope IN ('', ?)", (sid, idx, pid or ""))
        return dict(r) if r else None

    def passages_of(self, sids: list[int], pid: str = "", every_edition: bool = False) -> list[dict]:
        """Passages of several sources: the active edition of each, or (for checking a quotation) every edition the
        project may see."""
        if not sids:
            return []
        rows = [dict(r) for r in self.q(
            f"SELECT * FROM passage WHERE source_id IN ({','.join('?' * len(sids))}) AND scope IN ('', ?) "
            "ORDER BY source_id, idx", list(sids) + [pid or ""])]
        if every_edition:
            return rows
        act = self.active_editions(list(sids), pid)
        return [r for r in rows if (e := act.get(r["source_id"])) and e["scope"] == r["scope"] and e["rev"] == r["rev"]]

    def fts_passages(self, match: str, sids: list[int], limit: int = 40, pid: str = "") -> list[dict]:
        """Keyword hits inside the active editions.  `match` must be an FTS5 expression of quoted terms; a failing
        query is an error, not an empty result."""
        if not sids or not match:
            return []
        rows = self.q(
            "SELECT p.*, bm25(passage_fts) AS bm FROM passage_fts JOIN passage p ON p.id=passage_fts.rowid "
            f"WHERE passage_fts MATCH ? AND p.source_id IN ({','.join('?' * len(sids))}) AND p.scope IN ('', ?) "
            "ORDER BY bm LIMIT ?", [match] + list(sids) + [pid or "", limit * 4])
        act = self.active_editions(list(sids), pid)
        out = [dict(r) for r in rows
               if (e := act.get(r["source_id"])) and e["scope"] == r["scope"] and e["rev"] == r["rev"]]
        return out[:limit]

    # ---- vectors ----------------------------------------------------------
    def get_vecs(self, kind: str, refs: list[int], profile: str) -> dict[int, tuple[bytes, str]]:
        """ref -> (vector, digest of the text it was computed from), for vectors of this embedding profile only."""
        out: dict[int, tuple[bytes, str]] = {}
        for i in range(0, len(refs), 800):
            part = refs[i:i + 800]
            for r in self.q(f"SELECT ref, v, sha FROM vec WHERE kind=? AND profile=? AND ref IN ({','.join('?' * len(part))})",
                            [kind, profile] + part):
                out[r["ref"]] = (r["v"], r["sha"] or "")
        return out

    def put_vecs(self, kind: str, items: dict[int, tuple[bytes, str]], profile: str) -> None:
        with self.tx() as c:
            c.executemany("INSERT OR REPLACE INTO vec(kind,ref,v,sha,profile) VALUES(?,?,?,?,?)",
                          [(kind, k, v, sha, profile) for k, (v, sha) in items.items()])

    # ---- values -----------------------------------------------------------
    @staticmethod
    def _val(r) -> dict | None:
        if r is None:
            return None
        d = dict(r)
        d["extra"] = _jload(d.get("extra"), {})
        d["origin"] = _jload(d.get("origin"), {})
        if d.get("kind") in ("table", "file"):
            d["body"] = _jload(d.get("body"), {})
        return d

    def value(self, pid: str, name: str, ver: int | None = None) -> dict | None:
        if ver is None:
            r = self.q1("SELECT * FROM value WHERE project=? AND name=? AND current=1", (pid, name))
        else:
            r = self.q1("SELECT * FROM value WHERE project=? AND name=? AND ver=?", (pid, name, ver))
        return self._val(r)

    def values(self, pid: str, current: bool = True, panel: str = "") -> list[dict]:
        sql = "SELECT * FROM value WHERE project=?" + (" AND current=1" if current else " AND current=0")
        args = [pid]
        if panel:
            sql += " AND panel=? COLLATE NOCASE"
            args.append(panel)
        return [self._val(r) for r in self.q(sql + " ORDER BY name, ver", args)]

    def history(self, pid: str, name: str) -> list[dict]:
        return [self._val(r) for r in self.q("SELECT * FROM value WHERE project=? AND name=? ORDER BY ver", (pid, name))]

    @staticmethod
    def same_value(a: dict, b: dict) -> bool:
        if a.get("kind") != b.get("kind") or (a.get("formula") or "") != (b.get("formula") or ""):
            return False
        if not all(_feq(a.get(k), b.get(k)) for k in NUM_FACETS):
            return False
        ea = {k: v for k, v in (a.get("extra") or {}).items() if isinstance(v, (int, float))}
        eb = {k: v for k, v in (b.get("extra") or {}).items() if isinstance(v, (int, float))}
        if ea.keys() != eb.keys() or not all(_feq(ea[k], eb[k]) for k in ea):
            return False
        ba, bb = a.get("body"), b.get("body")
        if a.get("kind") == "file":
            return (ba or {}).get("sha") == (bb or {}).get("sha")
        return (ba or None) == (bb or None)

    def write_value(self, pid: str, cur: dict | None, v: dict, session: str = "") -> tuple[str, dict | None, dict]:
        """Write one value given the current row the caller read INSIDE the same transaction.
        -> ('same' | 'changed' | 'new', old row, stored row)."""
        c = self.db
        if not c.in_transaction:
            raise RuntimeError("write_value must run inside Store.tx()")
        if cur:
            for k in ("label", "unit", "panel", "sweep"):
                if not v.get(k) and cur.get(k):
                    v[k] = cur[k]
            if "digits" not in (v.get("extra") or {}) and "digits" in cur["extra"]:
                v.setdefault("extra", {})["digits"] = cur["extra"]["digits"]
        if cur and self.same_value(cur, v):
            new_tags = (v.get("label") or "", v.get("unit") or "", v.get("panel") or "", v.get("sweep") or "")
            old_tags = (cur.get("label") or "", cur.get("unit") or "", cur.get("panel") or "", cur.get("sweep") or "")
            new_extra = json.dumps(v.get("extra") or {}, ensure_ascii=False, sort_keys=True)
            if new_tags != old_tags or new_extra != json.dumps(cur.get("extra") or {}, ensure_ascii=False, sort_keys=True):
                c.execute("UPDATE value SET label=?, unit=?, panel=?, sweep=?, extra=? WHERE id=?",
                          (*new_tags, json.dumps(v.get("extra") or {}, ensure_ascii=False), cur["id"]))
            return "same", cur, self._val(c.execute("SELECT * FROM value WHERE id=?", (cur["id"],)).fetchone())
        body = v.get("body")
        if isinstance(body, (dict, list)):
            body = json.dumps(body, ensure_ascii=False)
        if cur:
            c.execute("UPDATE value SET current=0 WHERE id=?", (cur["id"],))
        row = c.execute(
            "INSERT INTO value(project,name,ver,current,kind,num,lo,hi,p,n,extra,unit,label,body,formula,origin,"
            "created,session,panel,sweep) VALUES(?,?,?,1,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?) RETURNING *",
            (pid, v["name"], (cur["ver"] + 1) if cur else 1, v.get("kind", "num"), v.get("num"), v.get("lo"),
             v.get("hi"), v.get("p"), v.get("n"), json.dumps(v.get("extra") or {}, ensure_ascii=False),
             v.get("unit") or "", v.get("label") or "", body, v.get("formula") or None,
             json.dumps(v.get("origin") or {}, ensure_ascii=False), now(), session, v.get("panel") or "",
             v.get("sweep") or "")).fetchone()
        return ("changed" if cur else "new"), cur, self._val(row)

    def put_value(self, pid: str, v: dict, session: str = "") -> tuple[str, dict | None, dict]:
        """One value in its own transaction (values.record writes a whole batch in one)."""
        with self.tx():
            return self.write_value(pid, self.value(pid, v["name"]), v, session)

    # ---- notes ------------------------------------------------------------
    def add_note(self, pid: str, kind: str, text: str, session: str = "") -> int:
        cur = self.db.execute("INSERT INTO note(project,kind,text,created,session) VALUES(?,?,?,?,?)",
                              (pid, kind, text, now(), session))
        return cur.lastrowid

    def close_note(self, pid: str, nid: int, status: str = "done") -> dict | None:
        self.db.execute("UPDATE note SET status=?, closed=? WHERE project=? AND id=?", (status, now(), pid, nid))
        r = self.q1("SELECT * FROM note WHERE project=? AND id=?", (pid, nid))
        return dict(r) if r else None

    def notes(self, pid: str, status: str | None = None) -> list[dict]:
        if status:
            rows = self.q("SELECT * FROM note WHERE project=? AND status=? ORDER BY id", (pid, status))
        else:
            rows = self.q("SELECT * FROM note WHERE project=? ORDER BY id", (pid,))
        return [dict(r) for r in rows]

    # ---- drafts & bindings ------------------------------------------------
    def save_check(self, pid: str, path: str, sha: str, summary: dict, bindings: list[tuple]) -> None:
        """bindings: (loc, shown, name, facet, ver, status).  status is what the check found there: 'ok', or 'stale' /
        'conflict' with ver = the version the draft still shows, so a later brief() keeps saying so."""
        with self.tx() as c:
            c.execute("INSERT OR REPLACE INTO draft(project,path,checked,sha,summary) VALUES(?,?,?,?,?)",
                      (pid, path, now(), sha, json.dumps(summary, ensure_ascii=False)))
            c.execute("DELETE FROM binding WHERE project=? AND path=?", (pid, path))
            c.executemany("INSERT INTO binding(project,path,loc,shown,name,facet,ver,status) VALUES(?,?,?,?,?,?,?,?)",
                          [(pid, path) + tuple(b) for b in bindings])

    def drafts(self, pid: str) -> list[dict]:
        out = []
        for r in self.q("SELECT * FROM draft WHERE project=? ORDER BY checked DESC", (pid,)):
            d = dict(r)
            d["summary"] = _jload(d["summary"], {})
            out.append(d)
        return out

    def bindings(self, pid: str, names: list[str] | None = None) -> list[dict]:
        if names is None:
            return [dict(r) for r in self.q("SELECT * FROM binding WHERE project=?", (pid,))]
        out = []
        for i in range(0, len(names), 500):
            part = names[i:i + 500]
            out += [dict(r) for r in self.q(
                f"SELECT * FROM binding WHERE project=? AND name IN ({','.join('?' * len(part))})", [pid] + part)]
        return out

    # ---- small cache (reference lookups etc.) -----------------------------
    def cache_get(self, key: str, max_age_days: float = 30):
        r = self.q1("SELECT data, ts FROM cache WHERE key=?", (key,))
        if not r:
            return None
        try:
            t = _dt.datetime.strptime(r["ts"], "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=_dt.timezone.utc)
            if (_dt.datetime.now(_dt.timezone.utc) - t).total_seconds() > max_age_days * 86400:
                return None
        except ValueError:
            return None
        return _jload(r["data"], None)

    def cache_put(self, key: str, data) -> None:
        self.db.execute("INSERT OR REPLACE INTO cache(key,data,ts) VALUES(?,?,?)",
                        (key, json.dumps(data, ensure_ascii=False), now()))


# ---------------------------------------------------------------- file format
def connect(path: str | Path) -> sqlite3.Connection:
    """A version-4 writer connection: autocommit, WAL, and the guard function every write trigger calls."""
    c = sqlite3.connect(path, timeout=15, isolation_level=None)
    c.row_factory = sqlite3.Row
    c.create_function(GUARD, 0, lambda: SCHEMA_VERSION, deterministic=True)
    c.execute("PRAGMA journal_mode=WAL")
    c.execute("PRAGMA synchronous=NORMAL")
    c.execute("PRAGMA busy_timeout=15000")
    return c


_UPGRADE = f"""
ALTER TABLE project ADD COLUMN dua INTEGER NOT NULL DEFAULT 1;

ALTER TABLE passage ADD COLUMN rev INTEGER NOT NULL DEFAULT 0;
ALTER TABLE passage ADD COLUMN scope TEXT NOT NULL DEFAULT '';
DROP INDEX IF EXISTS passage_src;
CREATE UNIQUE INDEX passage_loc ON passage(source_id, idx);
CREATE TABLE edition(
  source_id INTEGER NOT NULL, scope TEXT NOT NULL DEFAULT '', rev INTEGER NOT NULL, status TEXT, origin TEXT,
  text_sha TEXT, n INTEGER, first_idx INTEGER, last_idx INTEGER, path TEXT, file_sha TEXT, created TEXT,
  PRIMARY KEY(source_id, scope, rev));
CREATE TRIGGER passage_au AFTER UPDATE OF text ON passage BEGIN
  INSERT INTO passage_fts(passage_fts, rowid, text) VALUES ('delete', old.id, old.text);
  INSERT INTO passage_fts(rowid, text) VALUES (new.id, new.text); END;
CREATE TRIGGER passage_frozen_u BEFORE UPDATE ON passage BEGIN
  SELECT RAISE(ABORT, 'passages are immutable: new text is added as a new edition'); END;
CREATE TRIGGER passage_frozen_d BEFORE DELETE ON passage BEGIN
  SELECT RAISE(ABORT, 'passages are never deleted: a locator such as S12¶41 must keep its words'); END;

DROP INDEX IF EXISTS source_doi;
DROP INDEX IF EXISTS source_pmid;
DROP INDEX IF EXISTS source_pmcid;
DROP INDEX IF EXISTS source_arxiv;
DROP INDEX IF EXISTS source_sha;
CREATE UNIQUE INDEX source_u_doi ON source(doi) WHERE doi IS NOT NULL AND doi<>'';
CREATE UNIQUE INDEX source_u_pmid ON source(pmid) WHERE pmid IS NOT NULL AND pmid<>'';
CREATE UNIQUE INDEX source_u_pmcid ON source(pmcid) WHERE pmcid IS NOT NULL AND pmcid<>'';
CREATE UNIQUE INDEX source_u_arxiv ON source(arxiv) WHERE arxiv IS NOT NULL AND arxiv<>'';
CREATE UNIQUE INDEX source_u_sha ON source(sha) WHERE sha IS NOT NULL AND sha<>'';

ALTER TABLE value ADD COLUMN panel TEXT NOT NULL DEFAULT '';
ALTER TABLE value ADD COLUMN sweep TEXT NOT NULL DEFAULT '';
CREATE UNIQUE INDEX value_one_current ON value(project, name) WHERE current=1;
CREATE INDEX value_panel ON value(project, panel) WHERE panel<>'';

ALTER TABLE binding ADD COLUMN status TEXT NOT NULL DEFAULT 'ok';

ALTER TABLE vec ADD COLUMN sha TEXT;
ALTER TABLE vec ADD COLUMN profile TEXT;

CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT);
""" + "".join(
    f"CREATE TRIGGER guard_{t}_{op.lower()} BEFORE {op} ON {t} BEGIN SELECT {GUARD}(); END;\n"
    for t in GUARDED for op in ("INSERT", "UPDATE", "DELETE"))


def upgrade(c: sqlite3.Connection, came_from: str = "new") -> None:
    """Version-3 layout -> version 4, in one transaction.  The caller has checked the data (tools/migrate_ledger.py)
    or the file is new and empty."""
    c.execute("BEGIN IMMEDIATE")
    try:
        for stmt in _split(_UPGRADE):
            c.execute(stmt)
        for r in c.execute("SELECT s.id, s.text_status, s.text_origin, s.fetched, count(*) n, min(p.idx) a, max(p.idx) b "
                           "FROM passage p JOIN source s ON s.id=p.source_id GROUP BY s.id").fetchall():
            text = "\n".join(x[0] for x in c.execute("SELECT text FROM passage WHERE source_id=? ORDER BY idx", (r["id"],)))
            c.execute("INSERT INTO edition(source_id,scope,rev,status,origin,text_sha,n,first_idx,last_idx,created) "
                      "VALUES(?,'',0,?,?,?,?,?,?,?)",
                      (r["id"], r["text_status"], r["text_origin"], sha256_text(text), r["n"], r["a"], r["b"], r["fetched"]))
        top = c.execute("SELECT coalesce(max(id),0) FROM source").fetchone()[0]
        for k, v in (("schema_version", SCHEMA_VERSION), ("came_from", came_from), ("upgraded_at", now()),
                     ("source_hwm", top)):
            c.execute("INSERT OR REPLACE INTO meta(key,value) VALUES(?,?)", (k, str(v)))
        c.execute(f"PRAGMA user_version = {SCHEMA_VERSION}")
        c.execute("COMMIT")
    except BaseException:
        if c.in_transaction:
            c.execute("ROLLBACK")
        raise


def _split(script: str) -> list[str]:
    """Split a script into statements, keeping each CREATE TRIGGER … END; whole."""
    out, buf, in_trigger = [], [], False
    for line in script.splitlines():
        if not line.strip():
            continue
        buf.append(line)
        if re.match(r"\s*CREATE TRIGGER", line, re.I):
            in_trigger = True
        done = line.rstrip().endswith("END;") if in_trigger else line.rstrip().endswith(";")
        if done:
            out.append("\n".join(buf))
            buf, in_trigger = [], False
    if buf:
        out.append("\n".join(buf))
    return out
