"""Open a library and write to it the same way everywhere.

Every writer (migrations, crawler, extractor) goes through upsert_paper / add_section / insert_atom /
link_hook / start_run / finish_run so that identity, idempotency and the FTS tables stay consistent."""
from __future__ import annotations

import hashlib
import json
import sqlite3
import urllib.parse
from datetime import datetime, timezone
from pathlib import Path

from . import ids

SCHEMA_VERSION = "1"
LIBRARIES = ("omics", "vaccine", "clinical")
SCHEMA_PATH = Path(__file__).with_name("schema.sql")
QUOTE_MAX_CHARS = 600
QUOTE_MAX_CHARS_NO_TEXT = 300   # papers whose licence does not let us keep the full text


def now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _ro_uri(path: Path) -> str:
    return "file:" + urllib.parse.quote(path.resolve().as_posix(), safe="/:") + "?mode=ro"


def open_library(path, library: str | None = None, *, readonly: bool = False) -> sqlite3.Connection:
    """Open (and, unless readonly, create or check) a library file.

    readonly=True opens with mode=ro and never touches the schema (query service).  Otherwise the schema
    is applied (idempotent), and `library` is required when the file is new and checked when it is not."""
    path = Path(path)
    if readonly:
        con = sqlite3.connect(_ro_uri(path), uri=True, check_same_thread=False)
        con.row_factory = sqlite3.Row
        con.execute("PRAGMA busy_timeout=30000")
        return con
    path.parent.mkdir(parents=True, exist_ok=True)
    con = sqlite3.connect(str(path))
    con.row_factory = sqlite3.Row
    con.execute("PRAGMA journal_mode=WAL")
    con.execute("PRAGMA foreign_keys=ON")
    con.execute("PRAGMA busy_timeout=30000")
    con.executescript(SCHEMA_PATH.read_text(encoding="utf-8"))
    have = {row[0]: row[1] for row in con.execute("SELECT key, value FROM meta")}
    if not have:
        if library not in LIBRARIES:
            con.close()
            raise ValueError(f"new library file {path} needs library in {LIBRARIES}, got {library!r}")
        con.executemany("INSERT INTO meta(key, value) VALUES (?, ?)",
                        [("schema_version", SCHEMA_VERSION), ("library", library), ("created_at", now_iso())])
        con.commit()
    else:
        if have.get("schema_version") != SCHEMA_VERSION:
            con.close()
            raise RuntimeError(f"{path}: schema_version {have.get('schema_version')!r}, code expects {SCHEMA_VERSION}")
        if library and have.get("library") != library:
            con.close()
            raise ValueError(f"{path} is the {have.get('library')!r} library, not {library!r}")
    return con


def library_name(con: sqlite3.Connection) -> str:
    row = con.execute("SELECT value FROM meta WHERE key='library'").fetchone()
    return row[0] if row else ""


# ---- papers --------------------------------------------------------------------------------------------

def find_paper(con: sqlite3.Connection, doi=None, pmid=None, pmcid=None) -> str | None:
    """paper_key of an existing paper sharing any identifier (PMCID checked first, then PMID, then DOI)."""
    for id_type, value in (("pmcid", ids.normalize_pmcid(pmcid)), ("pmid", ids.normalize_pmid(pmid)),
                           ("doi", ids.normalize_doi(doi))):
        if value:
            row = con.execute("SELECT paper_key FROM paper_ids WHERE id_type=? AND id_value=?",
                              (id_type, value)).fetchone()
            if row:
                return row[0]
    return None


def upsert_paper(con: sqlite3.Connection, *, origin: str, doi=None, pmid=None, pmcid=None, title=None,
                 journal=None, year=None, pub_date=None, license_url=None, license_class=None,
                 fulltext_relpath=None, fulltext_sha256=None, extra: dict | None = None) -> tuple[str, bool]:
    """Insert a paper or merge into the existing one that shares an identifier.

    Returns (paper_key, created).  An existing paper keeps its key; missing fields are filled, existing
    non-empty fields are kept; every identifier is recorded in paper_ids unless it already points at another
    paper.  license_class defaults to lit.ids.license_class(license_url).  extra is merged key by key
    (existing keys win)."""
    n_doi, n_pmid, n_pmcid = ids.normalize_doi(doi), ids.normalize_pmid(pmid), ids.normalize_pmcid(pmcid)
    key = find_paper(con, n_doi, n_pmid, n_pmcid)
    lic_cls = license_class or ids.license_class(license_url)
    try:
        year_i = int(str(year)[:4]) if year not in (None, "") else None
    except ValueError:
        year_i = None
    created = key is None
    if created:
        key = ids.paper_key(n_doi, n_pmid, n_pmcid)
        if key is None:
            raise ValueError("a paper needs at least one of DOI, PMID, PMCID")
        con.execute(
            "INSERT INTO papers(paper_key, doi, pmid, pmcid, title, journal, year, pub_date, license_url,"
            " license_class, fulltext_relpath, fulltext_sha256, origin, added_at, extra_json)"
            " VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
            (key, n_doi, n_pmid, n_pmcid, title, journal, year_i, pub_date, license_url, lic_cls,
             fulltext_relpath, fulltext_sha256, origin, now_iso(),
             json.dumps(extra, ensure_ascii=False, sort_keys=True) if extra else None))
    else:
        row = con.execute("SELECT * FROM papers WHERE paper_key=?", (key,)).fetchone()
        updates = {}
        for col, val in (("doi", n_doi), ("pmid", n_pmid), ("pmcid", n_pmcid), ("title", title),
                         ("journal", journal), ("year", year_i), ("pub_date", pub_date),
                         ("license_url", license_url), ("fulltext_relpath", fulltext_relpath),
                         ("fulltext_sha256", fulltext_sha256)):
            if val not in (None, "") and row[col] in (None, ""):
                updates[col] = val
        if license_url and row["license_class"] == "unknown" and lic_cls != "unknown":
            updates["license_class"] = lic_cls
        if extra:
            merged = dict(extra)
            merged.update(json.loads(row["extra_json"]) if row["extra_json"] else {})
            updates["extra_json"] = json.dumps(merged, ensure_ascii=False, sort_keys=True)
        if updates:
            sets = ", ".join(f"{c}=?" for c in updates)
            con.execute(f"UPDATE papers SET {sets} WHERE paper_key=?", (*updates.values(), key))
    for id_type, value in (("doi", n_doi), ("pmid", n_pmid), ("pmcid", n_pmcid)):
        if value:
            con.execute("INSERT OR IGNORE INTO paper_ids(id_type, id_value, paper_key) VALUES (?,?,?)",
                        (id_type, value, key))
    return key, created


def paper_may_store_text(con: sqlite3.Connection, paper_key: str) -> bool:
    row = con.execute("SELECT license_class FROM papers WHERE paper_key=?", (paper_key,)).fetchone()
    return bool(row) and ids.may_store_fulltext(row[0])


def quote_limit(con: sqlite3.Connection, paper_key: str) -> int:
    """Longest verbatim quote kept for this paper: shorter when its licence forbids keeping the text."""
    return QUOTE_MAX_CHARS if paper_may_store_text(con, paper_key) else QUOTE_MAX_CHARS_NO_TEXT


# ---- sections ------------------------------------------------------------------------------------------

def add_section(con: sqlite3.Connection, paper_key: str, *, ord: int, kind: str, heading: str | None,
                text: str | None) -> tuple[int, bool]:
    """Insert one section (idempotent on (paper_key, ord)).  The text is stored only when the paper's
    licence allows (paper_may_store_text); char_len always records the original length.
    Returns (section_id, created)."""
    row = con.execute("SELECT section_id FROM sections WHERE paper_key=? AND ord=?", (paper_key, ord)).fetchone()
    if row:
        return row[0], False
    keep = text if (text and paper_may_store_text(con, paper_key)) else None
    cur = con.execute("INSERT INTO sections(paper_key, ord, kind, heading, text, char_len) VALUES (?,?,?,?,?,?)",
                      (paper_key, ord, kind, heading, keep, len(text or "")))
    return cur.lastrowid, True


# ---- atoms and hooks -----------------------------------------------------------------------------------

def atom_digest(paper_key: str, kind: str, statement: str, quote: str | None) -> str:
    return sha256_text("\x1f".join((paper_key, kind, statement, quote or "")))


def context_text(context) -> str:
    """Values of a context/evidence object, flattened and joined with ' ; ' (keys are not included)."""
    out: list[str] = []

    def walk(v):
        if v is None or v == "":
            return
        if isinstance(v, dict):
            for x in v.values():
                walk(x)
        elif isinstance(v, (list, tuple)):
            for x in v:
                walk(x)
        else:
            out.append(str(v))

    walk(context)
    return " ; ".join(out)


def ensure_hook(con: sqlite3.Connection, hook_key: str, label: str) -> None:
    row = con.execute("SELECT aliases_json FROM hooks WHERE hook_key=?", (hook_key,)).fetchone()
    if row is None:
        con.execute("INSERT INTO hooks(hook_key, label, aliases_json) VALUES (?,?,?)",
                    (hook_key, label, json.dumps([label], ensure_ascii=False)))
        return
    aliases = json.loads(row[0])
    if label not in aliases and len(aliases) < 50:
        aliases.append(label)
        con.execute("UPDATE hooks SET aliases_json=? WHERE hook_key=?", (json.dumps(aliases, ensure_ascii=False), hook_key))


def hook_key(hook_type: str, text) -> str | None:
    s = ids.slug(text)
    return f"{hook_type}:{s}" if s else None


def link_hook(con: sqlite3.Connection, atom_id: int, hook_type: str, text, role: str = "subject",
              *, key: str | None = None) -> str | None:
    """Attach a hook (created on first use).  key overrides the computed '<type>:<slug>' (parameter hooks)."""
    k = key or hook_key(hook_type, text)
    if not k:
        return None
    ensure_hook(con, k, str(text))
    con.execute("INSERT OR IGNORE INTO atom_hooks(atom_id, hook_key, role) VALUES (?,?,?)", (atom_id, k, role))
    return k


def insert_atom(con: sqlite3.Connection, *, paper_key: str, kind: str, statement: str, status: str, source: str,
                subject=None, relation=None, object=None, value=None, unit=None, context: dict | None = None,
                evidence: dict | None = None, quote: str | None = None, section_id: int | None = None,
                quote_start: int | None = None, quote_end: int | None = None,
                section_path: str | None = None) -> tuple[int, bool]:
    """Insert one atom (idempotent on atom_digest) and its atoms_fts row.  Returns (atom_id, created)."""
    limit = quote_limit(con, paper_key)
    if quote and len(quote) > limit:
        quote = quote[:limit]
    digest = atom_digest(paper_key, kind, statement, quote)
    row = con.execute("SELECT atom_id FROM atoms WHERE atom_sha256=?", (digest,)).fetchone()
    if row:
        return row[0], False
    cur = con.execute(
        "INSERT INTO atoms(paper_key, kind, statement, subject, relation, object, value, unit, context_json,"
        " evidence_json, quote, section_id, quote_start, quote_end, section_path, status, source, created_at,"
        " atom_sha256) VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
        (paper_key, kind, statement, subject, relation, object,
         None if value is None else str(value), unit,
         json.dumps(context, ensure_ascii=False, sort_keys=True) if context else None,
         json.dumps(evidence, ensure_ascii=False, sort_keys=True) if evidence else None,
         quote, section_id, quote_start, quote_end, section_path, status, source, now_iso(), digest))
    atom_id = cur.lastrowid
    con.execute("INSERT INTO atoms_fts(rowid, statement, quote, context_text) VALUES (?,?,?,?)",
                (atom_id, statement, quote or "", context_text(context)))
    return atom_id, True


# ---- runs ----------------------------------------------------------------------------------------------

def start_run(con: sqlite3.Connection, job: str, note: str | None = None) -> int:
    cur = con.execute("INSERT INTO runs(job, started_at, note) VALUES (?,?,?)", (job, now_iso(), note))
    con.commit()
    return cur.lastrowid


def finish_run(con: sqlite3.Connection, run_id: int, status: str, counts: dict | None = None,
               note: str | None = None) -> None:
    con.execute("UPDATE runs SET finished_at=?, status=?, counts_json=?, note=COALESCE(?, note) WHERE run_id=?",
                (now_iso(), status, json.dumps(counts or {}, ensure_ascii=False, sort_keys=True), note, run_id))
    con.commit()
