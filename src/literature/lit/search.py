"""Read-only queries across the local literature libraries."""

import json
import os
import re
import time
from collections import defaultdict
from pathlib import Path
from threading import Lock

from . import db, embed, ids, vectors


NOTE = "Published values are study-specific observations to cite, not defaults."
_DEFAULT_EMBEDDER = object()
_KINDS = ("atom", "chunk")
_PAPER_FIELDS = ("paper_key", "pmid", "pmcid", "doi", "title", "journal", "year", "license_class")
_SOURCE_TABLES = {
    "pipeline": ("extracted_pipelines", "pipeline_id"),
    "canonical": ("canonical_pipelines", "canon_id"),
}


def literature_root():
    return Path(os.environ.get("LIT_ROOT", "~/literature")).expanduser()


class Libraries:
    def __init__(self, libs_dir, names=db.LIBRARIES, embedder=_DEFAULT_EMBEDDER,
                 model=embed.DEFAULT_MODEL, index_factory=vectors.VectorIndex):
        self.connections = {}
        self.paths = {}
        self.missing = []
        self.model = model
        self.index_factory = index_factory
        self._indexes = {}
        self._index_lock = Lock()
        self.embedding_error = None
        try:
            self.embedder = embed.get_embedder() if embedder is _DEFAULT_EMBEDDER else embedder
        except Exception as exc:
            self.embedder = None
            self.embedding_error = _exception_reason(exc)

        try:
            for name in names:
                path = Path(libs_dir) / f"{name}.sqlite"
                if path.is_file():
                    self.connections[name] = db.open_library(path, readonly=True)
                    self.paths[name] = path
                else:
                    self.missing.append(name)
        except Exception:
            self.close()
            raise

    def __enter__(self):
        return self

    def __exit__(self, *_exc):
        self.close()

    def close(self):
        for con in self.connections.values():
            con.close()
        self.connections.clear()
        self._indexes.clear()

    def select(self, library):
        if library is None or library == "all":
            return self.connections
        if library not in self.connections:
            raise ValueError(f"unknown library: {library}")
        return {library: self.connections[library]}

    def topk(self, name, query_vec, kinds):
        with self._index_lock:
            state = self._indexes.get(name)
            if state is None:
                index = self.index_factory(self.paths[name], self.model)
                self._indexes[name] = (index, time.monotonic(), None)
            else:
                index, last_refresh, refresh_error = state
                if time.monotonic() - last_refresh >= 60:
                    refresh_error = None
                    try:
                        index.refresh()
                    except Exception as exc:
                        refresh_error = _exception_reason(exc)
                        raise
                    finally:
                        self._indexes[name] = (index, time.monotonic(), refresh_error)
                elif refresh_error is not None:
                    raise RuntimeError(refresh_error)
            return index.topk(query_vec, 50, kinds)


def _exception_reason(exc):
    return str(exc) or type(exc).__name__


def log_query(tool, query, library, module, hits, papers=(), n_match=None):
    """One line per query.  `papers` = distinct paper_keys the caller showed (10 kept, all counted): the
    extractor moves those papers up its queue.  `n_match` = papers containing every key term of the query
    (None when unknown): the crawler turns queries with fewer than 3 into watches."""
    try:
        path = literature_root() / "logs" / "queries.jsonl"
        path.parent.mkdir(parents=True, exist_ok=True)
        papers = list(dict.fromkeys(papers))
        entry = dict(ts=db.now_iso(), tool=tool, query=query, library=library, module=module, hits=hits,
                     n_papers=len(papers), papers=papers[:10], n_match=n_match)
        with path.open("a", encoding="utf-8") as handle:
            handle.write(json.dumps(entry, ensure_ascii=False) + "\n")
    except (OSError, ValueError, RuntimeError):
        pass


def _fts_query(query):
    words = dict.fromkeys(word.lower() for word in re.findall(r"\w+", query) if len(word) > 1)
    return " OR ".join(f'"{word}"' for word in list(words)[:12])


def _owner_filter(kind, section, module_hook):
    clauses, params = [], []
    if kind == "chunk" and section is not None:
        clauses.append("owner.section_id IN (SELECT section_id FROM sections WHERE kind=?)")
        params.append(section)
    if module_hook is not None:
        if kind == "atom":
            clauses.append("owner.atom_id IN (SELECT atom_id FROM atom_hooks WHERE hook_key=?)")
        else:
            clauses.append("owner.paper_key IN (SELECT a.paper_key FROM atoms a "
                           "JOIN atom_hooks h ON a.atom_id=h.atom_id WHERE h.hook_key=?)")
        params.append(module_hook)
    return "".join(f" AND {clause}" for clause in clauses), params


def _vector_candidates(libs, selected, query, kinds, section, module_hook):
    if libs.embedding_error is not None:
        return [], f"unavailable: {libs.embedding_error}"
    if libs.embedder is None or not selected:
        return [], "off"
    try:
        vec = libs.embedder.embed([query])[0]
        raw = {name: [(kind, int(owner_id)) for kind, owner_id, _ in libs.topk(name, vec, kinds)
                      if kind in kinds] for name in selected}
    except Exception as exc:
        return [], f"unavailable: {_exception_reason(exc)}"

    candidates = []
    for name, con in selected.items():
        eligible = set()
        for kind in kinds:
            owner_ids = [owner_id for owner_kind, owner_id in raw[name] if owner_kind == kind]
            if not owner_ids:
                continue
            placeholders = ",".join("?" for _ in owner_ids)
            where, params = _owner_filter(kind, section, module_hook)
            rows = con.execute(f"SELECT owner.{kind}_id FROM {kind}s owner "
                               f"WHERE owner.{kind}_id IN ({placeholders}){where}", (*owner_ids, *params))
            eligible.update((kind, row[0]) for row in rows)
        candidates.append([(name, kind, owner_id) for kind, owner_id in raw[name]
                           if (kind, owner_id) in eligible])
    return candidates, "ok"


def search(libs, query, *, library=None, kind="any", section=None, module=None, limit=10, offset=0):
    total, papers, n_match = 0, [], None
    try:
        try:
            selected = libs.select(library)
        except ValueError as exc:
            return {"error": str(exc)}
        if kind not in (*_KINDS, "any"):
            return {"error": f"unknown search kind: {kind}"}
        kinds = _KINDS if kind == "any" else (kind,)
        module_hook = (db.hook_key("module", module) or "module:") if module is not None else None
        fts = _fts_query(query)
        lists = []
        if fts:
            for name, con in selected.items():
                for owner_kind in kinds:
                    table = f"{owner_kind}s_fts"
                    where, params = _owner_filter(owner_kind, section, module_hook)
                    rows = con.execute(
                        f"SELECT {table}.rowid FROM {table} JOIN {owner_kind}s owner "
                        f"ON owner.{owner_kind}_id={table}.rowid WHERE {table} MATCH ?{where} "
                        f"ORDER BY bm25({table}), {table}.rowid LIMIT 50", (fts, *params),
                    )
                    lists.append([(name, owner_kind, row[0]) for row in rows])

        vector_lists, vector_search = _vector_candidates(libs, selected, query, kinds, section, module_hook)
        scores = defaultdict(float)
        for candidates in lists + vector_lists:
            for rank, candidate in enumerate(dict.fromkeys(candidates), start=1):
                scores[candidate] += 1 / (60 + rank)
        ranked = sorted(scores, key=lambda candidate: (-scores[candidate], *candidate))
        total = len(ranked)
        offset = max(0, offset)
        end = offset + limit
        results = [_search_result(selected[name], name, owner_kind, owner_id, scores[name, owner_kind, owner_id])
                   for name, owner_kind, owner_id in ranked[offset:end]]
        papers = [result["paper"]["paper_key"] for result in results]
        n_match = _papers_matching_all(selected, query)
        return dict(query=query, library=library, kind=kind, total=total, offset=offset,
                    next_offset=end if end < total else None, results=results,
                    vector_search=vector_search, note=NOTE)
    finally:
        log_query("reference_search", query, library, module, total, papers, n_match=n_match)


def _papers_matching_all(selected, query, cap=50):
    """How many papers have one passage or evidence item containing every key term of the query
    (lit.ids.content_words), counted up to `cap`; None when the query has no key terms (e.g. Chinese only).
    Vector search always returns neighbours, so this is the measure of "the library can answer this"."""
    words = ids.content_words(query)
    if not words:
        return None
    match = " AND ".join(f'"{w}"' for w in words)
    found = set()
    for con in selected.values():
        for table, owner in (("chunks_fts", "chunks"), ("atoms_fts", "atoms")):
            key = "chunk_id" if owner == "chunks" else "atom_id"
            rows = con.execute(f"SELECT DISTINCT o.paper_key FROM {table} JOIN {owner} o ON o.{key}={table}.rowid "
                               f"WHERE {table} MATCH ? LIMIT ?", (match, cap))
            found.update(row[0] for row in rows)
            if len(found) >= cap:
                return cap
    return len(found)


def _hooks(con, atom_id):
    return [row[0] for row in con.execute(
        "SELECT DISTINCT hook_key FROM atom_hooks WHERE atom_id=? ORDER BY hook_key", (atom_id,))]


def _section(con, section_id):
    return dict(con.execute("SELECT kind, heading FROM sections WHERE section_id=?", (section_id,)).fetchone())


def _search_result(con, name, kind, owner_id, score):
    owner = con.execute(f"SELECT * FROM {kind}s WHERE {kind}_id=?", (owner_id,)).fetchone()
    paper = con.execute("SELECT * FROM papers WHERE paper_key=?", (owner["paper_key"],)).fetchone()
    result = dict(library=name, type=kind, id=owner_id, score=score,
                  paper={field: paper[field] for field in _PAPER_FIELDS})
    section_id = owner["section_id"]
    if kind == "chunk":
        result.update(section=_section(con, section_id), text=owner["text"][:600])
    else:
        quote = owner["quote"]
        result.update(section=_section(con, section_id) if section_id is not None else {"path": owner["section_path"]},
                      text=quote[:600] if quote is not None else None, statement=owner["statement"],
                      status=owner["status"], hooks=_hooks(con, owner_id))
    return result


def table_exists(con, name):
    return con.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name=?", (name,)).fetchone() is not None


def _decoded_row(row):
    return {key: json.loads(value) if key.endswith("_json") and value is not None else value
            for key, value in dict(row).items()}


def _paper_record(con, name, record_id, offset, limit):
    paper = con.execute("SELECT * FROM papers WHERE paper_key=?", (record_id,)).fetchone()
    if paper is None:
        # A bare number is first interpreted as a PMID. Explicit PMC prefixes resolve as PMCIDs.
        key = db.find_paper(con, pmid=record_id) or db.find_paper(con, doi=record_id, pmcid=record_id)
        if key is None:
            return None
        paper = con.execute("SELECT * FROM papers WHERE paper_key=?", (key,)).fetchone()
    key = paper["paper_key"]
    identifiers = [dict(row) for row in con.execute(
        "SELECT id_type, id_value FROM paper_ids WHERE paper_key=? ORDER BY id_type, id_value", (key,))]
    sections = [dict(row, has_text=bool(row["has_text"])) for row in con.execute(
        "SELECT section_id, kind, heading, char_len, text IS NOT NULL AS has_text "
        "FROM sections WHERE paper_key=? ORDER BY ord", (key,))]
    atoms = [dict(row, hooks=_hooks(con, row["atom_id"])) for row in con.execute(
        "SELECT * FROM atoms WHERE paper_key=? ORDER BY atom_id LIMIT ? OFFSET ?", (key, limit + 1, offset))]
    return dict(library=name, paper=dict(paper), ids=identifiers, sections=sections, atoms=atoms[:limit],
                offset=offset, next_offset=offset + limit if len(atoms) > limit else None)


def get_record(libs, record_type, record_id, *, library=None, offset=0, limit=10):
    try:
        selected = libs.select(library)
    except ValueError as exc:
        return {"error": str(exc)}
    if record_type == "paper":
        for name, con in selected.items():
            record = _paper_record(con, name, record_id, max(0, offset), limit)
            if record is not None:
                return record
    elif record_type in _KINDS:
        if library is None or library == "all":
            return {"error": f"library is required for {record_type} records"}
        con = selected[library]
        row = con.execute(f"SELECT * FROM {record_type}s WHERE {record_type}_id=?", (record_id,)).fetchone()
        if row is not None:
            paper = con.execute("SELECT * FROM papers WHERE paper_key=?", (row["paper_key"],)).fetchone()
            if record_type == "atom":
                return dict(library=library, atom=dict(row, hooks=_hooks(con, row["atom_id"])), paper=dict(paper))
            section = con.execute("SELECT * FROM sections WHERE section_id=?", (row["section_id"],)).fetchone()
            return dict(library=library, chunk=dict(row), paper=dict(paper), section=dict(section))
    elif record_type in _SOURCE_TABLES:
        con = selected.get("omics")
        table, key = _SOURCE_TABLES[record_type]
        if con is not None and table_exists(con, table):
            row = con.execute(f"SELECT * FROM {table} WHERE {key}=?", (record_id,)).fetchone()
            if row is not None:
                return _decoded_row(row)
    else:
        return {"error": f"unknown record type: {record_type}"}
    return {"error": f"{record_type} record not found: {record_id}"}


def status(libs):
    libraries = {}
    for name, con in libs.connections.items():
        counts = dict(con.execute("""SELECT
            (SELECT count(*) FROM papers) AS papers,
            (SELECT count(DISTINCT paper_key) FROM sections WHERE text IS NOT NULL) AS papers_with_text,
            (SELECT count(*) FROM sections) AS sections,
            (SELECT count(*) FROM chunks) AS chunks,
            (SELECT count(*) FROM atoms) AS atoms,
            (SELECT count(*) FROM atoms WHERE status='verified') AS atoms_verified,
            (SELECT count(*) FROM hooks) AS hooks
        """).fetchone())
        vector_counts = dict.fromkeys(("atom", "chunk", "paper"), 0)
        vector_counts.update(con.execute(
            "SELECT owner_kind, count(*) FROM vectors WHERE model=? GROUP BY owner_kind", (libs.model,)))
        coverage = {kind: n / counts[kind + "s"] if counts[kind + "s"] else 0.0
                    for kind, n in vector_counts.items()}
        runs = {row["job"]: dict(started_at=row["started_at"], finished_at=row["finished_at"],
                                 status=row["status"], counts=json.loads(row["counts_json"] or "{}"))
                for row in con.execute("SELECT * FROM runs WHERE run_id IN (SELECT max(run_id) FROM runs GROUP BY job)")}
        libraries[name] = dict(path=str(libs.paths[name]), **counts, vectors=vector_counts,
                               vector_coverage=coverage, last_runs=runs)
    return dict(libraries=libraries, missing=list(libs.missing), embed_model=libs.model)


def signals(libs, *, topic="", library=None, kind=None, limit=20):
    try:
        selected = libs.select(library)
    except ValueError as exc:
        return {"error": str(exc)}
    clauses, params = [], []
    if topic:
        fts = _fts_query(topic)
        if not fts:
            return []
        clauses.append("s.atom_id IN (SELECT rowid FROM atoms_fts WHERE atoms_fts MATCH ?)")
        params.append(f"{{statement quote}} : ({fts})")
    if kind is not None:
        clauses.append("s.kind=?")
        params.append(kind)
    where = " WHERE " + " AND ".join(clauses) if clauses else ""
    results = []
    for name, con in selected.items():
        for row in con.execute("SELECT s.* FROM signals s" + where +
                               " ORDER BY s.created_at DESC, s.signal_id DESC LIMIT ?", (*params, limit)):
            atom = con.execute("SELECT * FROM atoms WHERE atom_id=?", (row["atom_id"],)).fetchone()
            paper = con.execute("SELECT * FROM papers WHERE paper_key=?", (atom["paper_key"],)).fetchone()
            results.append(dict(row, library=name, atom=dict(atom), paper=dict(paper)))
    results.sort(key=lambda row: (row["created_at"], row["signal_id"], row["library"]), reverse=True)
    return results[:limit]
