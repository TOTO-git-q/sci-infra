"""Compile the read-only literature terrain (state/corpus.<version>.db) from snapshots of the three GT103 libraries.

    python build_corpus.py assemble  [--staging DIR] [--state DIR] [--fresh-ids]     # minutes: merge the libraries, no model
    python build_corpus.py abstracts [--state DIR]                     # seconds: (re)load state/abstracts into the assembled file
    python build_corpus.py embed     [--state DIR] [--workers 3]       # resumable: stop it any time, run it again
    python build_corpus.py finish    [--state DIR] [--allow-shrink]      # pack vectors, verify, publish a new version
    python build_corpus.py status    [--state DIR]

What goes in, losslessly: papers (merged across libraries by identity, every library's own row kept), their
identifiers, sections, chunks (+ full-text index), evidence items (+ index, their verified/legacy status), hooks and
their links, the omics pipelines, the collision signals, the vaccine knowledge tables.
What stays out: the crawler's run state (watch, crawl_seen, extractions, runs) and the bge-m3 vectors.

Vectors (this machine's model only, one text per inference, see labev/embed.py):
  topic    one per paper, from its title and abstract          - absent when the paper has neither
           (the abstract a library holds; else the one a public index had, see abstract_fill)
  methods  one per paper, the mean of up to 6 of its methods chunks spread over the section - absent without one
  atom     one per evidence item
Nothing is filled in for a paper that lacks the material; the coverage is stored and reported instead.
Every vector is cached by the digest of the exact text it was computed from, so a rebuild recomputes only what
changed and an interrupted run loses nothing.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import sqlite3
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from labev import embed  # noqa: E402
from labev.corpus import MANIFEST, build_matrices, current_path  # noqa: E402
from labev.store import norm_id  # noqa: E402

LIBS = ("omics", "vaccine", "clinical")      # the order the original service pooled them in
BUILDER = "build_corpus/2"
PENDING_TITLE = re.compile(r"^PMID \d+ \(corpus metadata pending\)$")
METHODS_CHUNKS = 6

# Statements every paper carries and no paper's method consists of.  The libraries file them under "methods"; a
# methods vector made of them would say nothing about how the work was done, so they are left out of the text that
# vector is computed from (they stay in the terrain and in full-text search).  Judged by headings only: the last part
# of the section heading, and the heading lines inside a chunk.
STATEMENT = re.compile(
    r"(?i)\b(?:data|code|materials?|software|resources?)\s+(?:and\s+\w+\s+)?(?:availability|sharing|access(?:ibility)?)\b"
    r"|\bavailability\s+of\s+(?:data|code|materials|supporting)|^notes?\s*\(|^lead\s+contact\b"
    r"|\bsupplement(?:ary|al)\s+(?:data|materials?|information|files?|figures?|tables?)\b|^supplement(?:ary|al)$"
    r"|\bsupporting\s+information\b"
    # ethics and consent only when the heading is about nothing else ("Animals and ethics statement" is methods)
    r"|^ethic(?:s|al)(?:\s+(?:approval|statements?|committee|standards|considerations?|declarations?|review|"
    r"clearance|oversight))?(?:\s+and\s+(?:informed\s+)?consent(?:\s+to\s+participate)?)?$"
    r"|^compliance\s+with\s+ethical\s+standards$|^study\s+approval$|^(?:informed\s+|patient\s+)?consent(?:\s+(?:to|for)\s+(?:participate|publication))?$"
    r"|\b(?:conflicts?|competing|declarations?)\s+of\s+(?:competing\s+)?interests?\b|\bcompeting\s+interests?\b"
    r"|\bauthors?['’]?s?\s+contributions?\b|\bcredit\s+author|^funding\b|\backnowledg|^abbreviations?\b|^disclosures?\b"
    r"|\bpublisher['’]?s?\s+note|\breporting\s+summary\b")


def _is_statement(heading: str | None) -> bool:
    """A heading is often a path ("Methods > Resource availability > Lead contact"): any part of it may say so."""
    return any(STATEMENT.search(part.strip().strip("★*_ ")) for part in (heading or "").lstrip("# ").split(">"))


def methods_text(section_heading: str | None, text: str) -> str:
    """The part of a methods chunk that is about method: the chunk without the blocks headed as publication
    statements.  A chunk is markdown; a block runs from one heading line to the next.  Text before the first heading
    line belongs to the section the chunk sits in.  '' when nothing is left."""
    keep, head, body = [], None, []

    def close():
        said = "\n".join(body).strip().strip("-").strip()
        if said and not _is_statement(section_heading if head is None else head):
            keep.append(((head + "\n\n") if head else "") + said)

    for line in (text or "").splitlines():
        if re.match(r"\s*#{1,6}\s+\S", line):
            close()
            head, body = line.strip(), []
        else:
            body.append(line)
    close()
    return "\n\n".join(keep)


LICENSE_RANK = {"cc-open": 0, "cc-restricted": 1, "free-to-read": 2, "unknown": 3}

# which chunks a paper's methods vector was computed from, and how much of each (statements left out)
PARTS_TABLE = """
CREATE TABLE IF NOT EXISTS paper_vec_parts(paper_id INTEGER NOT NULL, axis TEXT NOT NULL, ord INTEGER NOT NULL,
  chunk_id INTEGER NOT NULL, digest TEXT NOT NULL, chars INTEGER NOT NULL, PRIMARY KEY(paper_id, axis, ord));
"""

# Abstracts no library holds, taken from public indexes by tools/fetch_abstracts.py.  They are kept apart from
# `sections`, which stays exactly what the libraries hold: a reader of the terrain can always tell library text
# from text that was fetched to describe a paper.
ABSTRACT_FILL = """
CREATE TABLE IF NOT EXISTS abstract_fill(paper_id INTEGER PRIMARY KEY, text TEXT NOT NULL, source TEXT NOT NULL,
  matched_by TEXT NOT NULL, fetched_at TEXT, sha256 TEXT NOT NULL);
"""
SCHEMA = """
CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT NOT NULL);
CREATE TABLE papers(
  paper_id INTEGER PRIMARY KEY, paper_key TEXT NOT NULL UNIQUE, doi TEXT, pmid TEXT, pmcid TEXT, title TEXT,
  journal TEXT, year INTEGER, pub_date TEXT, license_class TEXT NOT NULL, libs TEXT NOT NULL, origins TEXT NOT NULL);
CREATE TABLE paper_sources(      -- each library's own row for the paper, as it was
  paper_id INTEGER NOT NULL, lib TEXT NOT NULL, paper_key TEXT NOT NULL, doi TEXT, pmid TEXT, pmcid TEXT, title TEXT,
  journal TEXT, year INTEGER, pub_date TEXT, license_url TEXT, license_class TEXT, fulltext_relpath TEXT,
  fulltext_sha256 TEXT, origin TEXT, added_at TEXT, extra_json TEXT, PRIMARY KEY(lib, paper_key));
CREATE INDEX paper_sources_paper ON paper_sources(paper_id);
CREATE TABLE paper_ids(id_type TEXT NOT NULL, id_value TEXT NOT NULL, paper_id INTEGER NOT NULL, PRIMARY KEY(id_type, id_value));
CREATE INDEX paper_ids_paper ON paper_ids(paper_id);
CREATE TABLE identity_conflicts(detail TEXT NOT NULL);
CREATE TABLE sections(
  section_id INTEGER PRIMARY KEY, paper_id INTEGER NOT NULL, lib TEXT NOT NULL, src_section_id INTEGER NOT NULL,
  ord INTEGER NOT NULL, kind TEXT NOT NULL, heading TEXT, text TEXT, char_len INTEGER NOT NULL, UNIQUE(lib, src_section_id));
CREATE INDEX sections_paper ON sections(paper_id, kind);
CREATE TABLE chunks(
  chunk_id INTEGER PRIMARY KEY, paper_id INTEGER NOT NULL, lib TEXT NOT NULL, src_chunk_id INTEGER NOT NULL,
  section_id INTEGER NOT NULL, ord INTEGER NOT NULL, text TEXT NOT NULL, char_start INTEGER NOT NULL,
  char_end INTEGER NOT NULL, text_sha256 TEXT NOT NULL, dup_of INTEGER, UNIQUE(lib, src_chunk_id));
CREATE INDEX chunks_paper ON chunks(paper_id);
CREATE INDEX chunks_section ON chunks(section_id, ord);
CREATE VIRTUAL TABLE chunks_fts USING fts5(text, content='chunks', content_rowid='chunk_id', tokenize='porter unicode61');
CREATE TABLE atoms(
  atom_id INTEGER PRIMARY KEY, paper_id INTEGER NOT NULL, lib TEXT NOT NULL, src_atom_id INTEGER NOT NULL,
  paper_key TEXT NOT NULL, kind TEXT NOT NULL, statement TEXT NOT NULL, subject TEXT, relation TEXT, object TEXT,
  value TEXT, unit TEXT, context_json TEXT, evidence_json TEXT, quote TEXT, section_id INTEGER, quote_start INTEGER,
  quote_end INTEGER, section_path TEXT, status TEXT NOT NULL, source TEXT NOT NULL, created_at TEXT NOT NULL,
  atom_sha256 TEXT NOT NULL, UNIQUE(lib, src_atom_id));
CREATE INDEX atoms_paper ON atoms(paper_id);
CREATE INDEX atoms_kind_rel ON atoms(kind, relation);
CREATE INDEX atoms_subject ON atoms(relation, subject);
CREATE VIRTUAL TABLE atoms_fts USING fts5(statement, quote, context_text, tokenize='porter unicode61');
CREATE TABLE hooks(lib TEXT NOT NULL, hook_key TEXT NOT NULL, label TEXT NOT NULL, aliases_json TEXT NOT NULL, PRIMARY KEY(lib, hook_key));
CREATE TABLE atom_hooks(atom_id INTEGER NOT NULL, hook_key TEXT NOT NULL, role TEXT NOT NULL, PRIMARY KEY(atom_id, hook_key, role));
CREATE INDEX atom_hooks_hook ON atom_hooks(hook_key);
CREATE TABLE signals(
  signal_id INTEGER PRIMARY KEY, lib TEXT NOT NULL, src_signal_id INTEGER NOT NULL, kind TEXT NOT NULL, hook_key TEXT,
  atom_id INTEGER NOT NULL, other_atom_id INTEGER, detail_json TEXT, created_at TEXT NOT NULL, UNIQUE(lib, src_signal_id));
CREATE INDEX signals_atom ON signals(atom_id);
CREATE INDEX signals_hook ON signals(hook_key);
CREATE TABLE paper_vec(paper_id INTEGER NOT NULL, axis TEXT NOT NULL, digest TEXT NOT NULL, parts INTEGER NOT NULL,
  parts_available INTEGER NOT NULL, v BLOB NOT NULL, PRIMARY KEY(paper_id, axis));
CREATE TABLE atom_vec(atom_id INTEGER PRIMARY KEY, digest TEXT NOT NULL, v BLOB NOT NULL);
CREATE TABLE embedding_profile(id TEXT PRIMARY KEY, spec_json TEXT NOT NULL);
""" + ABSTRACT_FILL + """
""" + PARTS_TABLE


def log(msg: str) -> None:
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def sha_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def cache_db(state: Path) -> sqlite3.Connection:
    c = sqlite3.connect(state / "build" / "vectors.cache.db", timeout=60)
    c.execute("PRAGMA journal_mode=WAL")
    c.execute("CREATE TABLE IF NOT EXISTS vec(profile TEXT NOT NULL, digest TEXT NOT NULL, v BLOB NOT NULL, PRIMARY KEY(profile, digest))")
    return c


# ---------------------------------------------------------------- assemble
class Groups:
    """Union-find over (library, paper_key)."""

    def __init__(self):
        self.parent: dict = {}

    def find(self, x):
        self.parent.setdefault(x, x)
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.parent[max(ra, rb)] = min(ra, rb)


def _manifest(state: Path) -> dict:
    path = state / MANIFEST
    return json.loads(path.read_bytes()) if path.is_file() else {}


def assemble(staging: Path, state: Path, prev: Path | None = None, fresh_ids: bool = False) -> None:
    if fresh_ids:
        prev = None
    elif prev is None:
        name = _manifest(state).get("file")
        if name:
            prev = state / name

    build = state / "build"
    build.mkdir(parents=True, exist_ok=True)
    work = build / "corpus.work.db"
    for p in (work, Path(str(work) + "-wal"), Path(str(work) + "-shm")):
        if p.exists():
            p.unlink()
    src = {lib: staging / f"{lib}.sqlite" for lib in LIBS}
    for lib, p in src.items():
        if not p.is_file():
            raise SystemExit(f"missing snapshot: {p}")
    log("hashing snapshots")
    snap = {lib: {"sha256": sha_file(p), "bytes": p.stat().st_size} for lib, p in src.items()}
    c = sqlite3.connect(f"file:{work.as_posix()}", uri=True)     # uri=True so the snapshots can be attached read-only
    c.row_factory = sqlite3.Row
    c.execute("PRAGMA journal_mode=OFF")
    c.execute("PRAGMA synchronous=OFF")
    c.executescript(SCHEMA)
    for lib, p in src.items():
        c.execute(f"ATTACH DATABASE 'file:{p.as_posix()}?mode=ro' AS {lib}")

    old_sources, old_ids = {}, {}
    carry = {"from_version": None}
    tables = ("papers", "sections", "chunks", "atoms", "signals")
    maxima = dict.fromkeys(tables, 0)
    totals = dict.fromkeys(tables, 0)
    if prev is not None:
        c.execute("ATTACH DATABASE ? AS prev", (prev.resolve().as_uri() + "?mode=ro",))
        carry["from_version"] = dict(c.execute("SELECT key, value FROM prev.meta")).get("corpus_version")
        for table in tables:
            col = table[:-1] + "_id"
            maxima[table], totals[table] = c.execute(
                f"SELECT coalesce(max({col}), 0), count(*) FROM prev.{table}").fetchone()
        old_sources = {(lib, key): pid for lib, key, pid in c.execute(
            "SELECT lib, paper_key, paper_id FROM prev.paper_sources")}
        old_ids = {(k, v): pid for k, v, pid in c.execute("SELECT id_type, id_value, paper_id FROM prev.paper_ids")}

    # ---- which rows are the same paper
    log("resolving paper identity across libraries")
    rows, ids_of = {}, {}
    g = Groups()
    owner: dict[tuple[str, str], tuple[str, str]] = {}
    for lib in LIBS:
        for r in c.execute(f"SELECT * FROM {lib}.papers"):
            node = (lib, r["paper_key"])
            rows[node] = dict(r)
            ids_of[node] = {}
            g.find(node)
            for k in ("doi", "pmid", "pmcid"):
                v = norm_id(k, r[k])
                if v:
                    ids_of[node].setdefault(k, set()).add(v)
        for r in c.execute(f"SELECT id_type, id_value, paper_key FROM {lib}.paper_ids"):
            node = (lib, r["paper_key"])
            v = norm_id(r["id_type"], r["id_value"])
            if v and node in ids_of:
                ids_of[node].setdefault(r["id_type"], set()).add(v)
    for node, ids in ids_of.items():
        for k, vals in ids.items():
            for v in vals:
                if (k, v) in owner:
                    g.union(owner[(k, v)], node)
                else:
                    owner[(k, v)] = node
    members: dict = {}
    for node in rows:
        members.setdefault(g.find(node), []).append(node)
    conflicts = []
    final_groups = []
    for root, nodes in members.items():
        bad = None
        for i, a in enumerate(nodes):
            for b in nodes[i + 1:]:
                if a[0] == b[0]:
                    continue        # two rows of one library joined through a third: that library keeps them apart
                for k in ("doi", "pmid", "pmcid"):
                    va, vb = ids_of[a].get(k, set()), ids_of[b].get(k, set())
                    if va and vb and not (va & vb):
                        bad = (a, b, k, sorted(va), sorted(vb))
        same_lib = len({n[0] for n in nodes}) < len(nodes)
        if bad or same_lib:
            conflicts.append({"nodes": [list(n) for n in nodes],
                              "why": "two rows of one library" if same_lib and not bad else
                                     f"{bad[2]} differs: {bad[3]} vs {bad[4]}"})
            final_groups += [[n] for n in nodes]      # never merged on doubtful identity
        else:
            final_groups.append(nodes)
    final_groups.sort(key=lambda ns: min((LIBS.index(n[0]), n[1]) for n in ns))
    paper_id_of: dict = {}
    used_keys: set[str] = set()
    claimed = set()
    next_pid = maxima["papers"] + 1
    for nodes in final_groups:
        allids: dict[str, set] = {}
        for n in nodes:
            for k, vals in ids_of[n].items():
                allids.setdefault(k, set()).update(vals)
        candidates = {old_sources[n] for n in nodes if n in old_sources}
        candidates.update(old_ids[k, v] for k, vals in allids.items() for v in vals if (k, v) in old_ids)
        candidates.difference_update(claimed)
        if len(candidates) == 1:
            pid = candidates.pop()
            claimed.add(pid)
        else:
            pid = next_pid
            next_pid += 1
        for n in nodes:
            paper_id_of[n] = pid
        pmcid = min(allids.get("pmcid", [""]), default="") or None
        pmid = min(allids.get("pmid", [""]), key=lambda x: (len(x), x), default="") or None
        doi = min(allids.get("doi", [""]), default="") or None
        key = f"pmcid:{pmcid}" if pmcid else f"pmid:{pmid}" if pmid else f"doi:{doi}" if doi else f"{nodes[0][0]}:{nodes[0][1]}"
        if key in used_keys:
            key = f"{key}#{pid}"
        used_keys.add(key)
        rs = [rows[n] for n in sorted(nodes, key=lambda n: LIBS.index(n[0]))]
        title = max((r["title"] or "" for r in rs), key=len) or None
        first = lambda f: next((r[f] for r in sorted(rs, key=lambda r: LIBS.index(r_lib(r, nodes, rows)) * -1) if r[f] not in (None, "")), None)  # noqa: E731
        lic = min((r["license_class"] or "unknown" for r in rs), key=lambda x: LICENSE_RANK.get(x, 9))
        c.execute("INSERT INTO papers VALUES(?,?,?,?,?,?,?,?,?,?,?,?)",
                  (pid, key, doi, pmid, pmcid, title, first("journal"), first("year"), first("pub_date"), lic,
                   json.dumps(sorted({n[0] for n in nodes}, key=LIBS.index)),
                   json.dumps({n[0]: rows[n]["origin"] for n in nodes}, ensure_ascii=False)))
        for n in nodes:
            r = rows[n]
            c.execute("INSERT INTO paper_sources VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                      (pid, n[0], r["paper_key"], r["doi"], r["pmid"], r["pmcid"], r["title"], r["journal"], r["year"],
                       r["pub_date"], r["license_url"], r["license_class"], r["fulltext_relpath"], r["fulltext_sha256"],
                       r["origin"], r["added_at"], r["extra_json"]))
        for k, vals in allids.items():
            for v in vals:
                c.execute("INSERT OR IGNORE INTO paper_ids VALUES(?,?,?)", (k, v, pid))
    for x in conflicts:
        c.execute("INSERT INTO identity_conflicts VALUES(?)", (json.dumps(x, ensure_ascii=False),))
    c.execute("CREATE TEMP TABLE pmap(lib TEXT, paper_key TEXT, paper_id INTEGER, PRIMARY KEY(lib, paper_key))")
    c.executemany("INSERT INTO pmap VALUES(?,?,?)", [(n[0], n[1], pid) for n, pid in paper_id_of.items()])
    log(f"papers: {len(rows)} library rows -> {len(final_groups)} papers ({len(conflicts)} doubtful groups kept apart)")

    if prev is not None:
        # the previous terrain has no index on (lib, src id): copy the id maps into indexed temp tables so every
        # lookup below is an index probe, whatever the planner would have done with 50,000-row joins
        for table in ("sections", "chunks", "atoms", "signals"):
            col = table[:-1] + "_id"
            owner = "atom_id" if table == "signals" else "paper_id"
            c.execute(f"CREATE TEMP TABLE old_{table} AS SELECT lib, src_{col} AS src, {col} AS id, {owner} AS owner "
                      f"FROM prev.{table}")
            c.execute(f"CREATE INDEX temp.old_{table}_i ON old_{table}(lib, src)")

    def row_ids(table, lib, source, paper):
        """Reuse an indexed source match on the same paper. Count only unmatched rows toward the next id."""
        if prev is None:
            return "NULL", ""
        col = table[:-1] + "_id"
        high = c.execute(f"SELECT max({col}) FROM {table}").fetchone()[0] or 0
        base = max(high, maxima[table])
        owner = "old.owner"
        if table == "signals":
            owner = "(SELECT a.paper_id FROM prev.atoms a WHERE a.atom_id=old.owner)"
        join = (f"LEFT JOIN old_{table} old ON old.lib='{lib}' AND old.src={source}.{col} "
                f"AND {owner}={paper}.paper_id")
        value = f"coalesce(old.id, {base} + sum(old.id IS NULL) OVER (ORDER BY {source}.{col}))"
        return value, join

    # Insert parents with their final ids before resolving any child links.
    for lib in LIBS:
        value, join = row_ids("sections", lib, "s", "m")
        c.execute(f"INSERT INTO sections(section_id, paper_id, lib, src_section_id, ord, kind, heading, text, char_len) "
                  f"SELECT {value}, m.paper_id, '{lib}', s.section_id, s.ord, s.kind, s.heading, s.text, s.char_len "
                  f"FROM {lib}.sections s JOIN pmap m ON m.lib='{lib}' AND m.paper_key=s.paper_key {join} ORDER BY s.section_id")
    log(f"sections: {c.execute('SELECT count(*) FROM sections').fetchone()[0]}")
    for lib in LIBS:
        value, join = row_ids("chunks", lib, "k", "m")
        c.execute(f"INSERT INTO chunks(chunk_id, paper_id, lib, src_chunk_id, section_id, ord, text, char_start, char_end, text_sha256) "
                  f"SELECT {value}, m.paper_id, '{lib}', k.chunk_id, s.section_id, k.ord, k.text, k.char_start, k.char_end, k.text_sha256 "
                  f"FROM {lib}.chunks k JOIN pmap m ON m.lib='{lib}' AND m.paper_key=k.paper_key "
                  f"JOIN sections s ON s.lib='{lib}' AND s.src_section_id=k.section_id {join} ORDER BY k.chunk_id")
    # the same passage of the same paper held by two libraries is indexed once
    c.execute("CREATE TEMP TABLE firsts AS SELECT paper_id, text_sha256, min(chunk_id) AS keep FROM chunks GROUP BY paper_id, text_sha256")
    c.execute("CREATE INDEX temp.firsts_i ON firsts(paper_id, text_sha256)")
    c.execute("UPDATE chunks SET dup_of=(SELECT keep FROM firsts f WHERE f.paper_id=chunks.paper_id AND f.text_sha256=chunks.text_sha256) "
              "WHERE chunk_id<>(SELECT keep FROM firsts f WHERE f.paper_id=chunks.paper_id AND f.text_sha256=chunks.text_sha256)")
    c.execute("INSERT INTO chunks_fts(rowid, text) SELECT chunk_id, text FROM chunks WHERE dup_of IS NULL")
    n_chunks, n_dup = c.execute("SELECT count(*), sum(dup_of IS NOT NULL) FROM chunks").fetchone()
    log(f"chunks: {n_chunks} ({n_dup or 0} repeat a passage another library already holds for the same paper)")
    for lib in LIBS:
        value, join = row_ids("atoms", lib, "a", "m")
        c.execute(f"INSERT INTO atoms(atom_id, paper_id, lib, src_atom_id, paper_key, kind, statement, subject, relation, object, value, unit, "
                  f"context_json, evidence_json, quote, section_id, quote_start, quote_end, section_path, status, source, created_at, atom_sha256) "
                  f"SELECT {value}, m.paper_id, '{lib}', a.atom_id, a.paper_key, a.kind, a.statement, a.subject, a.relation, a.object, a.value, a.unit, "
                  f"a.context_json, a.evidence_json, a.quote, s.section_id, a.quote_start, a.quote_end, a.section_path, a.status, a.source, "
                  f"a.created_at, a.atom_sha256 FROM {lib}.atoms a JOIN pmap m ON m.lib='{lib}' AND m.paper_key=a.paper_key "
                  f"LEFT JOIN sections s ON s.lib='{lib}' AND s.src_section_id=a.section_id {join} ORDER BY a.atom_id")
        c.execute(f"INSERT INTO atoms_fts(rowid, statement, quote, context_text) "
                  f"SELECT n.atom_id, f.statement, f.quote, f.context_text FROM {lib}.atoms_fts f "
                  f"JOIN atoms n ON n.lib='{lib}' AND n.src_atom_id=f.rowid")
        c.execute(f"INSERT INTO hooks SELECT '{lib}', hook_key, label, aliases_json FROM {lib}.hooks")
        c.execute(f"INSERT INTO atom_hooks SELECT n.atom_id, h.hook_key, h.role FROM {lib}.atom_hooks h "
                  f"JOIN atoms n ON n.lib='{lib}' AND n.src_atom_id=h.atom_id")
        value, join = row_ids("signals", lib, "g", "n")
        c.execute(f"INSERT INTO signals(signal_id, lib, src_signal_id, kind, hook_key, atom_id, other_atom_id, detail_json, created_at) "
                  f"SELECT {value}, '{lib}', g.signal_id, g.kind, g.hook_key, n.atom_id, o.atom_id, g.detail_json, g.created_at "
                  f"FROM {lib}.signals g JOIN atoms n ON n.lib='{lib}' AND n.src_atom_id=g.atom_id "
                  f"LEFT JOIN atoms o ON o.lib='{lib}' AND o.src_atom_id=g.other_atom_id {join} ORDER BY g.signal_id")
    log(f"atoms: {c.execute('SELECT count(*) FROM atoms').fetchone()[0]} · atom_hooks: "
        f"{c.execute('SELECT count(*) FROM atom_hooks').fetchone()[0]} · signals: {c.execute('SELECT count(*) FROM signals').fetchone()[0]}")

    for table in tables:
        col = table[:-1] + "_id"
        count, kept = c.execute(f"SELECT count(*), count(*) FILTER (WHERE {col}<=?) FROM {table}",
                                (maxima[table],)).fetchone()
        carry[table] = {"kept": kept, "new": count - kept, "gone": totals[table] - kept}
    log("id_carry: " + json.dumps(carry))

    # ---- library-specific knowledge tables, copied as they are
    verbatim = {}
    for lib in LIBS:
        for (t,) in c.execute(f"SELECT name FROM {lib}.sqlite_master WHERE type='table' AND (name LIKE 'src\\_%' ESCAPE '\\' "
                              f"OR name IN ('extracted_pipelines','canonical_pipelines'))").fetchall():
            c.execute(f'CREATE TABLE "{t}" AS SELECT * FROM {lib}."{t}"')
            verbatim[t] = {"lib": lib, "rows": c.execute(f'SELECT count(*) FROM "{t}"').fetchone()[0]}
    log("verbatim tables: " + ", ".join(f"{t} {v['rows']}" for t, v in verbatim.items()))

    counts = {}
    for lib in LIBS:
        counts[lib] = {t: c.execute(f"SELECT count(*) FROM {lib}.{t}").fetchone()[0]
                       for t in ("papers", "paper_ids", "sections", "chunks", "atoms", "hooks", "atom_hooks", "signals")}
    meta = {"builder": BUILDER, "id_carry": json.dumps(carry), "assembled_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "snapshots": json.dumps(snap),
            "source_counts": json.dumps(counts), "verbatim_tables": json.dumps(verbatim),
            "left_out": json.dumps(["watch", "crawl_seen", "extractions", "runs", "vectors (bge-m3)"]),
            "identity_conflicts": str(len(conflicts)), "library_order": json.dumps(LIBS)}
    meta["abstract_fill"] = json.dumps(load_abstracts(c, state), ensure_ascii=False)
    c.executemany("INSERT INTO meta VALUES(?,?)", list(meta.items()))
    c.commit()
    for lib in LIBS:
        c.execute(f"DETACH DATABASE {lib}")
    c.close()
    log(f"assembled {work} ({work.stat().st_size / 1e6:.0f} MB)")


def r_lib(r: dict, nodes: list, rows: dict) -> str:
    return next(n[0] for n in nodes if rows[n] is r)


# ---------------------------------------------------------------- what to embed
def context_text(context) -> str:
    """Values of a context object, flattened and joined with ' ; ' (the original lit.db.context_text)."""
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


def atom_text(statement: str, quote: str | None, context_json: str | None) -> str:
    ctx = context_text(json.loads(context_json)) if context_json else ""
    return f"{statement}\n{quote or ''}\n{ctx}".strip()[:2000]


def abstract_of(c: sqlite3.Connection, pid: int) -> tuple[str, str]:
    """The abstract the topic vector of a paper is made from -> (text, where it is from: 'library' | 'index' | '').
    The library's own abstract always wins; a fetched one only fills a gap."""
    row = c.execute("SELECT text FROM sections WHERE paper_id=? AND kind='abstract' AND coalesce(text,'')<>'' "
                    "ORDER BY length(text) DESC LIMIT 1", (pid,)).fetchone()
    if row:
        return row[0], "library"
    try:
        row = c.execute("SELECT text FROM abstract_fill WHERE paper_id=?", (pid,)).fetchone()
    except sqlite3.OperationalError:      # a work file assembled before abstracts could be filled in
        row = None
    return (row[0], "index") if row else ("", "")


def load_abstracts(c: sqlite3.Connection, state: Path) -> dict:
    """(Re)fill abstract_fill from state/abstracts/abstracts.jsonl -> what was loaded, for the terrain's meta.
    A record is matched to a paper through the terrain's own identifier table, and is used only where no library
    holds an abstract."""
    src = state / "abstracts" / "abstracts.jsonl"
    c.executescript(ABSTRACT_FILL)
    c.execute("DELETE FROM abstract_fill")
    about = {"file": str(src), "records": 0, "matched": 0, "by_source": {}}
    if not src.is_file():
        return about
    about["sha256"] = sha_file(src)
    for line in src.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        rec = json.loads(line)
        about["records"] += 1
        text = (rec.get("abstract") or "").strip()
        hit = None
        for kind in ("doi", "pmid", "pmcid"):
            for value in (rec.get("asked_" + kind), rec.get(kind)):
                v = norm_id(kind, value)
                row = v and c.execute("SELECT paper_id FROM paper_ids WHERE id_type=? AND id_value=?", (kind, v)).fetchone()
                if row:
                    hit = (row[0], f"{kind}:{v}")
                    break
            if hit:
                break
        if not hit or not text or abstract_of(c, hit[0])[1]:
            continue
        c.execute("INSERT INTO abstract_fill VALUES(?,?,?,?,?,?)", (hit[0], text, rec.get("source") or "", hit[1],
                                                              rec.get("fetched_at"), hashlib.sha256(text.encode("utf-8")).hexdigest()))
        about["matched"] += 1
        about["by_source"][rec.get("source") or ""] = about["by_source"].get(rec.get("source") or "", 0) + 1
    return about


def do_abstracts(state: Path) -> None:
    work = state / "build" / "corpus.work.db"
    c = sqlite3.connect(work)
    c.execute("PRAGMA journal_mode=OFF")
    about = load_abstracts(c, state)
    c.execute("INSERT OR REPLACE INTO meta VALUES('abstract_fill', ?)", (json.dumps(about, ensure_ascii=False),))
    c.commit()
    c.close()
    log(f"abstract_fill: {about['matched']} papers given an abstract from {about['records']} fetched records {about['by_source']}")


def plan(c: sqlite3.Connection) -> dict:
    """Every text that needs a vector: {digest: text}, and which vector each owner is made of."""
    texts: dict[str, str] = {}
    atoms: dict[int, str] = {}
    for r in c.execute("SELECT atom_id, statement, quote, context_json FROM atoms"):
        t = atom_text(r[1], r[2], r[3])
        d = embed.digest(t)
        texts[d] = t
        atoms[r[0]] = d
    topic: dict[int, str] = {}
    for pid, title in c.execute("SELECT paper_id, title FROM papers"):
        if PENDING_TITLE.match(title or ""):
            title = ""      # the library's stand-in for a title it does not have yet says nothing about the paper
        abstract = abstract_of(c, pid)[0]
        if not (title or abstract):
            continue
        t = f"{title or ''}\n{abstract}".strip()
        d = embed.digest(t)
        texts[d] = t
        topic[pid] = d
    # methods: one library's copy of the paper (the one holding the most methods text; two libraries cut the same
    # paper into different chunks), publication statements left out, each passage once, in reading order
    copies: dict[int, dict[str, list[tuple[int, str]]]] = {}
    with_sections, left_out = set(), 0
    for pid, lib, cid, heading, text in c.execute(
            "SELECT k.paper_id, k.lib, k.chunk_id, s.heading, k.text FROM chunks k JOIN sections s ON s.section_id=k.section_id "
            "WHERE s.kind='methods' ORDER BY k.paper_id, k.lib, s.ord, k.ord, k.chunk_id"):
        with_sections.add(pid)
        said = methods_text(heading, text)
        left_out += max(0, len(text.strip()) - len(said))
        if said:
            copies.setdefault(pid, {}).setdefault(lib, []).append((cid, said))
    methods: dict[int, tuple[list[str], int, list[tuple[int, str, int]]]] = {}
    for pid, by_lib in copies.items():
        lib = max(LIBS, key=lambda name: (sum(len(t) for _, t in by_lib.get(name, [])), -LIBS.index(name)))
        seen, chunks = set(), []
        for cid, text in by_lib[lib]:
            if text not in seen:
                seen.add(text)
                chunks.append((cid, text))
        n = len(chunks)
        pick = chunks if n <= METHODS_CHUNKS else [chunks[round(i * (n - 1) / (METHODS_CHUNKS - 1))] for i in range(METHODS_CHUNKS)]
        ds, parts = [], []
        for cid, t in pick:
            d = embed.digest(t)
            texts[d] = t
            ds.append(d)
            parts.append((cid, d, len(t)))
        methods[pid] = (ds, n, parts)
    stats = {"methods_papers_with_sections": len(with_sections), "methods_papers_statements_only": len(with_sections) - len(methods),
             "methods_statement_chars_left_out": left_out}
    return {"texts": texts, "atoms": atoms, "topic": topic, "methods": methods, "stats": stats}


# ---------------------------------------------------------------- embed (resumable, parallel)
def _worker_init(threads: int):
    os.environ["LABEV_EMBED_THREADS"] = str(threads)
    try:
        import psutil  # type: ignore

        psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    except Exception:
        pass


def _worker(batch: list[tuple[str, str]]):
    vecs = embed.encode([t for _, t in batch])
    return [(d, embed.pack(v)) for (d, _), v in zip(batch, vecs)]


def do_embed(state: Path, workers: int, threads: int) -> None:
    import multiprocessing as mp

    work = state / "build" / "corpus.work.db"
    c = sqlite3.connect(f"file:{work.as_posix()}?mode=ro", uri=True)
    prof = embed.profile()
    if prof is None:
        raise SystemExit("embedding model not available")
    p = plan(c)
    c.close()
    cache = cache_db(state)
    have = {r[0] for r in cache.execute("SELECT digest FROM vec WHERE profile=?", (prof["id"],))}
    todo = [(d, t) for d, t in p["texts"].items() if d not in have]
    todo.sort(key=lambda x: len(x[1]))
    log(f"profile {prof['id']} · {len(p['texts'])} texts needed · {len(have & set(p['texts']))} cached · {len(todo)} to compute "
        f"({workers} workers x {threads} threads)")
    if not todo:
        return
    batches = [todo[i:i + 32] for i in range(0, len(todo), 32)]
    t0, done = time.time(), 0
    with mp.get_context("spawn").Pool(workers, initializer=_worker_init, initargs=(threads,)) as pool:
        for out in pool.imap_unordered(_worker, batches):
            cache.executemany("INSERT OR REPLACE INTO vec VALUES(?,?,?)", [(prof["id"], d, v) for d, v in out])
            cache.commit()
            done += len(out)
            if done % 1600 < 32:
                rate = done / max(1e-9, time.time() - t0)
                log(f"  {done}/{len(todo)}  {rate:.0f}/s  about {(len(todo) - done) / max(rate, 1e-9) / 60:.1f} min left")
    log(f"embedded {done} texts in {(time.time() - t0) / 60:.1f} min")


# ---------------------------------------------------------------- finish
def shrink_problems(old: dict, new: dict) -> list[str]:
    """Reject coverage losses beyond the permitted percentage for each measure."""
    return [f"{key} dropped from {old[key]} to {new.get(key, 0)} (minimum {pct}%)"
            for key, pct in (("papers", 98), ("atoms", 95), ("topic", 98))
            if key in old and new.get(key, 0) * 100 < old[key] * pct]


def finish(state: Path, allow_shrink=False) -> None:
    import numpy as np

    work = state / "build" / "corpus.work.db"
    prof = embed.profile()
    c = sqlite3.connect(work)
    c.execute("PRAGMA journal_mode=OFF")
    p = plan(c)
    cache = cache_db(state)
    got = {}
    for d, v in cache.execute("SELECT digest, v FROM vec WHERE profile=?", (prof["id"],)):
        got[d] = v
    cache.close()
    missing = [d for d in p["texts"] if d not in got]
    if missing:
        raise SystemExit(f"{len(missing)} vectors are not computed yet: run `python build_corpus.py embed` (it resumes)")
    c.execute("DELETE FROM atom_vec")
    c.execute("DELETE FROM paper_vec")
    c.execute("DROP TABLE IF EXISTS paper_vec_parts")
    c.executescript(PARTS_TABLE)
    c.execute("DELETE FROM embedding_profile")
    c.executemany("INSERT INTO atom_vec VALUES(?,?,?)", [(a, d, got[d]) for a, d in p["atoms"].items()])
    c.executemany("INSERT INTO paper_vec VALUES(?,?,?,?,?,?)", [(pid, "topic", d, 1, 1, got[d]) for pid, d in p["topic"].items()])
    rows = []
    parts = []
    for pid, (ds, n, used) in p["methods"].items():
        m = np.stack([embed.unpack(got[d]) for d in ds]).mean(axis=0)
        rows.append((pid, "methods", hashlib.sha256("".join(ds).encode()).hexdigest(), len(ds), n, embed.pack(embed.renorm(m))))
        parts += [(pid, "methods", i, cid, d, chars) for i, (cid, d, chars) in enumerate(used)]
    c.executemany("INSERT INTO paper_vec VALUES(?,?,?,?,?,?)", rows)
    c.executemany("INSERT INTO paper_vec_parts VALUES(?,?,?,?,?,?)", parts)
    c.execute("INSERT INTO embedding_profile VALUES(?,?)", (prof["id"], json.dumps(prof, ensure_ascii=False)))
    n_papers = c.execute("SELECT count(*) FROM papers").fetchone()[0]
    cov = {"papers": n_papers, "topic": len(p["topic"]), "methods": len(p["methods"]),
           "atoms": len(p["atoms"]),
           "atoms_verified": c.execute("SELECT count(*) FROM atoms WHERE status='verified'").fetchone()[0],
           "atoms_legacy": c.execute("SELECT count(*) FROM atoms WHERE status='legacy'").fetchone()[0],
           "methods_chunks_used": sum(len(ds) for ds, _, _ in p["methods"].values()),
           "methods_chunks_available": sum(n for _, n, _ in p["methods"].values()),
           **p["stats"],
           "topic_from_title_alone": sum(1 for pid in p["topic"] if not abstract_of(c, pid)[1]),
           "topic_abstract_from_index": sum(1 for pid in p["topic"] if abstract_of(c, pid)[1] == "index")}
    bad = c.execute("SELECT (SELECT count(*) FROM atom_vec WHERE length(v)<>?) + (SELECT count(*) FROM paper_vec WHERE length(v)<>?)",
                    (embed.VEC_BYTES, embed.VEC_BYTES)).fetchone()[0]
    if bad:
        raise SystemExit(f"{bad} vectors have the wrong length")
    version = time.strftime("%Y%m%d-%H%M%S")
    for k, v in (("corpus_version", version), ("finished_at", time.strftime("%Y-%m-%dT%H:%M:%S%z")),
                 ("coverage", json.dumps(cov)), ("embedding_profile", prof["id"]),
                 ("methods_rule", f"the copy of the paper with the most methods text; publication statements left out; mean of up "
                                  f"to {METHODS_CHUNKS} of its chunks spread evenly over the section, re-normalised; "
                                  f"the chunks used are in paper_vec_parts")):
        c.execute("INSERT OR REPLACE INTO meta VALUES(?,?)", (k, v))
    c.execute("INSERT INTO chunks_fts(chunks_fts) VALUES('optimize')")
    c.execute("INSERT INTO atoms_fts(atoms_fts) VALUES('optimize')")
    c.execute("PRAGMA user_version = 1")
    c.commit()
    carry = json.loads(dict(c.execute("SELECT key, value FROM meta")).get("id_carry", "null"))
    ok = c.execute("PRAGMA quick_check").fetchone()[0]
    c.close()
    if ok != "ok":
        raise SystemExit(f"quick_check: {ok}")
    previous = _manifest(state)
    problems = shrink_problems(previous.get("coverage", {}), cov)
    if problems and not allow_shrink:
        raise SystemExit(", ".join(problems) + ". Use --allow-shrink to publish anyway.")
    publish(work, state, version, {"coverage": cov, "embedding_profile": prof,
                                   "previous_version": previous.get("corpus_version"), "id_carry": carry})
    log("coverage: " + json.dumps(cov))


def publish(built: Path, state: Path, version: str, about: dict) -> Path:
    """Put a finished terrain in place as a NEW file and point the manifest at it.  Running servers keep reading the
    version they opened and move to this one at their next call; older versions are removed once nothing holds them."""
    import shutil

    state.mkdir(parents=True, exist_ok=True)
    final = state / f"corpus.{version}.db"
    tmp = state / f"corpus.{version}.db.part"
    shutil.copyfile(built, tmp)
    os.replace(tmp, final)
    build_matrices(final, version)
    manifest = {"corpus_version": version, "file": final.name, "bytes": final.stat().st_size, "sha256": sha_file(final), **about}
    tmp = state / (MANIFEST + ".part")
    tmp.write_bytes(json.dumps(manifest, ensure_ascii=False, indent=1).encode("utf-8"))
    for attempt in range(25):        # a server reading the manifest at this instant holds it for a moment
        try:
            os.replace(tmp, state / MANIFEST)
            break
        except PermissionError:
            if attempt == 24:
                raise
            time.sleep(0.2)
    log(f"published {final} ({final.stat().st_size / 1e6:.0f} MB) version {version}")
    kept = []
    for old in list(state.glob("corpus.*.db")) + list(state.glob("corpus.*.f32")) + list(state.glob("corpus.*.ids")):
        if old.name.startswith(f"corpus.{version}."):
            continue
        try:
            old.unlink()
        except PermissionError:      # still open in a running server: it goes the next time a version is published
            kept.append(old.name)
    if kept:
        log(f"older files still in use, left in place: {', '.join(sorted(kept))}")
    return final


def status(state: Path) -> None:
    work = state / "build" / "corpus.work.db"
    if not work.is_file():
        print("not assembled yet")
        return
    c = sqlite3.connect(f"file:{work.as_posix()}?mode=ro", uri=True)
    p = plan(c)
    prof = embed.profile()
    have = {r[0] for r in cache_db(state).execute("SELECT digest FROM vec WHERE profile=?", (prof["id"],))}
    need = set(p["texts"])
    print(json.dumps({"texts_needed": len(need), "cached": len(need & have), "atoms": len(p["atoms"]), "topic": len(p["topic"]),
                      "methods_papers": len(p["methods"]), "published": str(current_path(state) or "")}))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=["assemble", "abstracts", "embed", "finish", "status"])
    ap.add_argument("--state", type=Path, default=HERE / "state")
    ap.add_argument("--staging", type=Path)
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--fresh-ids", action="store_true")
    ap.add_argument("--allow-shrink", action="store_true")
    a = ap.parse_args()
    if a.step == "assemble":
        assemble(a.staging or a.state / "import_staging", a.state, fresh_ids=a.fresh_ids)
    elif a.step == "abstracts":
        do_abstracts(a.state)
    elif a.step == "embed":
        do_embed(a.state, a.workers, a.threads)
    elif a.step == "finish":
        finish(a.state, allow_shrink=a.allow_shrink)
    else:
        status(a.state)
