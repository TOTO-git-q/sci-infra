"""The literature terrain: a read-only, versioned snapshot of open papers held in full.

Built by build_corpus.py from the three GT103 libraries into state/corpus.<version>.db; state/corpus.manifest.json
names the current one.  (A new version is a new file: on Windows a database that any server has open can be neither
replaced nor deleted, and several servers always have it open.)  This module only reads: the file is opened with
mode=ro on its own connections and is never attached to the ledger.

What it answers:
  neighbours(query vector, axis)  papers nearest by what they study (topic) or by how they did it (methods)
  atoms(query)                    evidence items: one checkable statement each, with the source sentence and whether
                                  that sentence was found verbatim in the paper ('verified') or not ('legacy')
  chunks(query)                   passages: full-text recall, then a small re-ranking by meaning
  advise(module)                  how published papers set a tool's parameters, counted by paper
A paper without the material for an axis has no vector on that axis; coverage() says how many do.
"""
from __future__ import annotations

import json
import os
import re
import sqlite3
import threading
from collections import defaultdict
from pathlib import Path

import numpy as np

from . import embed
from .store import HOME, norm_id

CAVEATS = ("Published values are study-specific observations.",
           "A value used by many papers is a convention, not a validated optimum.",
           "Confirm any choice against the module contract and your study design.")
_CONTEXT_KEYS = ("modality", "organism", "species", "design", "study_design", "tissue", "platform")
_QUOTE_MAP = {"‘": "'", "’": "'", "‚": "'", "‛": "'", "′": "'", "“": '"', "”": '"', "„": '"', "″": '"',
              "‐": "-", "‑": "-", "‒": "-", "–": "-", "—": "-", "−": "-"}
_DROP = {"­", "​", "‌", "‍", "﻿"}


def slug(text, max_len: int = 80) -> str:
    """The libraries' hook slug: lowercase, NFKC, every run of non-word characters becomes '-'."""
    import unicodedata

    s = unicodedata.normalize("NFKC", str(text or "")).lower()
    s = re.sub(r"[\W_]+", "-", s).strip("-")
    return s[:max_len].rstrip("-")


def normalize_for_match(text: str) -> str:
    """The libraries' matching form of a value: quotes, dashes, NFKC, whitespace runs."""
    import unicodedata

    out: list[str] = []
    in_space = False
    for ch in text or "":
        if ch in _DROP:
            continue
        if ch.isspace():
            if not in_space and out:
                out.append(" ")
            in_space = True
            continue
        in_space = False
        for c in unicodedata.normalize("NFKC", _QUOTE_MAP.get(ch, ch)):
            out.append(_QUOTE_MAP.get(c, c))
    while out and out[-1] == " ":
        out.pop()
    return "".join(out)


def fts_words(query: str, limit: int = 12) -> str:
    words = dict.fromkeys(w.lower() for w in re.findall(r"\w+", query) if len(w) > 1)
    return " OR ".join('"' + w.replace('"', "") + '"' for w in list(words)[:limit])


MANIFEST = "corpus.manifest.json"


def current_path(home: Path | None = None) -> Path | None:
    """The terrain file in use: LABEV_CORPUS when set, else the file the manifest names, else none."""
    if os.environ.get("LABEV_CORPUS"):
        return Path(os.environ["LABEV_CORPUS"])
    home = Path(home) if home else HOME
    try:
        name = json.loads((home / MANIFEST).read_bytes().decode("utf-8")).get("file")
    except (OSError, ValueError):
        return None
    return home / name if name else None


def build_matrices(db_path: Path, version: str, *, missing_only: bool = False) -> list[Path]:
    """Materialise the vector files for an immutable terrain version, including empty axes."""
    paths = []
    db = sqlite3.connect(db_path.resolve().as_uri() + "?mode=ro", uri=True)
    try:
        for name in ("topic", "methods", "atom"):
            f32 = db_path.with_name(f"corpus.{version}.{name}.f32")
            idf = db_path.with_name(f"corpus.{version}.{name}.ids")
            paths.extend((f32, idf))
            # A lazy repair may have another axis already memory-mapped on Windows.
            if missing_only and f32.is_file() and idf.is_file():
                continue
            if name == "atom":
                rows = db.execute("SELECT atom_id, v FROM atom_vec ORDER BY atom_id").fetchall()
            else:
                rows = db.execute("SELECT paper_id, v FROM paper_vec WHERE axis=? ORDER BY paper_id", (name,)).fetchall()
            ids = np.array([r[0] for r in rows], dtype=np.int64)
            mat = (np.frombuffer(b"".join(r[1] for r in rows), dtype=np.float16).reshape(len(rows), embed.DIM).astype(np.float32)
                   if rows else np.zeros((0, embed.DIM), dtype=np.float32))
            mat /= np.clip(np.linalg.norm(mat, axis=1, keepdims=True), 1e-12, None)
            for path, array in ((f32, mat), (idf, ids)):
                tmp = path.with_name(f"{path.name}.{os.getpid()}.{threading.get_ident()}.tmp")
                array.tofile(tmp)
                os.replace(tmp, path)
    finally:
        db.close()
    return paths


class Corpus:
    def __init__(self, path: str | Path | None = None):
        self.path = Path(path) if path else (current_path() or HOME / "corpus.none.db")
        self._local = threading.local()
        self._lock = threading.Lock()
        self._mats: dict[str, tuple[np.ndarray, np.ndarray]] = {}
        self._meta: dict | None = None

    # ---- access -----------------------------------------------------------
    def available(self) -> bool:
        return self.path.is_file()

    @property
    def db(self) -> sqlite3.Connection:
        c = getattr(self._local, "c", None)
        if c is None:
            c = sqlite3.connect(f"file:{self.path.as_posix()}?mode=ro", uri=True, timeout=10)
            c.row_factory = sqlite3.Row
            self._local.c = c
        return c

    def meta(self) -> dict:
        if self._meta is None:
            m = {r["key"]: r["value"] for r in self.db.execute("SELECT key, value FROM meta")}
            for k in ("coverage", "snapshots", "source_counts", "verbatim_tables"):
                if k in m:
                    m[k] = json.loads(m[k])
            self._meta = m
        return self._meta

    def coverage(self) -> dict:
        return self.meta().get("coverage") or {}

    def coverage_line(self) -> str:
        c, m = self.coverage(), self.meta()
        if not c:
            return "terrain: no coverage recorded"
        alone = f" ({c['topic_from_title_alone']:,} from the title alone)" if c.get("topic_from_title_alone") else ""
        return (f"terrain {m.get('corpus_version', '?')}: {c['papers']:,} papers · topic vectors {c['topic']:,}/{c['papers']:,}{alone} · "
                f"methods vectors {c['methods']:,}/{c['papers']:,} · evidence items {c['atoms']:,} "
                f"({c['atoms_verified']:,} verified, {c['atoms_legacy']:,} legacy)")

    def usable_vectors(self) -> bool:
        """Vectors are compared only with queries embedded by the very same profile."""
        return bool(embed.profile_id()) and self.meta().get("embedding_profile") == embed.profile_id()

    def _matrix(self, name: str) -> tuple[np.ndarray, np.ndarray]:
        """(ids, float32 matrix) for 'topic' | 'methods' | 'atom', memory-mapped from a file next to the database so
        that many server processes share one copy.  The file is derived from the database and rebuilt when missing."""
        with self._lock:
            if name in self._mats:
                return self._mats[name]
            version = self.meta().get("corpus_version", "0")
            f32 = self.path.with_name(f"corpus.{version}.{name}.f32")
            idf = self.path.with_name(f"corpus.{version}.{name}.ids")
            if not (f32.is_file() and idf.is_file()):
                build_matrices(self.path, version, missing_only=True)
            ids = np.fromfile(idf, dtype=np.int64)
            mat = np.memmap(f32, dtype=np.float32, mode="r", shape=(len(ids), embed.DIM)) if len(ids) else np.zeros((0, embed.DIM), np.float32)
            self._mats[name] = (ids, mat)
            return self._mats[name]

    # ---- papers -----------------------------------------------------------
    def identify(self, doi=None, pmid=None, pmcid=None) -> int | None:
        for k, v in (("pmcid", pmcid), ("pmid", pmid), ("doi", doi)):
            n = norm_id(k, v)
            if n:
                r = self.db.execute("SELECT paper_id FROM paper_ids WHERE id_type=? AND id_value=?", (k, n)).fetchone()
                if r:
                    return r[0]
        return None

    def paper(self, paper_id: int) -> dict | None:
        r = self.db.execute("SELECT * FROM papers WHERE paper_id=?", (paper_id,)).fetchone()
        if r is None:
            return None
        d = dict(r)
        d["libs"], d["origins"] = json.loads(d["libs"]), json.loads(d["origins"])
        return d

    def papers(self, ids: list[int]) -> dict[int, dict]:
        out = {}
        for i in range(0, len(ids), 500):
            part = ids[i:i + 500]
            for r in self.db.execute(f"SELECT * FROM papers WHERE paper_id IN ({','.join('?' * len(part))})", part):
                d = dict(r)
                d["libs"], d["origins"] = json.loads(d["libs"]), json.loads(d["origins"])
                out[d["paper_id"]] = d
        return out

    def sections(self, paper_id: int) -> list[dict]:
        """The paper's sections with text, each passage once (a paper held by two libraries is not read twice)."""
        rows = [dict(r) for r in self.db.execute(
            "SELECT * FROM sections WHERE paper_id=? AND coalesce(text,'')<>'' ORDER BY lib, ord", (paper_id,))]
        if not rows:
            return []
        by_lib: dict[str, list[dict]] = defaultdict(list)
        for r in rows:
            by_lib[r["lib"]].append(r)
        best = max(by_lib.values(), key=lambda rs: sum(r["char_len"] for r in rs))     # the fullest copy
        return best

    def neighbours(self, qv: np.ndarray, axis: str, k: int = 10) -> list[tuple[int, float]]:
        ids, mat = self._matrix(axis)
        if not len(ids):
            return []
        sims = mat @ qv
        top = np.argsort(-sims)[:k]
        return [(int(ids[i]), float(sims[i])) for i in top]

    # ---- evidence items ---------------------------------------------------
    def atoms_by_vector(self, qv: np.ndarray, k: int = 30) -> list[tuple[int, float]]:
        ids, mat = self._matrix("atom")
        if not len(ids):
            return []
        sims = mat @ qv
        top = np.argsort(-sims)[:k]
        return [(int(ids[i]), float(sims[i])) for i in top]

    def atoms_by_words(self, query: str, k: int = 30, hook: str | None = None) -> list[int]:
        fts = fts_words(query)
        if not fts:
            return []
        extra, args = "", [fts]
        if hook:
            extra = " AND atoms_fts.rowid IN (SELECT atom_id FROM atom_hooks WHERE hook_key=?)"
            args.append(hook)
        return [r[0] for r in self.db.execute(
            f"SELECT rowid FROM atoms_fts WHERE atoms_fts MATCH ?{extra} ORDER BY bm25(atoms_fts), rowid LIMIT ?", args + [k])]

    def atom_rows(self, ids: list[int]) -> dict[int, dict]:
        out: dict[int, dict] = {}
        for i in range(0, len(ids), 500):
            part = ids[i:i + 500]
            ph = ",".join("?" * len(part))
            for r in self.db.execute(
                    f"SELECT a.*, p.pmcid AS p_pmcid, p.pmid AS p_pmid, p.doi AS p_doi, p.title AS p_title, p.year AS p_year "
                    f"FROM atoms a JOIN papers p USING (paper_id) WHERE a.atom_id IN ({ph})", part):
                out[r["atom_id"]] = dict(r)
            for r in self.db.execute(f"SELECT atom_id, kind, other_atom_id, detail_json FROM signals WHERE atom_id IN ({ph})", part):
                out[r["atom_id"]].setdefault("signals", []).append(dict(r))
        return out

    # ---- passages ---------------------------------------------------------
    def chunks_by_words(self, query: str, k: int = 40, kind: str | None = None) -> list[int]:
        fts = fts_words(query)
        if not fts:
            return []
        extra, args = "", [fts]
        if kind:
            extra = " AND chunks_fts.rowid IN (SELECT k.chunk_id FROM chunks k JOIN sections s USING (section_id) WHERE s.kind=?)"
            args.append(kind)
        return [r[0] for r in self.db.execute(
            f"SELECT rowid FROM chunks_fts WHERE chunks_fts MATCH ?{extra} ORDER BY bm25(chunks_fts), rowid LIMIT ?", args + [k])]

    def chunks_of(self, paper_ids: list[int], kinds: tuple[str, ...] = ("abstract", "methods", "results"), per_paper: int = 2) -> list[int]:
        out = []
        for pid in paper_ids:
            ph = ",".join("?" * len(kinds))
            out += [r[0] for r in self.db.execute(
                f"SELECT k.chunk_id FROM chunks k JOIN sections s USING (section_id) WHERE k.paper_id=? AND k.dup_of IS NULL "
                f"AND s.kind IN ({ph}) ORDER BY (s.kind='abstract') DESC, s.ord, k.ord LIMIT ?", [pid, *kinds, per_paper])]
        return out

    def chunk_rows(self, ids: list[int]) -> dict[int, dict]:
        out: dict[int, dict] = {}
        for i in range(0, len(ids), 500):
            part = ids[i:i + 500]
            for r in self.db.execute(
                    f"SELECT k.chunk_id, k.paper_id, k.text, k.ord, s.kind, s.heading, p.pmcid, p.pmid, p.doi, p.title, p.year "
                    f"FROM chunks k JOIN sections s USING (section_id) JOIN papers p ON p.paper_id=k.paper_id "
                    f"WHERE k.chunk_id IN ({','.join('?' * len(part))})", part):
                out[r["chunk_id"]] = dict(r)
        return out

    def rerank(self, query: str, qv: np.ndarray, chunk_ids: list[int], keep: int = 6, budget: int = 14) -> list[tuple[int, float]]:
        """Order a small set of recalled passages by meaning.  At most `budget` passages are embedded now (each
        embedded once per process); the rest keep their recall order after them."""
        rows = self.chunk_rows(chunk_ids)
        scored: list[tuple[int, float]] = []
        cache = self.__dict__.setdefault("_chunk_vecs", {})
        for cid in chunk_ids[:budget]:
            if cid not in rows:
                continue
            v = cache.get(cid)
            if v is None:
                enc = embed.encode([rows[cid]["text"]])
                if enc is None:
                    return [(c, 0.0) for c in chunk_ids[:keep]]
                v = cache[cid] = enc[0]
                if len(cache) > 4000:
                    cache.clear()
            scored.append((cid, float(v @ qv)))
        scored.sort(key=lambda x: -x[1])
        return scored[:keep]

    # ---- how papers set a module's parameters (the original reference_advise, counted by merged paper) --------
    def _parameter_atoms(self, hook_keys: tuple[str, ...]) -> list[dict]:
        ph = ",".join("?" * len(hook_keys))
        return [dict(r) for r in self.db.execute(
            f"""SELECT a.*, ps.pmcid AS pmcid, ps.year AS year,
                (SELECT group_concat(h.label, char(31)) FROM atom_hooks ah JOIN hooks h ON h.hook_key=ah.hook_key AND h.lib=a.lib
                 WHERE ah.atom_id=a.atom_id AND ah.hook_key LIKE 'stage:%') AS stage_labels
            FROM atoms a JOIN paper_sources ps ON ps.lib=a.lib AND ps.paper_key=a.paper_key
            WHERE a.kind='did' AND a.relation != 'uses' AND a.atom_id IN (SELECT atom_id FROM atom_hooks WHERE hook_key IN ({ph}))
            ORDER BY a.atom_id""", hook_keys)]

    @staticmethod
    def _value_key(atom: dict) -> str:
        value = atom["value"] if atom["value"] is not None else atom["object"]
        if value is None:
            return "(not stated)"
        return normalize_for_match(str(value)).lower()

    def advise(self, module: str, study_contract: dict | None = None, examples: int = 3) -> dict:
        study_contract = study_contract or {}
        s = slug(module)
        atoms = self._parameter_atoms((f"module:{s}",)) if s else []
        via = "module"
        if not atoms and s:
            atoms = self._parameter_atoms((f"tool:{s}", f"method:{s}"))
            via = "tool/method"
        if not atoms:
            return {"module": module, "status": "no_evidence"}
        filters = {k: study_contract[k] for k in _CONTEXT_KEYS if isinstance(study_contract.get(k), str) and study_contract[k].strip()}
        context_filter: dict | str = filters
        if filters:
            needles = [v.casefold() for v in filters.values()]

            def fields(v):
                if isinstance(v, dict):
                    v = list(v.values())
                elif not isinstance(v, list):
                    if v is not None:
                        yield str(v).casefold()
                    return
                for f in v:
                    yield from fields(f)

            kept = [a for a in atoms if all(any(n in f for f in list(fields(json.loads(a["context_json"] or "{}")))) for n in needles)]
            if len({a["paper_id"] for a in kept}) >= 3:
                atoms = kept
            else:
                context_filter = "too_few_matches"
        params: dict[str, list[dict]] = defaultdict(list)
        for a in atoms:
            params[a["relation"]].append(a)
        dist = {}
        for name, group in sorted(params.items(), key=lambda kv: (kv[0] is None, kv[0] or "")):
            values: dict[str, list[dict]] = defaultdict(list)
            for a in group:
                values[self._value_key(a)].append(a)
            entries = []
            for value, ev in values.items():
                # the original's order: verified first, newest first, then each library's own item number
                ev.sort(key=lambda a: (a["status"] != "verified", -(a["year"] or 0), a["src_atom_id"]))
                entries.append({"value": value, "n_papers": len({a["paper_id"] for a in ev}),
                                "papers": sorted({a["paper_id"] for a in ev}), "atom_ids": [a["atom_id"] for a in ev],
                                "examples": [{"pmcid": a["pmcid"], "paper_key": a["paper_key"], "year": a["year"],
                                              "quote": a["quote"][:300] if a["quote"] else None, "status": a["status"],
                                              "library": a["lib"], "atom_id": a["atom_id"]} for a in ev[:max(0, examples)]]})
            entries.sort(key=lambda e: (-e["n_papers"], e["value"]))
            dist[name] = {"n_papers": len({a["paper_id"] for a in group}), "values": entries}
        stages = set()
        for a in atoms:
            if a["stage_labels"]:
                stages.update(a["stage_labels"].split("\x1f"))
            elif a["subject"]:
                stages.add(a["subject"].split(":", 1)[0])
        tools = []
        if stages:
            seen: dict[str, set] = defaultdict(set)
            st = tuple(stages)
            for tool, pid in self.db.execute(
                    f"SELECT DISTINCT object, paper_id FROM atoms WHERE relation='uses' AND subject IN ({','.join('?' * len(st))}) "
                    "AND object IS NOT NULL AND object != ''", st):
                seen[tool].add(pid)
            tools = [{"tool": t, "n_papers": len(p)} for t, p in sorted(seen.items(), key=lambda kv: (-len(kv[1]), kv[0]))[:10]]
        canonical = []
        if self.db.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='canonical_pipelines'").fetchone():
            for r in self.db.execute(
                    "SELECT canon_id, paper_count, param_consensus_json FROM canonical_pipelines c WHERE EXISTS "
                    "(SELECT 1 FROM json_tree(c.omicstat_module_chain_json) WHERE (type='text' AND value=?) OR key=?) ORDER BY canon_id",
                    (module, module)):
                canonical.append({"canon_id": r["canon_id"], "paper_count": r["paper_count"],
                                  "params": json.loads(r["param_consensus_json"] or "{}").get(module)})
        hooks = (f"module:{s}",) if via == "module" else (f"tool:{s}", f"method:{s}")
        sig = [dict(r) for r in self.db.execute(
            f"SELECT s.kind, s.atom_id, s.other_atom_id, s.detail_json FROM signals s WHERE s.atom_id IN "
            f"(SELECT atom_id FROM atom_hooks WHERE hook_key IN ({','.join('?' * len(hooks))})) ORDER BY s.signal_id DESC LIMIT 40", hooks)]
        return {"module": module, "via": via, "n_papers": len({a["paper_id"] for a in atoms}), "n_atoms": len(atoms),
                "atoms_verified": sum(a["status"] == "verified" for a in atoms),
                "atoms_legacy": sum(a["status"] == "legacy" for a in atoms),
                "context_filter": context_filter, "parameters": dist, "tools_for_same_stage": tools,
                "canonical": canonical, "signals": sig, "caveats": list(CAVEATS)}


_default: Corpus | None = None
_default_lock = threading.Lock()


def get() -> Corpus:
    """The terrain this process reads.  A version published while the process runs is picked up at the next call."""
    global _default
    with _default_lock:
        now = current_path()
        if _default is None or (now is not None and now != _default.path):
            _default = Corpus(now)
    return _default
