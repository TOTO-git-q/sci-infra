"""Embeddings through a loopback Ollama server."""
from __future__ import annotations

import argparse
import json
import os
import sqlite3
import time
from contextlib import closing
from typing import Protocol
from urllib.error import HTTPError
from urllib.parse import urlsplit
from urllib.request import HTTPRedirectHandler, ProxyHandler, Request, build_opener

import numpy as np

from . import db, vectors

DEFAULT_URL = "http://127.0.0.1:11434"
DEFAULT_MODEL = "bge-m3"
ATOM_TEXT_MAX = 2000
PAPER_TEXT_MAX = 2000

_OWNER_SELECTS = {
    "atom": "SELECT atom_id AS id, statement, quote, context_json FROM atoms",
    "chunk": "SELECT chunk_id AS id, text FROM chunks",
    "paper": """
        SELECT paper_key AS id, title, (
            SELECT text FROM sections
            WHERE sections.paper_key = papers.paper_key AND text <> ''
            ORDER BY (kind = 'abstract') DESC, ord
            LIMIT 1
        ) FROM papers
    """,
}


class Embedder(Protocol):
    model: str

    def embed(self, texts: list[str]) -> np.ndarray:
        """float32 array (len(texts), dim); every row L2-normalized."""
        ...


class _NoRedirect(HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        return None


class OllamaEmbedder:
    """Requests carry no runner options.  Ollama keeps one runner per model and option set, and a request whose
    options differ from the loaded runner's has to wait for a reload.  On 2026-12-19/20 every request with
    options.num_thread=6 hung (the nightly embed for two hours, the crawl gate until systemd killed it) while the
    same request without options answered in 0.45 s from the runner another client keeps loaded.  Without
    options every caller shares that runner; Ollama's default thread count is the number of physical cores.

    A request that does not answer within `timeout` is not retried: a stuck runner does not recover in seconds,
    and retrying turned one hang into forty minutes.  Refused or reset connections and 5xx answers are retried."""

    def __init__(self, url: str = DEFAULT_URL, model: str = DEFAULT_MODEL, timeout: float = 120.0, batch: int = 16):
        parsed = urlsplit(url)
        if parsed.scheme not in ("http", "https") or parsed.hostname not in ("127.0.0.1", "localhost", "::1"):
            raise ValueError("Ollama URL must use a loopback HTTP(S) host")
        if parsed.username is not None or parsed.query or parsed.fragment:
            raise ValueError("Ollama URL must be a base URL without credentials, query, or fragment")
        if batch < 1:
            raise ValueError("batch must be positive")
        self._url = parsed.geturl().rstrip("/")
        self.model = model
        self._timeout = timeout
        self.batch = batch

    def _post(self, path: str, payload: dict) -> dict:
        request = Request(self._url + path, data=json.dumps(payload).encode("utf-8"),
                          headers={"Content-Type": "application/json"}, method="POST")
        opener = build_opener(ProxyHandler({}), _NoRedirect())
        with opener.open(request, timeout=self._timeout) as response:
            return json.load(response)

    def _wait(self, seconds: float) -> None:
        time.sleep(seconds)

    def _embed_batch(self, texts: list[str]) -> np.ndarray:
        payload = {
            "model": self.model,
            "input": [text or " " for text in texts],
            "truncate": True,
        }
        for delay in (2, 4, 8, None):
            try:
                response = self._post("/api/embed", payload)
                break
            except OSError as error:
                hung = isinstance(error, TimeoutError) or isinstance(getattr(error, "reason", None), TimeoutError)
                if delay is None or hung or isinstance(error, HTTPError) and not 500 <= error.code < 600:
                    raise
                self._wait(delay)
        array = _embedding_array(response["embeddings"], len(texts))
        return vectors._normalize(array)

    def embed(self, texts: list[str]) -> np.ndarray:
        if not texts:
            return np.empty((0, 0), dtype=np.float32)
        return np.concatenate([
            self._embed_batch(texts[start:start + self.batch])
            for start in range(0, len(texts), self.batch)
        ])


def get_embedder() -> Embedder | None:
    """Environment: LIT_EMBED=off -> None.  LIT_EMBED_URL (default DEFAULT_URL), LIT_EMBED_MODEL (default
    DEFAULT_MODEL).  (LIT_EMBED_THREADS is no longer read: see OllamaEmbedder.)"""
    if os.environ.get("LIT_EMBED", "").lower() == "off":
        return None
    return OllamaEmbedder(
        url=os.environ.get("LIT_EMBED_URL", DEFAULT_URL),
        model=os.environ.get("LIT_EMBED_MODEL", DEFAULT_MODEL),
    )


def _format_owner_text(owner_kind: str, fields: tuple) -> str | None:
    if owner_kind == "chunk":
        return fields[0]
    if owner_kind == "atom":
        statement, quote, context_json = fields
        context = db.context_text(json.loads(context_json)) if context_json else ""
        return f"{statement}\n{quote or ''}\n{context}".strip()[:ATOM_TEXT_MAX]
    title, section = fields
    if not title and not section:
        return None
    return f"{title or ''}\n{section or ''}"[:PAPER_TEXT_MAX]


def owner_text(con: sqlite3.Connection, owner_kind: str, owner_id: str) -> str | None:
    """The exact text embedded for an owner (SPEC.md 5.2); None when there is nothing to embed."""
    if owner_kind not in _OWNER_SELECTS:
        raise ValueError(f"unknown owner kind {owner_kind!r}")
    source = _OWNER_SELECTS[owner_kind]
    row = con.execute(f"SELECT * FROM ({source}) WHERE id=?", (owner_id,)).fetchone()
    return _format_owner_text(owner_kind, row[1:]) if row is not None else None


def _owners(con: sqlite3.Connection, model: str, kinds: set[str]):
    for kind, source in _OWNER_SELECTS.items():
        if kind not in kinds:
            continue
        last_id = None
        while True:
            after = "" if last_id is None else "WHERE owner.id > ?"
            values = (kind, model) if last_id is None else (kind, model, last_id)
            # Finish the read before yielding so a batch can commit without an open cursor.
            page = con.execute(
                f"""SELECT owner.*, vectors.text_sha256 FROM ({source}) AS owner
                    LEFT JOIN vectors ON vectors.owner_kind = ? AND vectors.model = ?
                                     AND vectors.owner_id = CAST(owner.id AS TEXT)
                    {after} ORDER BY owner.id LIMIT 256""",
                values,
            ).fetchall()
            if not page:
                break
            for row in page:
                yield kind, row
            last_id = page[-1][0]


def _embedding_array(result, size: int) -> np.ndarray:
    array = np.asarray(result, dtype=np.float32)
    if array.ndim != 2 or array.shape[0] != size or array.shape[1] == 0:
        raise ValueError("expected one nonempty embedding vector per text")
    return array


def _store_batch(con, embedder, pending, counts):
    array = _embedding_array(embedder.embed([text for _, _, text, _ in pending]), len(pending))
    created_at = db.now_iso()
    con.executemany(
        "INSERT OR REPLACE INTO vectors (owner_kind, owner_id, model, dim, text_sha256, vec, created_at)"
        " VALUES (?, ?, ?, ?, ?, ?, ?)",
        [(kind, owner_id, embedder.model, array.shape[1], digest, vectors.pack(vec), created_at)
         for (kind, owner_id, _, digest), vec in zip(pending, array)],
    )
    con.commit()
    counts["embedded"] += len(pending)
    for kind, _, _, _ in pending:
        counts["by_kind"][kind] += 1
    pending.clear()


def embed_missing(con: sqlite3.Connection, embedder: Embedder, *, kinds=("atom", "chunk", "paper"),
                  max_items: int | None = None, max_seconds: float | None = None, batch: int = 16) -> dict:
    """Embed every owner whose vector for embedder.model is missing or stale; commit after every batch.
    Returns counts {"embedded": n, "skipped": n, "by_kind": {...}, "seconds": s, "stopped": reason|None}."""
    selected = set(kinds)
    if selected - _OWNER_SELECTS.keys():
        raise ValueError(f"unknown owner kinds: {sorted(selected - _OWNER_SELECTS.keys())}")
    if batch < 1 or (max_items is not None and max_items < 0):
        raise ValueError("batch must be positive and max_items must be nonnegative")

    start = time.monotonic()
    deadline = None if max_seconds is None else start + max_seconds
    counts = {"embedded": 0, "skipped": 0, "by_kind": {kind: 0 for kind in _OWNER_SELECTS if kind in selected},
              "seconds": 0.0, "stopped": None}
    run_id = db.start_run(con, "embed")
    pending = []
    try:
        for kind, row in _owners(con, embedder.model, selected):
            if deadline is not None and time.monotonic() >= deadline:
                counts["stopped"] = "max_seconds"
                break
            text = _format_owner_text(kind, row[1:-1])
            digest = db.sha256_text(text) if text is not None else None
            if digest is None or digest == row[-1]:
                counts["skipped"] += 1
                continue
            if counts["embedded"] == max_items:
                counts["stopped"] = "max_items"
                break
            pending.append((kind, str(row[0]), text, digest))
            if len(pending) == batch or counts["embedded"] + len(pending) == max_items:
                if deadline is not None and time.monotonic() >= deadline:
                    counts["stopped"] = "max_seconds"
                    break
                _store_batch(con, embedder, pending, counts)
        if pending and counts["stopped"] is None:
            if deadline is not None and time.monotonic() >= deadline:
                counts["stopped"] = "max_seconds"
            else:
                _store_batch(con, embedder, pending, counts)
    except Exception as error:
        con.rollback()
        counts["seconds"] = time.monotonic() - start
        db.finish_run(con, run_id, "failed", counts, str(error))
        raise
    counts["seconds"] = time.monotonic() - start
    db.finish_run(con, run_id, "partial" if counts["stopped"] else "ok", counts)
    return counts


def main() -> None:
    parser = argparse.ArgumentParser(description="Embed missing and stale vectors in a literature library")
    parser.add_argument("--db", required=True)
    parser.add_argument("--kinds", default="atom,chunk,paper")
    parser.add_argument("--max-items", type=int)
    parser.add_argument("--max-minutes", type=float)
    parser.add_argument("--batch", type=int, default=16)
    args = parser.parse_args()
    embedder = get_embedder()
    if embedder is None:
        parser.error("LIT_EMBED=off disables embeddings")
    if isinstance(embedder, OllamaEmbedder):
        embedder.batch = args.batch
    max_seconds = None if args.max_minutes is None else args.max_minutes * 60
    with closing(db.open_library(args.db)) as con:
        counts = embed_missing(con, embedder, kinds=args.kinds.split(","), max_items=args.max_items,
                               max_seconds=max_seconds, batch=args.batch)
    vectors.build_cache(args.db, embedder.model)
    print(json.dumps(counts))


if __name__ == "__main__":
    main()
