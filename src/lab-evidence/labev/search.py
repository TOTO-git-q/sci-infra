"""Retrieval over what a project holds: passages (FTS5 + vectors), values and notes (lexical + vectors),
and locating a quotation inside source text.

A stored vector is used only while it still belongs to its text: next to every vector sit the digest of the exact
string that was embedded and the id of the embedding profile.  Anything else counts as missing and is recomputed.
"""
from __future__ import annotations

import difflib
import queue
import re
import threading

import numpy as np

from . import embed, textio
from .store import Store

_jobs: "queue.Queue[tuple[Store, str, list[int]]]" = queue.Queue()
_worker_started = threading.Lock()
_worker: list[threading.Thread] = []
_embed_lock = threading.Lock()
SYNC_CAP = 260  # texts we are willing to embed while the caller waits (~25 ms each)


def _work():
    while True:
        store, kind, ids = _jobs.get()
        try:
            _embed_missing(store, kind, ids, cap=None)
        except Exception:
            pass
        finally:
            _jobs.task_done()


def embed_later(store: Store, kind: str, ids: list[int]) -> None:
    """Queue embedding in the background so later questions are instant."""
    if not ids or not embed.available():
        return
    with _worker_started:
        if not _worker:
            t = threading.Thread(target=_work, daemon=True, name="labev-embed")
            t.start()
            _worker.append(t)
    _jobs.put((store, kind, ids))


def texts_for(store: Store, kind: str, ids: list[int]) -> dict[int, str]:
    """The text each vector stands for, read now."""
    out: dict[int, str] = {}
    for i in range(0, len(ids), 500):
        part = ids[i:i + 500]
        ph = ",".join("?" * len(part))
        if kind == "p":
            for r in store.q(f"SELECT id, section, text FROM passage WHERE id IN ({ph})", part):
                out[r["id"]] = f"{r['section']}: {r['text']}" if r["section"] else r["text"]
        elif kind == "v":
            for r in store.q(f"SELECT id, name, label, unit FROM value WHERE id IN ({ph})", part):
                out[r["id"]] = f"{r['name'].replace('_', ' ').replace('.', ' ')} — {r['label'] or ''} {r['unit'] or ''}"
        elif kind == "n":
            for r in store.q(f"SELECT id, text FROM note WHERE id IN ({ph})", part):
                out[r["id"]] = r["text"]
    return out


def _embed_missing(store: Store, kind: str, ids: list[int], cap: int | None) -> dict[int, np.ndarray]:
    prof = embed.profile_id()
    if not prof:
        return {}
    texts = texts_for(store, kind, ids)
    want = {i: embed.digest(texts[i]) for i in ids if i in texts}

    def usable(found: dict) -> dict[int, np.ndarray]:
        return {i: embed.unpack(blob) for i, (blob, sha) in found.items() if sha == want.get(i)}

    have = usable(store.get_vecs(kind, list(want), prof))
    missing = [i for i in want if i not in have]
    if not missing:
        return have
    if cap is not None and len(missing) > cap:
        embed_later(store, kind, missing[cap:])
        missing = missing[:cap]
    for s in range(0, len(missing), 32):
        chunk = missing[s:s + 32]
        with _embed_lock:  # the background worker and a waiting caller share the work instead of repeating it
            fresh = usable(store.get_vecs(kind, chunk, prof))
            have.update(fresh)
            todo = [i for i in chunk if i not in fresh]
            if not todo:
                continue
            vecs = embed.encode([texts[i] for i in todo])
            if vecs is None:
                break
            with store.tx():   # a vector is stored only next to the words it was computed from
                still = texts_for(store, kind, todo)
                keep = {i: (embed.pack(v), want[i]) for i, v in zip(todo, vecs)
                        if i in still and embed.digest(still[i]) == want[i]}
                store.put_vecs(kind, keep, prof)
            have.update({i: v for i, v in zip(todo, vecs)})
    return have


def query_vec(text: str) -> np.ndarray | None:
    v = embed.encode([text], query=True)
    return None if v is None else v[0]


def fts_query(question: str) -> str:
    """An FTS5 expression that cannot be malformed: quoted latin words joined by OR ('' when there are none)."""
    words = [w for w in re.findall(r"[A-Za-z][A-Za-z0-9\-]{2,}", question) if w.lower() not in textio._STOP]
    return " OR ".join('"' + w.replace('"', "") + '"' for w in dict.fromkeys(words)) if words else ""


def passages(store: Store, sids: list[int], question: str, k: int = 6, pid: str = "") -> tuple[list[dict], str]:
    """Top passages for a question across the given sources (the editions this project reads)
    -> (rows with 'score', note)."""
    rows = store.passages_of(sids, pid)
    if not rows:
        return [], ""
    by_id = {r["id"]: r for r in rows}
    fts = store.fts_passages(fts_query(question), sids, 50, pid)
    fts_rank = {r["id"]: i for i, r in enumerate(fts)}
    vec_rank: dict[int, int] = {}
    cos: dict[int, float] = {}
    note = ""
    qv = query_vec(question) if embed.available() else None
    if qv is not None:
        vecs = _embed_missing(store, "p", list(by_id), cap=SYNC_CAP)
        if len(vecs) < len(by_id):
            note = f"semantic index {len(vecs)}/{len(by_id)} passages (rest is being built; keyword match used meanwhile)"
        if vecs:
            ids = list(vecs)
            sims = np.stack([vecs[i] for i in ids]) @ qv
            order = np.argsort(-sims)
            for rank, j in enumerate(order[:80]):
                vec_rank[ids[j]] = rank
            cos = {ids[j]: float(sims[j]) for j in order[:80]}
    elif not fts:
        note = "no semantic model and no keyword overlap; rephrase with words that appear in the text"
    scores: dict[int, float] = {}
    for rid, r in fts_rank.items():
        scores[rid] = scores.get(rid, 0) + 1 / (60 + r)
    for rid, r in vec_rank.items():
        scores[rid] = scores.get(rid, 0) + 1.3 / (60 + r)
    for rid in scores:  # an answer usually lives in running text; captions and table rows only win on merit
        row = by_id[rid]
        if row["kind"] != "p" or len(row["text"]) < 90:
            scores[rid] *= 0.8
    top = sorted(scores, key=lambda i: -scores[i])[:k]
    out = []
    for rid in top:
        r = dict(by_id[rid])
        r["score"] = scores[rid]
        r["cos"] = cos.get(rid)
        out.append(r)
    return out, note


def strength(cos: float | None) -> float:
    """Map e5 cosine (noise floor ~0.74) onto 0..1."""
    if cos is None:
        return 0.0
    return float(min(1.0, max(0.0, (cos - 0.76) / 0.14)))


def rank_texts(store: Store, kind: str, items: list[tuple[int, str]], query: str) -> list[tuple[int, float]]:
    """Score short texts (values, notes) against a query: lexical overlap blended with embeddings."""
    if not items:
        return []
    qt = textio.content_tokens(query)
    lex = {}
    for ref, text in items:
        tt = textio.content_tokens(text)
        lex[ref] = len(qt & tt) / max(1, len(qt)) if qt else 0.0
    sem: dict[int, float] = {}
    qv = query_vec(query) if embed.available() else None
    if qv is not None:
        vecs = _embed_missing(store, kind, [r for r, _ in items], cap=SYNC_CAP)
        for ref, v in vecs.items():
            sem[ref] = strength(float(v @ qv))
    scored = [(ref, 0.55 * lex[ref] + 0.45 * sem.get(ref, 0.0) if sem else lex[ref]) for ref, _ in items]
    return sorted(scored, key=lambda x: -x[1])


def similarity(texts_a: list[str], texts_b: list[str]) -> np.ndarray | None:
    """Cosine matrix between two lists of texts (a as queries), or None without the model."""
    if not texts_a or not texts_b:
        return None
    a = embed.encode(texts_a, query=True)
    b = embed.encode(texts_b)
    if a is None or b is None:
        return None
    return a @ b.T


# ---------------------------------------------------------------- quotes
def locate_quote(passages_rows: list[dict], quote: str) -> dict:
    """Find a quotation in passages. -> {verdict: verbatim|near|altered|partial|absent, ratio, row, rows, diff}.
    'altered': the wording matches but a number or a comparison sign differs.

    Compared word by word, and sign by sign: "p < 0.05" is not "p > 0.05", "−1.2" is not "1.2", "0.05" is not "0.5".
    """
    qt = textio.quote_tokens(quote)
    if len([t for t in qt if t[0].isalnum()]) < 4:
        return {"verdict": "short", "ratio": 0.0}
    qs = " ".join(qt)
    toks = [textio.quote_tokens(r["text"]) for r in passages_rows]
    joined = [" ".join(t) for t in toks]

    def has(hay: str) -> bool:
        return f" {qs} " in f" {hay} "

    for i, s in enumerate(joined):
        if has(s):
            return {"verdict": "verbatim", "ratio": 1.0, "row": passages_rows[i]}
    for i in range(len(joined) - 1):
        if passages_rows[i]["source_id"] == passages_rows[i + 1]["source_id"] and has(joined[i] + " " + joined[i + 1]):
            return {"verdict": "verbatim", "ratio": 1.0, "row": passages_rows[i], "rows": passages_rows[i:i + 2]}
    n = 3 if len(qt) < 12 else 4
    shingles = {" ".join(qt[i:i + n]) for i in range(len(qt) - n + 1)}
    votes = []
    for i, t in enumerate(toks):
        ps = {" ".join(t[j:j + n]) for j in range(len(t) - n + 1)}
        votes.append((len(shingles & ps), i))
    votes.sort(reverse=True)
    best = {"verdict": "absent", "ratio": 0.0}
    for hits, i in votes[:4]:
        if hits == 0 and best["ratio"] > 0:
            break
        window = toks[i] + (toks[i + 1] if i + 1 < len(toks) and
                            passages_rows[i]["source_id"] == passages_rows[i + 1]["source_id"] else [])
        sm = difflib.SequenceMatcher(None, qt, window, autojunk=False)
        run = 3 if len(qt) >= 8 else 2  # scattered single-word coincidences are not a match
        matched = sum(b.size for b in sm.get_matching_blocks() if b.size >= run)
        ratio = matched / len(qt)
        if ratio > best["ratio"]:
            diff, altered = [], False
            for op, a0, a1, b0, b1 in sm.get_opcodes() if ratio >= 0.9 else []:
                hard = any(not t[0].isalpha() for t in qt[a0:a1] + window[b0:b1])     # a number or a sign is involved
                if op == "replace":
                    diff.append(f"“{' '.join(qt[a0:a1])}” ≠ “{' '.join(window[b0:b1])}”")
                    altered = altered or hard
                elif op == "delete" and 0 < a0 and a1 < len(qt):
                    diff.append(f"“{' '.join(qt[a0:a1])}” not in source")
                    altered = altered or hard
                elif op == "insert" and 0 < a0 < len(qt):
                    diff.append(f"source also has “{' '.join(window[b0:b1][:8])}”")
                    altered = altered or hard
            # a quotation whose words match but whose number or comparison sign does not is not "nearly" the source
            verdict = ("altered" if altered else "near") if ratio >= 0.9 else "partial" if ratio >= 0.6 else "absent"
            best = {"verdict": verdict, "ratio": ratio, "row": passages_rows[i], "diff": diff[:4]}
    return best
