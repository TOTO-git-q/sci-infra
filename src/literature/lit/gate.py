"""Library-specific similarity gate over cached paper title embeddings, and the filters a watch can name
instead of it."""
from __future__ import annotations

import json
import math
import os
import re
import tempfile
from pathlib import Path

import numpy as np

from . import db, ids


class GateUnavailable(Exception):
    """The embedder could not provide embeddings for the gate."""


def title_text(title, extra_json) -> str | None:
    if title and (text := title.strip()):
        return text
    try:
        extra = json.loads(extra_json) if extra_json else {}
    except (TypeError, ValueError):
        return None
    citation = extra.get("citation") if isinstance(extra, dict) else None
    return (citation.strip() or None) if isinstance(citation, str) else None


def _embed(embedder, texts):
    try:
        vectors = np.asarray(embedder.embed(texts), dtype=np.float32)
        if (vectors.ndim != 2 or vectors.shape[0] != len(texts)
                or not vectors.shape[1] or not np.isfinite(vectors).all()):
            raise ValueError("invalid title embeddings")
        return vectors
    except Exception as exc:
        raise GateUnavailable(str(exc)) from exc


def _normalize(rows):
    norms = np.linalg.norm(rows, axis=-1, keepdims=True)
    return rows / np.where(norms == 0, 1, norms)


def _read_cache(matrix_path, metadata_path, model):
    try:
        metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
        if metadata["model"] == model:
            matrix = np.load(matrix_path, allow_pickle=False)
            if (matrix.dtype == np.dtype("float16")
                    and matrix.shape == (len(metadata["keys"]), metadata["dim"])
                    and len(metadata["keys"]) == len(metadata["sha"])):
                return metadata, matrix
    except (OSError, ValueError, KeyError, TypeError, EOFError):
        pass
    return {"keys": [], "sha": []}, np.empty((0, 0), dtype=np.float16)


def _write_cache(matrix_path, metadata_path, matrix, metadata):
    matrix_path.parent.mkdir(parents=True, exist_ok=True)
    temporary = []
    try:
        with tempfile.NamedTemporaryFile(dir=matrix_path.parent, delete=False) as handle:
            temporary.append(Path(handle.name))
            np.save(handle, matrix)
        with tempfile.NamedTemporaryFile(dir=metadata_path.parent, delete=False) as handle:
            temporary.append(Path(handle.name))
            handle.write(json.dumps(metadata, ensure_ascii=False).encode("utf-8"))
        os.replace(temporary[0], matrix_path)
        os.replace(temporary[1], metadata_path)
    finally:
        for path in temporary:
            path.unlink(missing_ok=True)


def _top_mean(scores, k):
    return np.partition(scores, scores.shape[-1] - k, axis=-1)[..., -k:].mean(axis=-1)


def _threshold(matrix, k, percentile):
    n = len(matrix)
    if n < 2:
        # With no other papers to compare, accept any cosine score.
        return -1.0
    means = np.empty(n, dtype=np.float32)
    for start in range(0, n, 1024):
        block = matrix[start:start + 1024] @ matrix.T
        row = np.arange(len(block))
        block[row, start + row] = -np.inf
        means[start:start + len(block)] = _top_mean(block, min(k, n - 1))
    return float(np.percentile(means, percentile))


class Gate:
    def __init__(self, con, db_path, embedder, *, k=5, percentile=10, min_papers=20, cache_dir=None):
        papers = [
            (key, text, db.sha256_text(text))
            for key, title, extra in con.execute("SELECT paper_key, title, extra_json FROM papers ORDER BY paper_key")
            if (text := title_text(title, extra)) is not None
        ]
        self.n_papers = len(papers)
        self.enabled = self.n_papers >= min_papers
        self._embedder = embedder
        self._k = k
        if k < 1:
            raise ValueError("k must be positive")

        db_path = Path(db_path)
        directory = Path(cache_dir) if cache_dir is not None else db_path.parent
        prefix = f"{db_path.stem}.{ids.slug(embedder.model)}.titles"
        matrix_path = directory / f"{prefix}.npy"
        metadata_path = directory / f"{prefix}.json"
        cached, matrix = _read_cache(matrix_path, metadata_path, embedder.model)
        keys = [key for key, _, _ in papers]
        hashes = [sha for _, _, sha in papers]
        same_rows = keys == cached["keys"] and hashes == cached["sha"]
        if not same_rows:
            cached_rows = dict(zip(zip(cached["keys"], cached["sha"]), matrix))
            missing = [(key, text, sha) for key, text, sha in papers if (key, sha) not in cached_rows]
            for start in range(0, len(missing), 64):
                batch = missing[start:start + 64]
                vectors = _embed(embedder, [text for _, text, _ in batch]).astype(np.float16)
                cached_rows.update(((key, sha), vector) for (key, _, sha), vector in zip(batch, vectors))
            matrix = (np.stack([cached_rows[key, sha] for key, _, sha in papers])
                      if papers else np.empty((0, 0), dtype=np.float16))

        self._matrix = _normalize(matrix.astype(np.float32))
        threshold = cached.get("threshold")
        valid_threshold = (isinstance(threshold, (float, int)) and math.isfinite(threshold)
                           if self.enabled else threshold is None and "threshold" in cached)
        if (not same_rows or not valid_threshold or cached.get("k") != k
                or cached.get("percentile") != percentile):
            threshold = _threshold(self._matrix, k, percentile) if self.enabled else None
            _write_cache(matrix_path, metadata_path, matrix,
                         {"model": embedder.model, "dim": matrix.shape[1], "keys": keys,
                          "sha": hashes, "threshold": threshold, "k": k, "percentile": percentile})
        self.threshold = threshold

    def check(self, title) -> tuple[bool, float | None]:
        if not self.enabled or not self.n_papers or not (title := title.strip()):
            return True, None
        vector = _normalize(_embed(self._embedder, [title])[0])
        score = float(_top_mean(self._matrix @ vector, min(self._k, self.n_papers)))
        return score >= self.threshold, score


_ISSN = re.compile(r"^\d{4}-\d{3}[\dX]$")
_TAG = re.compile(r"<[^>]+>")


def record_issns(rec: dict) -> list[str]:
    """The ISSNs a Europe PMC core record names: journalInfo.journal issn / essn and journalIssn (";"-separated),
    upper-cased, malformed ones dropped."""
    info = rec.get("journalInfo") if isinstance(rec.get("journalInfo"), dict) else {}
    journal = info.get("journal") if isinstance(info.get("journal"), dict) else {}
    found = [value for value in (journal.get("issn"), journal.get("essn")) if isinstance(value, str)]
    if isinstance(rec.get("journalIssn"), str):
        found.extend(rec["journalIssn"].split(";"))
    return [issn for issn in dict.fromkeys(value.strip().upper() for value in found) if _ISSN.match(issn)]


class WatchFilters:
    """The filters a watch spec can name instead of the vector gate (all optional, patterns case-insensitive):

    - "journals": a whitelist name in config["journals"] ([{"name", "issns", "tier"}]): the record's ISSN must
      be on it;
    - "exclude_regex": must not match the record's title + abstract (HTML tags removed), checked before the
      full text is fetched;
    - "require_regex", "require_also_regex": must each match the paper's methods text (its sections of kind
      "methods"), checked on the parsed full text.

    check_record / check_text return None (pass) or the reason for crawl_seen.detail."""

    KEYS = ("journals", "exclude_regex", "require_regex", "require_also_regex")

    @classmethod
    def from_spec(cls, spec: dict, config: dict) -> WatchFilters | None:
        return cls(spec, config) if any(spec.get(key) for key in cls.KEYS) else None

    def __init__(self, spec: dict, config: dict):
        name = spec.get("journals")
        self.issns = ({issn.upper() for journal in config["journals"][name] for issn in journal["issns"]}
                      if name else None)
        self.exclude = re.compile(spec["exclude_regex"], re.I) if spec.get("exclude_regex") else None
        self.require = [(key, re.compile(spec[key], re.I))
                        for key in ("require_regex", "require_also_regex") if spec.get(key)]

    def check_record(self, rec: dict) -> str | None:
        if self.issns is not None and self.issns.isdisjoint(record_issns(rec)):
            return "journal_not_listed"
        if self.exclude is not None:
            title = str(rec.get("title") or "").strip()
            abstract = _TAG.sub(" ", str(rec.get("abstractText") or ""))
            if self.exclude.search(title + " \n " + abstract):
                return "exclude_regex"
        return None

    def check_text(self, parsed: dict) -> str | None:
        if not self.require:
            return None
        methods = "\n\n".join(section["text"] for section in parsed["sections"]
                              if section["kind"] == "methods" and section["text"])
        if not methods:
            return "no_methods_text"
        return next((key for key, pattern in self.require if not pattern.search(methods)), None)
