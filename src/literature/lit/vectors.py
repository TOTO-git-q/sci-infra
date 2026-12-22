"""Vector storage and blockwise cosine search over a memory-mapped cache."""
from __future__ import annotations

import heapq
import json
import os
import tempfile
import uuid
import weakref
from contextlib import closing
from pathlib import Path

import numpy as np

from . import db, ids

_BLOCK_ROWS = 32768
_CACHE_STATE = "SELECT count(*), max(rowid) FROM vectors WHERE model=?"


def _normalize(vec: np.ndarray) -> np.ndarray:
    array = np.asarray(vec, dtype=np.float64)
    norm = np.linalg.norm(array, axis=-1, keepdims=True)
    return (array / np.where(norm == 0, 1, norm)).astype(np.float32)


def pack(vec: np.ndarray) -> bytes:
    """L2-normalize, convert to float16 little-endian bytes."""
    return _normalize(vec).astype("<f2").tobytes()


def unpack(blob: bytes, dim: int) -> np.ndarray:
    """float16 little-endian bytes -> float32 array of length dim."""
    return np.frombuffer(blob, "<f2", dim).astype(np.float32)


def _cache_paths(db_path: Path, model: str) -> tuple[Path, Path]:
    prefix = f"{db_path.stem}.{ids.slug(model)}.vec"
    return db_path.with_name(prefix + ".npy"), db_path.with_name(prefix + ".json")


def build_cache(db_path: Path, model: str) -> Path:
    """(Re)write the .vec.npy / .vec.json cache for one model atomically; return the .npy path."""
    npy_path, json_path = _cache_paths(Path(db_path), model)
    temporary_paths = []
    try:
        for path in (npy_path, json_path):
            with tempfile.NamedTemporaryFile(dir=path.parent, prefix=f".{path.name}.",
                                             delete=False) as temporary:
                temporary_paths.append(Path(temporary.name))
        npy_temp, json_temp = temporary_paths

        with closing(db.open_library(db_path, readonly=True)) as con:
            con.execute("BEGIN")
            count, max_rowid = con.execute(_CACHE_STATE, (model,)).fetchone()
            rows = con.execute(
                "SELECT owner_kind, owner_id, dim, vec FROM vectors WHERE model=? ORDER BY rowid",
                (model,),
            )
            first = rows.fetchone()
            dim = first["dim"] if first is not None else 0
            matrix = np.lib.format.open_memmap(npy_temp, mode="w+", dtype="<f2", shape=(count, dim))
            owner_ids = []
            try:
                row = first
                while row is not None:
                    if row["dim"] != dim:
                        raise ValueError(f"inconsistent vector dimensions for model {model!r}")
                    matrix[len(owner_ids)] = np.frombuffer(row["vec"], "<f2", dim)
                    owner_ids.append((row["owner_kind"], row["owner_id"]))
                    row = rows.fetchone()
                matrix.flush()
            finally:
                del matrix

        metadata = {"model": model, "dim": dim, "count": count, "max_rowid": max_rowid, "ids": owner_ids}
        json_temp.write_text(json.dumps(metadata, ensure_ascii=False), encoding="utf-8")
        os.replace(npy_temp, npy_path)
        os.replace(json_temp, json_path)
    finally:
        for temporary in temporary_paths:
            temporary.unlink(missing_ok=True)
    return npy_path


def _remove_mapping(mapping, link: Path) -> None:
    mapping.close()
    link.unlink(missing_ok=True)


def _load_matrix(path: Path) -> np.memmap:
    if os.name != "nt":
        return np.load(path, mmap_mode="r")

    # Windows prevents replacing the name used to open a file mapping.
    link = path.with_name(f".{path.name}.{uuid.uuid4().hex}")
    os.link(path, link)
    try:
        matrix = np.load(link, mmap_mode="r")
    except BaseException:
        link.unlink()
        raise
    weakref.finalize(matrix, _remove_mapping, matrix._mmap, link)
    return matrix


class VectorIndex:
    def __init__(self, db_path, model: str):
        self._db_path = Path(db_path)
        self._model = model
        self._npy_path, self._json_path = _cache_paths(self._db_path, model)
        self._index = None
        self.refresh()

    def refresh(self) -> bool:
        """Reload when the vectors table changed since the cache was built.  True when reloaded."""
        with closing(db.open_library(self._db_path, readonly=True)) as con:
            state = tuple(con.execute(_CACHE_STATE, (self._model,)).fetchone())

        files_exist = self._npy_path.is_file() and self._json_path.is_file()
        if self._index is not None and files_exist:
            cached, _ = self._index
            if (cached["count"], cached["max_rowid"]) == state:
                return False

        metadata = None
        if files_exist:
            metadata = json.loads(self._json_path.read_text(encoding="utf-8"))
        if (metadata is None or metadata["model"] != self._model
                or (metadata["count"], metadata["max_rowid"]) != state):
            build_cache(self._db_path, self._model)
            metadata = json.loads(self._json_path.read_text(encoding="utf-8"))

        self._index = metadata, _load_matrix(self._npy_path)
        return True

    def topk(self, query_vec: np.ndarray, k: int = 50, kinds=("atom", "chunk")) -> list[tuple[str, str, float]]:
        """[(owner_kind, owner_id, cosine)] best first, only owners of the given kinds."""
        metadata, matrix = self._index
        if not len(matrix) or k <= 0:
            return []
        owner_ids = metadata["ids"]
        kinds = set(kinds)
        if not kinds:
            return []
        query = _normalize(query_vec)

        def candidates():
            for start in range(0, len(matrix), _BLOCK_ROWS):
                block = matrix[start:start + _BLOCK_ROWS]
                scores = block.astype(np.float32) @ query
                for row, score in enumerate(scores, start):
                    if owner_ids[row][0] in kinds:
                        yield float(score), -row

        return [(*owner_ids[-row], score) for score, row in heapq.nlargest(k, candidates())]
