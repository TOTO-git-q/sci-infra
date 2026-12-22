"""In-memory index of active and archived cards, unit vectors, MDL postings, and private-name lexicon."""
from __future__ import annotations

import json
import re
import sqlite3
from typing import Any

import numpy as np

from .lexical import LexicalIndex
from .text import card_hook, card_units, extract_atoms, is_private_core_name, norm

UNITS_SQL = """
CREATE TABLE IF NOT EXISTS units (
    model TEXT NOT NULL,
    card_id TEXT NOT NULL REFERENCES engrams(id) ON DELETE CASCADE,
    ord INTEGER NOT NULL,
    text TEXT NOT NULL,
    vec BLOB NOT NULL,
    PRIMARY KEY (model, card_id, ord)
);
"""

CARD_FIELDS = (
    "id",
    "kind",
    "title",
    "content",
    "project",
    "tags_json",
    "source_agent",
    "source_ref",
    "event_date",
    "created_at",
    "content_hash",
    "status",
    "superseded_by",
    "retired_at",
    "retire_note",
)


def embed_text(title: str, unit: str, ordinal: int) -> str:
    return title if ordinal == 0 else f"{title}\n{unit}"


class MemoryIndex:
    def __init__(self, model_id: str, dim: int) -> None:
        self.model_id, self.dim = model_id, dim
        self.ids: list[str] = []
        self.pos: dict[str, int] = {}
        self.rows: list[dict[str, Any]] = []
        self.status: list[str] = []
        self.unit_start: list[int] = []
        self.unit_texts: list[str] = []
        self.unit_card: list[int] = []
        self.unit_card_arr = np.zeros(0, dtype=np.int64)
        self.missing: list[str] = []
        self.lex = LexicalIndex()

        self.hooks: list[str] = []
        self.strict_core_atoms: list[set[str]] = []
        self.core_atoms: list[set[str]] = []
        self.all_atoms: list[set[str]] = []
        self.df_active: dict[str, int] = {}
        self.private_lexicon: set[str] = set()
        self.private_counts: dict[str, int] = {}

        self._raw = np.zeros((0, dim), dtype=np.float16)
        self._has_vec = np.zeros(0, dtype=bool)
        self._pending: list[tuple[np.ndarray, np.ndarray]] = []
        self.V = np.zeros((0, dim), dtype=np.float32)
        self.mean = np.zeros(dim, dtype=np.float32)

    def __len__(self) -> int:
        return len(self.ids)

    def units_of(self, i: int) -> range:
        end = self.unit_start[i + 1] if i + 1 < len(self.unit_start) else len(self.unit_texts)
        return range(self.unit_start[i], end)

    def add(self, row: dict[str, Any], units: list[str], vecs: np.ndarray | None) -> None:
        i = len(self.ids)
        is_act = row["status"] == "active"
        self.ids.append(row["id"])
        self.pos[row["id"]] = i
        self.rows.append(row)
        self.status.append(row["status"])
        self.unit_start.append(len(self.unit_texts))
        self.unit_texts += units
        self.unit_card += [i] * len(units)
        self.lex.add(row["title"] + "\n" + row["content"], in_null=is_act)

        tags_list = json.loads(row.get("tags_json") or "[]")
        tags_str = " ".join(tags_list)
        proj = row.get("project") or "global"
        proj_str = "" if proj == "global" else proj
        hk = card_hook(row["content"])
        self.hooks.append(hk)

        sca = extract_atoms(f"{row['title']} {tags_str} {proj_str} {row['id']}")
        ca = sca | (extract_atoms(hk) if hk else set())
        aa = ca | extract_atoms(row["content"])
        self.strict_core_atoms.append(sca)
        self.core_atoms.append(ca)
        self.all_atoms.append(aa)

        if is_act:
            for a in aa:
                self.df_active[a] = self.df_active.get(a, 0) + 1
            priv_here: set[str] = set()
            for a in sca:
                if is_private_core_name(a) and not a.startswith("em_") and not re.fullmatch(r"[0-9a-f]{10}", a):
                    self.private_lexicon.add(a)
                    priv_here.add(a)
                elif re.fullmatch(r"em_[0-9a-f]{10}", a):
                    self.private_lexicon.add(a)
            if proj_str and proj_str not in ("workspace", "global", "claude-workspace") and len(proj_str) >= 3:
                pn = norm(proj_str)
                self.private_lexicon.add(pn)
                priv_here.add(pn)
            for a in priv_here:
                self.private_counts[a] = self.private_counts.get(a, 0) + 1

        if vecs is None or vecs.shape != (len(units), self.dim):
            vecs = np.zeros((len(units), self.dim), dtype=np.float16)
            if is_act:
                self.missing.append(row["id"])
            has = np.zeros(len(units), dtype=bool)
        else:
            has = np.ones(len(units), dtype=bool)
        self._pending.append((vecs.astype(np.float16, copy=False), has))

    def finalize(self) -> "MemoryIndex":
        self.unit_card_arr = np.asarray(self.unit_card, dtype=np.int64)
        if self._pending:
            self._raw = np.vstack([self._raw, *(v for v, _ in self._pending)])
            self._has_vec = np.concatenate([self._has_vec, *(h for _, h in self._pending)])
            self._pending = []
        if self._has_vec.any():
            self.mean = self._raw[self._has_vec].mean(axis=0, dtype=np.float32)
            c = self._raw.astype(np.float32) - self.mean
            c[~self._has_vec] = 0.0
            n = np.linalg.norm(c, axis=1, keepdims=True)
            self.V = np.divide(c, n, out=np.zeros_like(c), where=n > 0)
        else:
            self.V = np.zeros(self._raw.shape, dtype=np.float32)
        return self

    def center(self, q: np.ndarray) -> np.ndarray:
        c = q - self.mean
        n = float(np.linalg.norm(c))
        return c / n if n > 0 else c

    @property
    def has_vectors(self) -> bool:
        return bool(self._has_vec.any())

    def unit_has_vec(self) -> np.ndarray:
        return self._has_vec


def build(con: sqlite3.Connection, model_id: str, dim: int) -> MemoryIndex:
    ix = MemoryIndex(model_id, dim)
    stored: dict[str, dict[int, tuple[str, bytes]]] = {}
    for cid, k, text, vec in con.execute("SELECT card_id, ord, text, vec FROM units WHERE model=?", (model_id,)):
        stored.setdefault(cid, {})[k] = (text, vec)
    cols = ", ".join(CARD_FIELDS)
    for r in con.execute(
        f"SELECT {cols} FROM engrams WHERE status IN ('active','archived','superseded') ORDER BY created_at, id"
    ):
        row = dict(zip(CARD_FIELDS, r))
        units = card_units(row["title"], row["content"])
        have = stored.get(row["id"], {})
        vecs = None
        if len(have) == len(units) and all(
            have.get(k, ("",))[0] == embed_text(row["title"], u, k) for k, u in enumerate(units)
        ):
            vecs = np.vstack([np.frombuffer(have[k][1], dtype=np.float16) for k in range(len(units))])
        ix.add(row, units, vecs)
    return ix.finalize()
