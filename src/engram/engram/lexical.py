"""Leave-one-card-out MDL literal evidence (within-corpus discrimination)."""
from __future__ import annotations

import math
from typing import Sequence

from .text import norm

_INF = float("inf")


class LexicalIndex:
    """Card texts in normal form, with character and bigram postings."""

    def __init__(self) -> None:
        self.texts: list[str] = []
        self._null: list[bool] = []
        self._post: dict[str, list[int]] = {}
        self._null_len = 0
        self._n_null = 0
        self._held: dict[str, tuple[list[int], list[int], int]] = {}

    def add(self, text: str, *, in_null: bool) -> None:
        i = len(self.texts)
        t = norm(text)
        self.texts.append(t)
        self._null.append(in_null)
        for g in {*t, *(t[k : k + 2] for k in range(len(t) - 1))}:
            self._post.setdefault(g, []).append(i)
        if in_null:
            self._null_len += len(t)
            self._n_null += 1
        self._held.clear()

    def _positions(self, m: int) -> int:
        return max(1, self._null_len - self._n_null * (m - 1))

    def held(self, s: str) -> tuple[list[int], list[int], int]:
        h = self._held.get(s)
        if h is None:
            if len(s) <= 2:
                cand = self._post.get(s, [])
            else:
                posts = [self._post.get(s[k : k + 2]) for k in range(len(s) - 1)]
                cand = min(posts, key=len) if all(p is not None for p in posts) else []
            holders, counts, total = [], [], 0
            for i in cand:
                c = self.texts[i].count(s)
                if c:
                    holders.append(i)
                    counts.append(c)
                    if self._null[i]:
                        total += c
            h = self._held[s] = (holders, counts, total)
        return h

    def evidence(self, q: str, allowed: Sequence[bool]) -> dict[int, tuple[float, str]]:
        n = len(q)
        if n == 0:
            return {}
        lnpos = [0.0] + [math.log(self._positions(m)) for m in range(1, n + 1)]
        spell: list[list[tuple[int, float]]] = [[] for _ in range(n + 1)]
        own: dict[int, dict[tuple[int, int], float]] = {}
        copies: dict[int, list[tuple[int, int]]] = {}
        for a in range(n):
            for b in range(a + 1, n + 1):
                m = b - a
                holders, counts, total = self.held(q[a:b])
                if not holders:
                    if m == 1:
                        spell[b].append((a, lnpos[1]))
                    break
                floor = 1 if m == 1 else 0
                cnt = max(floor, total)
                cost = lnpos[m] - math.log(cnt) if cnt else _INF
                if cnt:
                    spell[b].append((a, cost))
                for i, c in zip(holders, counts):
                    if not allowed[i]:
                        continue
                    loo = cost
                    if self._null[i]:
                        left = max(floor, total - c)
                        loo = lnpos[m] - math.log(left) if left else _INF
                        if loo != cost:
                            own.setdefault(i, {})[(a, b)] = loo
                    if math.log(max(1, len(self.texts[i]) - m + 1)) < loo:
                        copies.setdefault(i, []).append((a, b))
        out: dict[int, tuple[float, str]] = {}
        for i, stretches in copies.items():
            ov = own.get(i, {})
            size = len(self.texts[i])
            ends: list[list[int]] = [[] for _ in range(n + 1)]
            for a, b in stretches:
                ends[b].append(a)
            f = [0.0] + [_INF] * n
            g = [0.0] + [_INF] * n
            prev = [0] * (n + 1)
            copied = [False] * (n + 1)
            for b in range(1, n + 1):
                fb = gb = _INF
                pb, cb = 0, False
                for a, c in spell[b]:
                    c = ov.get((a, b), c)
                    if f[a] + c < fb:
                        fb = f[a] + c
                    if g[a] + c < gb:
                        gb, pb, cb = g[a] + c, a, False
                for a in ends[b]:
                    c = g[a] + math.log(max(1, size - (b - a) + 1))
                    if c < gb:
                        gb, pb, cb = c, a, True
                f[b], g[b], prev[b], copied[b] = fb, gb, pb, cb
            saved = f[n] - g[n]
            if saved > 0:
                best, b = "", n
                while b > 0:
                    a = prev[b]
                    if copied[b] and b - a > len(best):
                        best = q[a:b]
                    b = a
                out[i] = (saved, best.strip())
        return out
