"""check: read a draft the way a sceptical reviewer would, but mechanically.

Every number is tied to a recorded value (or to a reference document) at the precision shown; numbers that came
from an older version are called stale; statistics that contradict each other inside a sentence are recomputed;
references are looked up; quotations are searched for in the source text.
"""
from __future__ import annotations

import math
import re
import time
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path

from . import calc, numbers, search, textio, values
from .numbers import Group, Tok
from .store import Store
from .textio import Seg
from .values import Fact

SEV = {3: "✗", 2: "!", 1: "·"}


@dataclass
class Issue:
    kind: str       # stale unbacked conflict inconsistent against abstract ref cite quote figure
    loc: str
    snippet: str
    msg: str
    sev: int = 2
    seg: int = -1
    start: int = 0
    end: int = 0
    zh: str = ""   # the same message for the human-facing receipts page


@dataclass
class Mark:
    seg: int
    tok: Tok
    status: str = "weak"   # ok doc derived stale unbacked conflict weak skip
    fact: Fact | None = None
    note: str = ""
    ver: int | None = None   # the version of the value the text shows (older than the current one when stale)
    told: bool = False       # an issue has already been raised for this number
    hint: str = ""           # what the reader can do about an unbacked number (English, for the issue line)
    tie: str = ""            # for a backed number, what ties it to its value: composite | rare | words | value
    ledger: str = ""         # what the ledger said, when a reference document then overruled it


@dataclass
class Result:
    target: str
    segs: list[Seg]
    marks: list[Mark] = field(default_factory=list)
    issues: list[Issue] = field(default_factory=list)
    refs: list = field(default_factory=list)       # refcheck.Entry
    cites: list = field(default_factory=list)      # (seg index, start, end, entry numbers, status)
    figures: list[dict] = field(default_factory=list)
    counts: dict = field(default_factory=dict)
    meta: dict = field(default_factory=dict)
    has_facts: bool = True


def snippet(text: str, start: int, end: int, pad: int = 36) -> str:
    a, b = max(0, start - pad), min(len(text), end + pad)
    s = text[a:b].replace("\n", " ")
    return ("…" if a > 0 else "") + s + ("…" if b < len(text) else "")


def sentence_span(text: str, start: int, end: int) -> tuple[int, int]:
    """Offsets of the sentence(s) around a span."""
    pos = 0
    for s in textio.split_sentences(text):
        j = text.find(s, pos)
        if j < 0:
            continue
        if j <= start < j + len(s) + 2:
            return j, max(j + len(s), end)
        pos = j + len(s)
    return 0, len(text)


def sentence_at(text: str, start: int, end: int) -> str:
    """The sentence(s) around a span: the right context for deciding what a number is about."""
    a, b = sentence_span(text, start, end)
    return text[a:b]


# ---------------------------------------------------------------- binding numbers to facts
_AGREE = {"est": {"est", "cell", "x", "doc"}, "plain": {"est", "cell", "x", "n", "doc"}, "pct": {"est", "cell", "x", "doc"},
          "lo": {"lo", "cell", "doc"}, "hi": {"hi", "cell", "doc"}, "p": {"p", "cell", "doc"}, "q": {"q", "cell", "doc"},
          "n": {"n", "est", "cell", "doc"}, "k": {"n", "est", "cell", "doc"}, "N": {"n", "est", "cell", "doc"},
          "sd": {"x", "est", "cell", "doc"}, "stat": {"x", "est", "cell", "doc"}, "fold": {"est", "cell", "x", "doc"}}
_P_NEARBY = re.compile(r"(?<![A-Za-z])[Pp](?![A-Za-z])|[Pp][-‐ ]?values?|significan|显著|P\s?值")


class Binder:
    def __init__(self, facts: list[Fact]):
        self.cur = [f for f in facts if f.current]
        self.old = [f for f in facts if not f.current]
        self.cur_facet = {(f.name.lower(), f.facet): f for f in self.cur}
        self._idx: dict = {}
        self._lab: dict[int, set[str]] = {}

    def _index(self, which: str, d: int, pct: bool):
        key = (which, d, pct)
        if key not in self._idx:
            m: dict[str, list[Fact]] = defaultdict(list)
            for f in (self.cur if which == "cur" else self.old):
                if pct and (abs(f.num) > 1 or numbers.unit_key(f.unit) == "%"):
                    continue     # a value recorded in % is already in percentage points: it is never multiplied again
                for k in numbers.rounded_keys(f.num * 100 if pct else f.num, d):
                    m[k].append(f)
            self._idx[key] = m
        return self._idx[key]

    def lookup(self, tok: Tok, which: str = "cur", p_like: bool = False) -> list[Fact]:
        """Recorded numbers that show as this token.  Only numbers of a compatible kind come back: a raw P never
        backs an adjusted one, a count never backs a concentration, and a value stated in one unit never backs a
        number written in another.  p_like: the token sits where a bare number may be a P value (a table column, or
        a sentence about significance)."""
        pool = self.cur if which == "cur" else self.old
        if tok.role in ("p", "q") and tok.cmp != "=":
            return [f for f in pool if f.role == tok.role and numbers.p_consistent(tok, f.num)]
        if tok.sig or tok.decimals > 8:
            out = [f for f in pool if numbers.tok_matches(tok, f.num, points=numbers.unit_key(f.unit) == "%")]
        else:
            key = numbers.tok_key(tok)
            out = list(self._index(which, tok.decimals, False).get(key, []))
            if tok.pct:
                out += self._index(which, tok.decimals, True).get(key, [])
        out = [f for f in out if f.dec is None or f.dec >= tok.decimals]
        out = [f for f in out if numbers.units_agree(tok.unit, f.unit)
               and not (f.role == "n" and tok.unit not in ("", "%"))]
        if tok.role in ("p", "q"):
            return [f for f in out if f.role in (tok.role, "doc", "cell")]
        plain = [f for f in out if f.role not in ("p", "q")]
        return plain or (out if p_like else [])

    def label_tokens(self, f: Fact) -> set[str]:
        got = self._lab.get(id(f))
        if got is None:
            got = textio.content_tokens(f.label.replace("_", " ").replace(".", " "))
            self._lab[id(f)] = got
        return got

    def score(self, f: Fact, tok: Tok, ctx: set[str]) -> float:
        lab = self.label_tokens(f)
        s = len(lab & ctx) / (len(lab) or 1)
        if f.role in _AGREE.get(tok.role, ()):
            s += 0.25
        if tok.role in ("est", "lo", "hi", "p", "n") and f.role == tok.role:
            s += 0.25
        return s

    def best(self, cands: list[Fact], tok: Tok, ctx: set[str]) -> Fact | None:
        return max(cands, key=lambda f: self.score(f, tok, ctx)) if cands else None


def doc_facts(path: str) -> list[Fact]:
    """Every solid number of a reference document (its reference list left out), as facts a draft may lean on."""
    from . import refcheck

    segs, _ = textio.load_segments(path)
    name = Path(path).name
    out = []
    span = refcheck.reference_span(segs)
    for i, s in enumerate(segs):
        if span and span[0] <= i < span[1]:
            continue
        toks, _ = numbers.extract(s.text)
        for t in toks:
            if t.strong and not (t.role == "p" and t.cmp != "="):
                # a document backs a number only up to the precision it shows itself
                out.append(Fact(name, s.loc, t.value, 0, True, s.text[:400], "doc", f"{name} {s.loc}", t.unit, t.decimals))
    return out


_SOURCE_NUMBERS: dict = {}


def source_numbers(store: Store, pid: str, sids: list[int]) -> dict[int, Binder]:
    """Every solid number in the text held for these sources.  Only a sentence that cites the source may lean on
    them: a cited study's figures are checked against that study's own words, and nothing else is."""
    out: dict[int, Binder] = {}
    for sid in sids:
        rows = store.passages_of([sid], pid, every_edition=True)
        key = (str(store.path), pid, sid, len(rows), rows[-1]["id"] if rows else 0)
        b = _SOURCE_NUMBERS.get(key)
        if b is None:
            facts = []
            for r in rows:
                for t in numbers.extract(r["text"])[0]:
                    if t.strong and not (t.role in ("p", "q") and t.cmp != "="):
                        facts.append(Fact(f"S{sid}", f"¶{r['idx']}", t.value, 0, True, r["text"][:400], "doc",
                                          f"S{sid}¶{r['idx']}", t.unit, t.decimals))
            b = Binder(facts)
            if len(_SOURCE_NUMBERS) > 400:
                _SOURCE_NUMBERS.clear()
            _SOURCE_NUMBERS[key] = b
        out[sid] = b
    return out


def _facets_by_version(facts: list[Fact]) -> dict[tuple[str, int, bool], dict[str, float]]:
    out: dict = defaultdict(dict)
    for f in facts:
        if f.role in ("est", "lo", "hi", "p", "n"):
            out[(f.name.lower(), f.ver, f.current)][f.facet] = f.num
    return out


def _written_with(t: Tok, toks: list[Tok], local: dict, text: str) -> Fact | None:
    """The recorded estimate a P value is written right after ("1.27 (P = 0.024)", "1.27, p = 0.024"): only
    punctuation and the P label itself stand between the two."""
    prior = [x for x in toks if x.end <= t.start and x.role in ("est", "plain", "pct", "fold") and x.strong]
    if not prior:
        return None
    e = prior[-1]
    between = text[e.end:t.start]
    if len(between) > 40 or not re.fullmatch(r"[\s,;，；(（\[]*[A-Za-z.\- 值]{0,24}\s*[=<>≤≥⩽⩾＝＜＞]\s*[-−–]?", between):
        return None
    m = local[id(e)]
    return m.fact if m.status == "ok" and m.fact is not None and m.fact.role == "est" else None


def bind(segs: list[Seg], skip: set[int], facts: list[Fact], store: Store | None, pid: str, strict_bio: bool = False,
         cited: dict | None = None, sources: dict[int, Binder] | None = None):
    """-> (marks, groups per segment, issues from binding).
    cited / sources: the in-text citations of each segment and the numbers held for the sources they point at."""
    cited, sources = cited or {}, sources or {}
    binder = Binder(facts)
    versions = _facets_by_version(facts)
    cur_names = {n: fac for (n, v, c), fac in versions.items() if c}
    display = {f.name.lower(): f.name for f in facts}
    marks: list[Mark] = []
    issues: list[Issue] = []
    seg_groups: dict[int, list[Group]] = {}
    seg_toks: dict[int, list[Tok]] = {}
    table_head = ""
    for si, seg in enumerate(segs):
        if seg.kind == "table":
            if si == 0 or segs[si - 1].kind != "table":
                table_head = seg.text
        else:
            table_head = ""
        if si in skip or (seg.kind == "h" and not seg.loc.startswith("slide")):
            continue     # section headings carry numbering, not results; a slide title is content
        toks, groups = numbers.extract(seg.text, strict_bio)
        if not toks:
            continue
        seg_groups[si], seg_toks[si] = groups, toks
        ctx = textio.content_tokens(f"{seg.text} {seg.section} {table_head if seg.kind == 'table' else ''}")
        local: dict[int, Mark] = {}
        for t in toks:
            local[id(t)] = Mark(si, t, "skip" if t.role in ("year", "label", "df") else "weak")
        here = cited.get(si, [])

        def cited_sids(t: Tok, here=here, text=seg.text) -> list[int]:
            if not here:
                return []
            a, b = sentence_span(text, t.start, t.end)
            return list(dict.fromkeys(sid for cs, _ce, sids in here if a <= cs <= b + 3 for sid in sids))

        def docs(t: Tok) -> list[Fact]:
            """What a document may back here: a reference document given with against=, and the text of the sources
            this very sentence cites."""
            return [f for f in binder.lookup(t) if f.role == "doc"] + \
                   [f for sid in cited_sids(t) if sid in sources for f in sources[sid].lookup(t, p_like=True)]

        # confidence-interval triples are bound as a unit: all three numbers must come from one value
        for g in groups:
            if g.kind != "ci":
                continue
            e, lo, hi = g.toks["est"], g.toks["lo"], g.toks["hi"]
            # an interval quoted from a reference document (a cited study) is backed by that document as a whole
            shared = set.intersection(*({f.where for f in docs(t)} for t in (e, lo, hi)))
            if shared:
                for t in (e, lo, hi):
                    local[id(t)].status = "doc"
                    local[id(t)].fact = next(f for f in docs(t) if f.where in shared)
                continue
            names_e = {f.name.lower(): f for f in binder.lookup(e) if f.role == "est"}
            full = [n for n in names_e if numbers.tok_matches(lo, cur_names.get(n, {}).get("lo"))
                    and numbers.tok_matches(hi, cur_names.get(n, {}).get("hi"))]
            if full:
                shown_p = g.toks.get("p")
                pool = full
                if shown_p is not None and len(full) > 1:    # several values share this rounded estimate and interval: the P shown says which one is meant
                    pool = [x for x in full if cur_names[x].get("p") is not None and numbers.p_consistent(shown_p, cur_names[x]["p"])] or full
                n = max(pool, key=lambda x: binder.score(names_e[x], e, ctx))
                for t, facet in ((e, "est"), (lo, "lo"), (hi, "hi")):
                    local[id(t)].status, local[id(t)].fact = "ok", binder.cur_facet[(n, facet)]
                    local[id(t)].ver = binder.cur_facet[(n, facet)].ver
                qf, q = binder.cur_facet.get((n, "x:q")), g.toks.get("q")
                if q is not None and qf is not None and numbers.p_consistent(q, qf.num):
                    local[id(q)].status, local[id(q)].fact, local[id(q)].ver = "ok", qf, qf.ver
                p = g.toks.get("p")
                if p is not None and cur_names[n].get("p") is not None:
                    if numbers.p_consistent(p, cur_names[n]["p"]):
                        local[id(p)].status, local[id(p)].fact = "ok", binder.cur_facet[(n, "p")]
                        local[id(p)].ver = binder.cur_facet[(n, "p")].ver
                    else:
                        local[id(p)].status, local[id(p)].fact = "conflict", binder.cur_facet[(n, "p")]
                        local[id(p)].note = f"{display[n]} 登记的 p = {cur_names[n]['p']:.3g}"
                        issues.append(Issue("conflict", seg.loc, snippet(seg.text, g.start, p.end),
                                            f"P {p.cmp} {p.text} shown, but {display[n]} has p = {cur_names[n]['p']:.3g}", 3,
                                            si, g.start, p.end,
                                            f"文中写 P {p.cmp} {p.text}，但 {display[n]} 登记的 p = {cur_names[n]['p']:.3g}"))
                continue
            was = [(n, v) for (n, v, c), fac in versions.items() if not c
                   and numbers.tok_matches(e, fac.get("est")) and numbers.tok_matches(lo, fac.get("lo"))
                   and numbers.tok_matches(hi, fac.get("hi"))]
            if was:
                n, v = max(was, key=lambda x: x[1])
                now_v = store.value(pid, n) if store else None
                for t, facet in ((e, "est"), (lo, "lo"), (hi, "hi")):
                    local[id(t)].status = "stale"
                    local[id(t)].note = f"这是 {display[n]} 第 {v} 版的数，现在是 {values.fmt_value(now_v) if now_v else '?'}"
                    local[id(t)].fact = binder.cur_facet.get((n, facet)) or binder.cur_facet.get((n, "est"))
                    local[id(t)].ver = v
                issues.append(Issue("stale", seg.loc, snippet(seg.text, g.start, g.end),
                                    f"{display[n]} is now {values.fmt_value(now_v) if now_v else '?'} "
                                    f"(text still shows v{v})", 3, si, g.start, g.end,
                                    f"{display[n]} 现在是 {values.fmt_value(now_v) if now_v else '?'}，文中还是第 {v} 版的数"))
                continue
            lh = [n for n, fac in cur_names.items() if numbers.tok_matches(lo, fac.get("lo"))
                  and numbers.tok_matches(hi, fac.get("hi"))]
            if lh and not names_e:
                n = lh[0]
                for t, facet in ((lo, "lo"), (hi, "hi")):
                    local[id(t)].status, local[id(t)].fact = "ok", binder.cur_facet[(n, facet)]
                    local[id(t)].ver = binder.cur_facet[(n, facet)].ver
                local[id(e)].status, local[id(e)].fact = "conflict", binder.cur_facet.get((n, "est"))
                local[id(e)].note = f"{display[n]} 登记的是 {values.fmt_num(cur_names[n].get('est'))}"
                issues.append(Issue("conflict", seg.loc, snippet(seg.text, g.start, g.end),
                                    f"interval is {display[n]}'s, but the estimate shown is {e.text}; "
                                    f"{display[n]} = {cur_names[n].get('est'):.6g}", 3, si, g.start, g.end,
                                    f"区间是 {display[n]} 的，估计值却写成 {e.text}；{display[n]} 登记的是 "
                                    f"{cur_names[n].get('est'):.6g}"))
                continue
            with_ci = [n for n in names_e if cur_names.get(n, {}).get("lo") is not None]
            if with_ci and len(names_e) == 1:
                n = with_ci[0]
                local[id(e)].status, local[id(e)].fact = "ok", binder.cur_facet[(n, "est")]
                local[id(e)].ver = binder.cur_facet[(n, "est")].ver
                for t in (lo, hi):
                    local[id(t)].status = "conflict"
                    local[id(t)].note = f"{display[n]} 的区间是 {cur_names[n]['lo']:.6g}–{cur_names[n]['hi']:.6g}"
                issues.append(Issue("conflict", seg.loc, snippet(seg.text, g.start, g.end),
                                    f"estimate is {display[n]}, but its interval is "
                                    f"{cur_names[n]['lo']:.6g}–{cur_names[n]['hi']:.6g}, not {lo.text}–{hi.text}", 3,
                                    si, g.start, g.end,
                                    f"估计值是 {display[n]}，但它的区间是 {cur_names[n]['lo']:.6g}–{cur_names[n]['hi']:.6g}，"
                                    f"不是文中的 {lo.text}–{hi.text}"))

        in_table = seg.kind == "table"
        for t in toks:
            m = local[id(t)]
            if m.status not in ("weak",):
                continue
            p_like = in_table or bool(_P_NEARBY.search(seg.text[max(0, t.start - 40):t.start]))
            cands = binder.lookup(t, p_like=p_like) + \
                [f for sid in cited_sids(t) if sid in sources for f in sources[sid].lookup(t, p_like=True)]
            if t.role in ("p", "q") and t.group < 0:
                # a P written right after an estimate is that estimate's P: it is checked against the same record,
                # never matched to whichever other record happens to hold the same number
                owner = _written_with(t, toks, local, seg.text)
                if owner is not None:
                    n = owner.name.lower()
                    own = binder.cur_facet.get((n, "p" if t.role == "p" else "x:q"))
                    docs = [f for f in cands if f.role == "doc"]
                    if own is not None and numbers.p_consistent(t, own.num):
                        m.status, m.fact, m.ver = "ok", own, own.ver
                        continue
                    if docs:
                        cands = docs
                    elif own is not None:
                        m.status, m.fact, m.ver = "conflict", own, own.ver
                        m.note = f"{display[n]} 登记的 {t.role} = {own.num:.3g}"
                        issues.append(Issue("conflict", seg.loc, snippet(seg.text, max(0, t.start - 30), t.end),
                                            f"{t.role.upper()} {t.cmp} {t.text} is written with {display[n]}, which has "
                                            f"{t.role} = {own.num:.3g}", 3, si, t.start, t.end,
                                            f"{t.role.upper()} {t.cmp} {t.text} 紧跟着 {display[n]} 写，但它登记的 {t.role} = {own.num:.3g}"))
                        continue
                    else:
                        other = binder.best(cands, t, ctx) if cands else None
                        m.status = "unbacked" if t.strong else "weak"
                        m.note = f"{display[n]} 没有登记 {t.role}" + (f"；这个数是 {other.name} 的 {t.role}" if other else "")
                        if t.strong:
                            m.told = True
                            issues.append(Issue("unbacked", seg.loc, snippet(seg.text, max(0, t.start - 30), t.end),
                                                f"{t.role.upper()} {t.cmp} {t.text} is written with {display[n]}, which has no "
                                                f"{t.role} recorded" + (f" (the number is the {t.role} of {other.name})" if other else ""),
                                                2, si, t.start, t.end, m.note))
                        continue
            if cands:
                f = binder.best(cands, t, ctx)
                m.status, m.fact, m.ver = ("doc" if f.role == "doc" else "ok"), f, f.ver
                continue
            if t.role in ("p", "q") and t.cmp != "=" and not t.strong:
                continue
            old = [f for f in binder.lookup(t, "old", p_like=p_like)
                   if (c := binder.cur_facet.get((f.name.lower(), f.facet))) is not None
                   and not numbers.tok_matches(t, c.num, points=numbers.unit_key(c.unit) == "%")]
            if old and t.strong:
                f = max(old, key=lambda x: (binder.score(x, t, ctx), x.ver))
                cur = binder.cur_facet[(f.name.lower(), f.facet)]
                m.status, m.fact, m.ver = "stale", cur, f.ver
                m.note = (f"这是 {f.name}{'' if f.facet == 'est' else '.' + f.facet} 第 {f.ver} 版的数，"
                          f"现在是 {values.fmt_num(cur.num)}")
                issues.append(Issue("stale", seg.loc, snippet(seg.text, t.start, t.end),
                                    f"{t.text} was {f.name}{'' if f.facet == 'est' else '.' + f.facet} at v{f.ver}; "
                                    f"it is now {cur.num:.6g}", 3, si, t.start, t.end,
                                    f"{t.text} 是 {f.name}{'' if f.facet == 'est' else '.' + f.facet} 第 {f.ver} 版的数，"
                                    f"现在是 {cur.num:.6g}"))
                continue
            in_stat = t.group >= 0 and groups[t.group].kind == "stat"
            m.status = "unbacked" if t.strong and not in_stat else "weak"
            if m.status == "unbacked":
                bare = [sid for sid in cited_sids(t) if sid in sources and not sources[sid].cur]
                if bare:
                    m.note = f"这句话引用的 S{bare[0]} 手里没有原文，没法核对"
                    m.hint = f"the sentence cites S{bare[0]}, whose text is not held: read(source='S{bare[0]}') fetches it"
        marks += [local[id(t)] for t in toks]
    return marks, seg_groups, seg_toks, issues, binder


def derive(marks: list[Mark], seg_toks: dict[int, list[Tok]], seg_groups: dict[int, list[Group]], binder: Binder):
    """Unbacked percentages and counts that follow from recorded counts are 'derived', with the recipe.

    A recipe is accepted only when the text itself shows it: both counts are written in the same passage (or the
    one before it) and each is tied to a recorded value.  Two numbers from anywhere in the ledger that happen to
    divide or add up to the right figure are a coincidence, not an explanation; such a number stays unbacked."""
    by_tok = {id(m.tok): m for m in marks}

    def shown_counts(m: Mark) -> list[Fact]:
        out: dict[tuple, Fact] = {}
        for si in (m.seg, m.seg - 1):
            for x in seg_toks.get(si, []):
                mx = by_tok[id(x)]
                f = mx.fact
                if x is m.tok or x.pct or mx.status != "ok" or f is None or f.role not in ("n", "est", "cell"):
                    continue
                if float(f.num).is_integer() and f.num >= 1:
                    out[(f.name.lower(), f.facet)] = f
        return list(out.values())

    for m in marks:
        t = m.tok
        if m.status != "unbacked":
            continue
        g = next((g for g in seg_groups.get(m.seg, []) if t in g.toks.values()), None)
        if g is not None and g.kind == "frac" and t is g.toks.get("pct"):
            k, n = g.toks["k"], g.toks["N"]
            if n.value > 0 and numbers.tok_matches(t, 100 * k.value / n.value, points=True) \
                    and by_tok[id(k)].status in ("ok", "doc", "derived") and by_tok[id(n)].status in ("ok", "doc", "derived"):
                m.status, m.note = "derived", f"由同一句里的 {k.text} ÷ {n.text} 算出"
            continue
        facts = shown_counts(m)
        if len(facts) < 2:
            continue
        if t.pct and not t.sig:
            pairs = [(a, b) for a in facts for b in facts
                     if a is not b and a.num < b.num and numbers.tok_matches(t, 100 * a.num / b.num, points=True)]
            if len(pairs) == 1:
                a, b = pairs[0]
                m.status = "derived"
                m.note = f"= {a.name} ÷ {b.name}（{a.num:.0f} ÷ {b.num:.0f} = {100 * a.num / b.num:.{t.decimals + 1}f}%）"
        elif t.decimals == 0 and not t.sig and abs(t.value) >= 10 and t.role in ("n", "plain", "k", "N"):
            pairs = [("−", a, b) for a in facts for b in facts if a is not b and a.num - b.num == t.value]
            pairs += [("+", a, b) for i, a in enumerate(facts) for b in facts[i + 1:] if a.num + b.num == t.value]
            if len(pairs) == 1:
                op, a, b = pairs[0]
                m.status, m.note = "derived", f"= {a.name} {op} {b.name}（{a.num:.0f} {op} {b.num:.0f}）"


def suggest(marks: list[Mark], segs: list[Seg], seg_groups: dict[int, list[Group]], binder: Binder,
            store: Store | None, pid: str) -> list[Issue]:
    """For each unbacked number: the recorded value it most plausibly meant."""
    issues: list[Issue] = []
    unb = [m for m in marks if m.status == "unbacked" and not m.told]
    cur_vals = store.values(pid) if store else []
    val_items = [(v["id"], f"{v['name'].replace('_', ' ').replace('.', ' ')} {v.get('label') or ''}") for v in cur_vals
                 if v.get("kind") == "num"]
    by_id = {v["id"]: v for v in cur_vals}
    units: dict[tuple, list[Mark]] = {}   # numbers written as one unit (estimate + interval + P) are reported once
    for m in unb:
        key = (m.seg, m.tok.group) if m.tok.group >= 0 else (m.seg, -1, id(m))
        units.setdefault(key, []).append(m)
    for key, ms in list(units.items())[:60]:
        seg = segs[ms[0].seg]
        a, b = min(m.tok.start for m in ms), max(m.tok.end for m in ms)
        if key[1] >= 0:
            g = seg_groups[key[0]][key[1]]
            a, b = min(a, g.start), max(b, g.end)
        ctx = textio.content_tokens(sentence_at(seg.text, a, b))
        found = found_zh = ""
        for m in ms:
            t = m.tok
            near = []
            in_frac = t.group >= 0 and seg_groups[m.seg][t.group].kind == "frac"  # explained by its own k/N
            for f in binder.cur if not in_frac else []:
                why = numbers.near_miss(t, f.num)
                lab = binder.label_tokens(f)
                if why and (why != "close" or len(lab & ctx) >= max(2, 0.4 * len(lab))):
                    near.append((binder.score(f, t, ctx), why, f))
            if near:
                near.sort(key=lambda x: -x[0])
                _, why, f = near[0]
                facet = "" if f.facet == "est" else f".{f.facet}" if not f.facet.startswith(("cell", "x:")) \
                    else f" [{f.facet.split(':', 1)[1]}]"
                why_zh = {"digits swapped": "两位数字写反了", "one digit differs": "只差一位数字",
                          "same digits, different order": "数字相同、顺序不同", "close": "数值很接近"}[why]
                m.note = f"很可能是想写 {f.name}{facet} = {f.num:.6g}（{why_zh}）"
                found = found or f"{t.text} → closest: {f.name}{facet} = {f.num:.6g} ({why})"
                found_zh = found_zh or f"{t.text} {m.note}"
        if found:
            issues.append(Issue("unbacked", seg.loc, snippet(seg.text, a, b), found, 3, ms[0].seg, a, b, found_zh))
            continue
        hint = hint_zh = ""
        if val_items and len(units) <= 25:
            ranked = search.rank_texts(store, "v", val_items, sentence_at(seg.text, a, b)[:400])
            if ranked and ranked[0][1] >= 0.5:
                v = by_id[ranked[0][0]]
                hint = f"nearest value by meaning: {v['name']} = {values.fmt_value(v)}"
                hint_zh = f"没有登记过这个数。意思最接近的登记值是 {v['name']} = {values.fmt_value(v)}"
        maybe = next((m.hint for m in ms if m.hint), "")
        for m in ms:
            m.note = m.note or hint_zh or "没有登记过这个数"
        issues.append(Issue("unbacked", seg.loc, snippet(seg.text, a, b),
                            (maybe and f"no recorded value shows this — {maybe}") or hint
                            or "no recorded value shows this — record it, or correct the text", 2,
                            ms[0].seg, a, b, hint_zh or "没有登记过这个数：把它登记进来，或者改正文"))
    if len(units) > 60:
        issues.append(Issue("unbacked", "", "", f"… and {len(units) - 60} more unbacked numbers", 1,
                            zh=f"还有 {len(units) - 60} 处找不到出处的数字"))
    return issues


# ---------------------------------------------------------------- statistics that must agree with each other
def _half(t: Tok) -> float:
    return 0.5 * 10 ** (-t.decimals)


def _implied_p(e: Tok, lo: Tok, hi: Tok, ratio: bool) -> tuple[float, float, float] | None:
    """Range of two-sided P implied by an estimate and its 95% CI, allowing for rounding -> (min, mid, max)."""
    def p_of(ev, lv, hv):
        try:
            if ratio:
                if min(ev, lv, hv) <= 0:
                    return None
                se = (math.log(hv) - math.log(lv)) / 3.919928
                return calc.p_z(math.log(ev) / se) if se > 0 else None
            se = (hv - lv) / 3.919928
            return calc.p_z(ev / se) if se > 0 else None
        except (ValueError, ZeroDivisionError):
            return None

    mid = p_of(e.value, lo.value, hi.value)
    if mid is None:
        return None
    ps = [p for de in (-1, 1) for dl in (-1, 1) for dh in (-1, 1)
          if (p := p_of(e.value + de * _half(e), lo.value + dl * _half(lo), hi.value + dh * _half(hi))) is not None]
    return (min(ps + [mid]), mid, max(ps + [mid]))


def _p_says(p: Tok) -> tuple[float, float]:
    """Interval of true P compatible with what is reported."""
    if p.cmp in ("<", "≤"):
        return 0.0, p.value
    if p.cmp in (">", "≥"):
        return p.value, 1.0
    h = _half(p) if not p.sig else p.value * 0.5 * 10 ** (1 - p.sig)
    return max(0.0, p.value - h), p.value + h


def consistency(segs: list[Seg], seg_groups: dict[int, list[Group]]) -> list[Issue]:
    issues: list[Issue] = []
    for si, groups in seg_groups.items():
        seg = segs[si]
        for g in groups:
            g_end = max(g.end, max(t.end for t in g.toks.values()))
            snip = snippet(seg.text, g.start, g_end)
            if g.kind == "frac":
                k, n, pct = g.toks["k"], g.toks["N"], g.toks["pct"]
                if n.value <= 0:
                    issues.append(Issue("inconsistent", seg.loc, snip, f"denominator {n.text} is not positive", 3, si,
                                        g.start, g_end, f"分母 {n.text} 不是正数"))
                    continue
                real = 100 * k.value / n.value
                if k.value > n.value:
                    issues.append(Issue("inconsistent", seg.loc, snip, f"{k.text} is larger than its denominator {n.text}", 3, si, g.start, g_end,
                                        f"分子 {k.text} 比分母 {n.text} 还大"))
                elif not numbers.tok_matches(pct, real, points=True):
                    issues.append(Issue("inconsistent", seg.loc, snip,
                                        f"{k.text}/{n.text} = {real:.{max(1, pct.decimals)}f}%, text says {pct.text}", 3, si, g.start, g_end,
                                        f"{k.text}/{n.text} 算出来是 {real:.{max(1, pct.decimals)}f}%，文中写的是 {pct.text}"))
            elif g.kind == "ci":
                e, lo, hi, p = g.toks["est"], g.toks["lo"], g.toks["hi"], g.toks.get("p")
                if lo.value > hi.value:
                    issues.append(Issue("inconsistent", seg.loc, snip, "interval limits are in the wrong order", 3, si, g.start, g_end,
                                        "区间的上下限写反了"))
                    continue
                if not (lo.value - _half(lo) - _half(e) <= e.value <= hi.value + _half(hi) + _half(e)):
                    issues.append(Issue("inconsistent", seg.loc, snip,
                                        f"estimate {e.text} lies outside its own interval {lo.text}–{hi.text}", 3, si, g.start, g_end,
                                        f"估计值 {e.text} 落在它自己的区间 {lo.text}–{hi.text} 之外"))
                    continue
                if p is None or not g.labelled:
                    continue
                ratio = g.ratio
                if ratio is None:
                    if lo.value <= 0 <= hi.value or lo.value <= 0:
                        ratio = False
                    else:
                        a, b = _implied_p(e, lo, hi, True), _implied_p(e, lo, hi, False)
                        if a and b and (a[1] < 0.05) == (b[1] < 0.05) and 0.5 < (a[1] + 1e-300) / (b[1] + 1e-300) < 2:
                            ratio = True
                        else:
                            continue
                imp = _implied_p(e, lo, hi, ratio)
                if imp is None:
                    continue
                pmin, pmid, pmax = imp
                null = 1.0 if ratio else 0.0
                rlo, rhi = _p_says(p)
                excl = lo.value - _half(lo) > null or hi.value + _half(hi) < null
                incl = lo.value + _half(lo) < null < hi.value - _half(hi)
                if excl and rlo >= 0.05:
                    issues.append(Issue("inconsistent", seg.loc, snip,
                                        f"the interval excludes {null:g} but P {p.cmp} {p.text} (the interval implies p ≈ {pmid:.2g})", 3, si, g.start, g_end,
                                        f"区间不包含 {null:g}，P 却写成 {p.cmp} {p.text}（按这个区间算 p ≈ {pmid:.2g}）"))
                elif incl and rhi <= 0.05 and p.cmp in ("<", "≤", "="):
                    issues.append(Issue("inconsistent", seg.loc, snip,
                                        f"the interval includes {null:g} but P {p.cmp} {p.text} (the interval implies p ≈ {pmid:.2g})", 3, si, g.start, g_end,
                                        f"区间包含 {null:g}，P 却写成 {p.cmp} {p.text}（按这个区间算 p ≈ {pmid:.2g}）"))
                elif rhi < pmin / 5 or rlo > pmax * 5:
                    issues.append(Issue("inconsistent", seg.loc, snip,
                                        f"P {p.cmp} {p.text}, but this estimate and interval imply p ≈ {pmid:.2g} "
                                        f"(fine if the interval is not a Wald interval)", 2, si, g.start, g_end,
                                        f"P {p.cmp} {p.text}，但按这个估计值和区间算 p ≈ {pmid:.2g}"
                                        f"（区间如果不是按正态近似算的，可以不管）"))
            elif g.kind == "stat":
                p = g.toks.get("p")
                st = g.toks["stat"]
                if p is None:
                    continue
                try:
                    def pv(x):
                        if g.stat == "t":
                            return calc.p_t(x, g.toks["df"].value)
                        if g.stat == "chi2":
                            return calc.p_chi2(x, g.toks["df"].value)
                        if g.stat == "f":
                            return calc.p_f(x, g.toks["df"].value, g.toks["df2"].value)
                        if g.stat == "r":
                            return calc.p_r(x, g.toks["df"].value + 2)
                        return calc.p_z(x)

                    cand = [pv(st.value), pv(abs(st.value) + _half(st)), pv(max(0.0, abs(st.value) - _half(st)))]
                except (ValueError, KeyError, ZeroDivisionError, calc.CalcError):
                    continue
                pmin, pmax = min(cand), max(cand)
                rlo, rhi = _p_says(p)
                two = rlo <= pmax and rhi >= pmin
                one = rlo <= pmax / 2 and rhi >= pmin / 2
                if two or one:
                    continue
                flips = (cand[0] < 0.05) != ((rlo + rhi) / 2 < 0.05) if p.cmp == "=" else \
                    (cand[0] >= 0.05 and p.cmp in ("<", "≤") and p.value <= 0.05)
                name = {"t": "t", "chi2": "χ²", "f": "F", "z": "z", "r": "r"}[g.stat]
                issues.append(Issue("inconsistent", seg.loc, snip,
                                    f"{name} = {st.text} gives p = {cand[0]:.3g}, text says P {p.cmp} {p.text}",
                                    3 if flips else 2, si, g.start, g_end,
                                    f"{name} = {st.text} 对应的 p 是 {cand[0]:.3g}，文中写的是 P {p.cmp} {p.text}"))
    return issues


def abstract_vs_body(segs: list[Seg], seg_toks: dict[int, list[Tok]], skip: set[int], marks: list[Mark]) -> list[Issue]:
    import re

    is_abs = lambda s: bool(re.match(r"\s*(abstract|summary|摘要)\b", s.section or "", re.I))  # noqa: E731
    abs_idx = [i for i in seg_toks if is_abs(segs[i])]
    body_idx = [i for i in seg_toks if not is_abs(segs[i]) and i not in skip]
    if not abs_idx or len(body_idx) < 4:
        return []
    body = [t for i in body_idx for t in seg_toks[i] if t.role not in ("year", "label")]
    vouched = {id(m.tok) for m in marks if m.status in ("ok", "doc", "derived", "stale", "conflict")}
    out = []
    for i in abs_idx:
        lone = [t for t in seg_toks[i] if t.strong and not (t.role == "p" and t.cmp != "=") and id(t) not in vouched
                and not any(b.decimals >= t.decimals and numbers.tok_matches(t, b.value) for b in body)]
        seen = set()
        for t in lone:
            key = t.group if t.group >= 0 else id(t)
            if key in seen:
                continue
            seen.add(key)
            same = [x for x in lone if x.group == t.group] if t.group >= 0 else [t]
            out.append(Issue("abstract", segs[i].loc, snippet(segs[i].text, same[0].start, same[-1].end),
                             f"{', '.join(x.text for x in same)} appear{'s' if len(same) == 1 else ''} in the abstract "
                             f"but nowhere in the body", 2, i, same[0].start, same[-1].end,
                             f"{'、'.join(x.text for x in same)} 只在摘要里出现，正文里找不到"))
    return out


# ---------------------------------------------------------------- figures (docx / pptx)
def figures(store: Store, pid: str, meta: dict) -> tuple[list[dict], list[Issue]]:
    """Which recorded figure each picture is.  Exact content decides first: the bytes of the current version, then
    the bytes of an older one.  Only a picture that is neither is compared by look, and a look-alike is called
    current only when no older version of the same figure looks the same."""
    import hashlib

    imgs = meta.get("images") or []
    files = [v for v in store.values(pid) if v.get("kind") == "file"]
    old = [v for v in store.values(pid, current=False) if v.get("kind") == "file"]
    if not imgs or not (files or old):
        return [], []
    cur_sha = {v["body"].get("sha"): v for v in files}
    old_sha = {v["body"].get("sha"): v for v in old}

    def alike(dh, pool):
        out = []
        for v in pool:
            other = v["body"].get("dhash")
            if dh and other and bin(int(dh, 16) ^ int(other, 16)).count("1") <= 6:
                out.append(v)
        return out

    out, issues = [], []
    for im in imgs:
        sha = hashlib.sha256(im["blob"]).hexdigest()
        v = cur_sha.get(sha)
        if v is not None:
            out.append({"loc": im["loc"], "name": v["name"], "status": "current", "ver": v["ver"]})
            continue
        v = old_sha.get(sha)
        if v is not None:
            now_v = store.value(pid, v["name"])
            out.append({"loc": im["loc"], "name": v["name"], "status": "stale", "ver": v["ver"]})
            issues.append(Issue("figure", im["loc"], im.get("name", ""),
                                f"picture is {v['name']} v{v['ver']}; the recorded figure is now v{now_v['ver'] if now_v else '?'}", 3,
                                zh=f"这张图是 {v['name']} 的第 {v['ver']} 版，登记的图已经是第 {now_v['ver'] if now_v else '?'} 版"))
            continue
        dh = values.dhash(im["blob"])
        like_cur, like_old = alike(dh, files), alike(dh, old)
        if like_cur and not any(o["name"].lower() == like_cur[0]["name"].lower() for o in like_old):
            v = like_cur[0]
            out.append({"loc": im["loc"], "name": v["name"], "status": "current", "ver": v["ver"], "by": "look"})
        elif like_cur or like_old:
            v = (like_cur or like_old)[0]
            out.append({"loc": im["loc"], "name": v["name"], "status": "unverified", "ver": None})
            issues.append(Issue("figure", im["loc"], im.get("name", ""),
                                f"picture looks like {v['name']} but is not the file of any recorded version, and its "
                                f"versions look alike: insert the recorded file to be sure which one this is", 2,
                                zh=f"这张图看起来是 {v['name']}，但和登记过的任何一版都不是同一个文件，几版又长得很像："
                                   f"分不出是哪一版，请换成登记的那个文件"))
        else:
            out.append({"loc": im["loc"], "name": im.get("name", ""), "status": "unregistered", "ver": None})
    return out, issues


# ---------------------------------------------------------------- how firmly a backed number is tied to its value
COINCIDENCE = 0.02     # "rare": an unrelated number written this way would equal some recorded value at most this often


def _shape(tok: Tok) -> tuple[int, float] | None:
    """(decade, step) of a number as written: its order of magnitude and the precision it is written to.  Trailing
    zeros of a whole number are not precision (1,000 is one significant digit).  None for zero."""
    x = abs(tok.value)
    if not x or not math.isfinite(x):
        return None
    decade = math.floor(math.log10(x))
    if tok.sig:
        return decade, 10.0 ** (decade - tok.sig + 1)
    if tok.decimals > 0:
        return decade, 10.0 ** -tok.decimals
    digits = re.sub(r"\D", "", tok.text)
    return decade, 10.0 ** min(len(digits) - len(digits.rstrip("0")), max(decade, 0))


def coincidence(pool: list[Fact], tok: Tok, memo: dict) -> float:
    """How much of what a number of this magnitude and precision could be is already taken by the numbers in `pool`
    (the ledger's recorded values, or the numbers of one document): the chance that an unrelated number written
    like this one equals one of them.  It is measured on the pool at hand, so a short number is a firm tie in a
    small ledger and a loose one in a crowded ledger or a long paper."""
    shape = _shape(tok)
    if shape is None:
        return 1.0
    key = (id(pool), *shape, tok.pct)
    if key not in memo:
        decade, step = shape
        lo, hi = 10.0 ** decade, 10.0 ** (decade + 1)
        taken = set()
        for f in pool:
            if f.num is None or not math.isfinite(f.num):
                continue
            shown = [abs(f.num)] + ([abs(f.num) * 100] if tok.pct and abs(f.num) <= 1 and numbers.unit_key(f.unit) != "%" else [])
            taken |= {round(v / step) for v in shown if lo <= v < hi}
        memo[key] = min(1.0, len(taken) / max(1.0, round((hi - lo) / step)))
    return memo[key]


def tie_strength(marks: list[Mark], segs: list[Seg], binder: Binder, sources: dict[int, Binder]) -> int:
    """Says, for every backed number, what ties it to the recorded value or to the passage that backs it.  Matching
    is by value, and a short number (12, 95%, 5.8) equals some number in any sizeable ledger or paper whether or not
    it is that number.  Meaning cannot settle it: on real drafts a sentence is no closer to the right value's label
    than to a coincidental one (measured on the demo-study drafts).  So loose ties are counted and shown, not hidden:
      composite  two or more numbers of one interval / fraction / estimate-and-P come from the same value or passage
      rare       few numbers of this magnitude and precision exist in the ledger / the document (see coincidence)
      words      the sentence shares a content word with the value's label / with the passage
      value      nothing but the number itself
    -> how many are 'value'."""
    def home(f: Fact):
        return (f.name.lower(), f.where) if f.role == "doc" else f.name.lower()

    by_group: dict[tuple[int, int], list[Mark]] = defaultdict(list)
    for m in marks:
        if m.tok.group >= 0 and m.fact is not None and m.status in ("ok", "doc"):
            by_group[(m.seg, m.tok.group)].append(m)
    ledger = [f for f in binder.cur if f.role != "doc"]
    documents: dict[str, list[Fact]] = defaultdict(list)       # a reference document given with against=
    for f in binder.cur:
        if f.role == "doc":
            documents[f.name.lower()].append(f)
    by_source = {f"s{sid}": b.cur for sid, b in sources.items()}
    memo: dict = {}
    alone = 0
    for m in marks:
        if m.status not in ("ok", "doc") or m.fact is None:
            continue
        f = m.fact
        if any(x is not m and home(x.fact) == home(f) for x in by_group.get((m.seg, m.tok.group), [])):
            m.tie = "composite"
            continue
        pool = ledger if f.role != "doc" else by_source.get(f.name.lower()) or documents.get(f.name.lower()) or []
        chance = coincidence(pool, m.tok, memo) if pool else 1.0
        if chance <= COINCIDENCE:
            m.tie = "rare"
        elif binder.label_tokens(f) & textio.content_tokens(sentence_at(segs[m.seg].text, m.tok.start, m.tok.end)):
            m.tie = "words"
        else:
            m.tie = "value"
            alone += 1
            where = f"{f.where} 里" if f.role == "doc" else f"{f.name}："
            crowd = "这份文献里" if f.role == "doc" else "账本里"
            m.note = m.note or (f"只按数值对上了 {where}{crowd}同量级、同精度的数已占可能取值的 {chance:.0%}，这样写的数字碰巧相等并不稀奇")
    return alone


# ---------------------------------------------------------------- the reference document as the authority
def against_check(segs: list[Seg], marks: list[Mark], against: list[str], facts: list[Fact], store: Store | None,
                  pid: str) -> tuple[list[Issue], dict]:
    """With against=[final.docx] the reference document is the authority on what the target may show.

    Two findings, whatever the ledger holds:
      * contradiction (✗): target and reference show the same recorded value in different versions, and the two
        numbers disagree even at the coarser of the two precisions;
      * not there (!): a solid number of the target that the reference does not show anywhere.
    A number the reference does show, at the precision the target shows it, is fine.
    """
    from . import refcheck

    ledger = [f for f in facts if f.role != "doc"]
    docs = []          # (name, [(seg, solid tokens)])
    shown: dict[tuple[str, str], list[tuple[Tok, int, str, str]]] = {}     # (value, facet) -> how the reference shows it
    for path in against:
        dsegs, _ = textio.load_segments(path)
        span = refcheck.reference_span(dsegs)
        dskip = set(range(span[0], span[1])) if span else set()
        name = Path(path).name
        items = []
        for i, d in enumerate(dsegs):
            if i in dskip:
                continue
            toks = [t for t in numbers.extract(d.text)[0] if t.role not in ("year", "label", "df")]
            if toks:
                items.append((d, toks))
        docs.append((name, items))
        if ledger:
            dmarks, *_ = bind(dsegs, dskip, ledger, store, pid)
            for dm in dmarks:
                if dm.status in ("ok", "stale") and dm.fact is not None:
                    shown.setdefault((dm.fact.name.lower(), dm.fact.facet), []).append(
                        (dm.tok, dm.ver if dm.ver is not None else dm.fact.ver, name, dsegs[dm.seg].loc))

    def same(t: Tok, d: Tok) -> bool:
        if d.decimals < t.decimals and not t.sig:
            return False
        if (t.role in ("p", "q") or d.role in ("p", "q")) and t.role != d.role:
            return False
        return numbers.tok_matches(t, d.value, points=d.pct)

    def clash(t: Tok, d: Tok) -> bool:
        """The two numbers cannot be the same value shown at different precision."""
        coarse = min(t.decimals, d.decimals)
        a = t.value * (100 if d.pct and not t.pct and abs(t.value) <= 1 else 1)
        b = d.value * (100 if t.pct and not d.pct and abs(d.value) <= 1 else 1)
        return not (numbers.rounded_keys(a, coarse) & numbers.rounded_keys(b, coarse))

    issues: list[Issue] = []
    names = " / ".join(n for n, _ in docs)
    solid = found = 0
    for m in marks:
        t = m.tok
        if m.status == "skip" or not t.strong or (t.role in ("p", "q") and t.cmp != "="):
            continue
        solid += 1
        seg = segs[m.seg]
        mine = (m.ver if m.ver is not None else m.fact.ver) if m.fact is not None else None
        theirs = shown.get((m.fact.name.lower(), m.fact.facet), []) if m.fact is not None and m.fact.role != "doc" else []
        other = [x for x in theirs if x[1] != mine and clash(t, x[0])]
        if other and not any(x[1] == mine for x in theirs):
            d, ver, name, loc = other[0]
            m.ledger = m.ledger or m.status
            m.status, m.told = "conflict", True
            m.note = f"{name} {loc} 把 {m.fact.name} 写成 {d.text}（第 {ver} 版），这里是 {t.text}（第 {mine} 版）"
            issues.append(Issue("conflict", seg.loc, snippet(seg.text, t.start, t.end),
                                f"{name} {loc} shows {m.fact.name} as {d.text} (v{ver}); here it is {t.text} (v{mine})",
                                3, m.seg, t.start, t.end, m.note))
            continue
        if any(same(t, d) for _, items in docs for _, toks in items for d in toks):
            found += 1
            continue
        if m.status in ("unbacked", "stale", "conflict"):
            continue                     # already reported for what it is
        m.told = True
        m.note = (m.note + "；" if m.note else "") + f"{names} 里没有这个数"
        backed = f"backed only by the ledger ({m.fact.name})" if m.fact is not None and m.fact.role != "doc" else "not backed by it"
        issues.append(Issue("against", seg.loc, snippet(seg.text, t.start, t.end),
                            f"{t.text} is not in {names} — {backed}", 2, m.seg, t.start, t.end,
                            f"{names} 里没有 {t.text}" + (f"（只有账本里的 {m.fact.name} 有）" if m.fact is not None and m.fact.role != "doc" else "")))
    return issues, {"reference": names, "solid": solid, "in_reference": found}


# ---------------------------------------------------------------- orchestration
def run(store: Store, pid: str, target: str, against: list[str] | None = None, refs: bool = True,
        deadline: float = 40.0, strict_bio: bool = False) -> Result:
    from . import refcheck

    started = time.monotonic()
    segs, meta = textio.load_segments(target)
    res = Result(target=meta.get("path") or "(text)", segs=segs, meta=meta)
    ref_span = refcheck.reference_span(segs)
    skip = set(range(ref_span[0], ref_span[1])) if ref_span else set()
    facts = values.all_facts(store, pid)
    for doc in against or []:
        facts += doc_facts(doc)
    # numbers quoted from the literature: checked against the text of the source the sentence cites (no network)
    entries = refcheck.parse_entries(segs, ref_span) if ref_span else []
    refcheck.match_offline(store, pid, entries)
    cited = refcheck.cited_sources(segs, ref_span, entries)
    for si, named in refcheck.named_sources(store, pid, segs, ref_span).items():
        cited.setdefault(si, []).extend(named)
    sources = source_numbers(store, pid, sorted({sid for v in cited.values() for *_, ss in v for sid in ss}))
    res.has_facts = bool(facts) or any(b.cur for b in sources.values())
    marks, seg_groups, seg_toks, issues, binder = bind(segs, skip, facts, store, pid, strict_bio, cited, sources)
    if res.has_facts:
        derive(marks, seg_toks, seg_groups, binder)
        issues += suggest(marks, segs, seg_groups, binder, store, pid)
        if against:
            found, res.meta["against"] = against_check(segs, marks, list(against), facts, store, pid)
            issues += found
    else:
        for m in marks:
            if m.status == "unbacked":
                m.status = "weak"
    res.meta["by_value_alone"] = tie_strength(marks, segs, binder, sources)
    issues += consistency(segs, seg_groups)
    if not res.has_facts:  # with recorded values every solid number is already accounted for above
        issues += abstract_vs_body(segs, seg_toks, skip, marks)
    res.marks = marks
    figs, fig_issues = figures(store, pid, meta)
    res.figures, issues = figs, issues + fig_issues
    if refs:
        left = max(5.0, deadline - (time.monotonic() - started))
        entries, cites, ref_issues = refcheck.audit(store, pid, segs, ref_span, deadline=left)
        res.refs, res.cites = entries, cites
        issues += ref_issues
    res.issues = issues
    c = defaultdict(int)
    for m in marks:
        c[m.status] += 1
    res.counts = dict(c)
    if meta.get("path"):
        bindings = []
        for m in marks:
            held = m.ledger or m.status     # what the ledger said, before a reference document overruled it
            if held in ("ok", "stale", "conflict") and m.fact is not None and m.fact.role != "doc":
                shown = (m.tok.cmp if m.tok.role in ("p", "q") and m.tok.cmp != "=" else "") + m.tok.text
                bindings.append((segs[m.seg].loc, shown, m.fact.name, m.fact.facet,
                                 m.ver if m.ver is not None else m.fact.ver, held))
        summary = {**res.counts, "issues": sum(1 for i in issues if i.sev >= 2),
                   "refs": len(res.refs), "refs_bad": sum(1 for e in res.refs if e.verdict in ("missing", "mismatch", "wrong"))}
        store.save_check(pid, meta["path"], meta.get("sha", ""), summary, bindings)
        store.event(pid, "check", f"{Path(meta['path']).name}: issues {summary['issues']}, "
                                  f"backed {c['ok'] + c['doc'] + c['derived']}, stale {c['stale']}, unbacked {c['unbacked']}")
    return res


def render(res: Result, strict: bool = False, limit: int = 45) -> str:
    c = res.counts
    backed = c.get("ok", 0) + c.get("doc", 0)
    name = Path(res.target).name if res.target != "(text)" else "text"
    out = [f"check {name}"]
    if res.has_facts:
        line = f"numbers  {backed} backed"
        if res.meta.get("by_value_alone"):
            line += f" ({res.meta['by_value_alone']} of them by value alone: short numbers that may coincide)"
        if c.get("derived"):
            line += f" · {c['derived']} derived"
        line += f" · {c.get('stale', 0)} stale · {c.get('unbacked', 0)} unbacked"
        if c.get("conflict"):
            line += f" · {c['conflict']} conflicting"
        line += f" · {c.get('weak', 0)} small/unchecked"
        out.append(line)
    else:
        n = sum(v for k, v in c.items() if k != "skip")
        out.append(f"numbers  {n} found; nothing recorded to hold them against yet (record values, or pass against=…) "
                   f"— internal consistency and references checked")
    ag = res.meta.get("against")
    if ag:
        out.append(f"against  {ag['in_reference']} of {ag['solid']} solid numbers are in {ag['reference']}")
    if res.refs:
        v = defaultdict(int)
        for e in res.refs:
            v[e.verdict] += 1
        out.append("refs     " + " · ".join(f"{n} {k}" for k, n in v.items()))
    if res.figures:
        v = defaultdict(int)
        for f in res.figures:
            v[f["status"]] += 1
        out.append("figures  " + " · ".join(f"{n} {k}" for k, n in v.items()))
    order = [("stale", "STALE — the value changed after this was written"),
             ("against", "NOT IN THE REFERENCE DOCUMENT — shown here, absent there"),
             ("conflict", "CONFLICT — text disagrees with the recorded value"),
             ("inconsistent", "INCONSISTENT — the numbers contradict each other"),
             ("unbacked", "UNBACKED — no recorded value shows this"),
             ("abstract", "ABSTRACT vs BODY"), ("figure", "FIGURES"),
             ("ref", "REFERENCES"), ("cite", "CITATIONS"), ("quote", "QUOTES")]
    shown = 0
    for kind, title in order:
        items = [i for i in res.issues if i.kind == kind and (strict or i.sev >= 2)]
        if not items:
            continue
        items.sort(key=lambda i: -i.sev)
        out.append(f"\n{title}")
        for it in items:
            if shown >= limit:
                break
            where = f"{it.loc:<7} " if it.loc else ""
            snip = f"“{it.snippet}”  " if it.snippet else ""
            out.append(f" {SEV[it.sev]} {where}{snip}→ {it.msg}")
            shown += 1
    hidden = sum(1 for i in res.issues if strict or i.sev >= 2) - shown
    if hidden > 0:
        out.append(f"\n… {hidden} more (report=true writes the full annotated page)")
    minor = sum(1 for i in res.issues if i.sev == 1)
    if minor and not strict:
        looks = sum(1 for i in res.issues if i.sev == 1 and i.kind == "cite")
        out.append(f"\n{minor} minor note(s) not shown" + (f", {looks} of them citations worth a second look" if looks else "")
                   + " (strict=true lists them)")
    if not any(i.sev >= 2 for i in res.issues):
        out.append("\nnothing to fix.")
    return "\n".join(out)
