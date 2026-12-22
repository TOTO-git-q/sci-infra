"""References and quotations of a draft, checked against the outside world.

Each reference-list entry is looked up (DOI, PMID, arXiv id, or the whole line through Crossref) and compared with
the real record; in-text citations are matched to entries; quoted text is searched for in the cited source.
"""
from __future__ import annotations

import concurrent.futures as cf
import hashlib
import re
import time
import unicodedata

from .store import SourceConflict
from dataclasses import dataclass, field

from . import lit, search, textio
from .store import Store
from .textio import Seg

REF_HEAD = re.compile(r"^\s*(?:\d+\.?\s*)?(references?|reference list|bibliography|works cited|literature cited|"
                      r"参考文献|引用文献)\s*:?\s*$", re.I)
END_HEAD = re.compile(r"^\s*(?:\w\.?\s+)?(appendi|supplement|tables?\b|figures?\b|figure legends|acknowledg|附录|附表|致谢)", re.I)
_PARTICLES = r"(?:van|von|de|der|den|la|le|di|da|dos|del|el|al|ten|ter|du|des)"
_NONARTICLE = re.compile(r"https?://|available (?:from|at)|\[internet\]|\bpress\b|publish(?:er|ing)|\bed(?:s|itors?)?\.|"
                         r"\breport\b|guideline|thesis|dissertation|\bWHO\b|organization|committee|版社|出版", re.I)


@dataclass
class Entry:
    n: int | None
    text: str
    loc: str
    seg: int
    doi: str | None = None
    pmid: str | None = None
    arxiv: str | None = None
    years: list[int] = field(default_factory=list)
    family: str = ""
    verdict: str = "unchecked"   # ok minor mismatch wrong missing unindexed unchecked
    problems: list[str] = field(default_factory=list)
    problems_zh: list[str] = field(default_factory=list)
    rec: dict | None = None
    sid: int | None = None
    cited: int = 0


def _fold(s: str) -> str:
    return "".join(c for c in unicodedata.normalize("NFKD", s or "") if not unicodedata.combining(c)).lower()


def reference_span(segs: list[Seg]) -> tuple[int, int] | None:
    start = None
    for i, s in enumerate(segs):
        if REF_HEAD.match(s.text) and len(s.text) < 40:
            start = i
    if start is None:
        return None
    end = len(segs)
    for j in range(start + 1, len(segs)):
        if segs[j].kind == "h" and END_HEAD.match(segs[j].text):
            end = j
            break
    return (start, end) if end - start > 1 else None


def parse_entries(segs: list[Seg], span: tuple[int, int]) -> list[Entry]:
    out: list[Entry] = []
    for i in range(span[0] + 1, span[1]):
        s = segs[i]
        t = s.text.strip()
        if s.kind == "h" or len(t) < 20:
            continue
        m = re.match(r"^\s*(?:[-*•]\s*)?(?:\[(\d{1,3})\]|(\d{1,3})[.)])\s*", t)
        n = int(m.group(1) or m.group(2)) if m else None
        body = t[m.end():] if m else re.sub(r"^\s*[-*•]\s*", "", t)
        e = Entry(n, body, s.loc, i)
        d = lit._DOI_RE.search(body)
        if d:
            e.doi = lit.clean_doi(d.group(1))
        p = re.search(r"PMID:?\s*(\d{4,9})", body, re.I)
        if p:
            e.pmid = p.group(1)
        a = lit._ARXIV_RE.search(body)
        if a:
            e.arxiv = a.group(1)
        clean = re.sub(r"10\.\d{4,9}/\S+|https?://\S+", " ", body)
        e.years = [int(y) for y in re.findall(r"(?<![\d.])((?:19|20)\d{2})(?![\d])", clean)]
        fam = re.match(rf"\s*((?:{_PARTICLES}\s)*[A-ZÀ-ɏ][\w'’\-]+|[㐀-鿿]{{2,4}})", body)
        if fam:
            e.family = fam.group(1).split()[-1]
        out.append(e)
    if out and sum(1 for e in out if e.n is None) == len(out):
        for k, e in enumerate(out, 1):
            e.n = None
    return out


def _title_score(title: str, entry_text: str) -> float:
    tt = [w for w in textio.tokens(title) if len(w) > 2 or ord(w[0]) > 0x3000]
    if len(tt) < 2:
        return 0.0
    et = set(textio.tokens(entry_text))
    return sum(1 for w in tt if w in et) / len(tt)


def _venue_in(rec: dict, text: str) -> bool:
    low = _fold(text)
    for name in (rec.get("venue"), (rec.get("meta") or {}).get("abbr")):
        if not name:
            continue
        words = [w for w in re.findall(r"[a-z]+", _fold(name)) if w not in ("the", "of", "and", "in", "for", "on", "&")]
        if not words:
            continue
        ent = re.findall(r"[a-z]+", low)
        hit = sum(1 for w in words if any(x == w or w.startswith(x) or (len(w) > 2 and x.startswith(w)) for x in ent))
        if hit / len(words) >= 0.7:
            return True
    return not (rec.get("venue") or (rec.get("meta") or {}).get("abbr"))


def _compare(e: Entry, rec: dict, by_id: bool) -> None:
    ts = _title_score(rec.get("title") or "", e.text)
    if by_id and ts < 0.5:
        e.verdict = "wrong"
        e.problems.append(f"the identifier points to a different paper: “{(rec.get('title') or '')[:110]}” "
                          f"({lit.cite_short(rec)})")
        e.problems_zh.append(f"编号指向的是另一篇论文：“{(rec.get('title') or '')[:110]}”（{lit.cite_short(rec)}）")
        return
    probs, minor, zh = [], [], []
    y = rec.get("year")
    if y and e.years:
        if y not in e.years:
            shown = e.years[0] if len(e.years) == 1 else "/".join(map(str, e.years[:3]))
            (minor if any(abs(y - x) == 1 for x in e.years) else probs).append(f"year: draft {shown}, record {y}")
            zh.append(f"年份：稿子写 {shown}，实际是 {y}")
    fam = next((a.get("family") or (a.get("name") or "").split()[-1:] and (a.get("name") or "").split()[-1]
                for a in rec.get("authors") or []), "")
    if fam and _fold(fam) not in _fold(e.text):
        probs.append(f"first author: record says {fam}")
        zh.append(f"第一作者：实际是 {fam}")
    if not _venue_in(rec, e.text):
        minor.append(f"journal: record says {rec.get('venue')}")
        zh.append(f"期刊：实际是 {rec.get('venue')}")
    vol = str(rec.get("volume") or "")
    if vol and re.search(r"\d+\s*\(\w+\)\s*:\s*\w+|;\s*\d+\s*:\s*\w+|,\s*\d+\s*,\s*\w+\s*[-–]", e.text) \
            and not re.search(rf"(?<!\d){re.escape(vol)}(?!\d)", e.text):
        minor.append(f"volume: record says {vol}")
        zh.append(f"卷号：实际是 {vol}")
    e.problems, e.problems_zh = probs + minor, zh
    e.verdict = "mismatch" if probs else "minor" if minor else "ok"


def _guess_title(text: str) -> str:
    """The title inside a reference entry: its longest sentence that is neither a name list nor the imprint."""
    t = re.sub(r"\(\s*(?:19|20)\d{2}[a-z]?\s*\)\.?", ". ", re.sub(r"\s+", " ", text))
    best, size = "", 0
    for part in re.split(r"[.?]\s+(?=[A-Z\d\"\u201c\u2018\[])", t):
        part = part.strip(" .")
        words = part.split()
        if len(words) < 4 or re.search(r"\d{4}\s*;|\bdoi\b|https?:|\bet al\b", part, re.I):
            continue
        short = sum(1 for w in words if len(w.strip(",.;&")) <= 2)
        ratio = short / len(words)
        if ratio > 0.45 or (ratio > 0.3 and "," in part) or part.count(",") >= max(2, len(words) // 3):  # name lists
            continue
        if len(words) > size:
            best, size = part, len(words)
    return best


def _resolve(e: Entry, pubmed_first: bool = False) -> dict | None:
    """Look one entry up. Returns {'rec':…, 'by_id':bool} or {'rec': None, 'why':…}."""
    try:
        if e.doi:
            rec, failed = None, None
            for ask in (lit.crossref_work, lit.pubmed_by_doi):   # one index refusing must not hide what the other knows
                try:
                    rec = ask(e.doi)
                except ConnectionError as exc:
                    failed = exc
                    continue
                if rec is not None:
                    break
            if rec is None and e.doi.startswith("10.48550/arxiv."):
                got = lit.arxiv_fetch([e.doi.split("arxiv.", 1)[1]])
                rec = got[0] if got else None
            if rec is None:
                if failed is not None:      # an index that did not answer might have known it: not "does not exist"
                    raise failed
                return {"rec": None, "why": f"DOI {e.doi} does not resolve"}
            return {"rec": rec, "by_id": True}
        if e.pmid:
            got = lit.pubmed_fetch([e.pmid])
            return {"rec": got[0], "by_id": True} if got else {"rec": None, "why": f"PMID {e.pmid} not found"}
        if e.arxiv:
            got = lit.arxiv_fetch([e.arxiv])
            return {"rec": got[0], "by_id": True} if got else {"rec": None, "why": f"arXiv {e.arxiv} not found"}
        et = set(textio.tokens(e.text))

        def pick(cands):
            # the right record agrees on author / year / journal and has the most title words in the entry;
            # a short title that merely fits inside the entry ("Multivariate Imputation") must not win
            best, key = None, (0, 0, 0.0)
            for c in cands:
                s = _title_score(c.get("title") or "", e.text)
                hits = sum(1 for w in textio.tokens(c.get("title") or "") if len(w) > 2 and w in et)
                fam = next((a.get("family") or "" for a in c.get("authors") or []), "")
                agree = (bool(fam) and _fold(fam) in _fold(e.text)) + (bool(c.get("year")) and c["year"] in e.years) \
                    + (bool(c.get("venue")) and _venue_in(c, e.text))
                if s >= 0.8 and hits >= 2 and agree >= 1 and (agree, hits, s) > key:
                    best, key = c, (agree, hits, s)
            return best

        title = _guess_title(e.text)

        def via_crossref():
            q = f"{title} {e.family}" if title else e.text  # a short query is answered several times faster
            for y in list(dict.fromkeys(e.years))[:1]:  # among works of the stated year first: the paper, not a namesake
                got = pick(lit.crossref_search(q, n=6, year=str(y), bibliographic=True))
                if got is not None:
                    return got
            return pick(lit.crossref_search(q, n=6, bibliographic=True))

        def via_pubmed():
            words = re.findall(r"[A-Za-z][A-Za-z\-]{2,}", title)[:14]
            if len(words) < 4:
                return None
            ids = lit.pubmed_ids(" ".join(words) + "[Title]", 4)
            return pick(lit.pubmed_fetch(ids)) if ids else None

        failed = None
        for route in (via_pubmed, via_crossref):  # PubMed answers in a fraction of a second; Crossref takes seconds
            try:  # the two services share the load; one refusing must not hide what the other knows
                best = route()
            except ConnectionError as exc:
                failed = exc
                continue
            if best is not None:
                return {"rec": best, "by_id": False}
        if failed is not None:
            raise failed
        return {"rec": None, "why": "no matching record"}
    except ConnectionError as exc:
        return {"rec": None, "why": f"lookup failed ({str(exc)[:50]})", "net": True}


NOT_FOUND_DAYS = 1      # an index's "no" goes stale fast (new papers are indexed within days); a found record keeps


def resolve_entries(store: Store, pid: str, entries: list[Entry], deadline: float) -> None:
    todo = []
    for e in entries:
        key = "ref:" + hashlib.sha1(textio.norm(e.text).encode()).hexdigest()
        hit = store.cache_get(key)
        if hit is not None and hit.get("rec") is None:
            hit = store.cache_get(key, NOT_FOUND_DAYS)     # "no such record" is believed for a day, then asked again
        if hit is not None:
            _apply(store, pid, e, hit)
        else:
            todo.append((key, e))
    if not todo:
        return
    ex = cf.ThreadPoolExecutor(6)
    futs = {ex.submit(_resolve, e, i % 2 == 1): (key, e) for i, (key, e) in enumerate(todo)}
    done, pending = cf.wait(futs, timeout=deadline)
    for f in done:
        key, e = futs[f]
        try:
            got = f.result()
        except Exception as exc:  # one odd entry must not sink the audit
            got = {"rec": None, "why": f"lookup error ({type(exc).__name__})", "net": True}
        if not got.get("net"):
            store.cache_put(key, got)
        _apply(store, pid, e, got)
    for f in pending:
        futs[f][1].verdict = "unchecked"
        futs[f][1].problems.append("lookup timed out — run check again")
        futs[f][1].problems_zh.append("查询超时，再核对一次就行")
    ex.shutdown(wait=False, cancel_futures=True)


def _apply(store: Store, pid: str, e: Entry, got: dict) -> None:
    rec = got.get("rec")
    if rec is None:
        if got.get("net"):
            e.verdict = "unchecked"
            e.problems.append(got.get("why", ""))
            e.problems_zh.append("没查成（网络问题），再核对一次就行")
        elif e.doi or e.pmid or e.arxiv:
            e.verdict = "missing"
            e.problems.append(got.get("why", "identifier not found"))
            ident = f"DOI {e.doi}" if e.doi else f"PMID {e.pmid}" if e.pmid else f"arXiv {e.arxiv}"
            e.problems_zh.append(f"{ident} 查不到对应的文献")
        elif _NONARTICLE.search(e.text):
            e.verdict = "unindexed"
            e.problems.append("not in Crossref/PubMed (looks like a book, report or web page — check by hand)")
            e.problems_zh.append("Crossref 和 PubMed 里都没有（看起来是书、报告或网页，需要人工核对）")
        else:
            e.verdict = "missing"
            e.problems.append("no such article found in Crossref or PubMed — confirm it exists")
            e.problems_zh.append("Crossref 和 PubMed 里都查不到这篇文章，请确认它真的存在")
        return
    e.rec = rec
    _compare(e, rec, bool(got.get("by_id")))
    if e.verdict != "wrong":
        try:
            e.sid = store.upsert_source(rec)
        except SourceConflict as exc:
            e.problems.append(str(exc))
            e.problems_zh.append("这条文献的几个编号在库里分属不同的文献，没有合并，请人工核对")
            if e.verdict == "ok":
                e.verdict = "minor"
            return
        store.link_source(pid, e.sid)


def match_offline(store: Store, pid: str, entries: list[Entry]) -> None:
    """Which of the project's sources each reference-list entry is, decided without the network: an identifier
    written in the entry, an earlier lookup kept in the cache, or first author + year + title."""
    srcs = store.project_sources(pid)
    for e in entries:
        if e.sid:
            continue
        ids = {k: v for k, v in (("doi", e.doi), ("pmid", e.pmid), ("arxiv", e.arxiv)) if v}
        try:
            if ids:
                src = store.find_source(**ids)
                if src:
                    e.sid = src["id"]
                    continue
            rec = (store.cache_get("ref:" + hashlib.sha1(textio.norm(e.text).encode()).hexdigest(), 3650) or {}).get("rec")
            if rec:
                sid, _ = store.identify(rec)
                if sid:
                    e.sid = sid
                    continue
        except SourceConflict:
            continue
        best = None
        for s in srcs:
            fam = next((a.get("family") or (a.get("name") or "").split()[-1:] and (a.get("name") or "").split()[-1]
                        for a in s.get("authors") or []), "")
            score = _title_score(s.get("title") or "", e.text)
            if score >= 0.8 and fam and _fold(fam) in _fold(e.text) and (not e.years or s.get("year") in e.years):
                if best is None or score > best[0]:
                    best = (score, s["id"])
        if best:
            e.sid = best[1]


def cited_sources(segs: list[Seg], span: tuple[int, int] | None, entries: list[Entry]) -> dict[int, list[tuple[int, int, list[int]]]]:
    """Per segment: the in-text citations found there and the project sources they point at -> {seg: [(start, end, [source ids])]}."""
    out: dict[int, list[tuple[int, int, list[int]]]] = {}
    if entries:
        cites, _ = find_citations(segs, span, entries)
        for si, a, b, idxs, _ok in cites:
            sids = [entries[i].sid for i in idxs if entries[i].sid]
            if sids:
                out.setdefault(si, []).append((a, b, sids))
    return out


def named_sources(store: Store, pid: str, segs: list[Seg], span: tuple[int, int] | None) -> dict[int, list[tuple[int, int, list[int]]]]:
    """Sentences that name a study by its first author ("Mirabello 等", "Zhang et al.") without a citation mark:
    when exactly one of the project's sources has that first author, the sentence is about that source."""
    by_family: dict[str, list[int]] = {}
    for s in store.project_sources(pid):
        fam = next((a.get("family") or "" for a in s.get("authors") or []), "")
        if len(fam) >= 3:
            by_family.setdefault(_fold(fam), []).append(s["id"])
    unique = {fam: sids[0] for fam, sids in by_family.items() if len(sids) == 1}
    if not unique:
        return {}
    rx = re.compile(r"(?<![A-Za-z])([A-ZÀ-ɏ][\w'’\-]{2,})\s*(?:等|et\s+al\.?|and\s+colleagues)")
    out: dict[int, list[tuple[int, int, list[int]]]] = {}
    for si, s in enumerate(segs):
        if span and span[0] <= si < span[1]:
            continue
        for m in rx.finditer(s.text):
            sid = unique.get(_fold(m.group(1)))
            if sid is not None:
                out.setdefault(si, []).append((m.start(), m.end(), [sid]))
    return out


# ---------------------------------------------------------------- in-text citations
_NUM_CITE = re.compile(r"\[(\d{1,3}(?:\s*[-–,;]\s*\d{1,3})*)\]")
_PAREN = re.compile(r"[\(（]([^()（）]{4,160}?(?:19|20)\d{2}[a-z]?[^()（）]{0,40}?)[\)）]")
_NARR = re.compile(rf"((?:{_PARTICLES}\s)*[A-ZÀ-ɏ][\w'’\-]+)(?:\s+et\s+al\.?|\s+(?:and|&)\s+[A-Z][\w'’\-]+)?,?\s*[\(（]((?:19|20)\d{{2}})[a-z]?[\)）]")
_AY = re.compile(rf"((?:{_PARTICLES}\s)*[A-ZÀ-ɏ][\w'’\-]+|[㐀-鿿]{{2,4}})(?:\s+et\s+al\.?|等|\s+(?:and|&)\s+[A-Z][\w'’\-]+)?,?\s+((?:19|20)\d{{2}})")


def _expand(spec: str) -> list[int]:
    out: list[int] = []
    for part in re.split(r"[,;]", spec):
        m = re.fullmatch(r"\s*(\d+)\s*[-–]\s*(\d+)\s*", part)
        if m and 0 < int(m.group(2)) - int(m.group(1)) < 60:
            out += list(range(int(m.group(1)), int(m.group(2)) + 1))
        elif part.strip().isdigit():
            out.append(int(part))
    return out


def find_citations(segs: list[Seg], span: tuple[int, int] | None, entries: list[Entry]) -> tuple[list[tuple], list]:
    """-> ([(seg, start, end, [entry indexes], ok)], issues)."""
    from .check import Issue, snippet

    numbered = {e.n: i for i, e in enumerate(entries) if e.n is not None}
    by_family: dict[str, list[int]] = {}
    for i, e in enumerate(entries):
        if e.family:
            by_family.setdefault(_fold(e.family), []).append(i)
    cites, issues = [], []
    for si, s in enumerate(segs):
        if span and span[0] <= si < span[1]:
            continue
        if numbered:
            for m in _NUM_CITE.finditer(s.text):
                nums = _expand(m.group(1))
                hit = [numbered[n] for n in nums if n in numbered]
                miss = [n for n in nums if n not in numbered]
                cites.append((si, m.start(), m.end(), hit, not miss))
                if miss:
                    issues.append(Issue("cite", s.loc, snippet(s.text, m.start(), m.end()),
                                        f"citation {miss} has no entry in the reference list", 3, si, m.start(), m.end(),
                                        f"引用 {miss} 在参考文献表里没有对应条目"))
        if by_family:
            spans = [(m.start(1), m.end(1), m.group(1)) for m in _PAREN.finditer(s.text)]
            pairs = []
            for a, b, inner in spans:
                for part in inner.split(";"):
                    mm = _AY.search(part)
                    if mm:
                        pairs.append((a, b, mm.group(1), int(mm.group(2))))
            for m in _NARR.finditer(s.text):
                pairs.append((m.start(), m.end(), m.group(1), int(m.group(2))))
            for a, b, fam, year in pairs:
                cand = [i for i in by_family.get(_fold(fam.split()[-1]), []) if year in entries[i].years]
                cites.append((si, a, b, cand[:1], bool(cand)))
                if not cand:
                    issues.append(Issue("cite", s.loc, snippet(s.text, a, b),
                                        f"{fam} {year} is cited but not in the reference list", 2, si, a, b,
                                        f"文中引了 {fam} {year}，参考文献表里没有"))
    for c in cites:
        for i in c[3]:
            entries[i].cited += 1
    return cites, issues


# ---------------------------------------------------------------- quotes and grounding
_QUOTE = re.compile(r"[“\"]([^“”\"]{30,700})[”\"]")


def check_quotes(store: Store, segs: list[Seg], cites: list[tuple], entries: list[Entry], pid: str = "") -> list:
    from .check import Issue, snippet

    issues = []
    by_seg: dict[int, list[tuple]] = {}
    for c in cites:
        by_seg.setdefault(c[0], []).append(c)
    for si, cs in by_seg.items():
        s = segs[si]
        for m in _QUOTE.finditer(s.text):
            if len(textio.tokens(m.group(1))) < 6:
                continue
            near = [c for c in cs if c[3] and (0 <= c[1] - m.end() < 140 or 0 <= m.start() - c[2] < 60)]
            if not near:
                continue
            c = min(near, key=lambda c: abs(c[1] - m.end()))
            sids = [entries[i].sid for i in c[3] if entries[i].sid]
            snip = snippet(s.text, m.start(), min(m.end(), m.start() + 70), pad=0)
            rows = store.passages_of(sids, pid, every_edition=True) if sids else []
            if not rows:
                issues.append(Issue("quote", s.loc, snip, "cannot verify: no text held for the cited source"
                                    + (f" — read(source='S{sids[0]}') fetches it" if sids else ""), 1,
                                    si, m.start(), m.end(), "没法核对这句引语：手里没有被引文献的原文"))
                continue
            res = search.locate_quote(rows, m.group(1))
            full = any(store.text_status(x, pid)[0] == "full" for x in sids)
            if res["verdict"] == "verbatim":
                continue
            if res["verdict"] == "altered":
                issues.append(Issue("quote", s.loc, snip, f"quoted with a different number or sign than "
                                    f"S{res['row']['source_id']}¶{res['row']['idx']}: " + "; ".join(res.get("diff", [])[:2]),
                                    3, si, m.start(), m.end(),
                                    f"引语里的数字或比较符号和原文（S{res['row']['source_id']} 第 {res['row']['idx']} 段）不一样："
                                    + "；".join(res.get("diff", [])[:2])))
            elif res["verdict"] == "near":
                issues.append(Issue("quote", s.loc, snip, f"near-verbatim in S{res['row']['source_id']}¶{res['row']['idx']}: "
                                    + "; ".join(res.get("diff", [])[:2]), 2, si, m.start(), m.end(),
                                    f"和原文（S{res['row']['source_id']} 第 {res['row']['idx']} 段）差几个词："
                                    + "；".join(res.get("diff", [])[:2])))
            else:
                issues.append(Issue("quote", s.loc, snip,
                                    f"quoted words not found in S{sids[0]}" + ("" if full else " (only its abstract is held)"),
                                    3 if full else 2, si, m.start(), m.end(),
                                    f"在被引文献 S{sids[0]} 的原文里找不到这句话" + ("" if full else "（手里只有它的摘要）")))
    return issues


def grounding(store: Store, segs: list[Seg], cites: list[tuple], entries: list[Entry], limit: int = 5, pid: str = "",
              until: float | None = None) -> list:
    """Citing sentences that look least like anything in the cited paper (title, abstract, held passages).
    Passages are compared through their stored vectors; the work stops at `until` (monotonic time) and what was
    not compared is simply not reported."""
    from . import embed
    from .check import Issue, snippet

    if not embed.available():
        return []
    jobs = []
    per_seg: dict[int, int] = {}
    for c in cites:
        per_seg[c[0]] = per_seg.get(c[0], 0) + len(c[3])
    for si, a, b, idxs, _ in cites:
        if len(idxs) > 2:
            continue  # "as shown before [3-9]" says nothing specific about any one of them
        for i in idxs:
            e = entries[i]
            if not e.sid:
                continue
            sents = textio.split_sentences(segs[si].text) or [segs[si].text]
            pos, sent = 0, sents[0]
            for st in sents:
                j = segs[si].text.find(st, pos)
                if j <= a < j + len(st) + 2:
                    sent = st
                    break
                pos = max(pos, j + len(st)) if j >= 0 else pos
            clean = re.sub(r"\[[\d\s,;–-]+\]|[\(（][^()（）]*(?:19|20)\d{2}[^()（）]*[\)）]", " ", sent).strip()
            others = len(re.findall(r"\[[\d\s,;–-]+\]", sent)) + len(re.findall(r"(?:19|20)\d{2}[a-z]?[\)）]", sent))
            if len(textio.content_tokens(clean)) >= 7 and others <= 1:
                jobs.append((si, a, b, e, clean))
    jobs = jobs[:40]
    if not jobs:
        return []
    import numpy as np

    out = []
    cache: dict[int, tuple] = {}
    for si, a, b, e, sent in jobs:
        if until is not None and time.monotonic() > until:
            break
        if e.sid not in cache:
            src = store.source(e.sid) or {}
            rows = store.passages(e.sid, pid=pid)[:60]
            head = f"{src.get('title') or ''}. {(src.get('abstract') or '')[:900]}"
            vecs = search._embed_missing(store, "p", [r["id"] for r in rows], cap=None) if rows else {}
            rows = [r for r in rows if r["id"] in vecs]
            hv = embed.encode([head]) if (src.get("abstract") or src.get("title")) else None
            mats = ([hv[0]] if hv is not None else []) + [vecs[r["id"]] for r in rows]
            texts = ([head] if hv is not None else []) + [r["text"] for r in rows]
            labels = (["title+abstract"] if hv is not None else []) + [f"¶{r['idx']}" for r in rows]
            cache[e.sid] = (np.stack(mats), texts, labels) if mats else (None, [], [])
        mat, texts, labels = cache[e.sid]
        if mat is None:
            continue
        qv = search.query_vec(sent)
        if qv is None:
            return []
        sims = mat @ qv
        j = int(sims.argmax())
        out.append((float(sims[j]), si, a, b, e, labels[j], texts[j]))
    out.sort(key=lambda x: x[0])
    issues = []
    for cos, si, a, b, e, label, text in out[:limit]:
        if cos >= 0.80:
            break
        issues.append(Issue("cite", segs[si].loc, snippet(segs[si].text, a, b, pad=70),
                            f"weak match with S{e.sid} ({lit.cite_short(e.rec or {})}); the closest it says ({label}): "
                            f"“{text[:150]}…” — does it support this sentence?", 1, si, a, b,
                            f"这句话和被引文献 S{e.sid}（{lit.cite_short(e.rec or {})}）的内容对不太上，"
                            f"它最接近的原话是：“{text[:150]}…”"))
    return issues


def audit(store: Store, pid: str, segs: list[Seg], span: tuple[int, int] | None, deadline: float = 40.0):
    from .check import Issue

    if not span:
        return [], [], []
    t0 = time.monotonic()
    entries = parse_entries(segs, span)
    if not entries:
        return [], [], []
    resolve_entries(store, pid, entries, deadline)
    cites, issues = find_citations(segs, span, entries)
    for e in entries:
        label = f"[{e.n}]" if e.n is not None else (e.family or "ref")
        head = e.text[:90] + ("…" if len(e.text) > 90 else "")
        sev = {"wrong": 3, "missing": 3, "mismatch": 2, "minor": 1, "unindexed": 1, "unchecked": 1}.get(e.verdict)
        if sev:
            issues.append(Issue("ref", e.loc, f"{label} {head}", "; ".join(e.problems), sev, e.seg, 0, 0,
                                "；".join(e.problems_zh)))
    if cites:
        uncited = [e for e in entries if e.cited == 0]
        if uncited and len(uncited) < len(entries):
            names = ", ".join(f"[{e.n}]" if e.n is not None else e.family for e in uncited[:12])
            issues.append(Issue("cite", "", "", f"in the reference list but never cited: {names}"
                                + (" …" if len(uncited) > 12 else ""), 2,
                                zh=f"列在参考文献表里、正文却没引用过：{names}" + (" …" if len(uncited) > 12 else "")))
    issues += check_quotes(store, segs, cites, entries, pid)
    if time.monotonic() - t0 < deadline:
        issues += grounding(store, segs, cites, entries, pid=pid, until=t0 + deadline)
    return entries, cites, issues
