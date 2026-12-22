"""Get the text of a source and cut it into quotable passages.

Routes, best first: local file · PMC XML (NCBI, then Europe PMC) · arXiv HTML · open-access PDF · web page ·
abstract only. Whatever route wins, the result is the same: [{section, kind, text}] plus a status (full|abstract).
"""
from __future__ import annotations

import re
from pathlib import Path

from . import lit, textio
from .textio import Seg

MAX_PDF = 60 << 20


def _txt(el) -> str:
    return re.sub(r"\s+", " ", "".join(el.itertext())).strip() if el is not None else ""


# ---------------------------------------------------------------- JATS (PMC)
def jats_segments(xml: bytes) -> tuple[list[Seg], dict]:
    from lxml import etree

    root = etree.fromstring(xml, parser=etree.XMLParser(recover=True, huge_tree=True))
    art = root if root.tag == "article" else root.find(".//article")
    if art is None:
        return [], {}
    meta: dict = {}
    front = art.find("front")
    if front is not None:
        am = front.find("article-meta")
        if am is not None:
            meta["title"] = _txt(am.find("title-group/article-title"))
            for aid in am.findall("article-id"):
                t = aid.get("pub-id-type")
                if t in ("pmid", "doi") and aid.text:
                    meta[t] = aid.text.strip().lower() if t == "doi" else aid.text.strip()
                elif t in ("pmc", "pmcid") and aid.text:
                    meta["pmcid"] = aid.text.strip() if aid.text.startswith("PMC") else "PMC" + aid.text.strip()
            authors = []
            for c in am.findall(".//contrib[@contrib-type='author']"):
                if c.findtext("name/surname"):
                    authors.append({"family": c.findtext("name/surname"), "given": c.findtext("name/given-names") or ""})
                elif c.findtext("collab"):
                    authors.append({"name": _txt(c.find("collab"))})
            meta["authors"] = authors
            y = am.findtext("pub-date/year")
            meta["year"] = int(y) if y and y.isdigit() else None
            meta["volume"], meta["issue"] = am.findtext("volume"), am.findtext("issue")
            fp, lp = am.findtext("fpage"), am.findtext("lpage")
            meta["pages"] = (f"{fp}-{lp}" if lp and lp != fp else fp) or am.findtext("elocation-id")
            abs_el = am.find("abstract")
            meta["abstract"] = _txt(abs_el)
        jm = front.find("journal-meta")
        if jm is not None:
            meta["venue"] = _txt(jm.find(".//journal-title"))
            meta["meta"] = {"abbr": jm.findtext("journal-id[@journal-id-type='iso-abbrev']") or ""}
    segs: list[Seg] = []
    n = [0]

    def loc() -> str:
        n[0] += 1
        return f"x{n[0]}"

    def para_text(p) -> str:
        parts = [p.text or ""]
        for ch in p:
            if ch.tag not in ("table-wrap", "fig", "disp-formula", "supplementary-material"):
                parts.append("".join(ch.itertext()))
            parts.append(ch.tail or "")
        return re.sub(r"\s+", " ", "".join(parts)).strip()

    def table_rows(tw, section):
        cap = _txt(tw.find("label")) + " " + _txt(tw.find("caption"))
        if cap.strip():
            segs.append(Seg(loc(), cap.strip(), section, "caption"))
        for tr in tw.iter("tr"):
            cells = [_txt(c) for c in tr if c.tag in ("td", "th")]
            if any(cells):
                segs.append(Seg(loc(), " | ".join(cells), section, "table"))
        foot = _txt(tw.find("table-wrap-foot"))
        if foot:
            segs.append(Seg(loc(), foot, section, "caption"))

    def walk(el, path):
        for ch in el:
            if not isinstance(ch.tag, str):
                continue
            if ch.tag == "sec":
                title = _txt(ch.find("title"))
                sub = " > ".join(x for x in (path, title) if x)
                if title:
                    segs.append(Seg(loc(), title, sub, "h"))
                walk(ch, sub)
            elif ch.tag == "p":
                t = para_text(ch)
                if t:
                    segs.append(Seg(loc(), t, path))
                for inner in ch.iter("table-wrap"):
                    table_rows(inner, path)
                for inner in ch.iter("fig"):
                    cap = (_txt(inner.find("label")) + " " + _txt(inner.find("caption"))).strip()
                    if cap:
                        segs.append(Seg(loc(), cap, path, "caption"))
            elif ch.tag == "fig":
                cap = (_txt(ch.find("label")) + " " + _txt(ch.find("caption"))).strip()
                if cap:
                    segs.append(Seg(loc(), cap, path, "caption"))
            elif ch.tag == "table-wrap":
                table_rows(ch, path)
            elif ch.tag in ("list", "boxed-text", "disp-quote", "statement", "fig-group", "table-wrap-group",
                            "list-item", "def-list", "def-item", "def", "floats-group", "app", "app-group"):
                walk(ch, path)

    if front is not None:
        for ab in front.findall("article-meta/abstract"):
            if ab.get("abstract-type") in ("graphical", "teaser", "toc"):
                continue
            segs.append(Seg(loc(), "Abstract", "Abstract", "h"))
            if ab.find("sec") is not None:
                for sec in ab.findall("sec"):
                    t = " ".join(para_text(p) for p in sec.iter("p"))
                    title = _txt(sec.find("title"))
                    if t:
                        segs.append(Seg(loc(), f"{title}: {t}" if title else t, "Abstract"))
            else:
                for p in ab.iter("p"):
                    t = para_text(p)
                    if t:
                        segs.append(Seg(loc(), t, "Abstract"))
    body = art.find("body")
    has_body = body is not None and len(body) > 0
    if has_body:
        walk(body, "")
        fl = art.find("floats-group")
        if fl is not None:
            walk(fl, "Figures and tables")
        back = art.find("back")
        if back is not None:
            for app in back.iter("app"):
                walk(app, "Appendix")
    refs = []
    for ref in art.iter("ref"):
        ids = {p.get("pub-id-type"): (p.text or "").strip() for p in ref.iter("pub-id")}
        if ids.get("doi") or ids.get("pmid"):
            refs.append({k: v for k, v in (("doi", ids.get("doi", "").lower()), ("pmid", ids.get("pmid"))) if v})
    meta.setdefault("meta", {})["ref_ids"] = refs[:400]
    meta["has_body"] = has_body
    return segs, meta


def fetch_pmc(pmcid: str) -> tuple[list[Seg], dict, str]:
    num = pmcid.upper().replace("PMC", "")
    best: tuple[list[Seg], dict, str] = ([], {}, "")
    try:
        r = lit.get(lit.EUTILS + "efetch.fcgi", {"db": "pmc", "id": num, "retmode": "xml", "tool": "lab-evidence"},
                    timeout=25)
        if r.status_code == 200 and b"<article" in r.content:
            segs, meta = jats_segments(r.content)
            best = (segs, meta, "pmc-xml")
            if meta.get("has_body"):
                return best
    except ConnectionError:
        pass
    try:
        r = lit.get(f"https://www.ebi.ac.uk/europepmc/webservices/rest/PMC{num}/fullTextXML", timeout=12, tries=1)
        if r.status_code == 200 and b"<body" in r.content:
            segs, meta = jats_segments(r.content)
            if meta.get("has_body"):
                return segs, {**best[1], **{k: v for k, v in meta.items() if v}}, "europepmc-xml"
    except ConnectionError:
        pass
    return best


# ---------------------------------------------------------------- arXiv HTML
def arxiv_html_segments(html: str) -> list[Seg]:
    from bs4 import BeautifulSoup

    soup = BeautifulSoup(html, "lxml")
    art = soup.find("article") or soup
    for bad in art.select(".ltx_bibliography, .ltx_role_footnote, nav, .ltx_page_footer, .ltx_authors, .ltx_dates, "
                          "script, style, .ltx_note_content, button, .ltx_pagination"):
        bad.decompose()
    for m in art.find_all("math"):
        m.replace_with(f" {m.get('alttext') or m.get_text()} ")
    segs: list[Seg] = []
    n = 0
    stack: list[tuple[int, str]] = []
    for el in art.find_all(True):
        cls = " ".join(el.get("class") or [])
        name = el.name
        if name in ("h1", "h2", "h3", "h4", "h5", "h6") and "ltx_title" in cls:
            if "ltx_title_document" in cls:
                continue
            title = re.sub(r"\s+", " ", el.get_text(" ", strip=True))
            level = int(name[1])
            stack = [s for s in stack if s[0] < level] + [(level, title)]
            n += 1
            segs.append(Seg(f"x{n}", title, " > ".join(s[1] for s in stack), "h"))
        elif name == "p" and "ltx_p" in cls:
            if el.find_parent("figure") is not None:
                continue
            t = re.sub(r"\s+", " ", el.get_text(" ", strip=True))
            if t:
                n += 1
                segs.append(Seg(f"x{n}", t, " > ".join(s[1] for s in stack)))
        elif name == "figcaption":
            t = re.sub(r"\s+", " ", el.get_text(" ", strip=True))
            if t:
                n += 1
                segs.append(Seg(f"x{n}", t, " > ".join(s[1] for s in stack), "caption"))
        elif name == "tr" and "ltx_tr" in cls:
            cells = [re.sub(r"\s+", " ", c.get_text(" ", strip=True)) for c in el.find_all(["td", "th"])]
            if any(cells):
                n += 1
                segs.append(Seg(f"x{n}", " | ".join(cells), " > ".join(s[1] for s in stack), "table"))
    return segs


# ---------------------------------------------------------------- routes
def _pdf_from_url(url: str) -> bytes | None:
    try:
        r = lit.get(url, timeout=40, tries=1)
    except ConnectionError:
        return None
    if r.status_code != 200 or not r.content[:1024].lstrip().startswith(b"%PDF") or len(r.content) > MAX_PDF:
        return None
    return r.content


def _trim_references(segs: list[Seg]) -> list[Seg]:
    """Drop the reference list from parsed PDFs / pages (it is not quotable evidence)."""
    for i, s in enumerate(segs):
        if s.kind == "h" and re.fullmatch(r"(?:\d+\.?\s*)?(references|bibliography|literature cited|参考文献)\s*", s.text, re.I) \
                and i > len(segs) * 0.4:
            tail = [x for x in segs[i + 1:] if x.kind == "h" and
                    re.match(r"(?:[A-Z]\.?\s+)?(appendix|supplement)", x.text, re.I)]
            if tail:
                j = segs.index(tail[0])
                return segs[:i] + segs[j:]
            return segs[:i]
    return segs


def from_file(path: str) -> tuple[list[dict], dict]:
    segs, meta = textio.load_segments(path)
    if Path(path).suffix.lower() == ".pdf":
        segs = _trim_references(segs)
    return textio.to_passages(segs), meta


def from_terrain(src: dict) -> tuple[list[dict], str, str] | None:
    """The paper's text as the local terrain holds it (no network), or None when it is not there."""
    from . import corpus

    cp = corpus.get()
    if not cp.available():
        return None
    pid = cp.identify(src.get("doi"), src.get("pmid"), src.get("pmcid"))
    if pid is None:
        return None
    segs: list[Seg] = []
    n = 0
    body = False
    for sec in cp.sections(pid):
        head = sec["heading"] or sec["kind"].capitalize()
        n += 1
        segs.append(Seg(f"x{n}", head, head, "h"))
        body = body or sec["kind"] not in ("abstract", "captions")
        for para in (sec["text"] or "").split("\n"):
            para = re.sub(r"\s+", " ", para).strip()
            if para:
                n += 1
                segs.append(Seg(f"x{n}", para, head, "caption" if sec["kind"] == "captions" else "p"))
    passages = textio.to_passages(segs)
    if not passages:
        return None
    return passages, "full" if body else "abstract", f"terrain:{cp.meta().get('corpus_version', '?')}"


def acquire(src: dict) -> tuple[list[dict], str, str, dict]:
    """Best available text for a source row -> (passages, status, origin, extra_meta)."""
    extra: dict = {}
    if src.get("path") and Path(src["path"]).is_file():
        passages, meta = from_file(src["path"])
        if passages:
            return passages, "full", f"file:{Path(src['path']).suffix.lstrip('.')}", {"title": meta.get("title")}
    held = from_terrain(src)
    if held is not None and held[1] == "full":
        return held[0], held[1], held[2], extra
    if src.get("pmcid"):
        segs, meta, origin = fetch_pmc(src["pmcid"])
        extra = {k: v for k, v in meta.items() if k in ("title", "authors", "year", "venue", "volume", "issue",
                                                        "pages", "abstract", "doi", "pmid", "meta") and v}
        if meta.get("has_body"):
            return textio.to_passages(segs), "full", origin, extra
    if src.get("arxiv"):
        try:
            r = lit.get(f"https://arxiv.org/html/{src['arxiv']}", timeout=25, tries=1)
            if r.status_code == 200 and "ltx_" in r.text:
                segs = arxiv_html_segments(r.text)
                if sum(1 for s in segs if s.kind == "p") > 8:
                    return textio.to_passages(segs), "full", "arxiv-html", extra
        except ConnectionError:
            pass
        blob = _pdf_from_url(f"https://arxiv.org/pdf/{src['arxiv']}")
        if blob:
            segs, _ = textio.pdf_segments(blob)
            return textio.to_passages(_trim_references(segs)), "full", "arxiv-pdf", extra
    for url in [u for u in (src.get("oa_url"),) if u]:
        blob = _pdf_from_url(url)
        if blob:
            segs, _ = textio.pdf_segments(blob)
            passages = textio.to_passages(_trim_references(segs))
            if len(passages) > 5:
                return passages, "full", "oa-pdf", extra
    if src.get("url") and not src.get("doi") and not src.get("pmid"):
        try:
            r = lit.get(src["url"], timeout=25, tries=1)
            if r.status_code == 200:
                if r.content[:1024].lstrip().startswith(b"%PDF"):
                    segs, m = textio.pdf_segments(r.content)
                    return textio.to_passages(_trim_references(segs)), "full", "web-pdf", {"title": m.get("title")}
                segs, title = textio.html_segments(r.text)
                passages = textio.to_passages(segs)
                if passages:
                    return passages, "full", "web", {"title": title}
        except ConnectionError:
            pass
    if held is not None:
        return held[0], held[1], held[2], extra
    abstract = extra.get("abstract") or src.get("abstract") or ""
    if abstract:
        segs = [Seg("x0", "Abstract", "Abstract", "h")] + [Seg(f"x{i + 1}", t, "Abstract")
                                                            for i, t in enumerate(abstract.split("\n")) if t.strip()]
        return textio.to_passages(segs, target=90), "abstract", "abstract", extra
    return [], "none", "", extra
