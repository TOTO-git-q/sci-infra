"""Turn any document into located text segments, and segments into quotable passages.

Seg.loc is where a human would look: L12 (line), ¶41 (docx paragraph), T2R3 (table row), slide 7, p3 (pdf page).
"""
from __future__ import annotations

import hashlib
import io
import re
import unicodedata
import zipfile
from dataclasses import dataclass
from pathlib import Path

TEXT_EXT = {".md", ".markdown", ".txt", ".rst", ".qmd", ".rmd"}
ALL_EXT = TEXT_EXT | {".tex", ".html", ".htm", ".docx", ".pptx", ".pdf"}


@dataclass
class Seg:
    loc: str
    text: str
    section: str = ""
    kind: str = "p"  # p | h | table | caption


# ---------------------------------------------------------------- basics
_CJK = r"\u3400-\u9fff\uf900-\ufaff"
_WORD_RE = re.compile(rf"[A-Za-z0-9]+(?:['’\-][A-Za-z0-9]+)*|[{_CJK}]")
_ABBR = {"al", "e.g", "i.e", "vs", "fig", "figs", "eq", "eqs", "ref", "refs", "dr", "prof", "mr", "mrs", "ms", "no",
         "approx", "ca", "cf", "resp", "inc", "ltd", "co", "st", "suppl", "tab", "sec", "vol", "pp", "p", "viz",
         "etc", "jr", "sr", "nos", "ed", "eds", "est", "dept", "univ", "ave"}
_SENT_END = re.compile(rf"([.!?]+[\"'”’)\]]*)\s+(?=[\"“‘(\[]?[A-Z0-9{_CJK}])|([。！？][”’）]*)")


def wlen(text: str) -> float:
    """Length in rough 'words' (CJK characters count as ~0.6 word each)."""
    n = 0.0
    for m in _WORD_RE.finditer(text):
        n += 0.6 if len(m.group()) == 1 and ord(m.group()) > 0x3000 else 1.0
    return n


def split_sentences(text: str) -> list[str]:
    out, start = [], 0
    for m in _SENT_END.finditer(text):
        end = m.end(1) if m.group(1) else m.end(2)
        if m.group(1):
            head = text[start:m.start(1)]
            last = re.search(r"([A-Za-z.]+)$", head)
            word = last.group(1).lower().rstrip(".") if last else ""
            if word in _ABBR or (last and len(last.group(1)) == 1 and last.group(1).isupper()):
                continue
            if re.search(r"\d$", head) and text[m.start(1):m.end(1)] == "." and re.match(r"\s+\d", text[m.end(1):]):
                continue
        piece = text[start:end].strip()
        if piece:
            out.append(piece)
        start = m.end()
    tail = text[start:].strip()
    if tail:
        out.append(tail)
    return out


_TRANS = str.maketrans({"“": '"', "”": '"', "‘": "'", "’": "'", "–": "-", "—": "-", "−": "-", "‐": "-", "‑": "-",
                        "\u00ad": "", "\u00a0": " ", "\u2009": " ", "\u202f": " ", "ﬁ": "fi", "ﬂ": "fl"})


def norm(text: str) -> str:
    """Canonical form for matching: case, quotes, dashes, ligatures, whitespace, citation brackets removed."""
    t = unicodedata.normalize("NFKC", text).translate(_TRANS).lower()
    t = re.sub(r"\[\s*\d+(?:\s*[-,;]\s*\d+)*\s*\]", " ", t)
    t = re.sub(r"(?<=[a-z])-\s+(?=[a-z])", "", t)
    return re.sub(r"\s+", " ", t).strip()


def tokens(text: str) -> list[str]:
    return re.findall(rf"[a-z0-9]+|[{_CJK}]", norm(text))


_QUOTE_TOK = re.compile(rf"(?<![a-z0-9.])[-+]\d+(?:\.\d+)?|\d+(?:\.\d+)?|[a-z]+|[<>≤≥=≠±%]|[{_CJK}]")


def quote_tokens(text: str) -> list[str]:
    """Tokens for checking a quotation word for word: words, numbers with their decimal point and sign, and the
    comparison signs.  What `tokens` drops ("<", ">", "−", the dot in 0.05) is exactly what changes a claim."""
    return _QUOTE_TOK.findall(norm(text))


def content_tokens(text: str) -> set[str]:
    """Lexical keys for overlap scoring: latin words (3+ chars, light stemming) and CJK bigrams."""
    t = norm(text)
    out = set()
    for w in re.findall(r"[a-z][a-z0-9]{2,}", t):
        if w not in _STOP:
            out.add(re.sub(r"(?:ing|ed|es|s)$", "", w) if len(w) > 5 else w)
    out.update(re.findall(r"[a-z]+\d+[a-z0-9]*|\d+[a-z]+[a-z0-9]*", t))
    for run in re.findall(rf"[{_CJK}]+", t):
        out.update(run[i:i + 2] for i in range(len(run) - 1))
        if len(run) == 1:
            out.add(run)
    return out


_STOP = set("""the and for with was were are that this from has had have not but its our their than then which who whom
when where what into over under between among within without after before during per each both all any more most less
least been being also such can could may might will would should using used use via due based compared respectively
these those there here study studies results result data analysis showed shown found however therefore thus while
whereas because although though did does done only very much many some other others one two three""".split())


# ---------------------------------------------------------------- markdown / text / tex
_MD_STRIP = [
    (re.compile(r"!\[([^\]]*)\]\([^)]*\)"), r"\1"),
    (re.compile(r"\[([^\]]+)\]\((?:[^)(]|\([^)]*\))*\)"), r"\1"),
    (re.compile(r"\[\^[^\]]+\]"), ""),
    (re.compile(r"(\*\*|__)(?=\S)(.+?)(?<=\S)\1"), r"\2"),
    (re.compile(r"(?<![\w*])\*(?=\S)([^*\n]+?)(?<=\S)\*(?![\w*])"), r"\1"),
    (re.compile(r"(?<![\w_])_(?=\S)([^_\n]+?)(?<=\S)_(?![\w_])"), r"\1"),
    (re.compile(r"`([^`]*)`"), r"\1"),
    (re.compile(r"</?(?:sup|sub|b|i|em|strong|span|br|u|mark|small)\b[^>]*>", re.I), ""),
]


def _md_inline(s: str) -> str:
    for rx, rep in _MD_STRIP:
        s = rx.sub(rep, s)
    return s


def md_segments(text: str) -> list[Seg]:
    segs: list[Seg] = []
    section, buf, buf_line, fence = "", [], 0, False
    lines = text.replace("\r\n", "\n").split("\n")
    if lines and lines[0].strip() == "---":  # yaml front matter
        for j in range(1, min(len(lines), 200)):
            if lines[j].strip() in ("---", "..."):
                lines = [""] * (j + 1) + lines[j + 1:]
                break

    def flush():
        nonlocal buf
        if buf:
            t = _md_inline(" ".join(x.strip() for x in buf)).strip()
            if t:
                segs.append(Seg(f"L{buf_line}", t, section))
            buf = []

    for i, raw in enumerate(lines, 1):
        line = raw.rstrip()
        if re.match(r"^\s*(```|~~~)", line):
            flush()
            fence = not fence
            continue
        if fence:
            continue
        if not line.strip():
            flush()
            continue
        h = re.match(r"^(#{1,6})\s+(.*?)\s*#*$", line)
        if h:
            flush()
            section = _md_inline(h.group(2)).strip()
            segs.append(Seg(f"L{i}", section, section, "h"))
            continue
        if i < len(lines) and re.match(r"^\s*(=+|-{3,})\s*$", lines[i]) and buf == [] and not line.startswith("|"):
            if re.match(r"^\s*=+\s*$", lines[i]) or len(line) < 100:
                section = _md_inline(line).strip()
                segs.append(Seg(f"L{i}", section, section, "h"))
                lines[i] = ""
                continue
        if re.match(r"^\s*\|.*\|\s*$", line) or (line.count("|") >= 2 and "  " not in line.strip()[:2]):
            flush()
            if re.match(r"^\s*\|?\s*:?-{2,}", line):
                continue
            cells = [c.strip() for c in line.strip().strip("|").split("|")]
            segs.append(Seg(f"L{i}", " | ".join(_md_inline(c) for c in cells), section, "table"))
            continue
        if re.match(r"^\s*(?:[-*+]|\d{1,3}[.)])\s+", line) or re.match(r"^\s*\[\d{1,3}\]\s+", line):
            flush()
            buf, buf_line = [line.strip()], i
            continue
        if re.match(r"^\s*(?:-{3,}|\*{3,}|_{3,})\s*$", line):
            flush()
            continue
        if not buf:
            buf_line = i
        buf.append(re.sub(r"^\s*>\s?", "", line))
    flush()
    return segs


def tex_segments(text: str) -> list[Seg]:
    t = re.sub(r"(?<!\\)%.*", "", text)
    t = re.sub(r"\\(?:cite[tp]?\*?|citep|citet|autocite|parencite|textcite)(?:\[[^\]]*\])*\{([^}]*)\}",
               lambda m: "[" + "; ".join("@" + k.strip() for k in m.group(1).split(",")) + "]", t)
    t = re.sub(r"\\[dt]?frac\s*\{([^{}]*)\}\s*\{([^{}]*)\}", r"\1/\2", t)     # \frac{1}{200} stays a fraction: 1/200
    t = re.sub(r"\\(?:label|ref|eqref|autoref|cref|includegraphics|bibliographystyle|bibliography|usepackage|"
               r"documentclass|input|include)(?:\[[^\]]*\])*\{[^}]*\}", "", t)
    t = re.sub(r"\\begin\{abstract\}", r"\\section{Abstract}", t)
    t = re.sub(r"\\(?:begin|end)\{[^}]*\}(?:\[[^\]]*\])?", "", t)
    t = re.sub(r"\\(?:sub)*section\*?\{([^}]*)\}", r"\n\n# \1\n\n", t)
    t = re.sub(r"\\(?:paragraph|title)\*?\{([^}]*)\}", r"\n\n# \1\n\n", t)
    t = re.sub(r"\\(?:textbf|textit|emph|texttt|textsc|underline|mbox|text|mathrm|caption)\{([^{}]*)\}", r"\1", t)
    t = t.replace("\\%", "%").replace("\\&", "&").replace("\\_", "_").replace("~", " ").replace("\\,", " ")
    t = t.replace("\\pm", "±").replace("\\times", "×").replace("\\leq", "≤").replace("\\geq", "≥").replace("\\le", "≤")
    t = t.replace("\\ge", "≥").replace("\\chi", "χ").replace("\\beta", "β").replace("--", "–")
    t = re.sub(r"\\[a-zA-Z]+\*?", " ", t)
    t = t.replace("$", "").replace("{", "").replace("}", "")
    return md_segments(t)


# ---------------------------------------------------------------- html
def html_segments(html: str) -> tuple[list[Seg], str]:
    from bs4 import BeautifulSoup

    soup = BeautifulSoup(html, "lxml")
    title = (soup.title.get_text(" ", strip=True) if soup.title else "") or ""
    for bad in soup(["script", "style", "nav", "header", "footer", "aside", "form", "noscript", "button", "svg"]):
        bad.decompose()
    root = soup.find("article") or soup.find("main") or soup.body or soup
    segs, section, n = [], "", 0
    for el in root.find_all(["h1", "h2", "h3", "h4", "h5", "p", "li", "blockquote", "pre", "tr", "figcaption", "dd"]):
        if el.name in ("p", "li", "blockquote", "dd") and el.find(["p", "li", "tr"]):
            continue
        t = re.sub(r"\s+", " ", el.get_text(" " if el.name != "tr" else " | ", strip=True)).strip()
        if not t:
            continue
        n += 1
        if el.name.startswith("h"):
            section = t
            segs.append(Seg(f"b{n}", t, section, "h"))
        else:
            kind = "table" if el.name == "tr" else "caption" if el.name == "figcaption" else "p"
            segs.append(Seg(f"b{n}", t, section, kind))
    return segs, title


# ---------------------------------------------------------------- docx
_W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
_A = "{http://schemas.openxmlformats.org/drawingml/2006/main}"
_R = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"


def _docx_ptext(p) -> str:
    parts = []
    for node in p.iter():
        tag = node.tag
        if tag == _W + "t":
            parts.append(node.text or "")
        elif tag == _W + "tab":
            parts.append("\t")
        elif tag in (_W + "br", _W + "cr"):
            parts.append(" ")
        elif tag == _W + "noBreakHyphen":
            parts.append("-")
    return "".join(parts)


def docx_segments(path: str | Path) -> tuple[list[Seg], dict]:
    with zipfile.ZipFile(path) as z:
        return _docx_segments(z)


def _docx_segments(z: zipfile.ZipFile) -> tuple[list[Seg], dict]:
    from lxml import etree

    doc = etree.fromstring(z.read("word/document.xml"))
    heads: dict[str, bool] = {}
    if "word/styles.xml" in z.namelist():
        for st in etree.fromstring(z.read("word/styles.xml")).iter(_W + "style"):
            name_el = st.find(_W + "name")
            name = (name_el.get(_W + "val") if name_el is not None else "").lower()
            ppr = st.find(_W + "pPr")
            outline = ppr is not None and ppr.find(_W + "outlineLvl") is not None
            heads[st.get(_W + "styleId") or ""] = (
                name.startswith(("heading", "标题", "title", "subtitle")) or outline)
    rels: dict[str, str] = {}
    if "word/_rels/document.xml.rels" in z.namelist():
        for rel in etree.fromstring(z.read("word/_rels/document.xml.rels")):
            rels[rel.get("Id")] = rel.get("Target") or ""
    segs: list[Seg] = []
    images: list[dict] = []
    section, pn, tn = "", 0, 0
    body = doc.find(_W + "body")

    def handle_p(p, loc_prefix=""):
        nonlocal section, pn
        text = re.sub(r"[ \t\u00a0]+", " ", _docx_ptext(p)).strip()
        blips = [b.get(_R + "embed") for b in p.iter(_A + "blip")]
        if not text and not blips:
            return
        pn += 1
        loc = f"¶{pn}"
        for rid in blips:
            target = rels.get(rid or "", "")
            name = "word/" + target.lstrip("/") if not target.startswith("word/") else target
            if name in z.namelist():
                images.append({"loc": loc, "name": Path(name).name, "blob": z.read(name)})
        if not text:
            return
        ppr = p.find(_W + "pPr")
        style = ""
        if ppr is not None and ppr.find(_W + "pStyle") is not None:
            style = ppr.find(_W + "pStyle").get(_W + "val") or ""
        is_head = heads.get(style, False) or style.lower().startswith("heading")
        if is_head and len(text) < 200:
            section = text
            segs.append(Seg(loc, text, section, "h"))
        else:
            kind = "caption" if "caption" in style.lower() else "p"
            segs.append(Seg(loc, text, section, kind))

    for child in body:
        if child.tag == _W + "p":
            handle_p(child)
        elif child.tag == _W + "tbl":
            tn += 1
            for ri, tr in enumerate(child.iter(_W + "tr"), 1):
                cells = []
                for tc in tr.findall(_W + "tc"):
                    cells.append(re.sub(r"\s+", " ", " ".join(_docx_ptext(p) for p in tc.iter(_W + "p"))).strip())
                row = " | ".join(cells)
                if row.replace("|", "").strip():
                    segs.append(Seg(f"T{tn}R{ri}", row, section, "table"))
        elif child.tag == _W + "sdt":
            for p in child.iter(_W + "p"):
                handle_p(p)
    return segs, {"images": images}


# ---------------------------------------------------------------- pptx
def pptx_segments(path: str | Path) -> tuple[list[Seg], dict]:
    from pptx import Presentation
    from pptx.util import Emu  # noqa: F401  (import keeps python-pptx's lazy loader happy)

    prs = Presentation(str(path))
    segs: list[Seg] = []
    images: list[dict] = []

    def walk(shapes, loc, title, count):
        # locators say where on the slide: "slide 3 box 2" (text boxes in drawing order), "slide 3 T1R2" (table row)
        for sh in shapes:
            if sh.shape_type == 6 and hasattr(sh, "shapes"):  # group
                walk(sh.shapes, loc, title, count)
                continue
            if getattr(sh, "has_text_frame", False) and sh.has_text_frame:
                paras = [re.sub(r"\s+", " ", "".join(r.text for r in para.runs) or para.text).strip()
                         for para in sh.text_frame.paragraphs]
                paras = [t for t in paras if t and t != title]
                if paras:
                    count["box"] += 1
                    segs.extend(Seg(f"{loc} box {count['box']}", t, title) for t in paras)
            if getattr(sh, "has_table", False) and sh.has_table:
                count["table"] += 1
                for ri, row in enumerate(sh.table.rows, 1):
                    cells = [re.sub(r"\s+", " ", c.text).strip() for c in row.cells]
                    if any(cells):
                        segs.append(Seg(f"{loc} T{count['table']}R{ri}", " | ".join(cells), title, "table"))
            if sh.shape_type == 13:  # picture
                try:
                    images.append({"loc": loc, "name": sh.name, "blob": sh.image.blob})
                except Exception:
                    pass

    for i, slide in enumerate(prs.slides, 1):
        loc = f"slide {i}"
        title = ""
        try:
            if slide.shapes.title is not None and slide.shapes.title.has_text_frame:
                title = re.sub(r"\s+", " ", slide.shapes.title.text_frame.text).strip()
        except Exception:
            title = ""
        if title:
            segs.append(Seg(f"{loc} title", title, title, "h"))
        walk(slide.shapes, loc, title, {"box": 0, "table": 0})
        if slide.has_notes_slide and slide.notes_slide.notes_text_frame is not None:
            for para in slide.notes_slide.notes_text_frame.paragraphs:
                t = re.sub(r"\s+", " ", para.text).strip()
                if t:
                    segs.append(Seg(f"{loc} notes", t, title))
    return segs, {"images": images}


# ---------------------------------------------------------------- pdf
_HEAD_WORDS = re.compile(
    r"^(?:\d{1,2}(?:\.\d{1,2})*\.?\s+)?(abstract|summary|introduction|background|related work|methods?|"
    r"materials and methods|patients and methods|study design|participants|statistical analys[ie]s|results?|"
    r"discussion|conclusions?|limitations|references|bibliography|acknowledge?ments?|funding|"
    r"supplementary (?:material|information)s?|appendix(?: [a-z0-9])?|data availability|"
    r"摘要|引言|前言|背景|方法|材料与方法|对象与方法|结果|讨论|结论|参考文献|致谢)\s*[:.]?$", re.I)


def pdf_segments(source: str | Path | bytes) -> tuple[list[Seg], dict]:
    import fitz

    doc = fitz.open(stream=source, filetype="pdf") if isinstance(source, (bytes, bytearray)) else fitz.open(str(source))
    try:
        return _pdf_segments(doc)
    finally:
        doc.close()


def _pdf_segments(doc) -> tuple[list[Seg], dict]:
    pages: list[list[str]] = []
    for page in doc:
        blocks = [b for b in page.get_text("blocks") if b[6] == 0 and b[4].strip()]
        texts = []
        for b in blocks:
            t = re.sub(r"(?<=[A-Za-z])-\n(?=[a-z])", "", b[4])
            t = re.sub(r"\s*\n\s*", " ", t).strip()
            if t:
                texts.append(t)
        pages.append(texts)
    counts: dict[str, int] = {}
    for texts in pages:
        for key in {re.sub(r"\d+", "#", t) for t in texts if len(t) < 120}:
            counts[key] = counts.get(key, 0) + 1
    repeated = {k for k, c in counts.items() if len(pages) >= 4 and c >= max(3, 0.4 * len(pages))}
    segs: list[Seg] = []
    section = ""
    for pi, texts in enumerate(pages, 1):
        for t in texts:
            if re.sub(r"\d+", "#", t) in repeated or re.fullmatch(r"[\d\s|/-]{1,12}", t):
                continue
            if len(t) < 90 and _HEAD_WORDS.match(t):
                section = re.sub(r"^\d[\d.]*\s+", "", t).strip(" :.")
                segs.append(Seg(f"p{pi}", t, section, "h"))
            else:
                segs.append(Seg(f"p{pi}", t, section))
    title = ((doc.metadata or {}).get("title") or "").strip()
    if (not title or len(title) < 8 or title.lower().endswith((".pdf", ".doc", ".docx", ".tex"))) and len(doc):
        sized: dict[float, list[str]] = {}
        for block in doc[0].get_text("dict").get("blocks", []):
            for ln in block.get("lines", []):
                for sp in ln.get("spans", []):
                    if sp.get("text", "").strip():
                        sized.setdefault(round(sp["size"], 1), []).append(sp["text"].strip())
        big = [(size, " ".join(parts)) for size, parts in sized.items() if 12 <= len(" ".join(parts)) <= 300]
        title = max(big)[1] if big else (pages[0][0] if pages and pages[0] else "")
    return segs, {"title": re.sub(r"\s+", " ", title).strip(), "pages": len(pages)}


# ---------------------------------------------------------------- dispatch
def read_text_file(path: str | Path) -> str:
    raw = Path(path).read_bytes()
    for enc in ("utf-8-sig", "utf-8", "gb18030", "utf-16"):
        try:
            return raw.decode(enc)
        except UnicodeDecodeError:
            continue
    return raw.decode("utf-8", "replace")


def load_segments(target: str) -> tuple[list[Seg], dict]:
    """A file path (any supported format) or raw text → segments + meta{format, path, sha, images, title}."""
    p = None
    if len(target) < 600 and "\n" not in target:
        cand = Path(target.strip().strip('"'))
        try:
            if cand.is_file():
                p = cand
        except OSError:
            p = None
    if p is None:
        return md_segments(target), {"format": "text", "path": "", "sha": hashlib.sha256(target.encode()).hexdigest()}
    ext = p.suffix.lower()
    meta: dict = {"format": ext.lstrip("."), "path": str(p), "sha": hashlib.sha256(p.read_bytes()).hexdigest()}
    if ext == ".docx":
        segs, m = docx_segments(p)
    elif ext == ".pptx":
        segs, m = pptx_segments(p)
    elif ext == ".pdf":
        segs, m = pdf_segments(p)
    elif ext in (".html", ".htm"):
        segs, title = html_segments(read_text_file(p))
        m = {"title": title}
    elif ext == ".tex":
        segs, m = tex_segments(read_text_file(p)), {}
    else:
        segs, m = md_segments(read_text_file(p)), {}
    meta.update(m)
    return segs, meta


# ---------------------------------------------------------------- passages
def to_passages(segs: list[Seg], target: float = 120, hard: float = 200) -> list[dict]:
    """Chunk segments into quotable passages: sentence-aligned, never across sections."""
    out: list[dict] = []
    buf: list[str] = []
    buf_section, buf_kind = "", "p"

    def flush():
        nonlocal buf
        if buf:
            out.append({"section": buf_section, "kind": buf_kind, "text": " ".join(buf).strip()})
            buf = []

    for s in segs:
        if s.kind == "h":
            flush()
            continue
        if s.kind in ("table", "caption"):
            if buf and (buf_kind != s.kind or buf_section != s.section or wlen(" ".join(buf)) > target or
                        s.kind == "caption"):
                flush()
            buf_section, buf_kind = s.section, s.kind
            buf.append(s.text if s.kind == "caption" else s.text + " ;")
            continue
        if buf and (buf_kind != "p" or buf_section != s.section):
            flush()
        buf_section, buf_kind = s.section, "p"
        for sent in split_sentences(s.text) or [s.text]:
            cur = wlen(" ".join(buf))
            add = wlen(sent)
            if buf and cur + add > hard:
                flush()
            buf.append(sent)
            if wlen(" ".join(buf)) >= target:
                flush()
        if buf and wlen(" ".join(buf)) >= target * 0.6:
            flush()
    flush()
    return [p for p in out if len(p["text"]) > 1]
