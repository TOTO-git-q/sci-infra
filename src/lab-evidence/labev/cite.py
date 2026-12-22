"""Reference lists written from looked-up metadata, never from memory."""
from __future__ import annotations

import json
import re


def _people(src: dict) -> list[tuple[str, str]]:
    out = []
    for a in src.get("authors") or []:
        if a.get("family") and re.search(r"[()]", f"{a['family']}{a.get('given') or ''}"):
            continue  # a consortium name that a registry split into given/family: not a person
        if a.get("family"):
            out.append((a["family"], a.get("given") or ""))
        elif a.get("name"):
            name = a["name"].strip()
            if re.search(r"group|consorti|collaborat|committee|investigators|network|team|society|organi[sz]ation|"
                         r"on behalf|\(|trial", name, re.I):
                out.append((name, ""))
            else:
                bits = name.rsplit(" ", 1)
                out.append((bits[-1], bits[0] if len(bits) > 1 else ""))
    return out


def _initials(given: str, dots: bool = False, space: bool = False) -> str:
    parts = [p for p in re.split(r"[\s.\-]+", given) if p]
    ini = [p[0].upper() for p in parts]
    if dots:
        return (". " if space else ".").join(ini) + ("." if ini else "")
    return "".join(ini)


def _doi(src: dict) -> str:
    return f"doi:{src['doi']}" if src.get("doi") else ""


def _locator(src: dict) -> str:
    """Where to find it when there is no DOI."""
    if src.get("arxiv"):
        return f"arXiv:{src['arxiv']}"
    if src.get("pmid"):
        return f"PMID: {src['pmid']}"
    return src.get("url") or ""


def vancouver(src: dict) -> str:
    ppl = _people(src)
    names = [f"{f} {_initials(g)}".strip() for f, g in ppl[:6]] + (["et al"] if len(ppl) > 6 else [])
    venue = (src.get("meta") or {}).get("abbr") or src.get("venue") or ""
    venue = venue.replace(".", "")
    s = f"{', '.join(names)}. " if names else ""
    s += f"{(src.get('title') or '').rstrip('.')}. "
    tail = f"{venue}. " if venue else ""
    tail += f"{src.get('year') or ''}"
    if src.get("volume"):
        tail += f";{src['volume']}"
        if src.get("issue"):
            tail += f"({src['issue']})"
    if src.get("pages"):
        tail += f":{src['pages']}"
    s += tail.strip() + "."
    extra = _doi(src) or _locator(src)
    return s + (f" {extra}" if extra else "")


def apa(src: dict) -> str:
    ppl = _people(src)
    names = [f"{f}, {_initials(g, dots=True, space=True)}".rstrip(", ") for f, g in ppl[:20]]
    if len(names) > 1:
        names = names[:-1] + ["& " + names[-1]]
    s = (", ".join(names) + " " if names else "") + f"({src.get('year') or 'n.d.'}). "
    s += f"{(src.get('title') or '').rstrip('.')}. "
    if src.get("venue"):
        s += f"{src['venue']}"
        if src.get("volume"):
            s += f", {src['volume']}"
            if src.get("issue"):
                s += f"({src['issue']})"
        if src.get("pages"):
            s += f", {str(src['pages']).replace('-', '–')}"
        s += ". "
    if src.get("doi"):
        s += f"https://doi.org/{src['doi']}"
    else:
        s += _locator(src)
    return s.strip()


def nature(src: dict) -> str:
    ppl = _people(src)
    names = [f"{f}, {_initials(g, dots=True, space=True)}".rstrip(", ") for f, g in ppl[:5]]
    who = (names[0] + " et al." if len(ppl) > 5 else
           (", ".join(names[:-1]) + " & " + names[-1] if len(names) > 1 else (names[0] if names else "")))
    venue = (src.get("meta") or {}).get("abbr") or src.get("venue") or ""
    s = f"{who} " if who else ""
    s += f"{(src.get('title') or '').rstrip('.')}. "
    if venue:
        s += f"{venue} "
    if src.get("volume"):
        s += f"{src['volume']}, "
    if src.get("pages"):
        s += f"{str(src['pages']).replace('-', '–')} "
    s += f"({src.get('year') or ''})."
    if not src.get("volume") and (src.get("doi") or _locator(src)):
        s += f" {('https://doi.org/' + src['doi']) if src.get('doi') else _locator(src)}"
    return s


def jama(src: dict) -> str:
    ppl = _people(src)
    names = [f"{f} {_initials(g)}".strip() for f, g in ppl[:6 if len(ppl) <= 6 else 3]] + (["et al"] if len(ppl) > 6 else [])
    venue = ((src.get("meta") or {}).get("abbr") or src.get("venue") or "").replace(".", "")
    s = f"{', '.join(names)}. " if names else ""
    s += f"{(src.get('title') or '').rstrip('.')}. "
    if venue:
        s += f"{venue}. "
    s += f"{src.get('year') or ''}"
    if src.get("volume"):
        s += f";{src['volume']}"
        if src.get("issue"):
            s += f"({src['issue']})"
    if src.get("pages"):
        s += f":{src['pages']}"
    s += "."
    extra = _doi(src) or _locator(src)
    return s + (f" {extra}" if extra else "")


def bibkey(src: dict) -> str:
    ppl = _people(src)
    fam = re.sub(r"[^A-Za-z]", "", ppl[0][0]) if ppl else "anon"
    word = next((w for w in re.findall(r"[A-Za-z]{4,}", src.get("title") or "") if w.lower() not in
                 ("with", "from", "that", "this", "using", "between", "among", "into", "their")), "")
    return f"{fam.lower()}{src.get('year') or ''}{word.lower()}"


def bibtex(src: dict) -> str:
    kind = "article" if src.get("venue") and src.get("kind") != "preprint" else "misc"
    ppl = _people(src)
    fields = {"title": "{" + (src.get("title") or "") + "}",
              "author": " and ".join(f"{f}, {g}".rstrip(", ") for f, g in ppl),
              "journal": src.get("venue") if kind == "article" else None, "year": src.get("year"),
              "volume": src.get("volume"), "number": src.get("issue"),
              "pages": str(src["pages"]).replace("-", "--") if src.get("pages") else None, "doi": src.get("doi"),
              "pmid": src.get("pmid"), "eprint": src.get("arxiv"),
              "archivePrefix": "arXiv" if src.get("arxiv") else None, "url": src.get("url") if not src.get("doi") else None}
    body = ",\n".join(f"  {k} = {{{v}}}" for k, v in fields.items() if v not in (None, ""))
    return f"@{kind}{{{bibkey(src)},\n{body}\n}}"


def ris(src: dict) -> str:
    lines = ["TY  - " + ("JOUR" if src.get("venue") else "GEN")]
    for f, g in _people(src):
        lines.append(f"AU  - {f}, {g}".rstrip(", "))
    for tag, key in (("TI", "title"), ("JO", "venue"), ("PY", "year"), ("VL", "volume"), ("IS", "issue"), ("DO", "doi")):
        if src.get(key):
            lines.append(f"{tag}  - {src[key]}")
    if src.get("pages"):
        sp, _, ep = str(src["pages"]).partition("-")
        lines.append(f"SP  - {sp}")
        if ep:
            lines.append(f"EP  - {ep}")
    if src.get("pmid"):
        lines.append(f"AN  - {src['pmid']}")
    if src.get("url") and not src.get("doi"):
        lines.append(f"UR  - {src['url']}")
    return "\n".join(lines + ["ER  - "])


def csl(src: dict) -> dict:
    out = {"id": bibkey(src), "type": "article-journal" if src.get("venue") else "article",
           "title": src.get("title"), "container-title": src.get("venue"),
           "author": [{"family": f, "given": g} if g else {"literal": f} for f, g in _people(src)],
           "issued": {"date-parts": [[src["year"]]]} if src.get("year") else None, "volume": src.get("volume"),
           "issue": src.get("issue"), "page": src.get("pages"), "DOI": src.get("doi"), "PMID": src.get("pmid"),
           "URL": src.get("url") if not src.get("doi") else None}
    return {k: v for k, v in out.items() if v not in (None, "", [])}


STYLES = {"vancouver": vancouver, "apa": apa, "nature": nature, "jama": jama, "ama": jama}


def render(sources: list[dict], style: str = "vancouver") -> str:
    style = (style or "vancouver").lower()
    if style in ("bibtex", "bib"):
        return "\n\n".join(bibtex(s) for s in sources)
    if style == "ris":
        return "\n\n".join(ris(s) for s in sources)
    if style in ("csl", "csl-json", "json"):
        return json.dumps([csl(s) for s in sources], ensure_ascii=False, indent=1)
    if style not in STYLES:
        raise ValueError(f"style must be one of: {', '.join(list(STYLES) + ['bibtex', 'ris', 'csl-json'])}")
    fmt = STYLES[style]
    if style == "apa":
        return "\n".join(sorted((fmt(s) for s in sources), key=str.lower))
    return "\n".join(f"{i}. {fmt(s)}" for i, s in enumerate(sources, 1))
