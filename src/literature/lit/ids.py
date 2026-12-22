"""Identifiers, licences, slugs and verbatim-quote matching shared by every writer and reader."""
from __future__ import annotations

import re
import unicodedata

_DOI_PREFIXES = ("https://doi.org/", "http://doi.org/", "https://dx.doi.org/", "http://dx.doi.org/", "doi:")


def normalize_doi(value) -> str | None:
    if not value:
        return None
    s = str(value).strip()
    low = s.lower()
    for prefix in _DOI_PREFIXES:
        if low.startswith(prefix):
            s = s[len(prefix):]
            break
    s = s.strip().rstrip(".").lower()
    return s if s.startswith("10.") and "/" in s else None


def normalize_pmid(value) -> str | None:
    if value is None:
        return None
    s = str(value).strip()
    if s.lower().startswith("pmid:"):
        s = s[5:].strip()
    if s.endswith(".0") and s[:-2].isdigit():          # numbers that went through a float column
        s = s[:-2]
    return s if s.isdigit() and int(s) > 0 else None


def normalize_pmcid(value) -> str | None:
    if not value:
        return None
    s = str(value).strip().upper()
    if s.startswith("PMCID:"):
        s = s[6:].strip()
    if s.isdigit():
        s = "PMC" + s
    return s if re.fullmatch(r"PMC\d+", s) else None


def paper_key(doi=None, pmid=None, pmcid=None) -> str | None:
    """First available of PMCID, PMID, DOI.  Keys never change once a paper is stored (lit.db.upsert_paper)."""
    pmcid, pmid, doi = normalize_pmcid(pmcid), normalize_pmid(pmid), normalize_doi(doi)
    if pmcid:
        return f"pmcid:{pmcid}"
    if pmid:
        return f"pmid:{pmid}"
    if doi:
        return f"doi:{doi}"
    return None


_RESTRICTED = re.compile(r"by-nc|by-nd|\bnc-nd\b|\bnc\b|\bnd\b|non-?commercial|no-?derivatives|noderivs?")


def license_class(text) -> str:
    """'cc-open': CC BY, BY-SA, CC0, public domain.  'cc-restricted': a CC licence with NC or ND.
    'free-to-read': readable without a reuse licence (author manuscripts).  'unknown': anything else."""
    if not text:
        return "unknown"
    s = " ".join(str(text).lower().replace("_", "-").split())
    if "publicdomain" in s or "public domain" in s or re.search(r"\bcc0\b", s):
        return "cc-open"
    is_cc = ("creativecommons.org/licenses/" in s or "creative commons" in s
             or re.search(r"\bcc[ -]?by\b", s) is not None)
    if is_cc:
        return "cc-restricted" if _RESTRICTED.search(s) else "cc-open"
    if re.search(r"free[ -]to[ -]read|author manuscript|authmanuscript|nihms|europe pmc author", s):
        return "free-to-read"
    return "unknown"


def may_store_fulltext(license_cls: str) -> bool:
    return license_cls in ("cc-open", "cc-restricted")


def slug(text, max_len: int = 80) -> str:
    """Lowercase, NFKC, every run of non-word characters becomes '-'.  Unicode letters are kept."""
    s = unicodedata.normalize("NFKC", str(text or "")).lower()
    s = re.sub(r"[\W_]+", "-", s).strip("-")
    return s[:max_len].rstrip("-")


STOPWORDS = frozenset((
    "the and for with from into that this these those what which how are was were use used using does "
    "between other about than then when where why who can could should would not all any per via "
    "set setting settings value values parameter parameters method methods paper papers study studies "
    "published typical typically usually common commonly recommended default best").split())


def content_words(text, limit: int = 6) -> list[str]:
    """The query's key terms: lowercase ASCII words of 3+ characters (hyphens kept), minus STOPWORDS, first
    `limit` distinct ones in order.  Shared by the query log (lit.search) and auto watches (lit.crawl), so
    "the library cannot answer this" and "fetch papers about this" use the same words."""
    words = re.findall(r"[a-z0-9][a-z0-9\-]{2,}", str(text or "").lower())
    return [w for w in dict.fromkeys(w.strip("-") for w in words) if len(w) >= 3 and w not in STOPWORDS][:limit]


# ---- verbatim quote matching -------------------------------------------------------------------------

_QUOTE_MAP = {"‘": "'", "’": "'", "‚": "'", "‛": "'", "′": "'",
              "“": '"', "”": '"', "„": '"', "″": '"',
              "‐": "-", "‑": "-", "‒": "-", "–": "-", "—": "-", "−": "-"}
_DROP = {"­", "​", "‌", "‍", "﻿"}
MIN_QUOTE_CHARS = 20


def _normalized_with_map(text: str) -> tuple[str, list[int]]:
    """Normalize quotes, dashes, NFKC forms and whitespace runs; keep, for every output character, the index
    of the input character it came from."""
    out: list[str] = []
    pos: list[int] = []
    in_space = False
    for i, ch in enumerate(text):
        if ch in _DROP:
            continue
        if ch.isspace():
            if not in_space and out:
                out.append(" ")
                pos.append(i)
            in_space = True
            continue
        in_space = False
        for c in unicodedata.normalize("NFKC", _QUOTE_MAP.get(ch, ch)):
            out.append(_QUOTE_MAP.get(c, c))
            pos.append(i)
    while out and out[-1] == " ":
        out.pop()
        pos.pop()
    return "".join(out), pos


def normalize_for_match(text: str) -> str:
    return _normalized_with_map(text or "")[0]


def find_quote(haystack: str | None, quote: str | None) -> tuple[int, int] | None:
    """Locate quote verbatim (up to quote characters, dashes, NFKC forms and whitespace) inside haystack.
    Returns (start, end) offsets into the ORIGINAL haystack, or None.  Quotes shorter than MIN_QUOTE_CHARS
    after normalization never match: they are too short to prove anything."""
    if not haystack or not quote:
        return None
    q = normalize_for_match(quote).strip()
    if len(q) < MIN_QUOTE_CHARS:
        return None
    norm, pos = _normalized_with_map(haystack)
    at = norm.find(q)
    if at < 0:
        return None
    return pos[at], pos[at + len(q) - 1] + 1
