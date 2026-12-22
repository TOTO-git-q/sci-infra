"""Section kinds: one classifier used by every importer (JATS, writing corpus, omics Methods)."""
from __future__ import annotations

import re

KINDS = ("abstract", "introduction", "methods", "results", "discussion", "limitations", "captions", "other")

# JATS <sec sec-type="..."> values, lowercased.
_SEC_TYPE = {
    "abstract": "abstract",
    "intro": "introduction", "introduction": "introduction", "background": "introduction",
    "methods": "methods", "materials": "methods", "materials|methods": "methods", "methods|materials": "methods",
    "subjects": "methods", "cases": "methods",
    "results": "results", "results|discussion": "results",
    "discussion": "discussion", "conclusions": "discussion", "discussion|conclusions": "discussion",
    "supplementary-material": "other", "data-availability": "other",
}

# Checked in order, top-level heading first.  'limitations' is checked on every level before anything else.
_LIMITATIONS = re.compile(r"\blimitations?\b|strengths? and (weakness|limitation)")
_RULES = (
    ("abstract", re.compile(r"^abstract\b")),
    ("introduction", re.compile(r"\bintroduction\b|^background\b")),
    ("methods", re.compile(r"\bmethods?\b|\bmethodology\b|\bmaterials?\b|statistical analys|study design|"
                           r"study population|\bparticipants\b|data (source|collection|analysis)|"
                           r"experimental (procedures|design|section)|patients and|subjects and|\bethic")),
    ("results", re.compile(r"\bresults?\b|\bfindings\b")),
    ("discussion", re.compile(r"\bdiscussion\b|\bconclusions?\b|\binterpretation\b|\bcomments?\b")),
    ("captions", re.compile(r"\bfigure legends?\b|\btable legends?\b|\bcaptions?\b|^figures?\b")),
)


def classify_heading(heading_path: str | None, sec_type: str | None = None) -> str:
    """Map a heading path ('Methods > Statistical analysis') and an optional JATS sec-type to a section kind."""
    if sec_type:
        kind = _SEC_TYPE.get(sec_type.strip().lower())
        if kind:
            return kind
    if not heading_path:
        return "other"
    parts = [p.strip().lower() for p in str(heading_path).split(">") if p.strip()]
    if any(_LIMITATIONS.search(p) for p in parts):
        return "limitations"
    for part in parts:
        for kind, rx in _RULES:
            if rx.search(part):
                return kind
    return "other"
