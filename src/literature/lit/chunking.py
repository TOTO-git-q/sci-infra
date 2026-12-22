"""Cut sections into retrieval chunks while retaining source offsets."""

import re

from . import db


_SENTENCE_CUT = re.compile(r"(?<=[.!?]) (?=[^\s])")
_CUTS = (
    re.compile(r"(?:\r\n|\r(?!\n)|\n)[^\S\r\n]*(?:\r\n|\r(?!\n)|\n)"),
    re.compile(r"\r\n|\r(?!\n)|\n"),
    _SENTENCE_CUT,
    re.compile(r" +"),
)


def _trim(text, start, end):
    while start < end and text[start].isspace():
        start += 1
    while end > start and text[end - 1].isspace():
        end -= 1
    return start, end


def _cut(text, start, target, max_len):
    # Include the delimiters just beyond the available chunk text.
    window = text[start : start + max_len + 4]
    for pattern in _CUTS:
        candidates = []
        for match in pattern.finditer(window):
            cut = match.start()
            if pattern is _SENTENCE_CUT:
                following = window[match.end()]
                if not (following.isupper() or following.isdigit()):
                    continue
            if 0 < cut <= max_len:
                candidates.append(cut)
        if candidates:
            return start + min(candidates, key=lambda cut: (abs(target - cut), cut))
    return start + max_len


def chunk_spans(text: str, target: int = 2000, max_len: int = 2600,
                min_len: int = 300) -> list[tuple[int, int]]:
    if max_len <= 0:
        raise ValueError("max_len must be positive")
    start, end = _trim(text, 0, len(text))
    spans = []
    target = max(1, min(target, max_len))
    while end - start > target:
        cut = _cut(text, start, target, max_len)
        if cut >= end:
            break
        _, stop = _trim(text, start, cut)
        spans.append((start, stop))
        while cut < end and text[cut].isspace():
            cut += 1
        start = cut
    if start < end:
        if spans and end - start < min_len and end - spans[-1][0] <= max_len:
            spans[-1] = (spans[-1][0], end)
        else:
            spans.append((start, end))
    return spans


def paragraph_spans(paragraphs: list[str], sep: str = "\n\n", max_len: int = 2600,
                    min_len: int = 300) -> tuple[str, list[tuple[int, int]]]:
    if max_len <= 0:
        raise ValueError("max_len must be positive")
    text = sep.join(paragraphs)
    bounds = []
    offset = 0
    for paragraph in paragraphs:
        start, end = _trim(text, offset, offset + len(paragraph))
        if start < end:
            bounds.append((start, end))
        offset += len(paragraph) + len(sep)

    spans = []
    pending = None
    for start, end in bounds:
        if pending is not None:
            if end - pending[0] <= max_len:
                start = pending[0]
            else:
                spans.append(pending)
            pending = None
        if end - start > max_len:
            spans.extend((start + a, start + b) for a, b in
                         chunk_spans(text[start:end], max_len=max_len, min_len=min_len))
        elif end - start < min_len:
            pending = (start, end)
        else:
            spans.append((start, end))
    if pending is not None:
        if spans and pending[1] - spans[-1][0] <= max_len:
            spans[-1] = (spans[-1][0], pending[1])
        else:
            spans.append(pending)
    return text, spans


def insert_chunks(con, paper_key, section_id, text, spans) -> int:
    rows = []
    for order, (start, end) in enumerate(spans):
        chunk = text[start:end]
        rows.append((paper_key, section_id, order, chunk, start, end, db.sha256_text(chunk)))
    return con.executemany(
        "INSERT INTO chunks(paper_key, section_id, ord, text, char_start, char_end, text_sha256)"
        " VALUES (?,?,?,?,?,?,?) ON CONFLICT(section_id, ord) DO NOTHING",
        rows,
    ).rowcount
