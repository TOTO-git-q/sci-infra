"""Unit segmentation, NFKC normalization, and external-vocabulary private-name detection."""
from __future__ import annotations

import logging
import os
import re
import unicodedata
from datetime import date, timedelta
from pathlib import Path

logging.getLogger("jieba").setLevel(logging.ERROR)

import jieba
import wordfreq

# Pin jieba cache strictly onto E:\ so zero temp cache touches C:\
_JIEBA_CACHE_DIR = Path(os.environ.get("ENGRAM_HOME", str(Path(__file__).resolve().parents[1]))) / "data"
try:
    _JIEBA_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    jieba.dt.tmp_dir = str(_JIEBA_CACHE_DIR)
except OSError:
    pass

_MARKUP = re.compile(r"^\s*(?:[-*+>]+|#{1,6})(?=\s)")
_SENTENCE = re.compile(r"[^。！？!?；;]+(?:[。！？!?；;]+[」』）)\]】\"'”’]*)?|[。！？!?；;]+")
_ENGLISH_STOP = re.compile(r"(?<=[A-Za-z\u4e00-\u9fff)\]]\.)\s+(?=[A-Z\u4e00-\u9fff])")
_CONTENT = re.compile(r"[0-9A-Za-z\u4e00-\u9fff]")

_VOCAB_LOCK_DONE = False
VOCAB_ZH: set[str] = set()
VOCAB_EN: set[str] = set()


def ensure_vocabs() -> tuple[set[str], set[str]]:
    global _VOCAB_LOCK_DONE, VOCAB_ZH, VOCAB_EN
    if not _VOCAB_LOCK_DONE:
        VOCAB_ZH = set(wordfreq.get_frequency_dict("zh").keys())
        VOCAB_EN = set(wordfreq.get_frequency_dict("en").keys())
        _VOCAB_LOCK_DONE = True
    return VOCAB_ZH, VOCAB_EN


def norm(text: str) -> str:
    """NFKC (full-width = half-width) + case-folded."""
    return unicodedata.normalize("NFKC", text).casefold()


def split_units(content: str) -> list[str]:
    units: list[str] = []
    for line in content.splitlines():
        line = _MARKUP.sub("", line)
        for m in _SENTENCE.finditer(line):
            for piece in _ENGLISH_STOP.split(m.group(0)):
                piece = piece.strip()
                if _CONTENT.search(piece):
                    units.append(piece)
    return units


def card_units(title: str, content: str) -> list[str]:
    """Unit 0 is the title; then the statements of the content."""
    return [title.strip(), *split_units(content)]


def card_hook(content: str) -> str:
    first = content.strip().split("\n", 1)[0].strip()
    return first[3:].strip() if first.startswith("概要：") else ""


def is_private_core_name(atom: str) -> bool:
    """True when atom is a memory-specific proper name / ID absent from general human dictionaries."""
    v_zh, v_en = ensure_vocabs()
    a = atom.strip().lstrip(".")
    if len(a) < 3:
        return False
    if re.fullmatch(r"em_[0-9a-f]{10}", a):
        return True
    if a.isdigit():
        return 5 <= len(a) <= 8 and (a not in v_en) and (a not in v_zh)
    if a[0].isdigit() or a in v_en or a in v_zh:
        return False
    if any(sep in a for sep in ("-", "_", ".", "/")):
        parts = [p for p in re.split(r"[-_./]+", a) if p]
        if not parts:
            return False
        if all((p.isdigit() or len(p) <= 2 or p in v_en or p in v_zh) for p in parts):
            if wordfreq.word_frequency(a, "en") >= 2e-7 or a in v_zh:
                return False
    return True


_YMD = re.compile(r"(?<!\d)(20\d\d)\s*[-/.年]\s*(1[0-2]|0?[1-9])\s*[-/.月]\s*(3[01]|[12]\d|0?[1-9])(?:\s*[日号])?(?!\d)")
_MD_CN = re.compile(r"(?<!\d)(1[0-2]|0?[1-9])\s*月\s*(3[01]|[12]\d|0?[1-9])\s*[日号](?!\d)")
# Bare M-D / M/D only when one field is written with two digits ("12-13", "1/05"), so "2-3 天" is not a date,
# and never glued to letters or digits ("D1-6", "L2-1a", "v1.3" stay untouched).
_MD_NUM = re.compile(r"(?<![0-9A-Za-z.])(1[0-2]|0[1-9]|[1-9])\s*[-/]\s*(3[01]|[12]\d|0[1-9]|[1-9])(?![0-9A-Za-z])")
_YM = re.compile(r"(?<!\d)(20\d\d)\s*[-/年]\s*(1[0-2]|0?[1-9])(?:\s*月)?(?![\d日号/.-])")
_REL_DAY = {"大前天": 3, "前天": 2, "昨天": 1, "昨日": 1, "今天": 0, "今日": 0}


def _safe_date(y: int, m: int, d: int) -> date | None:
    try:
        return date(y, m, d)
    except ValueError:
        return None


def date_windows(text: str, today: date) -> list[tuple[date, date]]:
    """Calendar spans a question points at, read from its own words (inclusive [start, end] pairs).

    A month-day without a year means its latest occurrence not after today."""
    t = unicodedata.normalize("NFKC", text)
    spans: list[tuple[date, date]] = []
    taken: list[tuple[int, int]] = []

    def free(m: re.Match) -> bool:
        return all(m.end() <= a or m.start() >= b for a, b in taken)

    for m in _YMD.finditer(t):
        d = _safe_date(int(m.group(1)), int(m.group(2)), int(m.group(3)))
        if d:
            spans.append((d, d))
            taken.append(m.span())
    for rx in (_MD_CN, _MD_NUM):
        for m in rx.finditer(t):
            if not free(m):
                continue
            mo, dd = int(m.group(1)), int(m.group(2))
            if rx is _MD_NUM and len(m.group(1)) < 2 and len(m.group(2)) < 2:
                continue
            d = _safe_date(today.year, mo, dd)
            if d and d > today:
                d = _safe_date(today.year - 1, mo, dd)
            if d:
                spans.append((d, d))
                taken.append(m.span())
    for m in _YM.finditer(t):
        if not free(m):
            continue
        y, mo = int(m.group(1)), int(m.group(2))
        first = _safe_date(y, mo, 1)
        if first:
            nxt = date(y + (mo == 12), mo % 12 + 1, 1)
            spans.append((first, nxt - timedelta(days=1)))
            taken.append(m.span())
    for word, back in _REL_DAY.items():
        if t.count(word) > (t.count("大前天") if word == "前天" else 0):
            d = today - timedelta(days=back)
            spans.append((d, d))
    monday = today - timedelta(days=today.weekday())
    if re.search(r"本周|这周|这个星期|这礼拜", t):
        spans.append((monday, today))
    if re.search(r"上周|上个星期|上礼拜", t):
        spans.append((monday - timedelta(days=7), monday - timedelta(days=1)))
    first_this = today.replace(day=1)
    if re.search(r"本月|这个月", t):
        spans.append((first_this, today))
    if re.search(r"上个月|上月", t):
        last_end = first_this - timedelta(days=1)
        spans.append((last_end.replace(day=1), last_end))
    return spans


def extract_atoms(text_raw: str) -> set[str]:
    t = norm(text_raw)
    out: set[str] = set()
    for m in re.finditer(r"em_[0-9a-f]{10}|[a-z0-9]+(?:[._/-][a-z0-9]+)+|[a-z0-9]{2,}", t):
        w = m.group(0)
        out.add(w)
        for sub in re.finditer(r"[a-z0-9]{2,}", w):
            out.add(sub.group(0))
    for tok in jieba.cut_for_search(t):
        tok = tok.strip()
        if len(tok) >= 2 and any("\u4e00" <= ch <= "\u9fff" for ch in tok):
            out.add(tok)
    return out
