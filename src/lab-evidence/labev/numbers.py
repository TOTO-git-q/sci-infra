"""Find the numbers in prose and decide what each one is (estimate, interval limit, P, count, percent, label...).

Tokens keep the exact shown precision, so a recorded value can be tested against "what the text shows"
(1.3214 backs "1.32" and "1.3", not "1.33").
"""
from __future__ import annotations

import math
import re
from dataclasses import dataclass
from decimal import ROUND_HALF_EVEN, ROUND_HALF_UP, Decimal, InvalidOperation

_SUP = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁻⁺", "0123456789-+")
_N = r"(?:(?:\d{1,3}(?:,\d{3})+|\d+)(?:\.\d+)?|\.\d+)"
_EXP = r"(?:\s?[×x✕*]\s?10\s?(?:\^|\*\*)?\s?[-−–+]?\d+|\s?[×x✕*]\s?10[⁻⁺]?[⁰¹²³⁴⁵⁶⁷⁸⁹]+|[eE][-+−]?\d+)"
_EXP_PARTS = re.compile(r"\s?[×x✕*]\s?10\s?(?:\^|\*\*)?\s?(?P<p>[-−–+⁻⁺]?[\d⁰¹²³⁴⁵⁶⁷⁸⁹]+)|[eE](?P<e>[-+−]?\d+)")
_NUM_RE = re.compile(rf"(?P<num>{_N})(?P<exp>{_EXP})?(?P<suf>\s?(?:%|％|percent\b|per\s?cent\b)|\s?(?:万|亿|thousand\b|million\b|billion\b))?")
_S = r"[-−–]?\s?"  # optional sign in composite patterns
_INT = r"(?:\d{1,3}(?:,\d{3})+|\d+)"
_CI_WORD = (r"(?:CIs?|C\.I\.|confidence intervals?|credible intervals?|CrI|UI|uncertainty intervals?|"
            r"prediction intervals?|PI|可信区间|置信区间)")

# spans that look numeric but are labels, identifiers or addresses
_MASKS = [
    re.compile(r"https?://\S+|www\.\S+|\b\S+@\S+\.\w+\b"),
    re.compile(r"\b(?:TwoSampleMR|MendelianRandomization|MRPRESSO|MR-PRESSO|plink2?|PLINK2?|bcftools|samtools|R|Python|python|SAS|Stata|SPSS|"
               r"RStudio|MATLAB|Excel|GraphPad Prism|REDCap)\s?v?\d+(?:\.\d+)*"),   # software versions are not results
    re.compile(r"\b10\.\d{4,9}/[^\s\"<>)\]]+"),
    re.compile(r"\b(?:PMID|PMCID|PMC|NCT|ISRCTN|CRD|ChiCTR|ISSN|ISBN|arXiv|GSE|GSM|SRR|SRP|PRJNA|rs|ICD|ORCID|"
               r"UMIN|EudraCT|DOI|No\.|Grant|grant)[\s:#-]*[\dXx][\w./-]*", re.I),
    re.compile(r"\b\d{4}[-/.]\d{1,2}[-/.]\d{1,2}\b|\b\d{1,2}[-/]\d{1,2}[-/]\d{2,4}\b|\b\d{1,2}:\d{2}(?::\d{2})?\b"),
    re.compile(r"\b(?:Jan(?:uary)?|Feb(?:ruary)?|Mar(?:ch)?|Apr(?:il)?|May|June?|July?|Aug(?:ust)?|Sep(?:t(?:ember)?)?|"
               r"Oct(?:ober)?|Nov(?:ember)?|Dec(?:ember)?)\.?\s+\d{1,2}(?:st|nd|rd|th)?(?:,?\s+\d{4})?", re.I),
    re.compile(r"\b\d{1,2}(?:st|nd|rd|th)?\s+(?:January|February|March|April|May|June|July|August|September|October|"
               r"November|December)(?:,?\s+\d{4})?", re.I),
    re.compile(r"\d{4}\s?年(?:\s?\d{1,2}\s?月)?(?:\s?\d{1,2}\s?日)?|\d{1,2}\s?月\s?\d{1,2}\s?日"),
    re.compile(r"\[\s*\d{1,3}(?:\s*[-–,;]\s*\d{1,3})*\s*\]"),
    re.compile(r"\[@[^\]]+\]|\\\w+\{[^}]*\}"),
    re.compile(r"\b(?:Figs?\.?|Figures?|Tables?|Supplementary\s+(?:Fig(?:ure)?s?\.?|Tables?|Notes?|Data|Methods)|"
               r"Supp(?:l)?\.?\s+(?:Figs?\.?|Tables?)|eTables?|eFigures?|Sections?|Sec\.|Eqs?\.?|Equations?|"
               r"Appendi(?:x|ces)|Models?|Steps?|Panels?|Chapters?|Aims?|Phases?|Stages?|Grades?|Class(?:es)?|Types?|"
               r"Levels?|Days?|Weeks?|Months?|Years?|Visits?|Waves?|Clusters?|Groups?|Arms?|Cohorts?|Experiments?|"
               r"Stud(?:y|ies)|Scenarios?|Quartiles?|Quintiles?|Tertiles?|Deciles?|Items?|Questions?|Versions?|"
               r"Hypothes[ie]s|Reviewers?|Comments?|Refs?\.?|References?|Notes?|Boxe?s?|Lines?|Pages?|Rounds?|"
               r"Files?|Slides?|Parts?|Cases?\s+(?:No\.?|#)|Lanes?|Clones?|Batch(?:es)?|Runs?|Sites?|Centers?|"
               r"Tiers?|Categor(?:y|ies)|Criteri(?:on|a)|Schemes?|Options?|Tasks?|Trials?\s+(?:No\.?|#)|Q|H|M|S|v)"
               r"\s?[S#]?\d+(?:\.\d+)*[A-Za-z]?(?:\s?(?:[-–,&]|and|to)\s?[S#]?\d+(?:\.\d+)*[A-Za-z]?)*", re.I),
    # 图 2、表 3-1、第 2.1、2.3 节: figure / table / section numbers, also as a list
    # (a comma does not continue the list: in "表 5，2 个配对" the 2 is a count)
    re.compile(r"(?:图|表|式|附表|附图|第)\s?\d+(?:[-.]\d+)*(?:\s?[、和及与至~～\-–]\s?\d+(?:[-.]\d+)*)*\s?(?:章|节|步|期|组|阶段|个|项|次|天|周|位|名)?"),
    re.compile(r"\b\d+(?:\.\d+){2,}\b"),
    re.compile(r"\b(?:alpha|α|significance level|power)\s*(?:=|of|was|at|set (?:at|to))\s*\.?\d[\d.]*\s?%?", re.I),
]
_LEVEL = re.compile(rf"\d{{2}}(?:\.\d)?\s?[%％](?=\s?(?:{_CI_WORD}|confidence|credible|prediction|uncertainty|percentile))",
                    re.I)

# Names a biologist reads as words, not as quantities.  Their digits never enter the pool of numbers to be backed;
# a measured value next to them ("OD450 = 0.81", "IC50 = 12.4 nM") is a separate token and stays.
_BIO_MASKS = [
    # animal strains: C57BL/6J, BALB/c, DBA/2, 129S1/SvImJ, NOD/SCID, B6.129-…
    re.compile(r"\b(?:C57BL|C3H|DBA|CBA|FVB|NOD|NZB|NZW|SJL|AKR|MRL|BALB|B6|NSG|ICR|SD|Wistar)(?:/[A-Za-z0-9]+)+"
               r"|\b129[A-Z]?\d?(?:/[A-Za-z0-9]+)+|\bB6\.[A-Za-z0-9.\-]+|\b[A-Z][A-Za-z]*\d[A-Za-z0-9]*/\d[A-Za-z0-9]*"),
    # structure entries (4 characters, a digit first, two or more capitals): 1WWC, 4PBV, 6VXX
    re.compile(r"\b\d(?=[A-Z0-9]{3}\b)(?=[0-9]*[A-Z][0-9]*[A-Z])[A-Z0-9]{3}\b"),
    # UniProt accessions: Q6VNS1, P00698
    re.compile(r"\b(?:[OPQ]\d[A-Z0-9]{3}\d|[A-NR-Z]\d[A-Z][A-Z0-9]{2}\d)\b"),
    # the comparative-Ct method written as a formula: 2^-ΔΔCt, 2−ΔCt
    re.compile(r"\b2\s?\^?\s?[-−–]?\s?[ΔD∆]{1,2}\s?C[tTqp]\b"),
    # passage locators: S12¶100, ¶41–43
    re.compile(r"\bS\d+\s?¶\s?\d+(?:\s?[-–]\s?¶?\d+)?|¶\s?\d+(?:\s?[-–]\s?\d+)?"),
    # routine conditions: 37 °C, −80 ℃, 12,000 rpm, 500 × g, pH 7.4, absorbance at 450 nm
    re.compile(r"[-−–]?\d+(?:\.\d+)?\s?(?:°\s?[CFK]\b|℃|℉)"),
    re.compile(r"\b\d[\d,]*(?:\.\d+)?\s?(?:rpm\b|[×x]\s?g\b)"),
    re.compile(r"\bpH\s?(?:of\s|was\s|=\s?|~\s?)?\d+(?:\.\d+)?"),
    re.compile(r"(?:\bat|\bOD|\bA|absorbance|wavelengths?|excitation|emission|λ|\bEx|\bEm)\s?(?:of\s|at\s|[:=]\s?)?\d{3}\s?nm\b"),
    # names that carry a number: the 1000 Genomes Project, 10x Genomics, a UK Biobank field id, and instrument or
    # array models (HiSeq 2500, NovaSeq 6000, Infinium 450K, HumanOmni2.5, LightCycler 480).  Kept to names after
    # which a number is always part of the name: a number hidden here is a number nobody checks.
    re.compile(r"\b1[,\s]?000\s+Genomes\b|\b10\s?[xX×]\s+Genomics\b|\b(?:UK\s?Biobank|UKBB?)\s+(?:data[- ]?)?field\s+(?:ID\s+)?\d+\b"),
    re.compile(r"\b(?:HiSeq|NovaSeq|NextSeq|MiSeq|MiniSeq|iSeq|Infinium|QuantStudio|LightCycler|NanoDrop|Bioanalyzer|TapeStation)"
               r"\s?(?:[A-Za-z]+\s)?\d[\w.]*|\bHuman(?:Omni|Hap|Core|Methylation)\s?\d[\w.\-]*|\bAffymetrix\s(?:SNP\s)?(?:Array\s)?\d\.\d\b"),
]
# Ratios and dilutions (1:1000, "1: 1000", 3:1).  Looked for after every other mask has been applied, so the digit
# of a blanked label ("Table 2: 1000 patients") cannot pose as the left side of a ratio.
_RATIO = re.compile(r"(?<![\w.,])\d+(?:,\d{3})*\s?[:：]\s?\d+(?:,\d{3})*(?![\w.]|,\d)")
_FRAC_TEX = re.compile(r"\\[dt]?frac\s*\{([^{}]{1,30})\}\s*\{([^{}]{1,30})\}")
_GREEK_UNIT = set("µμΩ")
_UNIT_RE = re.compile(
    r"\s?(?P<u>%|％|‰|[fpnµμm]?M\b|[pnµμm]?g/(?:m?L|d?L|kg)\b|[pnµμmk]?g\b|[µμm]?L\b|k?Da\b|[kM]?bp\b|kb\b|"
    r"[µμnmc]?m\b|I?U/m?L\b|cells?/m?L\b|copies/m?L\b|h\b|hrs?\b|hours?\b|mins?\b|minutes?\b|s\b|sec\b|seconds?\b|"
    r"days?\b|weeks?\b|months?\b|years?\b|yrs?\b|points?\b|[-‐‑\s]?fold\b)")
_UNIT_ALIAS = {"％": "%", "μ": "µ", "hr": "h", "hrs": "h", "hour": "h", "hours": "h", "mins": "min", "minute": "min",
               "minutes": "min", "sec": "s", "second": "s", "seconds": "s", "day": "days", "week": "weeks",
               "month": "months", "year": "years", "yr": "years", "yrs": "years", "point": "points"}


def unit_key(unit: str) -> str:
    """A unit as a comparable key ('' = no unit).  Case is kept: nM and nm are different things."""
    u = (unit or "").strip().replace("μ", "µ").lstrip("-‐‑ ")
    return _UNIT_ALIAS.get(u, _UNIT_ALIAS.get(u.lower(), u))


def units_agree(a: str, b: str) -> bool:
    """False only when both sides state a unit and the two differ."""
    ka, kb = unit_key(a), unit_key(b)
    return not ka or not kb or ka == kb

_P_RE = re.compile(
    rf"(?<![A-Za-z])(?:[Pp]|[Qq]|FDR)(?:\s?[-‐]?\s?values?|值)?"
    rf"(?:[\s_-]{{0,2}}(?:for\s[A-Za-z -]{{2,25}}?|trend|interaction|adj(?:usted)?|het(?:erogeneity)?|overall|"
    rf"non-?linear(?:ity)?|corrected|FDR))?\s*(?P<cmp>[=<>≤≥⩽⩾＝＜＞])\s*(?P<v>{_N}{_EXP}?)")
_CI_RE = re.compile(
    rf"(?P<e>{_S}{_N})(?P<epct>\s?[%％])?\s*(?P<open>[\(\[（,;，；])\s*(?P<lab>{_CI_WORD}\s*[:：,=]?\s*)?"
    rf"(?P<l>{_S}{_N})\s?[%％]?\s*(?:[-–—~～,，]|to|至|and)\s*(?P<h>{_S}{_N})\s?[%％]?\s*[\)\]）]?", re.I)
_CI_LONE = re.compile(
    rf"{_CI_WORD}\s*[:：,=]?\s*[\(\[（]?\s*(?P<l>{_S}{_N})\s?[%％]?\s*(?:[-–—~～,，]|to|至|and)\s*(?P<h>{_S}{_N})", re.I)
_FRAC1 = re.compile(rf"(?P<k>{_INT})\s*/\s*(?P<n>{_INT})\s*[\(\[（,]?\s*(?P<pct>{_N})\s?[%％]")
_FRAC2 = re.compile(rf"(?P<pct>{_N})\s?[%％]\s*[\(\[（,]\s*(?:n\s*=\s*)?(?P<k>{_INT})\s*/\s*(?P<n>{_INT})")
_FRAC3 = re.compile(rf"(?P<k>{_INT})\s+(?:of|out of)\s+(?:the\s+)?(?P<n>{_INT})\b[^.;()（）]{{0,48}}?[\(（]\s*(?P<pct>{_N})\s?[%％]")
_FRAC4 = re.compile(rf"(?:\b[Oo]f|\b[Aa]mong)\s+(?:the\s+|all\s+)?(?P<n>{_INT})\b[^.;()（）]{{0,40}}?,\s*(?P<k>{_INT})\s*[\(（]\s*(?P<pct>{_N})\s?[%％]")
_PM = re.compile(rf"(?P<m>{_S}{_N})\s*(?:±|\+/-|\+-)\s*(?P<s>{_N})")
_STATS = [
    ("t", re.compile(rf"(?<![A-Za-z])t\s*\(\s*(?P<df>{_N})\s*\)\s*=\s*(?P<v>{_S}{_N})")),
    ("chi2", re.compile(rf"(?:χ|Χ|chi|X)\s?(?:2|²|\^2|-?squared?)\s*\(\s*(?P<df>\d+)(?:\s*,\s*[Nn]\s*=\s*{_INT})?\s*\)\s*=\s*"
                        rf"(?P<v>{_N})", re.I)),
    ("f", re.compile(rf"(?<![A-Za-z])F\s*\(\s*(?P<df>{_N})\s*,\s*(?P<df2>{_N})\s*\)\s*=\s*(?P<v>{_N})")),
    ("z", re.compile(rf"(?<![A-Za-z])[zZ]\s*=\s*(?P<v>{_S}{_N})")),
    ("r", re.compile(rf"(?<![A-Za-z])r\s*\(\s*(?P<df>\d+)\s*\)\s*=\s*(?P<v>{_S}{_N})")),
]
_N_EQ = re.compile(rf"(?<![A-Za-z])[nN]\s*=\s*(?P<v>{_INT})")
_COUNT_NOUN = re.compile(
    r"\s+(?:[A-Za-z-]+\s){0,2}?(?:participants|patients|subjects|individuals|people|persons|adults|children|women|men|"
    r"cases|controls|samples|respondents|students|mice|rats|animals|cells|studies|trials|articles|papers|records|"
    r"observations|events|deaths|admissions|visits|households|sites|hospitals|genes|proteins|variants|features)\b|"
    r"\s?(?:例|人|名|位|只|篇|项|个|家|份|条|次)")
_RATIO_WORD = re.compile(r"\b(?:a?ORs?|a?HRs?|a?RRs?|IRRs?|a?PRs?|SHRs?|odds ratios?|hazard ratios?|risk ratios?|"
                         r"relative risks?|rate ratios?|prevalence ratios?)\b|比值比|风险比|危险比")
_DIFF_WORD = re.compile(r"(?:\bbeta\b|β|\bcoefficients?\b|\bdifferences?\b|\bMD\b|\bSMD\b|\bchange\b|\bslope\b|"
                        r"\bRD\b|\bestimate\b|差值|系数)", re.I)
_COMMON_P = {0.05, 0.01, 0.001, 0.0001, 0.1, 0.005}
_MULT = {"万": 1e4, "亿": 1e8, "thousand": 1e3, "million": 1e6, "billion": 1e9}


@dataclass
class Tok:
    start: int
    end: int
    text: str
    value: float
    decimals: int
    pct: bool = False
    sig: int = 0          # significant digits when shown in scientific / multiplier form
    role: str = "plain"   # plain est lo hi p q n k N pct sd stat df fold year label
    cmp: str = "="
    strong: bool = False
    group: int = -1
    unit: str = ""        # unit written right after the number ("nM", "%", "fold", …), '' when none
    explicit: bool = False   # written as "n = 3": a stated sample size, however small

    @property
    def shown(self) -> str:
        return self.text


@dataclass
class Group:
    kind: str                 # ci | frac | pm | stat
    toks: dict
    start: int
    end: int
    ratio: bool | None = None
    labelled: bool = False
    stat: str = ""


_FOLD = re.compile(r"[-‐‑\s]?fold\b", re.I)
_NOT_FOLD_CHANGE = re.compile(r"\s+(?:cross|cv\b|validation|dilut|serial|stratif)", re.I)
_Q_HEAD = re.compile(r"^\s*[Qq]|FDR|adj|correct", re.I)
_Q_BEFORE = re.compile(r"(?:adjusted|corrected|FDR|Bonferroni|Benjamini|Hochberg|\bBH|Holm|校正后?|矫正后?)[\s\-‐‑]*$", re.I)


def _is_letter(ch: str) -> bool:
    return ch.isalpha() and ord(ch) < 0x0530


def _parse(num: str, exp: str | None, suf: str | None):
    body = num.replace(",", "")
    decimals = len(body.split(".")[1]) if "." in body else 0
    value = float(body)
    sig = 0
    if exp:
        m = _EXP_PARTS.fullmatch(exp)
        if m is None:
            raise ValueError("unreadable exponent")
        power = int((m.group("p") or m.group("e")).translate(_SUP).replace("−", "-").replace("–", "-"))
        if abs(power) > 300:
            raise OverflowError("exponent out of range")
        value *= 10.0 ** power
        sig = len(body.replace(".", "").lstrip("0")) or 1
        decimals = max(0, decimals - power)
    pct = False
    if suf:
        s = suf.strip().lower()
        if s in ("%", "％", "percent", "per cent", "percent"):
            pct = True
        elif s in _MULT:
            value *= _MULT[s]
            sig = len(body.replace(".", "").lstrip("0")) or 1
            decimals = 0
    return value, decimals, pct, sig


def mask(text: str) -> str:
    """Blank out look-alike numbers (ids, dates, citations, figure/table labels) keeping offsets."""
    out = list(text)

    def blank(m):
        for i in range(m.start(), m.end()):
            if out[i] not in "\n":
                out[i] = " "

    fracs = []
    for m in _FRAC_TEX.finditer(text):        # \frac{1}{200} keeps its meaning: "1/200" at the same offsets
        fracs.append((m.start(1), m.end(1), m.start(2), m.end(2), m.start(), m.end()))
    for rx in _MASKS + _BIO_MASKS:
        for m in rx.finditer(text):
            if any(a <= m.start() and m.end() <= b for *_, a, b in fracs):
                continue
            blank(m)
    for m in _LEVEL.finditer(text):
        blank(m)
    for n0, n1, d0, d1, a, b in fracs:
        for i in range(a, b):
            if not (n0 <= i < n1 or d0 <= i < d1) and out[i] != "\n":
                out[i] = " "
        out[d0 - 1] = "/"
    late = "".join(out)
    for m in _RATIO.finditer(late):
        blank(m)
    return "".join(out)


def _literal(t: str, m: re.Match):
    s, e = m.start("num"), m.end()
    prev = t[s - 1] if s > 0 else " "
    nxt = t[e] if e < len(t) else " "
    if _is_letter(prev) or prev.isdigit() or prev in "_#@^":
        return None
    if prev == "." and s >= 2 and t[s - 2].isdigit():
        return None
    if prev in "-‐‑–−" and s >= 2 and _is_letter(t[s - 2]):
        return None      # IL-6, IL−6, TGF-β1: a dash glued to a letter names something, it is not a minus sign
    if prev == ":" and s >= 2 and t[s - 2].isdigit():
        return None
    if nxt == "." and e + 1 < len(t) and t[e + 1].isdigit():
        return None
    if nxt == ":" and e + 1 < len(t) and t[e + 1].isdigit():
        return None
    role = "plain"
    if _is_letter(nxt) and not m.group("suf") and not m.group("exp"):
        j = e
        while j < len(t) and _is_letter(t[j]):
            j += 1
        tail = t[e:j]
        after = t[j] if j < len(t) else " "
        if tail.lower() in ("st", "nd", "rd", "th") or (len(tail) == 1 and tail.isupper()):
            return None
        if len(tail) > 4 or after.isdigit():
            return None
        if any(ord(ch) > 0x2af and ch not in _GREEK_UNIT for ch in tail):
            return None      # 2ΔCt, 1β: a Greek letter glued to the digit is a symbol, not a unit
    folded = _FOLD.match(t, e)
    if folded and not _NOT_FOLD_CHANGE.match(t, folded.end()):
        role = "fold"    # 3.5-fold, 2 fold: a ratio that someone measured
    elif nxt in "-‐‑" and e + 1 < len(t) and _is_letter(t[e + 1]):
        role = "label"   # 5-year, 10-fold cross-validation, 2-sided
    try:
        value, decimals, pct, sig = _parse(m.group("num"), m.group("exp"), m.group("suf"))
    except (OverflowError, ValueError):
        return None
    start = s
    if prev in "-−–":
        # a dash is a minus sign unless it follows a number / closing bracket (then it is a range or subtraction)
        before = t[:s - 1].rstrip()
        b = before[-1] if before else "("
        if not (b.isdigit() or b in ")%％]"):
            value, start = -value, s - 1
    tok = Tok(start, e, t[start:e], value, decimals, pct, sig, role)
    um = _UNIT_RE.match(t, e) if not pct else None
    tok.unit = "%" if pct else "fold" if role == "fold" else unit_key(um.group("u")) if um else ""
    return tok


def extract(text: str, strict_bio: bool = False) -> tuple[list[Tok], list[Group]]:
    """All numeric tokens of a segment with roles, plus the composite groups they form.
    strict_bio: small counts ("3 mice") and whole-number fold changes also have to be backed."""
    t = mask(text)
    toks: list[Tok] = []
    for m in _NUM_RE.finditer(t):
        tok = _literal(t, m)
        if tok is not None:
            toks.append(tok)
    by_num_start: dict[int, Tok] = {}
    for tok in toks:
        by_num_start[tok.start] = tok
        if tok.value < 0 or t[tok.start] in "-−–":
            by_num_start[tok.start + 1] = tok

    def at(m: re.Match, name: str) -> Tok | None:
        s = m.start(name)
        frag = m.group(name)
        lead = len(frag) - len(frag.lstrip("-−– "))
        return by_num_start.get(s + lead) or by_num_start.get(s)

    groups: list[Group] = []

    def add(kind, parts: dict, m, **kw) -> Group | None:
        if any(v is None for v in parts.values()) or any(v.group >= 0 for v in parts.values()):
            return None
        g = Group(kind, parts, m.start(), m.end(), **kw)
        for role, tok in parts.items():
            tok.group, tok.role = len(groups), role
        groups.append(g)
        return g

    for rx in (_FRAC1, _FRAC2, _FRAC3, _FRAC4):
        for m in rx.finditer(t):
            add("frac", {"k": at(m, "k"), "N": at(m, "n"), "pct": at(m, "pct")}, m)
    for name, rx in _STATS:
        for m in rx.finditer(t):
            parts = {"stat": at(m, "v")}
            if "df" in rx.groupindex and m.group("df"):
                parts["df"] = at(m, "df")
            if "df2" in rx.groupindex and m.group("df2"):
                parts["df2"] = at(m, "df2")
            add("stat", parts, m, stat=name)
    for m in _CI_RE.finditer(t):
        e, lo, hi = at(m, "e"), at(m, "l"), at(m, "h")
        if e is None or lo is None or hi is None or e.role == "label":
            continue
        labelled = bool(m.group("lab"))
        if not labelled and (not (lo.value <= hi.value) or m.group("open") in ",;，；"):
            continue  # a bare range after a comma or semicolon ("58; 5-10 days") is not an interval
        g = add("ci", {"est": e, "lo": lo, "hi": hi}, m, labelled=labelled)
        if g is not None:
            back = t[max(0, m.start() - 90):m.start()]
            r = [x.end() for x in _RATIO_WORD.finditer(back)]
            d = [x.end() for x in _DIFF_WORD.finditer(back)]
            if r or d:
                g.ratio = (max(r) if r else -1) > (max(d) if d else -1)
    for m in _CI_LONE.finditer(t):
        lo, hi = at(m, "l"), at(m, "h")
        if lo is None or hi is None or lo.group >= 0 or hi.group >= 0:
            continue
        prior = [x for x in toks if x.end <= m.start() and m.start() - x.end < 48 and x.group < 0
                 and x.role == "plain"]
        if prior:
            add("ci", {"est": prior[-1], "lo": lo, "hi": hi}, m, labelled=True)
    for m in _PM.finditer(t):
        add("pm", {"est": at(m, "m"), "sd": at(m, "s")}, m)
    for m in _P_RE.finditer(t):
        tok = by_num_start.get(m.start("v"))
        if tok is None or tok.group >= 0:
            continue
        # a P after multiple-testing correction (q, FDR, adjusted P) is its own kind of number
        key = "q" if (_Q_HEAD.search(t[m.start():m.start("cmp")]) or _Q_BEFORE.search(t[max(0, m.start() - 24):m.start()])) else "p"
        tok.role = key
        tok.cmp = {"＝": "=", "＜": "<", "＞": ">", "⩽": "≤", "⩾": "≥"}.get(m.group("cmp"), m.group("cmp"))
        owner = [g for g in groups if g.kind in ("ci", "stat") and 0 <= m.start() - g.end < 60 and key not in g.toks]
        if owner:
            g = owner[-1]
            between = t[g.end:m.start()]
            if not re.search(r"\.\s+[A-Z]|[。]", between):
                g.toks[key] = tok
                tok.group = groups.index(g)
    for m in _N_EQ.finditer(t):
        tok = by_num_start.get(m.start("v"))
        if tok is not None and tok.group < 0:
            tok.role, tok.explicit = "n", True
    for tok in toks:
        if tok.group < 0 and tok.role == "plain":
            is_int = tok.decimals == 0 and not tok.pct and not tok.sig
            if is_int and _COUNT_NOUN.match(t, tok.end):
                tok.role = "n"
            elif is_int and 1900 <= tok.value <= 2100 and "," not in tok.text:
                tok.role = "year"
            elif tok.pct:
                tok.role = "pct"
        tok.strong = _strong(tok, strict_bio)
    return toks, groups


def _strong(tok: Tok, strict_bio: bool = False) -> bool:
    if tok.role in ("year", "label", "df"):
        return False
    if tok.role in ("p", "q"):
        return tok.group >= 0 or tok.cmp == "=" or tok.value not in _COMMON_P
    if tok.role in ("est", "lo", "hi", "pct", "k", "N", "sd", "stat"):
        return True
    if tok.role == "fold":
        return tok.decimals > 0 or strict_bio
    if tok.role == "n":
        return tok.explicit or abs(tok.value) >= 10 or strict_bio
    return tok.decimals > 0 or tok.sig > 0 or abs(tok.value) >= 100


# ---------------------------------------------------------------- matching
def _dec(x: float) -> Decimal | None:
    try:
        d = Decimal(repr(float(x)))
    except (InvalidOperation, ValueError):
        return None
    return d if d.is_finite() else None


def rounded_keys(x: float, d: int) -> set[str]:
    """How x may legitimately be printed with d decimals (half-up and half-even both accepted)."""
    dec = _dec(x)
    if dec is None:
        return set()
    q = Decimal(1).scaleb(-d)
    out = set()
    for mode in (ROUND_HALF_UP, ROUND_HALF_EVEN):
        try:
            r = dec.quantize(q, rounding=mode)
        except InvalidOperation:
            continue
        out.add(format(r + 0, "f") if r != 0 else format(abs(r), "f"))
    return out


def tok_key(tok: Tok) -> str:
    dec = _dec(tok.value)
    if dec is None:
        return ""
    r = dec.quantize(Decimal(1).scaleb(-tok.decimals))
    return format(r + 0, "f") if r != 0 else format(abs(r), "f")


def _sig_eq(a: float, b: float, sig: int) -> bool:
    if a == 0 or b == 0:
        return a == b
    return math.isclose(a, b, rel_tol=0.5 * 10 ** (1 - sig) / (abs(float(f"{a:e}".split("e")[0])) or 1) + 1e-12) \
        or f"{a:.{sig - 1}e}" == f"{b:.{sig - 1}e}"


def tok_matches(tok: Tok, x: float | None, points: bool = False) -> bool:
    """Does number x back what the token shows?

    A percentage in the text may be backed by a stored proportion (0.279 backs "27.9%"): that one conversion is tried
    unless points=True, which says x already is in percentage points (it was computed as 100·k/N, or its unit is %).
    """
    if x is None or isinstance(x, bool) or not isinstance(x, (int, float)) or not math.isfinite(x):
        return False
    if tok.role in ("p", "q") and tok.cmp != "=":
        return p_consistent(tok, x)
    cands = [x]
    if tok.pct and abs(x) <= 1 and not points:
        cands.append(x * 100)
    for c in cands:
        if tok.sig:
            if _sig_eq(c, tok.value, tok.sig):
                return True
        elif tok_key(tok) in rounded_keys(c, tok.decimals):
            return True
    if tok.role in ("p", "q") and tok.value == 0 and 0 <= x < 0.5 * 10 ** (-tok.decimals):
        return True
    return False


def p_consistent(tok: Tok, p: float) -> bool:
    """Is a reported P statement (=, <, >) true of the recorded p?"""
    if tok.cmp in ("<", "≤"):
        return p < tok.value or (tok.cmp == "≤" and p <= tok.value)
    if tok.cmp in (">", "≥"):
        return p > tok.value or (tok.cmp == "≥" and p >= tok.value)
    return tok_matches(Tok(0, 0, tok.text, tok.value, tok.decimals, sig=tok.sig), p)


def parse_shown(shown: str) -> Tok | None:
    """Rebuild a token from its shown text (used to re-test stored bindings after values change)."""
    m = _NUM_RE.search(shown)
    if not m:
        return None
    try:
        value, decimals, pct, sig = _parse(m.group("num"), m.group("exp"), m.group("suf"))
    except (OverflowError, ValueError):
        return None
    if shown.strip()[:1] in "-−–":
        value = -value
    return Tok(0, len(shown), shown, value, decimals, pct, sig)


def plain_numbers(s: str) -> list[float]:
    """Numbers inside a table cell or short string (signs kept, % dropped)."""
    out = []
    t = mask(str(s))
    for m in _NUM_RE.finditer(t):
        tok = _literal(t, m)
        if tok is not None and tok.role != "label":
            out.append(tok.value)
    return out


def near_miss(tok: Tok, x: float) -> str:
    """Why x looks like the number the text meant: '' if it does not."""
    if x is None or not math.isfinite(x) or x == 0 and tok.value == 0:
        return ""
    target = x * 100 if tok.pct and abs(x) <= 1 else x
    keys = rounded_keys(target, tok.decimals)
    if not keys or (target < 0) != (tok.value < 0):
        return ""
    rel = abs(target - tok.value) / max(abs(tok.value), abs(target), 1e-300)
    shown, real = tok_key(tok), sorted(keys)[0]
    a, b = shown.replace(".", "").lstrip("-"), real.replace(".", "").lstrip("-")
    if len(a) == len(b) and a != b:
        diff = [i for i in range(len(a)) if a[i] != b[i]]
        if len(diff) == 2 and diff[1] - diff[0] == 1 and a[diff[0]] == b[diff[1]] and a[diff[1]] == b[diff[0]] \
                and rel < 0.6:
            return "digits swapped"
        if len(diff) == 1 and len(a.lstrip("0")) >= 2 and rel < 0.12:
            return "one digit differs"
    if sorted(a) == sorted(b) and a != b and len(a) >= 3 and rel < 0.6:
        return "same digits, different order"
    if tok.value != 0 and rel < 0.02:
        return "close"
    return ""
