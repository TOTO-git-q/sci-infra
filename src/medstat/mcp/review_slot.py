#!/usr/bin/env python3
"""Advisory, pluggable LLM review slot for MedStat (WP-I3).

The slot reviews the RESULT LOGIC and WORDING of finished runs (or of every
step of a scheme). It is deliberately outside medstat_run / medstat_run_scheme:
those stay network-free and never import this module's entry points.

Properties that matter:
  * Aggregates only. The packet is built from effect tables, QC findings,
    publication-review findings, model diagnostics, the StudyContract and the
    drafted Methods/Results. Keys that look like row-level data are refused and
    counts 1..9 are suppressed ("<10").
  * Advisory. Output is a separate artifact; nothing here edits an estimate,
    a reviewer decision or a human status.
  * Pluggable. Backends come from a JSON file named by MEDSTAT_REVIEW_BACKENDS:
    `codex_exec` (the codex CLI, ephemeral, read-only, tools and web disabled),
    `command` (any local program that reads the prompt on stdin and writes the
    answer on stdout) and `none`. No backend configured behaves as a dry run.
  * Never coerced. The answer must validate against llm_review.v1; anything
    else is recorded as a failed review.

This module does not import server.py (server imports it). ASCII only.
"""

import copy
import datetime as _dt
import hashlib
import json
import os
import re
import shutil
import subprocess
import tempfile
import time
from typing import Any, Dict, List, Optional, Tuple

import publication

REVIEW_PACKET_VERSION = "medstat.review-packet.v1"
LLM_REVIEW_VERSION = "medstat.llm-review.v1"
RECEIPT_VERSION = "medstat.llm-review-receipt.v1"
BACKENDS_ENV = "MEDSTAT_REVIEW_BACKENDS"
MAX_CHARS_ENV = "MEDSTAT_REVIEW_MAX_CHARS"
DEFAULT_MAX_CHARS = 120000
MIN_CELL = 10

PROMPT_PATH = os.path.join(publication.SHARED, "review", "prompt_review_v1.md")

REVIEW_PACKET_REL = publication.LLM_REVIEW_PACKET_REL
REVIEW_PROMPT_REL = publication.LLM_REVIEW_PROMPT_REL
LLM_REVIEW_REL = publication.LLM_REVIEW_REL
LLM_RECEIPT_REL = publication.LLM_REVIEW_RECEIPT_REL

# Keys that identify individual people or hold row-level data. Matched against
# every dictionary key in a packet, case-insensitively, after removing "_" "-" " ".
_ROW_LEVEL_KEYS = {
    "rows", "row", "records", "record", "subjectid", "subjectids", "hadmid", "hadmids", "stayid", "stayids",
    "patientid", "patientids", "personid", "participantid", "mrn", "ssn", "dob",
    "birthdate", "dateofbirth", "rowid", "recordid", "caseid", "individualdata",
    "microdata", "rawdata",
}
# Plural group words: refused only when their value is a container (a scalar
# description such as "participants": "adults aged 18+" is ordinary contract text).
_CONTAINER_ONLY_KEYS = {"observations", "subjects", "patients", "participants", "persons", "individuals"}
# Count-like keys whose small values (1..9) are suppressed.
_COUNT_KEY = re.compile(
    r"^(n|n_.*|.*_n|count|.*_count|counts|events|nonevents|non_events|n_events|cases|controls)$", re.I)


class ReviewRefusal(ValueError):
    """Typed refusal; the message starts with the MS_ code."""

    def __init__(self, code: str, message: str):
        super().__init__("%s: %s" % (code, message))
        self.code = code


def utc_now() -> str:
    return _dt.datetime.now(_dt.timezone.utc).isoformat().replace("+00:00", "Z")


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


# --------------------------------------------------------------------------
# Backend configuration
# --------------------------------------------------------------------------

def load_backends(path: Optional[str] = None) -> Dict[str, Any]:
    """Parse the backend config. Returns {"default": name|None, "backends": {...}}.

    No file configured -> an empty configuration (the slot then behaves as a
    dry run). A configured but unreadable or malformed file is an error, never
    silently ignored.
    """
    path = path or os.environ.get(BACKENDS_ENV)
    if not path:
        return {"default": None, "backends": {}, "source": None}
    if not os.path.isfile(path):
        raise ReviewRefusal("MS_REVIEW_CONFIG", "backend config not found: " + path)
    try:
        with open(path, encoding="utf-8-sig") as fh:
            raw = json.load(fh)
    except (OSError, ValueError) as exc:
        raise ReviewRefusal("MS_REVIEW_CONFIG", "backend config unreadable: %s" % exc) from exc
    backends = raw.get("backends") if isinstance(raw, dict) else None
    if not isinstance(backends, dict):
        raise ReviewRefusal("MS_REVIEW_CONFIG", "backend config needs a 'backends' object")
    for name, cfg in backends.items():
        if not isinstance(cfg, dict) or cfg.get("type") not in ("codex_exec", "command", "none"):
            raise ReviewRefusal("MS_REVIEW_CONFIG",
                                "backend %r needs type codex_exec, command or none" % name)
        if cfg["type"] == "command" and not (isinstance(cfg.get("argv"), list) and cfg["argv"]
                                              and all(isinstance(x, str) for x in cfg["argv"])):
            raise ReviewRefusal("MS_REVIEW_CONFIG", "backend %r (command) needs a non-empty argv list" % name)
        if cfg["type"] == "codex_exec" and not str(cfg.get("model", "")).strip():
            raise ReviewRefusal("MS_REVIEW_CONFIG", "backend %r (codex_exec) needs a model" % name)
    default = raw.get("default")
    if default is not None and default not in backends:
        raise ReviewRefusal("MS_REVIEW_CONFIG", "default backend %r is not defined" % default)
    return {"default": default, "backends": backends, "source": path}


def select_backend(config: Dict[str, Any], name: Optional[str]) -> Tuple[Optional[str], Optional[Dict[str, Any]]]:
    """(name, cfg), or (None, None) meaning 'no backend: dry run'."""
    backends = config.get("backends") or {}
    chosen = name or config.get("default")
    if chosen is None:
        return None, None
    if chosen not in backends:
        raise ReviewRefusal("MS_REVIEW_BACKEND_UNKNOWN",
                            "backend %r is not defined (known: %s)" % (chosen, ", ".join(sorted(backends)) or "none"))
    return chosen, backends[chosen]


# --------------------------------------------------------------------------
# Privacy: refuse row-level keys, redact identifiers, suppress counts 1..9
# --------------------------------------------------------------------------

def _norm_key(key: Any) -> str:
    return re.sub(r"[_\-\s]", "", str(key)).lower()


def find_row_level_keys(obj: Any, path: str = "$") -> List[str]:
    """Paths of dictionary keys that look like row-level data.

    Identifier keys (subject_id, hadm_id, ...) and `rows` / `records` are always
    refused. Plural group words (participants, patients, ...) are refused only
    when their value is a container, because a scalar description such as
    "participants": "adults aged 18+" is ordinary StudyContract text.
    """
    hits: List[str] = []
    if isinstance(obj, dict):
        for key, value in obj.items():
            here = "%s.%s" % (path, key)
            norm = _norm_key(key)
            if norm in _ROW_LEVEL_KEYS or (norm in _CONTAINER_ONLY_KEYS and isinstance(value, (list, dict))):
                hits.append(here)
            hits.extend(find_row_level_keys(value, here))
    elif isinstance(obj, list):
        for index, value in enumerate(obj):
            hits.extend(find_row_level_keys(value, "%s[%d]" % (path, index)))
    return hits


_SMALL = r"([1-9])(?!\d|[.,]\d)"
_COUNT_NOUN = (r"(?:events?|cases?|participants?|patients?|subjects?|deaths?|individuals?|persons?|people|"
               r"women|men|children|controls?|observations?|non-?events?|non-?survivors?|survivors?|decedents?)")
_WORD_NUM = r"(?:one|two|three|four|five|six|seven|eight|nine)"
# n = 4 / N=7, / n=4.
_PROSE_N = re.compile(r"(?<![\w.])([nN]\s*=\s*)" + _SMALL)
# Events: 3 / Deaths 4 / Cases (3) / n_events = 2  (label first; not a percentage)
_PROSE_LABEL = re.compile(
    r"\b((?:n_events|n_unweighted|n_nonevents|" + _COUNT_NOUN + r"|counts?)\b\s*[:=(]?\s*)" + _SMALL + r"(?!\s*%)",
    re.IGNORECASE)
# 4 events / 7 participants. / four deaths
_PROSE_NOUN = re.compile(r"(?<![\w.,%-])" + _SMALL + r"(\s+" + _COUNT_NOUN + r"\b)", re.IGNORECASE)
_PROSE_WORD = re.compile(r"\b" + _WORD_NUM + r"(\s+" + _COUNT_NOUN + r"\b)", re.IGNORECASE)
# 3 died / 2 survived / 4 were censored (a small count followed by an outcome verb)
_PROSE_VERB = re.compile(r"(?<![\w.,%/-])" + _SMALL + r"(\s+(?:died|survived|were\s+(?:alive|dead|censored|lost)|had\s+(?:an?\s+)?(?:events?|outcomes?))\b)", re.IGNORECASE)
# 2/15 or 3 / 40: a small numerator of a count fraction (not decimals, not dates like 1/2026)
_PROSE_FRACTION = re.compile(r"(?<![\w.,/-])([1-9])(\s*/\s*\d{1,3}(?:,\d{3})*(?![\d.]))")

_ID_LABELLED = re.compile(
    r"\b(?:subject|patient|person|participant|hadm|stay|icustay|study|record|case|row|member|encounter|"
    r"admission|visit)[ _\-]?(?:id|ids|no|num|number)\b\s*[:=#]?\s*"
    r"(?:['\"]?(?=[\w\-]*\d)[A-Za-z0-9][\w\-]*|[\[(]\s*\d[\d,;\s]*[\])]?)", re.IGNORECASE)
_ID_CODE = re.compile(r"\b(?:MRN|SSN|NHS\s*number)\b\s*[:=#]?\s*['\"]?(?=[\w\-]*\d)[\w\-]+", re.IGNORECASE)
_ID_SSN = re.compile(r"(?<![\w.])\d{3}-\d{2}-\d{4}(?![\w])")
_ID_LONG = re.compile(r"(?<![\w.])\d{7,}(?![\w])")

_COUNT_HEADER = re.compile(
    r"^\s*(?:n|no\.?|total|count|counts|events?|cases?|deaths?|participants?|patients?|subjects?|controls?|"
    r"observations?|individuals?|persons?)\b[^|]*$", re.IGNORECASE)
_SMALL_CELL = re.compile(r"^(\s*)([1-9])(?!\d|[.,]\d)")


def _count_header(cell: str) -> bool:
    return bool(_COUNT_HEADER.match(cell)) or cell.strip().lower() in ("n", "no.", "events", "deaths")


def _suppress_table_block(lines: List[str], counter: List[int]) -> List[str]:
    """Suppress small counts in a Markdown table: count-labelled columns and count-labelled rows."""
    rows = [[c for c in line.strip().strip("|").split("|")] for line in lines]
    if len(rows) < 2:
        return lines
    header = rows[0]
    is_sep = lambda cells: all(re.fullmatch(r"\s*:?-{2,}:?\s*", c) for c in cells if c.strip() != "") and any(c.strip() for c in cells)
    body_start = 2 if len(rows) > 1 and is_sep(rows[1]) else 1
    count_cols = {i for i, c in enumerate(header) if _count_header(c)}
    out = [lines[0]] + ([lines[1]] if body_start == 2 else [])
    for line, cells in zip(lines[body_start:], rows[body_start:]):
        row_is_count = bool(cells) and _count_header(cells[0])
        changed = False
        new_cells = list(cells)
        for i, cell in enumerate(cells):
            if ((i in count_cols) or (row_is_count and i > 0)) and _SMALL_CELL.match(cell):
                new_cells[i] = _SMALL_CELL.sub(lambda m: m.group(1) + "<%d" % MIN_CELL, cell, count=1)
                counter[0] += 1
                changed = True
        out.append(("|" + "|".join(new_cells) + "|") if changed else line)
    return out


def sanitize_text(text: str, counter: List[int]) -> str:
    """Redact identifier-like content and suppress small counts in free text.

    counter[0] counts suppressed small counts, counter[1] redacted identifiers.
    """
    if not text:
        return text
    # Markdown tables first (cell-wise), then the rest of the text.
    lines = text.split("\n")
    result: List[str] = []
    block: List[str] = []

    def flush():
        if block:
            result.extend(_suppress_table_block(list(block), counter))
            block.clear()

    for line in lines:
        if line.lstrip().startswith("|"):
            block.append(line)
        else:
            flush()
            result.append(line)
    flush()
    text = "\n".join(result)

    def redact(match):
        counter[1] += 1
        return "[ID-REDACTED]"

    for pattern in (_ID_LABELLED, _ID_CODE, _ID_SSN, _ID_LONG):
        text = pattern.sub(redact, text)

    def small(match):
        counter[0] += 1
        return match.group(1) + "<%d" % MIN_CELL

    text = _PROSE_N.sub(small, text)
    text = _PROSE_LABEL.sub(small, text)

    def noun(match):
        counter[0] += 1
        return "<%d" % MIN_CELL + match.group(2)

    text = _PROSE_NOUN.sub(noun, text)

    def word(match):
        counter[0] += 1
        return "<%d" % MIN_CELL + match.group(1)

    text = _PROSE_WORD.sub(word, text)
    text = _PROSE_VERB.sub(noun, text)

    def frac(match):
        counter[0] += 1
        return "<%d" % MIN_CELL + match.group(2)

    text = _PROSE_FRACTION.sub(frac, text)
    return text


def suppress_small_counts(obj: Any, counter: Optional[List[int]] = None) -> Any:
    """Copy of `obj` with small counts suppressed and identifiers redacted.

    Structured values are suppressed by key name; EVERY string (drafts, notes,
    QC messages, contract text) goes through sanitize_text. counter[0] counts
    suppressions, counter[1] redacted identifiers.
    """
    if counter is None:
        counter = [0, 0]
    while len(counter) < 2:
        counter.append(0)
    if isinstance(obj, dict):
        out = {}
        for key, value in obj.items():
            if _COUNT_KEY.match(str(key)) and not isinstance(value, bool):
                number = None
                if isinstance(value, (int, float)):
                    number = value
                elif isinstance(value, str):
                    try:
                        number = float(value)
                    except ValueError:
                        number = None
                if number is not None and number == number and 1 <= number <= MIN_CELL - 1 \
                        and float(number) == int(number):
                    counter[0] += 1
                    out[key] = "<%d" % MIN_CELL
                    continue
            out[key] = suppress_small_counts(value, counter)
        return out
    if isinstance(obj, list):
        return [suppress_small_counts(item, counter) for item in obj]
    if isinstance(obj, str):
        return sanitize_text(obj, counter)
    return obj


# --------------------------------------------------------------------------
# Packet builder
# --------------------------------------------------------------------------

_EFFECT_KEEP = ("analysis_id", "term", "level", "effect_type", "estimate", "ci_low", "ci_high",
                "ci_level", "p_value", "p_adjusted", "p_adj_method", "n_unweighted", "n_events",
                "design_df", "weighted", "stratum_var", "stratum", "test_name", "notes", "contrast")
_FINDING_KEEP = ("rule_id", "category", "severity", "message", "recommendation", "blocking",
                 "human_review", "check_status")
_DRAFT_EXT = {".md", ".txt"}
_QC_KEEP = ("id", "severity", "message", "blocking")
_DIAG_KEEP = ("analysis_id", "n", "outcome_model_family", "survey_weighted", "converged", "rank", "parameters",
              "full_rank", "finite_coefficients", "finite_standard_errors", "warnings",
              "complete_or_quasi_separation", "separation_reason",
              "all_covariate_patterns_have_events_and_nonevents", "any_covariate_pattern_cell_below10",
              "covariate_pattern_reason")


def _safe_degenerate(items: Any) -> List[Dict[str, str]]:
    """The wrapper's degenerate-estimate entries are {row, issue}; `row` names an aggregate
    effect row (not a data row) but collides with the row-level-key denylist, so it is
    translated to {effect_row_label, issue}."""
    out: List[Dict[str, str]] = []
    for item in items or []:
        if isinstance(item, dict):
            out.append({"effect_row_label": str(item.get("effect_row_label", item.get("row", "")) or ""),
                        "issue": str(item.get("issue", "") or "")})
    return out


def _read_text(path: str, limit: int) -> str:
    with open(publication._native_path(path), encoding="utf-8", errors="replace") as fh:
        text = fh.read(limit + 1)
    return text[:limit] + ("\n[TRUNCATED]" if len(text) > limit else "")


def _read_json_file(outdir: str, rel: str) -> Optional[Any]:
    try:
        path = publication.safe_join_under(outdir, rel, require_exists=True)
        with open(publication._native_path(path), encoding="utf-8-sig") as fh:
            return json.load(fh)
    except (OSError, ValueError):
        return None


def _effect_rows(outdir: str, limit: int) -> Tuple[List[Dict[str, Any]], List[str]]:
    candidates = publication.find_effect_table_candidates(outdir)
    rels = candidates["canonical"] or candidates["local"]
    rows: List[Dict[str, Any]] = []
    for rel in rels:
        try:
            for row in publication._read_csv(outdir, rel):
                keep = {k: v for k, v in row.items()
                        if k in _EFFECT_KEEP and v not in (None, "", "NA")}
                if len(rels) > 1:
                    keep["_source"] = rel
                rows.append(keep)
        except (OSError, ValueError):
            continue
    return rows[:limit], list(rels)


def _draft_texts(outdir: str, limit: int) -> Dict[str, str]:
    files, _errors = publication.safe_walk_under(outdir)
    out: Dict[str, str] = {}
    for rel, full in sorted(files):
        ext = os.path.splitext(rel)[1].lower()
        if ext not in _DRAFT_EXT:
            continue
        if publication.classify_artifact(rel) != "draft":
            continue
        out[rel] = _read_text(full, limit)
    return out


def build_run_section(outdir: str, label: Optional[str] = None, *,
                      effect_limit: int = 300, draft_limit: int = 30000) -> Dict[str, Any]:
    """One run's contribution to the packet (aggregates only)."""
    manifest = publication.read_publication_manifest(outdir) or {}
    review = _read_json_file(outdir, publication.REVIEW_REL) or {}
    diag = _read_json_file(outdir, "qc/model_diagnostics.json") or {}
    effect_rows, effect_sources = _effect_rows(outdir, effect_limit)
    qc = publication.scan_qc(outdir)
    pub_findings = [{k: f.get(k) for k in _FINDING_KEEP if k in f}
                    for f in (review.get("findings") or []) if isinstance(f, dict)]
    section: Dict[str, Any] = {
        "label": label,
        "run_id": manifest.get("run_id"),
        "module": manifest.get("module"),
        "engine": manifest.get("engine"),
        "exit_code": manifest.get("exit_code"),
        "publication_status": manifest.get("status"),
        "effect_row_sources": effect_sources,
        "effect_rows": effect_rows,
        # Allowlisted: id, severity, message (sanitised later with every other string).
        "qc_findings": [{k: f.get(k) for k in _QC_KEEP if k in f} for f in qc.get("findings", [])],
        "publication_findings": pub_findings,
        "degenerate_estimates": _safe_degenerate(manifest.get("degenerate_estimates")),
        "model_diagnostics": [{k: r.get(k) for k in _DIAG_KEEP if k in r}
                              for r in (diag.get("records") or []) if isinstance(r, dict)],
        "drafts": _draft_texts(outdir, draft_limit),
    }
    return section


def _packet_size(packet: Dict[str, Any]) -> int:
    return len(json.dumps(packet, ensure_ascii=False, sort_keys=True))


def fit_packet(packet: Dict[str, Any], max_chars: int) -> Dict[str, Any]:
    """Shrink in a fixed order until the packet fits; record what was dropped."""
    notes: List[str] = packet.setdefault("truncation_notes", [])
    if _packet_size(packet) <= max_chars:
        return packet
    steps = (
        ("drafts cut to 8000 characters each",
         lambda r: r.__setitem__("drafts", {k: v[:8000] for k, v in r.get("drafts", {}).items()})),
        ("effect_rows cut to 60 per run", lambda r: r.__setitem__("effect_rows", r.get("effect_rows", [])[:60])),
        ("qc_findings and publication_findings cut to 40 per run",
         lambda r: (r.__setitem__("qc_findings", r.get("qc_findings", [])[:40]),
                    r.__setitem__("publication_findings", r.get("publication_findings", [])[:40]))),
        ("drafts cut to 2500 characters each",
         lambda r: r.__setitem__("drafts", {k: v[:2500] for k, v in r.get("drafts", {}).items()})),
        ("effect_rows cut to 20 per run", lambda r: r.__setitem__("effect_rows", r.get("effect_rows", [])[:20])),
    )
    for label, fn in steps:
        if _packet_size(packet) <= max_chars:
            break
        for run in packet.get("runs", []):
            fn(run)
        notes.append(label)
    if _packet_size(packet) > max_chars:
        raise ReviewRefusal(
            "MS_REVIEW_PACKET_TOO_LARGE",
            "the review packet is %d characters after truncation; the cap is %d (set %s to raise it)"
            % (_packet_size(packet), max_chars, MAX_CHARS_ENV))
    return packet


def build_packet(runs: List[Dict[str, Any]], *, kind: str, study_contract: Optional[Dict[str, Any]],
                 scheme: Optional[Dict[str, Any]] = None, max_chars: Optional[int] = None,
                 review_id: Optional[str] = None) -> Dict[str, Any]:
    """Assemble, privacy-check, suppress and size-cap a packet.

    `runs` are build_run_section() results. Raises ReviewRefusal for row-level
    keys (MS_REVIEW_PRIVACY) or an oversize packet.
    """
    cap = int(max_chars or os.environ.get(MAX_CHARS_ENV) or DEFAULT_MAX_CHARS)
    packet: Dict[str, Any] = {
        "schema_version": REVIEW_PACKET_VERSION,
        "review_id": review_id,
        "kind": kind,
        "study_contract": study_contract,
        "scheme": scheme,
        "runs": copy.deepcopy(runs),
        "privacy": {
            "policy": "aggregates only; counts 1..%d are shown as '<%d' (also inside free text and "
                      "Markdown tables); identifier-like text is redacted; row-level keys are refused"
                      % (MIN_CELL - 1, MIN_CELL),
            "suppressed_values": 0,
            "redacted_identifiers": 0,
        },
        "limits": {"max_chars": cap},
        "truncation_notes": [],
    }
    hits = find_row_level_keys(packet)
    if hits:
        raise ReviewRefusal("MS_REVIEW_PRIVACY",
                            "the packet contains keys that look like row-level data: " + ", ".join(hits[:8]))
    counter = [0, 0]
    packet = suppress_small_counts(packet, counter)
    packet["privacy"]["suppressed_values"] = counter[0]
    packet["privacy"]["redacted_identifiers"] = counter[1]
    fit_packet(packet, cap)
    packet["limits"]["characters"] = _packet_size(packet)
    return packet


# --------------------------------------------------------------------------
# Prompt
# --------------------------------------------------------------------------

def render_prompt(packet: Dict[str, Any], review_id: str) -> str:
    with open(PROMPT_PATH, encoding="utf-8") as fh:
        template = fh.read()
    schema = json.dumps(publication.load_schema("llm_review"), indent=1, ensure_ascii=False)
    body = json.dumps(packet, indent=1, ensure_ascii=False, sort_keys=False)
    return (template.replace("{{ANSWER_SCHEMA}}", schema)
            .replace("{{REVIEW_ID}}", review_id)
            .replace("{{PACKET_JSON}}", body))


# --------------------------------------------------------------------------
# Backends
# --------------------------------------------------------------------------

CODEX_DISABLES = ("shell_tool", "multi_agent", "apps", "browser_use", "computer_use",
                  "image_generation", "hooks", "memories", "code_mode_host")


def codex_argv(cfg: Dict[str, Any], workdir: str, answer_path: str) -> List[str]:
    """The codex invocation: ephemeral, read-only, no tools, no web, prompt on stdin."""
    exe = cfg.get("codex_bin") or "codex"
    argv = [exe, "exec", "--ignore-user-config", "--ephemeral", "--skip-git-repo-check",
            "--ignore-rules", "-m", str(cfg["model"])]
    effort = cfg.get("reasoning_effort")
    if effort:
        argv += ["-c", "model_reasoning_effort=%s" % effort]
    argv += ["-c", "approval_policy=never", "-c", "web_search=disabled", "-s", "read-only",
             "--color", "never", "-C", workdir, "-o", answer_path]
    for feature in CODEX_DISABLES:
        argv += ["--disable", feature]
    argv.append("-")
    return argv


def _run_process(argv: List[str], prompt: str, timeout: int, cwd: str) -> Tuple[int, str, str, bool]:
    exe = shutil.which(argv[0])
    if exe is None:
        raise FileNotFoundError("backend executable not found: " + argv[0])
    argv = [exe] + argv[1:]
    try:
        proc = subprocess.run(argv, input=prompt.encode("utf-8"), capture_output=True,
                              timeout=timeout, cwd=cwd, check=False)
    except subprocess.TimeoutExpired:
        return 124, "", "timed out after %d s" % timeout, True
    return (proc.returncode, proc.stdout.decode("utf-8", "replace"),
            proc.stderr.decode("utf-8", "replace"), False)


def call_backend(name: str, cfg: Dict[str, Any], prompt: str) -> Dict[str, Any]:
    """Run one backend. Returns {answer_text, return_code, stderr_tail, timed_out, error}."""
    result = {"answer_text": None, "return_code": None, "stderr_tail": "", "timed_out": False, "error": None}
    timeout = int(cfg.get("timeout_s") or (1800 if cfg["type"] == "codex_exec" else 900))
    with tempfile.TemporaryDirectory(prefix="medstat-review-") as workdir:
        try:
            if cfg["type"] == "codex_exec":
                answer_path = os.path.join(workdir, "answer.txt")
                rc, out, err, timed_out = _run_process(codex_argv(cfg, workdir, answer_path), prompt, timeout, workdir)
                result.update(return_code=rc, stderr_tail=err[-1500:], timed_out=timed_out)
                if rc == 0 and os.path.isfile(answer_path):
                    with open(answer_path, encoding="utf-8", errors="replace") as fh:
                        result["answer_text"] = fh.read()
                elif rc == 0:
                    result["error"] = "codex produced no answer file"
            elif cfg["type"] == "command":
                rc, out, err, timed_out = _run_process(list(cfg["argv"]), prompt, timeout, workdir)
                result.update(return_code=rc, stderr_tail=err[-1500:], timed_out=timed_out)
                if rc == 0:
                    result["answer_text"] = out
            else:
                result["error"] = "backend type 'none' does not produce answers"
        except (OSError, ValueError) as exc:
            result["error"] = "%s: %s" % (type(exc).__name__, exc)
    if result["error"] is None and result["return_code"] not in (0, None):
        result["error"] = ("timed out" if result["timed_out"]
                           else "backend exited with code %s" % result["return_code"])
    return result


# --------------------------------------------------------------------------
# Answer validation (never coerced)
# --------------------------------------------------------------------------

def parse_answer(text: Optional[str]) -> Tuple[Optional[Dict[str, Any]], List[str]]:
    """Strict parse: the answer is one JSON object, optionally inside a single code fence."""
    if text is None or not text.strip():
        return None, ["empty answer"]
    body = text.strip()
    fence = re.fullmatch(r"```(?:json)?[ \t]*\r?\n(.*?)\r?\n```", body, re.S)
    if fence:
        body = fence.group(1).strip()
    try:
        obj = json.loads(body)
    except ValueError as exc:
        return None, ["answer is not valid JSON: %s" % exc]
    if not isinstance(obj, dict):
        return None, ["answer is not a JSON object"]
    return obj, []


def validate_answer(obj: Dict[str, Any]) -> List[str]:
    errors = publication.validate_instance(obj, "llm_review")
    if not errors:
        ids = [f["id"] for f in obj.get("findings", [])]
        if len(ids) != len(set(ids)):
            errors.append("$.findings: finding ids must be unique")
        if obj.get("overall") == "accept" and any(f.get("severity") == "blocker" for f in obj.get("findings", [])):
            errors.append("$.overall: 'accept' is inconsistent with a blocker finding")
    return errors


# --------------------------------------------------------------------------
# One review: packet -> prompt -> backend -> validate -> persist
# --------------------------------------------------------------------------

def _write(path: str, text: str) -> None:
    os.makedirs(os.path.dirname(path), exist_ok=True)
    publication._atomic_write_text(path, text)


def _sha_file(path: str) -> str:
    return publication.sha256_file(path)


def run_review(review_dir_root: str, packet_runs: List[Dict[str, Any]], *, kind: str,
               study_contract: Optional[Dict[str, Any]], scheme: Optional[Dict[str, Any]] = None,
               backend: Optional[str] = None, dry_run: bool = False,
               config_path: Optional[str] = None, max_chars: Optional[int] = None) -> Dict[str, Any]:
    """Build the packet, call the backend, validate, persist under <root>/review/.

    Returns a result dict: status (completed / failed / dry_run), the paths and
    hashes written, and the compact `reference` the caller stores in a manifest
    (None for a dry run). Raises ReviewRefusal for privacy / size / config errors
    before anything is written.
    """
    config = load_backends(config_path)
    name, cfg = select_backend(config, backend)
    review_id = "review-" + hashlib.sha256(("%s|%s" % (utc_now(), os.urandom(8).hex())).encode()).hexdigest()[:16]
    packet = build_packet(packet_runs, kind=kind, study_contract=study_contract, scheme=scheme,
                          max_chars=max_chars, review_id=review_id)
    prompt = render_prompt(packet, review_id)
    packet_text = json.dumps(packet, indent=2, ensure_ascii=False) + "\n"
    paths = {rel: os.path.join(review_dir_root, *rel.split("/"))
             for rel in (REVIEW_PACKET_REL, REVIEW_PROMPT_REL, LLM_REVIEW_REL, LLM_RECEIPT_REL)}
    _write(paths[REVIEW_PACKET_REL], packet_text)
    _write(paths[REVIEW_PROMPT_REL], prompt)
    result: Dict[str, Any] = {
        "review_id": review_id, "kind": kind, "backend": name,
        "packet": REVIEW_PACKET_REL, "packet_sha256": _sha_file(paths[REVIEW_PACKET_REL]),
        "prompt": REVIEW_PROMPT_REL, "prompt_sha256": _sha_file(paths[REVIEW_PROMPT_REL]),
        "packet_characters": packet["limits"]["characters"],
        "suppressed_values": packet["privacy"]["suppressed_values"],
        "reference": None,
    }
    if dry_run or cfg is None or cfg["type"] == "none":
        result["status"] = "dry_run"
        result["note"] = ("dry_run requested" if dry_run else
                          "no backend configured" if cfg is None else "backend type 'none'")
        return result

    started = utc_now()
    t0 = time.time()
    call = call_backend(name, cfg, prompt)
    finished = utc_now()
    answer, errors = (None, [])
    status = "failed"
    if call["error"]:
        errors = [call["error"]]
    else:
        answer, errors = parse_answer(call["answer_text"])
        if answer is not None:
            errors = validate_answer(answer)
            if errors:
                answer = None
    if not errors and answer is not None:
        status = "completed"
    answer_text = call["answer_text"] or ""
    record = {
        "schema_version": LLM_REVIEW_VERSION,
        "reviewer_type": "automated_llm",
        "advisory_only": True,
        "status": status,
        "review_id": review_id,
        "backend": name,
        "answer": answer if status == "completed" else None,
        "errors": errors,
        "rejected_answer_excerpt": None if status == "completed" else answer_text[:4000],
    }
    _write(paths[LLM_REVIEW_REL], json.dumps(record, indent=2, ensure_ascii=False) + "\n")
    receipt = {
        "schema_version": RECEIPT_VERSION,
        "review_id": review_id,
        "status": status,
        "backend": name,
        "backend_type": cfg["type"],
        "model": cfg.get("model"),
        "reasoning_effort": cfg.get("reasoning_effort"),
        "prompt_sha256": result["prompt_sha256"],
        "packet_sha256": result["packet_sha256"],
        "answer_sha256": sha256_text(answer_text) if answer_text else None,
        "started_utc": started,
        "finished_utc": finished,
        "duration_s": round(time.time() - t0, 2),
        "return_code": call["return_code"],
        "timed_out": call["timed_out"],
        "stderr_tail": call["stderr_tail"],
    }
    _write(paths[LLM_RECEIPT_REL], json.dumps(receipt, indent=2, ensure_ascii=False) + "\n")
    result.update({
        "status": status, "errors": errors,
        "overall": answer.get("overall") if answer else None,
        "finding_counts": ({s: sum(1 for f in answer["findings"] if f["severity"] == s)
                            for s in ("blocker", "major", "minor")} if answer else None),
        "review": LLM_REVIEW_REL, "review_sha256": _sha_file(paths[LLM_REVIEW_REL]),
        "receipt": LLM_RECEIPT_REL, "receipt_sha256": _sha_file(paths[LLM_RECEIPT_REL]),
    })
    result["reference"] = {
        "reviewer_type": "automated_llm",
        "advisory_only": True,
        "status": status,
        "overall": result["overall"],
        "backend": name,
        "model": cfg.get("model"),
        "reasoning_effort": cfg.get("reasoning_effort"),
        "review": LLM_REVIEW_REL, "review_sha256": result["review_sha256"],
        "receipt": LLM_RECEIPT_REL, "receipt_sha256": result["receipt_sha256"],
        "packet_sha256": result["packet_sha256"], "prompt_sha256": result["prompt_sha256"],
        "reviewed_at": finished,
    }
    return result
