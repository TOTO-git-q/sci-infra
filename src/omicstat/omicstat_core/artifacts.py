"""Output-tree primitives shared by the finalizer and the MCP envelope.

Safe path joins and walkers that never follow links/junctions/reparse points,
content hashing, atomic writes, artifact classification and QC-table
normalization.  Standard library only: engine images import this through
mcp/publication.py.
"""
from __future__ import annotations

import csv
import datetime as dt
import fnmatch
import hashlib
import json
import math
import mimetypes
import os
import re
import uuid
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

FIGURE_EXT = {".png", ".pdf", ".jpg", ".jpeg", ".svg", ".tif", ".tiff", ".eps"}


TEXT_EXT = {".md", ".csv", ".txt", ".json", ".yml", ".yaml", ".tsv"}


CORE_EFFECT_COLUMNS = {
    "term", "level", "analysis_id", "effect_type", "estimate", "ci_low",
    "ci_high", "ci_level", "p_value", "p_adjusted", "p_adj_method",
    "n_unweighted", "n_events", "design_df", "weighted", "stratum_var",
    "stratum", "test_name", "model_spec_hash", "notes",
}


def utc_now() -> str:
    return dt.datetime.now(dt.timezone.utc).isoformat().replace("+00:00", "Z")


def json_safe(
    value: Any,
    warnings: Optional[List[Dict[str, str]]] = None,
    path: str = "$",
) -> Any:
    """Return a strictly JSON-safe copy and optionally record lossy coercions."""
    if isinstance(value, str):
        normalized = re.sub(r"[\ud800-\udfff]", "\ufffd", value)
        if normalized != value and warnings is not None:
            warnings.append({
                "code": "OS_JSON_INVALID_UNICODE",
                "path": path,
                "message": "unpaired Unicode surrogate was replaced with U+FFFD",
            })
        return normalized
    if isinstance(value, float) and not math.isfinite(value):
        if warnings is not None:
            warnings.append({
                "code": "OS_JSON_NONFINITE",
                "path": path,
                "message": "non-finite numeric value was serialized as null",
            })
        return None
    if value is None or isinstance(value, (int, float, bool)):
        return value
    if isinstance(value, dict):
        result = {}
        original_keys = {}
        for key, child in value.items():
            raw_key = str(key)
            safe_key = json_safe(raw_key, warnings, "%s/<key>" % path)
            if safe_key in result and warnings is not None:
                warnings.append({
                    "code": "OS_JSON_KEY_COLLISION", "path": path,
                    "message": "distinct keys normalize to the same JSON key",
                    "keys": [original_keys[safe_key], raw_key],
                })
            original_keys[safe_key] = raw_key
            result[safe_key] = json_safe(child, warnings, "%s/%s" % (path, safe_key))
        return result
    if isinstance(value, (list, tuple, set)):
        return [json_safe(v, warnings, "%s/%d" % (path, i)) for i, v in enumerate(value)]
    return str(value)


def _read_json(path: str) -> Dict[str, Any]:
    with open(_native_path(path), encoding="utf-8") as fh:
        data = json.load(fh)
    if not isinstance(data, dict):
        raise ValueError("expected a JSON object in " + path)
    return data


def _native_path(path: str) -> str:
    """Use the extended Windows form only at the filesystem boundary.

    A publication artifact may combine a caller temporary directory, run UUID,
    content-addressed evidence filename, and atomic suffix.  That legitimate
    nesting can exceed legacy MAX_PATH even after every component passed the
    safe-path checks.  Stored manifest paths remain portable strings.
    """
    if os.name != "nt":
        return path
    absolute = os.path.abspath(path)
    if absolute.startswith("\\\\?\\"):
        return absolute
    if absolute.startswith("\\\\"):
        return "\\\\?\\UNC\\" + absolute[2:]
    return "\\\\?\\" + absolute


def _atomic_write_text(path: str, text: str) -> None:
    native_path = _native_path(path)
    os.makedirs(os.path.dirname(native_path), exist_ok=True)
    temporary = "%s.tmp-%s" % (native_path, uuid.uuid4().hex)
    try:
        with open(temporary, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)
        os.replace(temporary, native_path)
    finally:
        if os.path.exists(temporary):
            try:
                os.remove(temporary)
            except OSError:
                pass


def _atomic_write_bytes(path: str, content: bytes) -> None:
    """Restore an exact prior manifest/registry byte stream during rollback."""
    native_path = _native_path(path)
    os.makedirs(os.path.dirname(native_path), exist_ok=True)
    temporary = "%s.tmp-%s" % (native_path, uuid.uuid4().hex)
    try:
        with open(temporary, "wb") as fh:
            fh.write(content)
        os.replace(temporary, native_path)
    finally:
        if os.path.exists(temporary):
            try:
                os.remove(temporary)
            except OSError:
                pass


def sha256_file(path: str, chunk_size: int = 1024 * 1024) -> str:
    digest = hashlib.sha256()
    # Keep portable paths in manifests, but use the same Windows long-path
    # spelling for every filesystem observation as the atomic writer.  A deep
    # run directory can otherwise write a closed snapshot through ``\\?\``
    # and immediately misreport that same snapshot as absent through its
    # legacy spelling.
    with open(_native_path(path), "rb") as fh:
        while True:
            chunk = fh.read(chunk_size)
            if not chunk:
                break
            digest.update(chunk)
    return digest.hexdigest()


def _is_link_or_reparse(path: str) -> bool:
    """Do not follow symlinks, Windows junctions, or any reparse point."""
    try:
        stat = os.lstat(_native_path(path))
    except OSError:
        return False
    return os.path.islink(_native_path(path)) or bool(getattr(stat, "st_file_attributes", 0) & 0x400)


def _has_link_or_reparse_component(path: str) -> bool:
    path = os.path.abspath(path)
    drive, tail = os.path.splitdrive(path)
    current = drive + os.sep if drive else os.sep
    for component in tail.replace("/", "\\").split("\\"):
        if not component:
            continue
        current = os.path.join(current, component)
        if os.path.lexists(_native_path(current)) and _is_link_or_reparse(current):
            return True
    return False


def safe_join_under(root: str, relative: str, *, require_exists: bool = False) -> str:
    """Join a relative artifact path without following link/reparse components."""
    if not isinstance(relative, str) or not relative or os.path.isabs(relative):
        raise ValueError("unsafe relative path")
    normalized = relative.replace("\\", "/")
    parts = normalized.split("/")
    if any(part in {"", ".", ".."} for part in parts):
        raise ValueError("unsafe relative path: %r" % relative)
    root = os.path.abspath(root)
    if not os.path.isdir(_native_path(root)) or _is_link_or_reparse(root):
        raise ValueError("unsafe root")
    candidate = root
    for part in parts:
        candidate = os.path.join(candidate, part)
        if os.path.lexists(_native_path(candidate)) and _is_link_or_reparse(candidate):
            raise ValueError("link/reparse path refused: %s" % relative)
    parent_real = os.path.realpath(os.path.dirname(candidate))
    root_real = os.path.realpath(root)
    if os.path.commonpath([os.path.normcase(parent_real), os.path.normcase(root_real)]) != os.path.normcase(root_real):
        raise ValueError("path escapes root: %s" % relative)
    if require_exists and not os.path.exists(_native_path(candidate)):
        raise ValueError("missing path: %s" % relative)
    return candidate


def _normalize_category(category: str) -> str:
    normalized = str(category or "other").strip().lower()
    if normalized in {"narrative", "report", "reports"}:
        return "draft"
    if normalized in {
        "tables", "figures", "draft", "qc", "provenance", "publication",
        "machine", "other",
    }:
        return normalized
    return "other"


def classify_artifact(relpath: str, aliases: Optional[Dict[str, str]] = None) -> str:
    normalized_path = relpath.replace("\\", "/")
    parts = normalized_path.split("/")
    name = parts[-1].lower()
    first = parts[0].lower() if len(parts) > 1 else ""
    for pattern, target in (aliases or {}).items():
        pattern = str(pattern).replace("\\", "/").lower()
        if (fnmatch.fnmatch(normalized_path.lower(), pattern)
                or fnmatch.fnmatch(name, pattern)
                or fnmatch.fnmatch(first, pattern)):
            return _normalize_category(target)
    if first in {"tables", "figures", "qc", "provenance", "publication", "machine"}:
        return first
    if first == "figure_data":
        # Python lane (ENGINEERING_PLAN 10.5): data + request the R render step
        # draws from -- machine input of a figure, never a result table.
        return "machine"
    if first in {"draft", "report"}:
        return "draft"
    stem, ext = os.path.splitext(name)
    if ext in FIGURE_EXT:
        return "figures"
    if "qc" in re.split(r"[._-]", stem) or "warning" in stem or "guard" in stem:
        return "qc"
    if any(token in stem for token in ("session", "provenance", "manifest", "spec_used")):
        return "provenance"
    if any(token in stem for token in ("draft", "methods", "results", "legend", "caption")):
        return "draft"
    if ext in {".json", ".rds", ".rda"}:
        return "machine"
    if ext in {".csv", ".md", ".txt", ".docx", ".tsv", ".xlsx"}:
        return "tables"
    return "other"


def safe_walk_under(outdir: str) -> Tuple[List[Tuple[str, str]], List[str]]:
    """Enumerate only ordinary files below ``outdir`` without following redirects.

    This is deliberately the one walker used by publication and server scans.
    A link, junction, or reparse point is evidence of an unsafe output tree,
    never a silently skipped directory.
    """
    root = os.path.abspath(outdir)
    if not os.path.isdir(_native_path(root)) or _has_link_or_reparse_component(root):
        return [], ["unsafe output root: " + root]
    root_real = os.path.realpath(root)
    files: List[Tuple[str, str]] = []
    errors: List[str] = []
    pending = [root]
    while pending:
        current = pending.pop()
        try:
            entries = sorted(list(os.scandir(_native_path(current))), key=lambda entry: entry.name)
        except OSError as exc:
            errors.append("unreadable artifact directory: %s: %s" % (os.path.relpath(current, root), exc))
            continue
        for entry in entries:
            # Keep portable paths for relative-path and manifest processing;
            # entry metadata was obtained through the native directory handle.
            full = os.path.join(current, entry.name)
            rel = os.path.relpath(full, root).replace("\\", "/")
            if _is_link_or_reparse(full):
                errors.append("unsafe link/reparse artifact: " + rel)
                continue
            try:
                real = os.path.realpath(full)
                if os.path.commonpath([os.path.normcase(real), os.path.normcase(root_real)]) != os.path.normcase(root_real):
                    errors.append("artifact escapes output root: " + rel)
                    continue
                if entry.is_dir(follow_symlinks=False):
                    pending.append(full)
                elif entry.is_file(follow_symlinks=False):
                    files.append((rel, full))
            except OSError as exc:
                errors.append("unreadable artifact: %s: %s" % (rel, exc))
    return files, errors


def _iter_files(outdir: str) -> Iterable[Tuple[str, str]]:
    # Compatibility iterator for established callers. Callers needing blocking
    # evidence use ``collect_file_records`` / ``safe_walk_under`` directly.
    return iter(safe_walk_under(outdir)[0])


def collect_file_records(
    outdir: str,
    exclusions: Sequence[str] = (),
    aliases: Optional[Dict[str, str]] = None,
) -> Tuple[List[Dict[str, Any]], List[str]]:
    excluded = {p.replace("\\", "/") for p in exclusions}
    records: List[Dict[str, Any]] = []
    errors: List[str] = []
    walked, walk_errors = safe_walk_under(outdir)
    errors.extend(walk_errors)
    for rel, full in walked:
        if rel in excluded or ".tmp-" in os.path.basename(rel):
            continue
        try:
            records.append({
                "path": rel,
                "bytes": os.path.getsize(_native_path(full)),
                "sha256": sha256_file(full),
                "category": classify_artifact(rel, aliases),
                "media_type": mimetypes.guess_type(full)[0] or "application/octet-stream",
            })
        except OSError as exc:
            errors.append("%s: %s" % (rel, exc))
    return records, errors


def _flatten_strings(value: Any) -> Iterable[str]:
    if isinstance(value, str):
        yield value
    elif isinstance(value, dict):
        for child in value.values():
            yield from _flatten_strings(child)
    elif isinstance(value, (list, tuple)):
        for child in value:
            yield from _flatten_strings(child)


def collect_input_records(args: Dict[str, Any], base: str,
                          allowed_roots: Optional[Sequence[str]] = None) -> Tuple[List[Dict[str, Any]], List[str]]:
    seen = set()
    records = []
    errors = []
    roots = [os.path.realpath(os.path.abspath(root)) for root in (allowed_roots or [base])]
    for value in _flatten_strings(args):
        candidate = value if os.path.isabs(value) else os.path.join(base, value)
        candidate = os.path.abspath(candidate)
        if not os.path.isfile(_native_path(candidate)):
            continue
        if _has_link_or_reparse_component(candidate):
            errors.append("unsafe input refused: " + str(value))
            continue
        candidate = os.path.realpath(candidate)
        safe = False
        for root in roots:
            try:
                safe = (os.path.commonpath([os.path.normcase(candidate), os.path.normcase(root)])
                        == os.path.normcase(root))
            except ValueError:
                continue
            if safe:
                break
        if not safe:
            errors.append("unsafe input refused: " + str(value))
            continue
        if candidate in seen or not os.path.isfile(_native_path(candidate)):
            continue
        seen.add(candidate)
        records.append({
            "path": candidate,
            "bytes": os.path.getsize(_native_path(candidate)),
            "sha256": sha256_file(candidate),
        })
    return records, errors


def _truth(value: Any) -> bool:
    return str(value or "").strip().lower() in {"1", "true", "t", "yes", "y", "blocked"}


def _severity(value: Any) -> str:
    raw = str(value or "").strip().lower()
    # "blocker" is the omicstat QC vocabulary (ENGINEERING_PLAN; module qc_results.csv).
    if raw in {"hard_error", "critical", "fatal", "fail", "blocked", "blocker"}:
        return "critical"
    if raw in {"error", "high"}:
        return "error"
    if raw in {"major", "medium", "warning", "warn"}:
        return "warning"
    return "info"


def scan_qc(outdir: str) -> Dict[str, Any]:
    """Normalize the known QC CSV dialects without treating diagnostic tables as rules."""
    findings: List[Dict[str, Any]] = []
    checked = 0
    for rel, full in _iter_files(outdir):
        if not rel.lower().endswith(".csv"):
            continue
        in_qc = classify_artifact(rel) == "qc" or rel.lower().startswith("qc/")
        if not in_qc:
            continue
        try:
            with open(_native_path(full), encoding="utf-8-sig", newline="") as fh:
                rows = list(csv.DictReader(fh))
        except (OSError, csv.Error):
            continue
        if not rows:
            continue
        fields = set(rows[0])
        id_field = next((x for x in ("id", "code", "qc_id", "rule_id") if x in fields), None)
        message_field = "message" if "message" in fields else None
        if not id_field or not message_field:
            continue
        trigger_field = "triggered" if "triggered" in fields else None
        status_field = "status" if "status" in fields else None
        warning_file = "warning" in os.path.basename(rel).lower()
        for row in rows:
            checked += 1
            status = str(row.get(status_field, "") if status_field else "").strip().upper()
            if trigger_field:
                triggered = _truth(row.get(trigger_field))
            elif status_field:
                triggered = status in {"WARN", "WARNING", "FAIL", "ERROR", "BLOCKED", "TRIGGERED"}
            else:
                triggered = warning_file
            if not triggered:
                continue
            raw_severity = row.get("severity", status)
            explicit_blocking = _truth(row.get("blocking")) if "blocking" in fields else False
            blocking = explicit_blocking or status in {"FAIL", "ERROR", "BLOCKED"}
            evidence = next((row.get(k) for k in ("evidence", "evidence_artifact", "artifact") if row.get(k)), "")
            action = next((row.get(k) for k in ("action", "suggested_action", "note") if row.get(k)), "")
            findings.append({
                "id": str(row.get(id_field) or "?").strip(),
                "severity": _severity(raw_severity),
                "message": re.sub(r"\s+", " ", str(row.get(message_field) or "")).strip(),
                "blocking": bool(blocking),
                "action": re.sub(r"\s+", " ", str(action)).strip(),
                "evidence": re.sub(r"\s+", " ", str(evidence)).strip(),
                "source": rel,
            })
    return {
        "checked": checked,
        "triggered": len(findings),
        "blocking": sum(1 for item in findings if item["blocking"]),
        "findings": findings,
    }


def find_effect_table_candidates(outdir: str) -> Dict[str, List[str]]:
    canonical: List[str] = []
    invalid_named: List[str] = []
    local: List[str] = []
    for rel, full in _iter_files(outdir):
        if not rel.lower().endswith(".csv") or classify_artifact(rel) == "qc":
            continue
        try:
            with open(_native_path(full), encoding="utf-8-sig", newline="") as fh:
                reader = csv.reader(fh)
                header = next(reader, [])
                row_count = sum(1 for _ in reader)
        except (OSError, csv.Error, UnicodeError):
            continue
        columns = set(header)
        if CORE_EFFECT_COLUMNS.issubset(columns):
            canonical.append(rel)
        elif "effect_table" in os.path.basename(rel).lower():
            invalid_named.append(rel)
        else:
            has_ci = ({"ci_low", "ci_high"} <= columns or {"lower", "upper"} <= columns)
            if "estimate" in columns and has_ci and "p_value" in columns and 0 < row_count <= 60:
                local.append(rel)
    return {
        "canonical": sorted(canonical),
        "invalid_named": sorted(invalid_named),
        "local": sorted(local),
    }

MANIFEST_REL = "provenance/publication_manifest.json"


REVIEW_REL = "publication/review.json"


INDEX_REL = "publication/artifact_index.json"


OUTLINE_REL = "publication/results_outline.md"


VALUE_MAP_REL = "publication/value_map.json"


EVIDENCE_SNAPSHOT_DIR = "publication/evidence-snapshots"


COMMIT_FAILURE_REL = "publication/commit_failure.json"


COMMIT_MARKER_REL = "publication/commit.json"


INTEGRITY_EXCLUSIONS = [MANIFEST_REL]


PUBLICATION_DYNAMIC = {MANIFEST_REL, REVIEW_REL, INDEX_REL, OUTLINE_REL, VALUE_MAP_REL}


# These files are rewritten by finalization.  Evidence may not point at them,
# including through Windows spelling aliases (case, slash, dot/space) or a
# filesystem alias.  Use a platform-independent canonical spelling here: a
# manifest made on Linux must remain safe when opened on Windows.
_PUBLICATION_DYNAMIC_CANONICAL = {
    path.casefold() for path in PUBLICATION_DYNAMIC
}


def _canonical_relative_path(value: str) -> str:
    """Canonical, case-insensitive relative spelling for identity checks."""
    normalized = os.path.normpath(value.replace("\\", "/")).replace("\\", "/")
    # Windows aliases a trailing dot/space to the same path.  Treat those as
    # aliases everywhere, rather than allowing a cross-platform false-ready.
    return "/".join(part.rstrip(". ") for part in normalized.split("/")).casefold()


def _is_dynamic_relative_path(value: Any) -> bool:
    return isinstance(value, str) and _canonical_relative_path(value) in _PUBLICATION_DYNAMIC_CANONICAL
