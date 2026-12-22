"""The MCP manifest envelope: what landed on disk, summarized for the caller.

Artifact grouping, QC rows, effect/feature-table detection by column header
(header-only reads; bounded row sampling), degenerate-estimate scans,
console-warning extraction, results summary and the 8 KiB budget shrinker.
Nothing here interprets statistics.
"""
from __future__ import annotations

import copy
import csv
import io
import json
import logging
import os
import re
from itertools import islice
from typing import Any, Dict, List, Optional

from omicstat_core.artifacts import (CORE_EFFECT_COLUMNS, MANIFEST_REL, classify_artifact, json_safe,
                                     safe_join_under, safe_walk_under, scan_qc)

log = logging.getLogger("omicstat-mcp")
MANIFEST_BUDGET = 8000           # characters

MANIFEST_BUDGET = 8000           # characters


ARTIFACT_GROUPS = (
    "tables", "figures", "draft", "qc", "provenance", "publication",
    "machine", "other",
)


def _classify(relpath: str) -> str:
    return classify_artifact(relpath)


def _scan_artifacts(outdir: str):
    grouped: Dict[str, List[Dict[str, Any]]] = {g: [] for g in ARTIFACT_GROUPS}
    total = 0
    files, errors = safe_walk_under(outdir)
    for rel, full in files:
        try:
            size = os.path.getsize(full)
        except OSError:
            size = -1
        grouped[_classify(rel)].append({"name": rel, "bytes": size})
        total += 1
    for error in errors:
        log.warning("artifact scan safety evidence: %s", error)
    for group in list(grouped):
        grouped[group].sort(key=lambda item: item["name"])
        if not grouped[group]:
            del grouped[group]
    return grouped, total


_TRUE = {"TRUE", "True", "true", "T", "1", "yes"}


_QC_RANK = {"critical": 0, "error": 1, "warning": 2, "info": 3}


def _scan_qc(outdir: str) -> List[Dict[str, Any]]:
    # Keep the historical list-shaped field while accepting the suite's known
    # id/code/qc_id and triggered/status QC dialects. Blocking rows come first,
    # then by severity: _fit_budget keeps only the head of this list in a
    # compact response, so a blocker must never sit behind eight warnings.
    findings = scan_qc(outdir)["findings"]
    findings.sort(key=lambda h: (not h.get("blocking"), _QC_RANK.get(h.get("severity"), 9), str(h.get("id"))))
    return findings


# --- effect_table: the one payload that really is shared across modules ----
# The blind-user simulation (research/audit-0902/blind-user-simulation.md
# "What the tool should return", point 5) established that results.json has no
# cross-module schema but the effect table does, so the effect table is the
# manifest's PRIMARY payload and results_summary is demoted to optional.
# Detection is by COLUMN HEADER, not by filename: file naming is not
# predictable across modules (*_model_progression.csv, *_subgroup_detail.csv,
# ...), but _shared/docs/effect_table_schema.md fixes the columns.
_ET_REQUIRED = set(CORE_EFFECT_COLUMNS)


_ET_PREFERRED = ["analysis_id", "term", "level", "stratum", "effect_type",
                 "estimate", "ci_low", "ci_high", "lower", "upper",
                 "p_value", "n_unweighted", "n_events"]


# Columns that are the numbers themselves, so they can never serve as a row's
# identity when falling back to a module-local table.
_ET_NUMERIC = {"estimate", "ci_low", "ci_high", "lower", "upper", "p_value",
               "p_adjusted", "se", "std_error", "statistic", "ci_level",
               "n_unweighted", "n_events", "value"}


_ET_LABELLIKE = 2      # leading identity columns carried on a module-local table


_ET_FALLBACK_CI = [("ci_low", "ci_high"), ("lower", "upper")]


_ET_MAX_ROWS = 20


_ET_FALLBACK_MAX_ROWS = 60


# --- feature_table: the omics per-feature result table (omicstat fork) -----
# IMPLEMENTATION_SPEC section 3 step 7 (1): the primary-payload detection
# gains one more tier for _shared/scripts/feature_table.R's schema.  Detection
# is by COLUMN HEADER exactly like the effect table; a file qualifies when it
# carries the core subset below (the full schema has 14 columns).
_FT_COLUMNS = ["feature_id", "symbol", "contrast", "base_mean", "log2fc",
               "log2fc_se", "stat", "pvalue", "padj", "method", "shrinkage",
               "n_group1", "n_group2", "filtered_reason"]


_FT_REQUIRED = {"feature_id", "log2fc", "pvalue", "padj"}


_FT_PREFERRED = ["feature_id", "symbol", "contrast", "base_mean", "log2fc",
                 "log2fc_se", "stat", "pvalue", "padj"]


_FT_TEXT = {"feature_id", "symbol", "contrast", "method", "shrinkage",
            "filtered_reason"}


_FT_SIG_ALPHA = 0.05   # "all features significant" degenerate criterion


def _short_num(text: str) -> str:
    try:
        val = float(text)
    except (TypeError, ValueError):
        return (text or "")[:60]
    # omicstat fork: a feature table can legitimately carry Inf/-Inf/NaN
    # (the degenerate log2fc case); int(inf) would raise OverflowError here.
    if val != val or val in (float("inf"), float("-inf")):
        return (text or "")[:60]
    if val == int(val) and abs(val) < 1e15:
        return str(int(val))
    return "%.4g" % val


def _read_csv_rows(path: str, limit: Optional[int] = None):
    """(header, first ``limit`` rows) streamed from disk; limit None reads every row."""
    with io.open(path, encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh)
        rows = list(islice(reader, limit)) if limit is not None else list(reader)
        return list(reader.fieldnames or []), rows


def _read_csv_header(path: str) -> List[str]:
    with io.open(path, encoding="utf-8-sig", newline="") as fh:
        return next(csv.reader(fh), [])


def _count_rows_upto(path: str, cap: int) -> int:
    """Data rows, counting no further than cap + 1."""
    with io.open(path, encoding="utf-8-sig", newline="") as fh:
        reader = csv.reader(fh)
        next(reader, None)
        return sum(1 for _ in islice(reader, cap + 1))


def _scan_effect_tables(outdir: str):
    """Return (rows, sources, schema_kind).

    Tier 1: files carrying the shared 20-column effect-table schema.
    Tier 1b (omicstat; only if tier 1 finds nothing): files carrying the
    shared feature-table core columns (feature_id, log2fc, pvalue, padj).
    Tier 2 (only if tiers 1 and 1b find nothing): a module-local estimate
    table -- an estimate column plus a CI pair plus a p-value and few enough
    rows to be effect rows rather than plot data. rcs-analysis's
    point-contrast table is the reference case for tier 2.
    """
    tier1, tier_ft, tier2 = [], [], []
    files, errors = safe_walk_under(outdir)
    for error in errors:
        log.warning("effect-table scan safety evidence: %s", error)
    for rel, full in files:
            fname = os.path.basename(full)
            if not fname.lower().endswith(".csv"):
                continue
            if _classify(rel) == "qc":
                continue
            if rel.replace("\\", "/").startswith("figure_data/"):
                # Python lane: figure inputs (a volcano's copy of the feature
                # table) are never the run's payload.
                continue
            # Header-only classification: a giant feature table is never loaded whole.
            try:
                header = _read_csv_header(full)
                cols = set(header)
                if _ET_REQUIRED.issubset(cols):
                    tier1.append((rel, full, header))
                    continue
                if _FT_REQUIRED.issubset(cols):
                    tier_ft.append((rel, full, header))
                    continue
                has_ci = any(lo in cols and hi in cols for lo, hi in _ET_FALLBACK_CI)
                if ("estimate" in cols and has_ci and "p_value" in cols
                        and 0 < _count_rows_upto(full, _ET_FALLBACK_MAX_ROWS) <= _ET_FALLBACK_MAX_ROWS):
                    tier2.append((rel, full, header))
            except Exception as exc:                           # noqa: BLE001
                log.warning("csv parse failed for %s: %s", rel, exc)
                continue
    if tier1:
        chosen, kind = tier1, "shared-schema"
    elif tier_ft:
        chosen, kind = tier_ft, "feature-table"
    else:
        chosen, kind = tier2, "module-local"
    if not chosen:
        return [], [], "none"
    chosen.sort(key=lambda item: (item[0].count("/"), item[0]))
    out_rows, sources, budget = [], [], _ET_MAX_ROWS
    for rel, full, header in chosen:
        if budget <= 0:
            break
        try:
            _header, rows = _read_csv_rows(full, limit=budget)
        except Exception as exc:                               # noqa: BLE001
            log.warning("csv parse failed for %s: %s", rel, exc)
            continue
        sources.append(rel)
        if kind == "feature-table":
            # Rows are carried in the engine's own file order (the shell never
            # re-sorts or filters by significance).
            keep = [c for c in _FT_PREFERRED if c in header]
            labels = []
            text_cols = set(_FT_TEXT)
        else:
            keep = [c for c in _ET_PREFERRED if c in header]
            # A module-local table has none of the schema's identity columns, so a
            # row would come back as five anonymous numbers. Carry its own leading
            # non-numeric columns instead (for rcs-analysis's point contrasts that
            # is `comparison` and `label`).
            labels = [c for c in header
                      if c not in keep and c.lower() not in _ET_NUMERIC][:_ET_LABELLIKE]
            keep = labels + keep
            text_cols = set(labels) | {"analysis_id", "term", "level", "stratum",
                                       "effect_type"}
        for row in rows[:budget]:
            slim = {}
            for col in keep:
                val = (row.get(col) or "").strip()
                if val in ("", "NA", "NaN"):
                    continue
                slim[col] = val[:70] if col in text_cols else _short_num(val)
            if slim:
                if len(chosen) > 1:
                    slim["_src"] = rel
                out_rows.append(slim)
        budget = _ET_MAX_ROWS - len(out_rows)
    return out_rows, sources, kind


def _as_list(value: Any) -> List[Any]:
    if value is None:
        return []
    return value if isinstance(value, list) else [value]


def _degenerate_estimates(rows: List[Dict[str, Any]]) -> List[Dict[str, str]]:
    """Wrapper-level scan for estimates that cannot be real (blind-sim
    "Two wrapper-level guards worth adding"): a zero-width confidence interval,
    or a point estimate sitting outside its own interval. Catches the
    non-converged joint-frailty style result that no QC rule fires on."""
    flagged = []
    for row in rows:
        low = row.get("ci_low", row.get("lower"))
        high = row.get("ci_high", row.get("upper"))
        est = row.get("estimate")
        try:
            low_f, high_f = float(low), float(high)
        except (TypeError, ValueError):
            continue
        label = "%s / %s" % (row.get("analysis_id", "?"), row.get("term", "?"))
        if low_f == high_f:
            flagged.append({"row": label, "issue": "zero-width CI (%s)" % low})
            continue
        try:
            est_f = float(est)
        except (TypeError, ValueError):
            continue
        if not (min(low_f, high_f) <= est_f <= max(low_f, high_f)):
            flagged.append({
                "row": label,
                "issue": "estimate %s lies outside its CI (%s to %s)" % (est, low, high),
            })
    return flagged[:10]


def _float_or_none(text: Any) -> Optional[float]:
    """Parse an R-written CSV cell; NA/empty -> None, Inf/NaN kept as floats."""
    raw = ("" if text is None else str(text)).strip()
    if raw in ("", "NA"):
        return None
    try:
        return float(raw)
    except ValueError:
        return None


def _is_nonfinite(value: Optional[float]) -> bool:
    return value is not None and (value != value or value in (float("inf"), float("-inf")))


def _degenerate_features(outdir: str, sources: List[str]) -> List[Dict[str, str]]:
    """omicstat fork (IMPLEMENTATION_SPEC section 3 step 7 (2)): mechanical
    omics degeneracy criteria over the FULL feature table(s), not the 20-row
    manifest slice: padj NA for every feature, every non-NA padj below 0.05,
    or a non-finite (Inf/-Inf/NaN) log2fc.  Checked per (file, contrast),
    streaming the rows so memory stays flat for any table size."""
    flagged: List[Dict[str, str]] = []
    for rel in sources:
        stats: Dict[str, Dict[str, Any]] = {}
        try:
            full = safe_join_under(outdir, rel, require_exists=True)
            with io.open(full, encoding="utf-8-sig", newline="") as fh:
                reader = csv.DictReader(fh)
                if not _FT_REQUIRED.issubset(set(reader.fieldnames or [])):
                    continue
                for row in reader:
                    item = stats.setdefault((row.get("contrast") or "").strip(),
                                            {"n": 0, "finite": 0, "below": 0, "nonfinite": 0, "examples": []})
                    item["n"] += 1
                    padj = _float_or_none(row.get("padj"))
                    if padj is not None and padj == padj:
                        item["finite"] += 1
                        item["below"] += padj < _FT_SIG_ALPHA
                    if _is_nonfinite(_float_or_none(row.get("log2fc"))):
                        item["nonfinite"] += 1
                        if len(item["examples"]) < 3:
                            item["examples"].append(row.get("feature_id", "?"))
        except Exception as exc:                               # noqa: BLE001
            log.warning("feature-table re-read failed for %s: %s", rel, exc)
            continue
        for contrast, item in stats.items():
            label = "%s / contrast %s" % (rel, contrast or "?")
            if item["n"] and not item["finite"]:
                flagged.append({"row": label, "issue": "padj is NA for all %d features" % item["n"]})
            elif item["finite"] and item["below"] == item["finite"]:
                flagged.append({"row": label,
                                "issue": "all %d features with non-NA padj have padj < %s"
                                         % (item["finite"], _FT_SIG_ALPHA)})
            if item["nonfinite"]:
                flagged.append({"row": label,
                                "issue": "log2fc is non-finite (Inf/-Inf/NaN) for %d feature(s), e.g. %s"
                                         % (item["nonfinite"], ", ".join(item["examples"]))})
    return flagged[:10]


def _upstream_runs(outdir: str) -> List[str]:
    """omicstat fork (ENGINEERING_PLAN section 1.3): the upstream run_id chain a
    --from-run module records in objects/handoff.json.  Accepted shape:
    {"upstream_runs": ["<run_id>", ...]} or [{"run_id": "<run_id>"}, ...].
    Absent or unreadable -> []."""
    try:
        path = safe_join_under(outdir, "objects/handoff.json")
    except Exception as exc:                                   # noqa: BLE001
        log.warning("handoff.json path refused: %s", exc)
        return []
    if not os.path.isfile(path):
        return []
    try:
        with io.open(path, encoding="utf-8") as fh:
            data = json.load(fh)
    except Exception as exc:                                   # noqa: BLE001
        log.warning("handoff.json unreadable: %s", exc)
        return []
    items = data.get("upstream_runs") if isinstance(data, dict) else None
    out: List[str] = []
    for item in items if isinstance(items, list) else []:
        run = item.get("run_id") if isinstance(item, dict) else item
        if isinstance(run, str) and run.strip() and run.strip()[:128] not in out:
            out.append(run.strip()[:128])
    return out


# --- engine warnings ------------------------------------------------------
# The blind-user simulation's single highest-value recommendation: a
# non-converged engine's ONLY trace was a transient console line that no QC
# rule and no file recorded. Surface those lines next to the QC block.
_OS_CODE = re.compile(r"OS_[A-Z][A-Z0-9_]+")


_WARN_HINT = re.compile(
    r"converg|did not converge|NaN produced|Warning|numerically 0 or 1|"
    r"algorithm did not|singular|rank-deficient",
    re.IGNORECASE,
)


_BARE_WARN_HEADER = re.compile(r"^(In addition: )?Warning messages?:\s*$")


def _engine_warnings(stdout: str, stderr: str) -> List[str]:
    found: List[str] = []
    seen = set()

    def add(line: str) -> None:
        norm = re.sub(r"\s+", " ", line).strip()
        if not norm or norm in seen:
            return
        seen.add(norm)
        found.append(norm[:220])

    for stream in (stderr, stdout):
        lines = stream.split("\n")
        for idx, line in enumerate(lines):
            if not (_OS_CODE.search(line) or _WARN_HINT.search(line)):
                continue
            # "Warning message:" on its own says nothing; R puts the actual
            # warning on the following line(s).
            if _BARE_WARN_HEADER.match(line.strip()):
                taken = 0
                for nxt in lines[idx + 1:]:
                    if not nxt.strip():
                        break
                    add(nxt.strip())
                    taken += 1
                    if taken >= 3:
                        break
                continue
            add(line.strip())
    return found[:25]


def _structured_warnings(warnings: List[str]) -> List[Dict[str, str]]:
    """Machine-readable companion to the legacy console-warning strings."""
    structured = []
    for message in warnings:
        match = re.search(r"\b(OS_[A-Z0-9_]+)\b", message)
        structured.append({
            "code": match.group(1) if match else "OS_ENGINE_WARNING",
            "message": str(message),
        })
    return structured


def _scan_results(outdir: str) -> Dict[str, Any]:
    candidates: List[str] = []
    files, errors = safe_walk_under(outdir)
    for error in errors:
        log.warning("results scan safety evidence: %s", error)
    for rel, full in files:
            fname = os.path.basename(full)
            if not fname.lower().endswith(".json"):
                continue
            if rel.lower().endswith("_results.json") or rel.lower().startswith("results/"):
                candidates.append(full)
    if not candidates:
        return {}
    candidates.sort(key=lambda p: (p.count(os.sep), p))
    try:
        with io.open(candidates[0], encoding="utf-8") as fh:
            data = json.load(fh)
    except Exception as exc:                                   # noqa: BLE001
        log.warning("results parse failed: %s", exc)
        return {}
    if not isinstance(data, dict):
        return {}
    out: Dict[str, Any] = {}
    for key, value in list(data.items())[:30]:
        if isinstance(value, str):
            out[key] = value[:160]
        elif isinstance(value, (int, float, bool)) or value is None:
            out[key] = value
        elif isinstance(value, list) and len(value) <= 6 and all(
            isinstance(v, (int, float, bool, str)) or v is None for v in value
        ):
            out[key] = value
        elif isinstance(value, list):
            out[key] = "<array[%d]>" % len(value)
        elif isinstance(value, dict):
            out[key] = "<object: %d keys>" % len(value)
    return out


def _tail(text: str, lines: int) -> str:
    parts = text.rstrip("\n").split("\n") if text.strip() else []
    return "\n".join(parts[-lines:])


def _dumps(obj: Any) -> str:
    return json.dumps(
        json_safe(obj), ensure_ascii=True, indent=1, default=str,
        allow_nan=False,
    )


def _fit_budget(manifest: Dict[str, Any]) -> str:
    """Shrink structurally and always return one complete JSON document."""
    serialization_warnings: List[Dict[str, str]] = []
    manifest = copy.deepcopy(json_safe(manifest, serialization_warnings))
    if serialization_warnings:
        existing = manifest.setdefault("serialization_warnings", [])
        existing.extend(serialization_warnings)
    text = _dumps(manifest)
    if len(text) <= MANIFEST_BUDGET:
        return text
    notes: List[str] = manifest.setdefault("notes", [])

    def shrink(label, fn):
        nonlocal text
        if len(text) <= MANIFEST_BUDGET:
            return
        fn()
        notes.append(label)
        text = _dumps(manifest)

    shrink("stderr_tail trimmed to 10 lines",
           lambda: manifest.__setitem__("stderr_tail",
                                        _tail(manifest.get("stderr_tail", ""), 10)))
    shrink("stdout_tail trimmed to 5 lines",
           lambda: manifest.__setitem__("stdout_tail",
                                        _tail(manifest.get("stdout_tail", ""), 5)))

    # New publication metadata must not evict legacy result/QC fields from the
    # compact response. The complete request, hashes and versions remain in
    # the on-disk PublicationManifest.
    def cut_heavy_publication_details():
        validation = manifest.get("effect_table_validation") or {}
        manifest["effect_table_validation"] = {
            "ok": validation.get("ok"),
            "canonical": validation.get("canonical", []),
            "invalid_named": validation.get("invalid_named", []),
            "errors": validation.get("errors", []),
        }
        manifest.pop("outputs", None)
        manifest.pop("inputs", None)
        manifest.pop("request", None)
        manifest.pop("software_versions", None)
        manifest.pop("qc", None)
        manifest.pop("engine_outputs", None)
        # These are v1 publication inventory/provenance additions. They are
        # deliberately removable before the legacy artifact/effect payload so
        # a large RCS run still has a useful MCP envelope under 8 KiB.
        # Keep the legacy shape internally consistent when the complete
        # inventory is omitted from a compact response.
        manifest["all_artifacts"] = {}
        manifest["all_artifact_count"] = 0
        manifest["total_artifact_count"] = 0
        manifest["publication_artifact_count"] = 0
        manifest["inventory_truncated"] = True
        for key in (
            "publication_review", "artifact_index",
            "results_outline", "value_map", "rules_version", "runtime",
            "validator", "finalizer", "rule_catalog_hashes",
            "literature_provenance", "structured_warnings", "serialization_warnings",
            "reviewer_decisions", "integrity_exclusions",
        ):
            manifest.pop(key, None)
    shrink("publication detail omitted from compact response; read publication_manifest",
           cut_heavy_publication_details)

    # After new publication-only detail is removed, the legacy shrink order is
    # unchanged; effect_table / engine_warnings / degenerate_estimates trim last.
    def cut_results():
        summary = manifest.get("results_summary") or {}
        manifest["results_summary"] = dict(list(summary.items())[:10])
    shrink("results_summary trimmed to 10 keys", cut_results)

    def drop_results():
        manifest["results_summary"] = {}
    shrink("results_summary dropped", drop_results)

    def cut_qc():
        qc = manifest.get("qc_triggered") or []
        manifest["qc_triggered"] = [
            {"id": h["id"], "severity": h["severity"], "blocking": bool(h.get("blocking")),
             "message": h["message"][:80]}
            for h in qc[:8]
        ]
        if len(qc) > 8:
            manifest["qc_triggered_omitted"] = len(qc) - 8
    shrink("qc_triggered trimmed to 8 rows / short messages", cut_qc)

    def cut_artifacts():
        arts = manifest.get("artifacts") or {}
        for group in list(arts):
            if len(arts[group]) > 8:
                extra = len(arts[group]) - 8
                arts[group] = arts[group][:8] + [
                    {"name": "... %d more" % extra, "bytes": 0}
                ]
    shrink("artifacts listing truncated per group", cut_artifacts)

    def cut_effect():
        rows = manifest.get("effect_table") or []
        manifest["effect_table"] = rows[:8]
    shrink("effect_table trimmed to 8 rows", cut_effect)

    def cut_warnings():
        manifest["engine_warnings"] = (manifest.get("engine_warnings") or [])[:6]
    shrink("engine_warnings trimmed to 6", cut_warnings)

    if len(text) <= MANIFEST_BUDGET:
        return text

    # The full manifest is already on disk. This bounded envelope uses only
    # fixed-size identifiers and short paths, so it cannot need raw slicing.
    compact = {
        "schema_version": manifest.get("schema_version", "omicstat.publication-manifest.v1"),
        "run_id": str(manifest.get("run_id", ""))[:64],
        "status": manifest.get("status", "review_required"),
        "module": str(manifest.get("module", ""))[:160],
        "engine": manifest.get("engine"),
        "exit_code": manifest.get("exit_code"),
        "outdir": str(manifest.get("outdir", ""))[:2048],
        "upstream_runs": manifest.get("upstream_runs", []),
        # A compact envelope still says whether the run is usable: blocking QC
        # rows and degenerate estimates are counted, never silently dropped.
        "qc_triggered_count": len(manifest.get("qc_triggered") or []),
        "qc_blocking_count": sum(1 for h in (manifest.get("qc_triggered") or []) if h.get("blocking")),
        "degenerate_estimate_count": len(manifest.get("degenerate_estimates") or []),
        "engine_warning_count": len(manifest.get("engine_warnings") or []),
        "publication_manifest": str(
            manifest.get("publication_manifest", MANIFEST_REL)
        )[:512],
        "notes": ["compact response used; read the on-disk publication manifest"],
        "truncation": {"applied": True, "budget": MANIFEST_BUDGET},
    }
    text = _dumps(compact)
    if len(text) <= MANIFEST_BUDGET:
        return text
    emergency = {
        "run_id": str(manifest.get("run_id", ""))[:64],
        "status": manifest.get("status", "review_required"),
        "error": "response metadata exceeded the JSON budget; use run_id to read the manifest",
    }
    return _dumps(emergency)
