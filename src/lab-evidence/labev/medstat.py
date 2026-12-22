"""Results of a medstat run, at full precision.

medstat answers a call with a compact envelope whose `effect_table` is a preview: at most 20 rows, every number
rounded to 4 significant digits.  That preview is never read here.  The numbers come from the run directory: the
result tables the run wrote (CSV), checked against the digests in the run's own manifest.

A run is named by its directory, by its publication manifest, or by its run id (looked up in the registry of
MEDSTAT_RUNS_ROOT).  A run that failed, was blocked or needs input records nothing; rows the run itself marked as
degenerate are left out and named.  For a DUA-restricted project a table with a cell under 10 is refused whole.
"""
from __future__ import annotations

import csv
import hashlib
import io
import json
import math
import os
import re
from pathlib import Path

MANIFEST_REL = "provenance/publication_manifest.json"
OK_STATUS = ("ready_for_manuscript_integration", "completed", "review_required")
CORE = {"term", "level", "analysis_id", "effect_type", "estimate", "ci_low", "ci_high", "ci_level", "p_value",
        "p_adjusted", "p_adj_method", "n_unweighted", "n_events", "design_df", "weighted", "stratum_var", "stratum",
        "test_name", "model_spec_hash", "notes"}
CI_PAIRS = (("ci_low", "ci_high"), ("lower", "upper"))
NUMERIC = {"estimate", "ci_low", "ci_high", "lower", "upper", "p_value", "p_adjusted", "se", "std_error", "statistic",
           "ci_level", "n_unweighted", "n_events", "value", "design_df"}
SMALL_CELL = 10
_UUID = re.compile(r"[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}", re.I)


class MedstatError(ValueError):
    pass


def runs_root() -> Path:
    return Path(os.environ.get("MEDSTAT_RUNS_ROOT") or Path(__file__).resolve().parents[3] / "runs/medstat")


def _manifest_of(spec: str) -> Path | None:
    s = spec.strip().strip('"')
    if s.lower().startswith("medstat:"):
        s = s.split(":", 1)[1].strip()
    if _UUID.fullmatch(s):
        reg = runs_root() / "_registry" / f"{s}.json"
        if reg.is_file():
            entry = json.loads(reg.read_text(encoding="utf-8"))
            cand = Path(entry.get("manifest_path") or Path(entry.get("outdir", "")) / MANIFEST_REL)
            return cand if cand.is_file() else None
        return None
    p = Path(s)
    try:
        if p.is_dir() and (p / MANIFEST_REL).is_file():
            return p / MANIFEST_REL
        if p.is_file() and p.name == "publication_manifest.json":
            return p
        if p.is_file() and p.suffix.lower() == ".json" and p.stat().st_size < 8 << 20:
            head = json.loads(p.read_text(encoding="utf-8-sig"))
            if isinstance(head, dict) and str(head.get("schema_version", "")).startswith("medstat.publication-manifest"):
                out = Path(str(head.get("outdir") or ""))       # a saved response envelope: go to the run it describes
                return out / MANIFEST_REL if (out / MANIFEST_REL).is_file() else p
    except (OSError, ValueError):
        return None
    return None


def is_run(spec: str) -> bool:
    return _manifest_of(spec) is not None


def is_manifest_json(obj) -> bool:
    return isinstance(obj, dict) and str(obj.get("schema_version", "")).startswith("medstat.")


def _sha(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def _num(text):
    """The number a result cell holds, as written (no rounding), or None."""
    if text is None:
        return None
    s = str(text).strip()
    if s in ("", "NA", "NaN", "nan", "NULL", "null", "Inf", "-Inf", "inf", "-inf"):
        return None
    try:
        v = float(s)
    except ValueError:
        return None
    if not math.isfinite(v):
        return None
    return int(s) if re.fullmatch(r"-?\d+", s) else v


def _slug(s) -> str:
    return re.sub(r"[^\w.\-]+", "_", str(s).strip(), flags=re.UNICODE).strip("_.")[:60]


def _tables(outdir: Path, manifest: dict) -> list[tuple[str, Path]]:
    """The result tables the run itself named as its effect tables; when it named none, the CSV outputs that carry
    the shared effect-table columns or a module-local estimate table."""
    named = [str(r) for r in (manifest.get("effect_table_sources") or [])]
    if named:
        return [(rel, outdir / rel) for rel in named]
    found = []
    for o in manifest.get("outputs") or []:
        rel = str(o.get("path") or "")
        if rel.lower().endswith(".csv") and not rel.replace("\\", "/").startswith(("qc/", "publication/", "provenance/")):
            found.append((rel, outdir / rel))
    return found


def core_items(rel: str, header: list[str], rows: list[dict], *, prefix: str, module: str, seen: dict,
               is_degenerate) -> tuple[list[dict] | None, list[str], list[str]]:
    """Read shared and module-local estimates, keeping names unique across tables."""
    items, small, dropped = [], [], []
    cols = set(header)
    shared = CORE.issubset(cols)
    ci = next(((lo, hi) for lo, hi in CI_PAIRS if lo in cols and hi in cols), None)
    if not (shared or ("estimate" in cols and ci and "p_value" in cols)):
        return None, [], []
    labels = [c for c in header if c.lower() not in NUMERIC][:3] if not shared else ["analysis_id", "term", "level", "stratum"]
    for ri, row in enumerate(rows, 2):
        est = _num(row.get("estimate"))
        ident = {k: (row.get(k) or "").strip() for k in ("analysis_id", "term", "level", "stratum") if k in cols}
        where = f"{rel} row {ri}"
        if is_degenerate(ident):
            dropped.append(f"{where} ({' / '.join(v for v in ident.values() if v)}): marked degenerate by the run")
            continue
        if est is None:
            continue
        n_unw, n_ev = _num(row.get("n_unweighted")), _num(row.get("n_events"))
        for lab, cell in (("n_unweighted", n_unw), ("n_events", n_ev)):
            if cell is not None and 0 < cell < SMALL_CELL:
                small.append(f"{where}: {lab} = {cell}")
        parts = [_slug(row.get(c) or "") for c in labels if (row.get(c) or "").strip() not in ("", "NA")]
        name = ".".join(p for p in parts if p) or f"row{ri - 1}"
        seen[name] = seen.get(name, 0) + 1
        if seen[name] > 1:
            name = f"{name}.{seen[name]}"
        item: dict = {"name": f"{prefix}{name}", "value": est}
        lo, hi = (_num(row.get(ci[0])), _num(row.get(ci[1]))) if ci else (None, None)
        if lo is not None and hi is not None:
            item["ci"] = [lo, hi]
        for src, dst in (("p_value", "p"), ("p_adjusted", "p_adjusted"), ("n_unweighted", "n"), ("n_events", "n_events"),
                         ("ci_level", "ci_level"), ("se", "se"), ("std_error", "se"), ("statistic", "statistic"),
                         ("design_df", "design_df")):
            v = _num(row.get(src))
            if v is not None:
                item[dst] = v
        label = " ".join(x for x in ((row.get("effect_type") or "").strip(), (row.get("term") or "").strip(),
                                     (row.get("level") or "").strip(), (row.get("stratum") or "").strip()) if x and x != "NA")
        item["label"] = (label or name) + f" ({module})"
        items.append(item)
    return items, small, dropped


def load_run(spec: str, prefix: str = "", dua: bool = True) -> tuple[list[dict], dict, list[str]]:
    """-> (items for record, origin, notes).  Raises MedstatError when the run may not be recorded."""
    mpath = _manifest_of(spec)
    if mpath is None:
        raise MedstatError(f"not a medstat run: {spec}")
    manifest = json.loads(mpath.read_text(encoding="utf-8"))
    if "provenance" not in mpath.parts and manifest.get("effect_table") is not None:
        raise MedstatError("this file is the response envelope of a medstat run (a 20-row, 4-digit preview) and its "
                           "run directory is not on this machine; give the run directory or copy it here")
    outdir = mpath.parent.parent
    status = str(manifest.get("status") or "")
    run_id = str(manifest.get("run_id") or outdir.name)
    if status not in OK_STATUS or manifest.get("timed_out") or (manifest.get("exit_code") not in (0, None)):
        raise MedstatError(f"medstat run {run_id} is '{status or 'unknown'}'"
                           + (" (timed out)" if manifest.get("timed_out") else "")
                           + (f" (exit code {manifest.get('exit_code')})" if manifest.get("exit_code") not in (0, None) else "")
                           + ": nothing from it is recorded")
    digests = {str(o.get("path")).replace("\\", "/"): o.get("sha256") for o in manifest.get("outputs") or []}
    degenerate = manifest.get("degenerate_estimates") or []
    bad_keys = {json.dumps({k: str(v) for k, v in d.items() if k in ("analysis_id", "term", "level", "stratum")},
                           sort_keys=True) for d in degenerate if isinstance(d, dict)}
    items: list[dict] = []
    notes: list[str] = []
    small: list[str] = []
    dropped: list[str] = []
    module = str(manifest.get("module") or "medstat")
    seen: dict[str, int] = {}

    def is_degenerate(ident):
        return json.dumps(ident, sort_keys=True) in bad_keys

    read_any = False
    for rel, full in _tables(outdir, manifest):
        key = rel.replace("\\", "/")
        if not full.is_file():
            raise MedstatError(f"result table {rel} named by run {run_id} is missing")
        want = digests.get(key)
        if not want:
            raise MedstatError(f"run {run_id} has no digest for {rel}: the table cannot be verified")
        if _sha(full) != want:
            raise MedstatError(f"{rel} has changed since run {run_id} wrote it (digest mismatch): nothing is recorded")
        with io.open(full, encoding="utf-8-sig", newline="") as fh:
            reader = csv.DictReader(fh)
            header = list(reader.fieldnames or [])
            rows = list(reader)
        batch, cells, omitted = core_items(rel, header, rows, prefix=prefix, module=module, seen=seen,
                                           is_degenerate=is_degenerate)
        if batch is not None:
            read_any = True
            items.extend(batch)
            small.extend(cells)
            dropped.extend(omitted)
    if not read_any:
        raise MedstatError(f"run {run_id} has no result table with estimates (effect_table_schema: "
                           f"{manifest.get('effect_table_schema') or 'none'})")
    if dua and small:
        raise MedstatError(
            "this project is DUA-restricted and the run holds cells under 10, so none of it is recorded:\n  "
            + "\n  ".join(small[:12]) + (f"\n  … {len(small) - 12} more" if len(small) > 12 else "")
            + "\nSuppress or merge those cells in the analysis; brief(dua=false) is only for projects without restricted data.")
    if dropped:
        notes.append(f"left out {len(dropped)} degenerate row(s): " + "; ".join(dropped[:4]) + (" …" if len(dropped) > 4 else ""))
    if status == "review_required":
        qc = [str(q.get("id") or q.get("rule") or q)[:40] for q in (manifest.get("qc_triggered") or [])][:6]
        notes.append("medstat marked this run review_required" + (f" (QC: {', '.join(qc)})" if qc else ""))
    origin = {"how": f"medstat {module} run {run_id} ({status})", "file": str(outdir),
              "sha": hashlib.sha256(mpath.read_bytes()).hexdigest()[:12], "medstat_run": run_id}
    if manifest.get("engine_anchor_digest"):
        # which build of the engine produced these numbers: two versions of one value are only one series when
        # the engine did not change between them, and this is what lets a reader see whether it did
        origin["engine"] = str(manifest["engine_anchor_digest"])[:12]
    return items, origin, notes
