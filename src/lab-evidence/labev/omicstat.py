"""Read verified omicstat outputs at source precision, locally or over SSH."""
from __future__ import annotations

import csv
import hashlib
import io
import json
import math
import os
import re
import shlex
import sqlite3
import subprocess
import tarfile
import threading
import time
from contextlib import closing
from contextvars import ContextVar
from pathlib import Path

from . import medstat

OK_STATUS = ("ready_for_manuscript_integration", "review_required", "completed")
# HOST: ssh target when omicstat runs on another machine; empty = its runs are on this one, under ROOT.
HOST = os.environ.get("LABEV_OMICSTAT_HOST") or ""
ROOT = (os.environ.get("LABEV_OMICSTAT_ROOT") or os.environ.get("OMICSTAT_RUNS_ROOT")
        or str(Path(__file__).resolve().parents[3] / "runs" / "omicstat"))
_SSH = ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=8"]
_LIMIT = 60 << 20
_FETCH_TIMEOUT = ContextVar("fetch_timeout", default=40)
_REQUIRED = {"feature_id", "log2fc", "pvalue", "padj"}
_COLUMNS = ("symbol", "feature_id", "base_mean", "log2fc", "log2fc_se", "stat", "pvalue", "padj",
            "n_group1", "n_group2")


class OmicstatError(ValueError):
    pass


_RESOLVER = """
import json, sqlite3
from pathlib import Path

try:
    if ref.startswith("/"):
        path = Path(ref)
        if path.is_dir():
            out, path = path, path / "provenance/publication_manifest.json"
        elif path.name == "publication_manifest.json":
            out = path.parent.parent
        else:
            raise ValueError("not an omicstat run: " + ref)   # a plain remote file: never shipped back here
    else:
        reg = Path(root) / "_registry"
        db = reg / "runs.sqlite3"
        row = None
        if db.is_file():
            try:
                with sqlite3.connect(db.as_uri() + "?mode=ro", uri=True) as conn:
                    row = conn.execute("SELECT outdir, manifest_path FROM runs WHERE run_id=?", (ref,)).fetchone()
            except sqlite3.Error:
                if not (reg / (ref + ".json")).is_file():
                    raise
        if not row:
            entry = json.loads((reg / (ref + ".json")).read_bytes())
            row = entry.get("outdir"), entry.get("manifest_path")
        out = Path(row[0]) if row[0] else Path(row[1]).parent.parent
        path = Path(row[1]) if row[1] else out / "provenance/publication_manifest.json"
        if not path.is_absolute():
            path = out / path
    if path.stat().st_size > 8 << 20:
        raise ValueError("manifest larger than 8 MB: " + str(path))
    print(json.dumps(dict(outdir=str(out), manifest=path.read_bytes().decode("utf-8"))))
except Exception as exc:
    print(json.dumps(dict(error=str(exc))))
"""


def _remote_resolve(host: str, ref: str) -> tuple[str, bytes]:
    """Resolve registry and manifest together, preserving even the line endings."""
    program = f"root, ref = {ROOT!a}, {ref!a}\n" + _RESOLVER
    try:
        proc = subprocess.run([*_SSH, host, "python3", "-"], input=program.encode(), capture_output=True, timeout=25)
        if proc.returncode:
            raise OmicstatError(proc.stderr.decode(errors="replace") or f"cannot resolve {ref}")
        reply = json.loads(proc.stdout)
        if "error" in reply:
            raise OmicstatError(reply["error"])
        return reply["outdir"], reply["manifest"].encode()
    except (OSError, subprocess.SubprocessError, json.JSONDecodeError, KeyError) as exc:
        raise OmicstatError(f"cannot resolve {ref}: {exc}") from exc


def _remote_fetch(host: str, outdir: str, rels: list[str]) -> dict[str, bytes]:
    """Bound the incoming archive before parsing it. Never extract to disk."""
    command = shlex.join(["tar", "-C", outdir, "-cf", "-", "--", *rels])
    try:
        with subprocess.Popen([*_SSH, host, command], stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                              stderr=subprocess.DEVNULL) as proc:
            timer = threading.Timer(_FETCH_TIMEOUT.get(), proc.kill)
            timer.start()
            try:
                data = proc.stdout.read(_LIMIT + 1)
                if len(data) > _LIMIT:
                    proc.kill()
                    raise OmicstatError("omicstat archive exceeds 60 MB")
                code = proc.wait()
            finally:
                timer.cancel()
        found = {}
        remaining = _LIMIT
        with tarfile.open(fileobj=io.BytesIO(data), mode="r:") as archive:
            for member in archive:
                if member.isfile() and member.name in rels:
                    remaining -= member.size
                    if remaining < 0:
                        raise OmicstatError("omicstat outputs exceed 60 MB")
                    found[member.name] = archive.extractfile(member).read()
        for rel in rels:
            if rel not in found:
                raise OmicstatError(f"missing result file {rel}")
        if code:
            raise OmicstatError(f"tar failed for {outdir} (exit {code})")
        return found
    except (OSError, tarfile.TarError) as exc:
        raise OmicstatError(f"cannot fetch {', '.join(rels)}: {exc}") from exc


def _local_run(s):
    """The folder of a run on this machine, from its run id (or omicstat:<run id>)."""
    ref = s.partition(":")[2].strip() if s.lower().startswith("omicstat:") else s
    if not medstat._UUID.fullmatch(ref):
        return None
    reg = Path(ROOT) / "_registry"
    row = None
    if (reg / "runs.sqlite3").is_file():
        try:
            with closing(sqlite3.connect((reg / "runs.sqlite3").resolve().as_uri() + "?mode=ro", uri=True)) as conn:
                row = conn.execute("SELECT outdir, manifest_path FROM runs WHERE run_id=?", (ref,)).fetchone()
        except sqlite3.Error:
            row = None
    if not row and (reg / f"{ref}.json").is_file():
        entry = json.loads((reg / f"{ref}.json").read_bytes())
        row = entry.get("outdir"), entry.get("manifest_path")
    if not row:
        return None
    return str(row[0] or Path(row[1]).parent.parent)


def _remote(s):
    if not HOST and not re.fullmatch(r"([\w][\w.@-]+):(/.*)", s):
        return None
    if s.lower().startswith("omicstat:"):
        ref = s.partition(":")[2].strip()
        return (HOST, ref) if medstat._UUID.fullmatch(ref) else None
    if medstat._UUID.fullmatch(s):
        if not (medstat.runs_root() / "_registry" / f"{s}.json").is_file():
            return HOST, s
    if s.startswith((ROOT.rstrip("/") + "/", "/tmp/")):
        return HOST, s
    match = re.fullmatch(r"([\w][\w.@-]+):(/.*)", s)
    if match and match[1].lower() != "medstat":
        return ((HOST or "gt103") if match[1] == "gt103" else match[1]), match[2]
    return None


def _manifest(spec):
    s = str(spec).strip().strip("'\"").strip()
    remote = _remote(s)
    host = None
    if remote:
        host, ref = remote
        outdir, raw = _remote_resolve(host, ref)
    else:
        path = Path((not HOST and _local_run(s)) or s)
        if s and path.is_dir():
            path /= medstat.MANIFEST_REL
        if path.name != "publication_manifest.json" or not path.is_file():
            raise OmicstatError(f"not an omicstat run: {spec}")
        outdir, raw = str(path.parent.parent), path.read_bytes()
    manifest = json.loads(raw)
    if not isinstance(manifest, dict) or not str(manifest.get("schema_version")).startswith("omicstat."):
        raise OmicstatError(f"not an omicstat run: {spec}")
    return host, outdir, raw, manifest


def is_run(spec: str) -> bool:
    try:
        _manifest(spec)
        return True
    except Exception:
        return False


def _gate(m, run_id):
    status = m.get("status")
    if status in OK_STATUS and not m.get("timed_out") and m.get("exit_code") in (0, None):
        return
    msg = f"omicstat run {run_id} is '{status}': nothing from it is recorded"
    if status == "needs_input":
        msg += (" — it was run without a study contract or with inputs missing: create one with "
                "omicstat_create_study_contract and rerun with omicstat_run(study_contract=...), "
                "or answer what omicstat_validate_publication asks")
    findings = (m.get("qc") or {}).get("findings") or []
    reasons = [f"{q.get('id')}: {q.get('message')}" for q in findings if isinstance(q, dict) and q.get("blocking")]
    if not reasons and (m.get("exit_code") not in (0, None) or m.get("timed_out")):
        # the engine itself stopped: its OS_* codes are the reason (an error line without a code is noise beside them)
        coded = [w for w in m.get("structured_warnings") or [] if isinstance(w, dict) and w.get("code") != "OS_ENGINE_WARNING"]
        reasons = [str(w.get("message") or w.get("code")) for w in coded]
        reasons = reasons or [("timed out" if m.get("timed_out") else f"exit code {m.get('exit_code')}")]
    if reasons:
        msg += "\n" + "\n".join(reasons[:3])
    raise OmicstatError(msg)


def _files(m, host, outdir, run_id, started):
    """Check the same bytes that will be parsed, including summary JSON."""
    outputs = {o["path"].replace("\\", "/"): o for o in m.get("outputs") or []}
    # omicstat always names its effect tables (an empty list when the module has none); its other CSVs are cell,
    # cluster or QC tables, so medstat's fallback of reading every CSV output does not apply here
    tables = [str(rel).replace("\\", "/") for rel in m.get("effect_table_sources") or []]
    results = [p for p, o in outputs.items() if p.startswith("results/") and p.endswith(".json")
               and (o.get("bytes") or 0) <= 1 << 20]
    rels = tables + results
    for rel in rels:
        if Path(rel).anchor or ".." in rel.split("/") or ":" in rel:
            raise OmicstatError(f"invalid result path {rel}")
        if not outputs.get(rel, {}).get("sha256"):
            raise OmicstatError(f"run {run_id} has no digest for {rel}: nothing is recorded")
    files = {}
    if host and rels:
        # Leave time for parsing even when the registry lookup was slow.
        token = _FETCH_TIMEOUT.set(min(40, max(0, 50 - (time.monotonic() - started))))
        try:
            files = _remote_fetch(host, outdir, rels)
        finally:
            _FETCH_TIMEOUT.reset(token)
    for rel in rels:
        if not host:
            path = Path(outdir) / rel
            if not path.resolve().is_relative_to(Path(outdir).resolve()):
                raise OmicstatError(f"invalid result path {rel}")
            files[rel] = path.read_bytes()
        if rel not in files:
            raise OmicstatError(f"missing result file {rel}")
        if hashlib.sha256(files[rel]).hexdigest() != outputs[rel]["sha256"]:
            raise OmicstatError(f"{rel} has changed since run {run_id} wrote it (digest mismatch): nothing is recorded")
    return tables, results, files, {rel: outputs[rel]["sha256"][:12] for rel in tables}


def _rank(entry):
    _, row = entry
    q, p, stat = (medstat._num(row.get(k)) for k in ("padj", "pvalue", "stat"))
    return (q is None, q, p is None, p, stat is None, -abs(stat or 0))


def _feature_item(rel, contrast, header, entries, limit, name, module, small):
    cols = [c for c in _COLUMNS if c in header]

    def first(key):
        return next((r[key].strip() for _, r in entries if (r.get(key) or "").strip()), "")

    method, shrink = first("method"), first("shrinkage")
    if shrink:
        method += f", {shrink} shrinkage"
    rows = []
    for ri, row in sorted(entries, key=_rank)[:limit]:
        for key in ("n_group1", "n_group2", "n_unweighted", "n_events"):
            cell = medstat._num(row.get(key))
            if cell is not None and 0 < cell < medstat.SMALL_CELL:
                small.append(f"{rel} row {ri}: {key} = {cell}")
        row["symbol"] = (row.get("symbol") or "").strip() or None
        row["feature_id"] = (row.get("feature_id") or "").strip()
        rows.append([row[c] if c in ("symbol", "feature_id") else medstat._num(row.get(c)) for c in cols])
    label = f"{contrast} · {method} ({module}; {len(rows)} of {len(entries)} features, smallest adjusted P first)"
    return {"name": name, "table": {"columns": cols, "rows": rows}, "label": label}


def _numbers(obj, path=""):
    if isinstance(obj, dict):
        for key, val in obj.items():
            if key == "version" or key.endswith("_version"):
                continue
            yield from _numbers(val, f"{path}.{key}" if path else key)
    elif type(obj) is int or (type(obj) is float and math.isfinite(obj)):
        yield path, obj


def load_run(spec: str, prefix: str = "", dua: bool = True) -> tuple[list[dict], dict, list[str]]:
    """Return record items, manifest provenance and exclusions for one verified run."""
    started = time.monotonic()
    try:
        host, outdir, raw, m = _manifest(spec)
        run_id = m.get("run_id") or Path(outdir).name
        _gate(m, run_id)
        tables, results, files, digests = _files(m, host, outdir, run_id, started)
        module, status = m.get("module") or "omicstat", m["status"]
        bad = {d["row"]: d.get("issue", "") for d in m.get("degenerate_estimates") or [] if "row" in d}
        items, notes, small, dropped = [], [], [], []
        groups, seen = [], {}

        def is_degenerate(ident):
            return f"{ident.get('analysis_id', '')} / {ident.get('term', '')}" in bad

        for rel in tables:
            reader = csv.DictReader(io.StringIO(files[rel].decode("utf-8-sig"), newline=""))
            header = list(reader.fieldnames or [])
            if m.get("effect_table_schema") == "feature-table" or _REQUIRED.issubset(header):
                by_contrast = {}
                for ri, row in enumerate(reader, 2):
                    contrast = (row.get("contrast") or "").strip()
                    by_contrast.setdefault(contrast, []).append((ri, row))
                for contrast, entries in by_contrast.items():
                    key = f"{rel} / contrast {contrast}"
                    if key in bad:
                        notes.append(f"left out contrast {contrast} of {rel}: {bad[key]}")
                    else:
                        groups.append((rel, contrast, header, entries))
            else:
                rows = list(reader)
                batch, cells, omitted = medstat.core_items(rel, header, rows, prefix=prefix, module=module,
                                                           seen=seen, is_degenerate=is_degenerate)
                if batch is not None:
                    items.extend(batch)
                    small.extend(cells)
                    dropped.extend(omitted)
                    for key in {"n_group1", "n_group2"}.intersection(header):
                        for ri, row in enumerate(rows, 2):
                            cell = medstat._num(row.get(key))
                            if cell is not None and 0 < cell < medstat.SMALL_CELL:
                                ident = {k: (row.get(k) or "").strip() for k in ("analysis_id", "term")}
                                if medstat._num(row.get("estimate")) is not None and not is_degenerate(ident):
                                    small.append(f"{rel} row {ri}: {key} = {cell}")

        for rel, contrast, header, entries in groups:
            limit = min(2000, max(200, 10000 // len(groups)))
            name = prefix + "features" + ("." + medstat._slug(contrast) if len(groups) > 1 else "")
            items.append(_feature_item(rel, contrast, header, entries, limit, name, module, small))
            if len(entries) > limit:
                notes.append(f"kept {limit} of {len(entries)} features of contrast {contrast} (smallest adjusted "
                             f"P first); the full table stays in run {run_id}: {rel} sha256 {digests[rel]}")
        for rel in results:
            if len(files[rel]) <= 1 << 20:
                for path, value in _numbers(json.loads(files[rel])):
                    items.append({"name": f"{prefix}{Path(rel).stem}.{path}", "value": value,
                                  "label": f"{path} ({module})"})
    except (OSError, csv.Error, UnicodeError, json.JSONDecodeError) as exc:
        raise OmicstatError(f"cannot read omicstat run {spec}: {exc}") from exc

    if dua and small:
        raise OmicstatError(
            "this project is DUA-restricted and the run holds cells under 10, so none of it is recorded:\n  "
            + "\n  ".join(small[:12]) + (f"\n  … {len(small) - 12} more" if len(small) > 12 else "")
            + "\nSuppress or merge those cells in the analysis; brief(dua=false) is only for projects without restricted data.")
    if not items:
        raise OmicstatError(f"run {run_id} has no result table or results summary with numbers "
                            f"(effect_table_schema: {m.get('effect_table_schema') or 'none'})")
    if dropped:
        notes.append(f"left out {len(dropped)} degenerate row(s): " + "; ".join(dropped[:4]) + (" …" if len(dropped) > 4 else ""))
    if status == "review_required":
        ids = [str(q.get("id") if isinstance(q, dict) else q) for q in m.get("qc_triggered") or []]
        notes.append("omicstat marked this run review_required" + (f" (QC: {', '.join(ids)})" if ids else ""))
    warnings = m.get("engine_warnings") or []
    if warnings:
        parts = [str(w.get("code") or w.get("message")) if isinstance(w, dict) else str(w) for w in warnings[:3]]
        notes.append("engine warnings: " + "; ".join(parts))
    origin = {"how": f"omicstat {module} run {run_id} ({status})", "file": f"{host}:{outdir}" if host else str(spec),
              "sha": hashlib.sha256(raw).hexdigest()[:12], "omicstat_run": run_id}
    if m.get("engine_anchor_digest"):
        origin["engine"] = m["engine_anchor_digest"][:12]
    return items, origin, notes
