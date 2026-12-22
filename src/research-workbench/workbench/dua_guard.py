"""DUA / small-cell privacy guard.

Row-level IDs and unsuppressed counts 1..9 must never leave GT103.
Stdlib only; pandas is optional (only for suppress_df).
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path

FORBIDDEN_ID_COLS = {
    "subject_id", "hadm_id", "stay_id", "caregiver_id", "patientunitstayid",
    "op_id", "seqn", "spid", "participant_id", "person_id", "icustay_id",
}
COUNT_NAMES = {"n", "count", "events", "stays", "patients", "deaths", "cases", "controls", "missing_n"}
COUNT_SUFFIXES = ("_n", "_count", "_events", "_stays", "_patients")
MAX_BYTES = 5 * 1024 * 1024
SCAN_EXTS = {".csv", ".tsv", ".json", ".md"}
SUPPRESSED = "<10"


def is_count_col(name) -> bool:
    n = str(name).strip().lower()
    return n in COUNT_NAMES or n.startswith("n_") or n.endswith(COUNT_SUFFIXES)


def _small_int(val):
    """Return int if val is an int-like value in 1..9 (not bool), else None."""
    if isinstance(val, bool):
        return None
    if isinstance(val, int):
        return val if 1 <= val <= 9 else None
    if isinstance(val, float):
        return int(val) if math.isfinite(val) and val == int(val) and 1 <= val <= 9 else None
    if isinstance(val, str):
        s = val.strip()
        try:
            f = float(s)
        except ValueError:
            return None
        return int(f) if math.isfinite(f) and f == int(f) and 1 <= f <= 9 else None
    if hasattr(val, "item"):  # numpy scalars
        try:
            return _small_int(val.item())
        except Exception:
            return None
    return None


def suppress_count(val):
    """1..9 -> "<10"; 0, >=10, non-integer floats and non-numbers are returned unchanged."""
    if isinstance(val, bool):
        return val
    if isinstance(val, (int, float)) or hasattr(val, "item"):
        return SUPPRESSED if _small_int(val) is not None else val
    return val


def suppress_df(df, count_cols=None):
    """Return a copy of df with 1..9 replaced by "<10" in count columns only."""
    out = df.copy()
    cols = list(count_cols) if count_cols is not None else [c for c in out.columns if is_count_col(c)]
    for c in cols:
        if c in out.columns:
            out[c] = out[c].astype(object).map(suppress_count)
    return out


def _walk_json(obj, path, violations, file):
    if isinstance(obj, dict):
        for k, v in obj.items():
            if str(k).lower() in FORBIDDEN_ID_COLS:
                violations.append({"file": file, "type": "forbidden_id_key", "detail": f"{path}/{k}"})
            if is_count_col(k) and not isinstance(v, str) and _small_int(v) is not None:
                violations.append({"file": file, "type": "unsuppressed_small_cell", "detail": f"{path}/{k}={v}"})
            _walk_json(v, f"{path}/{k}", violations, file)
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            _walk_json(v, f"{path}[{i}]", violations, file)


def _scan_delimited(p: Path, rel: str, violations):
    delim = "\t" if p.suffix.lower() == ".tsv" else ","
    with open(p, newline="", encoding="utf-8-sig", errors="replace") as fh:
        reader = csv.reader(fh, delimiter=delim)
        header = next(reader, None)
        if not header:
            return
        for h in header:
            if h.strip().lower() in FORBIDDEN_ID_COLS:
                violations.append({"file": rel, "type": "forbidden_id_column", "detail": h})
        count_idx = [i for i, h in enumerate(header) if is_count_col(h)]
        hits = {}
        for ln, row in enumerate(reader, start=2):
            for i in count_idx:
                if i < len(row) and _small_int(row[i]) is not None:
                    hits.setdefault(header[i], []).append(ln)
        for col, lines in hits.items():
            violations.append({"file": rel, "type": "unsuppressed_small_cell",
                               "detail": f"column {col}: {len(lines)} value(s) in 1..9, first at line {lines[0]}"})


def scan_directory(path) -> dict:
    root = Path(path)
    violations: list[dict] = []
    scanned = 0
    if not root.exists():  # fail closed: a missing output dir must never read as "clean"
        return {"ok": False, "files_scanned": 0,
                "violations": [{"file": str(path), "type": "path_not_found", "detail": "path does not exist"}]}
    files = [root] if root.is_file() else sorted(q for q in root.rglob("*") if q.is_file())
    for p in files:
        if p.suffix.lower() not in SCAN_EXTS:
            continue
        rel = p.name if root.is_file() else p.relative_to(root).as_posix()
        scanned += 1
        if p.stat().st_size > MAX_BYTES:
            violations.append({"file": rel, "type": "file_too_large",
                               "detail": f"{p.stat().st_size} bytes > {MAX_BYTES}"})
            continue
        ext = p.suffix.lower()
        try:
            if ext in (".csv", ".tsv"):
                _scan_delimited(p, rel, violations)
            elif ext == ".json":
                _walk_json(json.loads(p.read_text(encoding="utf-8-sig")), "", violations, rel)
        except (json.JSONDecodeError, csv.Error, OSError) as e:
            violations.append({"file": rel, "type": "unreadable", "detail": str(e)})
    return {"ok": not violations, "files_scanned": scanned, "violations": violations}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="python -m workbench.dua_guard",
                                 description="DUA guard: block row-level IDs and unsuppressed small cells (1..9).")
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("check", help="scan a directory (.csv .tsv .json .md); exit 0 ok, 2 on violations")
    c.add_argument("dir")
    a = ap.parse_args(argv)
    res = scan_directory(a.dir)
    print(json.dumps(res, ensure_ascii=False, indent=2))
    return 0 if res["ok"] else 2


if __name__ == "__main__":
    sys.exit(main())
