"""ev.py — let an analysis script hand its results to lab-evidence without anyone retyping a number.

Copy this one file next to the script (no dependencies), then:

    import ev
    ev.uses("data/cohort.parquet")                       # optional: hash the inputs
    ev.put("n_total", 5198, label="participants analysed")
    ev.put("or_main", 1.2893, ci=(1.1502, 1.4453), p=1.3e-5, n=5198,
           label="odds ratio per hour less sleep, model 2")
    ev.table("table1", summary_df, label="baseline characteristics")   # DataFrame, list of dicts, or rows
    ev.fig("fig2", "out/fig2.png", label="dose-response curve")
    ev.text("model2_covariates", "age, sex, BMI, smoking")

When the script exits, everything is written to ./evidence.json (or ev.save("path.json")) together with where it
came from: script and its hash, arguments, host, git commit, package versions, input hashes, timing.
Then, in the session:  record(file="evidence.json")  — or  record(file="host:/path/evidence.json")  over ssh.
"""
from __future__ import annotations

import atexit
import datetime as _dt
import hashlib
import json
import math
import os
import platform
import socket
import subprocess
import sys
import time

_values: dict[str, dict] = {}
_inputs: list[dict] = []
_started = time.time()
_saved_to: str | None = None
_dirty = False


def _sha(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def _num(x):
    """Plain float/int out of numpy / pandas scalars; None for missing or non-finite."""
    if x is None:
        return None
    if hasattr(x, "item"):
        try:
            x = x.item()
        except (ValueError, TypeError):
            pass
    if isinstance(x, bool):
        return x
    if isinstance(x, (int, float)):
        return x if math.isfinite(x) else None
    try:
        f = float(x)
    except (TypeError, ValueError):
        return None
    return f if math.isfinite(f) else None


_panel = ""


def panel(name: str = ""):
    """Everything recorded from here on belongs to this figure panel (e.g. ev.panel("Fig2B")); ev.panel() ends it."""
    global _panel
    _panel = str(name or "")


def put(name: str, value, ci=None, p=None, n=None, unit: str = "", label: str = "", digits: int | None = None, **extra):
    """Record one number. ci=(low, high). Any further keyword (se=…, sd=…, i2=…, padj=…) is kept alongside;
    setting="mito<10%" marks one setting of a robustness sweep (pass sweep="…" to record())."""
    global _dirty
    item: dict = {"name": str(name), "value": _num(value)}
    for tag in ("panel", "sweep", "setting"):
        if isinstance(extra.get(tag), str):
            item[tag] = extra.pop(tag)
    if _panel and "panel" not in item:
        item["panel"] = _panel
    if item["value"] is None:
        raise ValueError(f"ev.put({name!r}): value is missing or not finite")
    if ci is not None:
        lo, hi = _num(ci[0]), _num(ci[1])
        if lo is not None and hi is not None:
            item["ci"] = [lo, hi]
    for key, val in (("p", p), ("n", n)):
        if _num(val) is not None:
            item[key] = _num(val)
    if unit:
        item["unit"] = unit
    if label:
        item["label"] = label
    if digits is not None:
        item["digits"] = int(digits)
    for key, val in extra.items():
        if _num(val) is not None:
            item[key] = _num(val)
    _values[item["name"]] = item
    _dirty = True
    return value


def text(name: str, value: str, label: str = ""):
    """Record a short piece of text that must be reused word for word (a model specification, a definition)."""
    global _dirty
    _values[str(name)] = {"name": str(name), "text": str(value), **({"label": label} if label else {})}
    _dirty = True


def table(name: str, data, label: str = ""):
    """Record a summary table: a pandas DataFrame, a list of dicts, or a list of rows whose first row is the header."""
    global _dirty
    if hasattr(data, "to_dict") and hasattr(data, "columns"):
        frame = data.reset_index() if getattr(data.index, "name", None) or not _plain_index(data) else data
        cols = [str(c) for c in frame.columns]
        rows = frame.values.tolist()
    elif data and isinstance(data[0], dict):
        cols = list(dict.fromkeys(k for row in data for k in row))
        rows = [[row.get(c) for c in cols] for row in data]
    else:
        cols, rows = [str(c) for c in data[0]], [list(r) for r in data[1:]]
    clean = [[(_num(c) if not isinstance(c, str) else c) if c is not None else None for c in row] for row in rows]
    if len(clean) > 2000:
        raise ValueError("ev.table: record a summary table, not row-level data")
    _values[str(name)] = {"name": str(name), "table": {"columns": cols, "rows": clean}, **({"label": label} if label else {})}
    _dirty = True


def _plain_index(frame) -> bool:
    try:
        return list(frame.index) == list(range(len(frame)))
    except Exception:
        return True


def fig(name: str, path: str, label: str = "", panel: str = ""):
    """Record a figure or any output file by its content hash (SHA-256), so stale copies can be recognised later."""
    global _dirty
    _values[str(name)] = {"name": str(name), "file": os.path.abspath(path), "sha": _sha(path),
                          **({"label": label} if label else {}),
                          **({"panel": panel or _panel} if (panel or _panel) else {})}
    _dirty = True


def uses(path: str):
    """Declare an input file; its hash goes into the origin of everything recorded."""
    _inputs.append({"path": os.path.abspath(path), "sha": _sha(path)[:16], "bytes": os.path.getsize(path)})
    return path


def _git(folder: str) -> str:
    try:
        head = subprocess.run(["git", "-C", folder, "rev-parse", "--short=12", "HEAD"], capture_output=True, text=True,
                              timeout=5, stdin=subprocess.DEVNULL)
        if head.returncode != 0:
            return ""
        dirty = subprocess.run(["git", "-C", folder, "status", "--porcelain"], capture_output=True, text=True,
                               timeout=5, stdin=subprocess.DEVNULL)
        return head.stdout.strip() + ("*" if dirty.stdout.strip() else "")
    except (OSError, subprocess.SubprocessError):
        return ""


def _origin() -> dict:
    script = os.path.abspath(sys.argv[0]) if sys.argv and sys.argv[0] and os.path.isfile(sys.argv[0]) else ""
    out: dict = {"host": socket.gethostname(), "python": platform.python_version(), "cwd": os.getcwd(),
                 "started": _dt.datetime.fromtimestamp(_started, _dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
                 "seconds": round(time.time() - _started, 1)}
    if script:
        out.update(script=script, script_sha=_sha(script)[:12], argv=sys.argv[1:])
        commit = _git(os.path.dirname(script))
        if commit:
            out["git"] = commit
    pk = {}
    for mod in ("numpy", "pandas", "scipy", "statsmodels", "sklearn", "lifelines", "pingouin", "xgboost", "lightgbm"):
        m = sys.modules.get(mod)
        if m is not None and getattr(m, "__version__", None):
            pk[mod] = m.__version__
    if pk:
        out["packages"] = pk
    if _inputs:
        out["inputs"] = _inputs
    return out


def save(path: str | None = None) -> str:
    """Write evidence.json now (it is also written automatically when the script ends)."""
    global _saved_to, _dirty
    path = path or os.environ.get("EVIDENCE_OUT") or _saved_to or "evidence.json"
    folder = os.path.dirname(os.path.abspath(path))
    os.makedirs(folder, exist_ok=True)
    data = json.dumps({"labev": 1, "origin": _origin(), "values": list(_values.values())}, ensure_ascii=False, indent=1)
    tmp = f"{path}.{os.getpid()}.tmp"        # written whole, then swapped in: a reader never sees half a file
    with open(tmp, "w", encoding="utf-8", newline="\n") as f:
        f.write(data)
        f.flush()
        os.fsync(f.fileno())
    os.replace(tmp, path)
    _saved_to, _dirty = path, False
    return os.path.abspath(path)


@atexit.register
def _autosave():
    if _values and _dirty:
        try:
            sys.stderr.write(f"[ev] {len(_values)} values -> {save()}\n")
        except OSError as exc:
            sys.stderr.write(f"[ev] could not write evidence.json: {exc}\n")
