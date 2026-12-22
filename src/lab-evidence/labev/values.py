"""Recorded values: take whatever shape results come in, version them, recompute what depends on them,
and say which drafts now hold an old number.
"""
from __future__ import annotations

import csv
import io
import json
import math
import re
import subprocess
from dataclasses import dataclass
from pathlib import Path

from . import calc, numbers
from .store import HOME, Store, ago, sha256_file

EST_KEYS = ["estimate", "est", "value", "coef", "coefficient", "beta", "b", "or", "aor", "hr", "ahr", "rr", "arr",
            "irr", "pr", "smd", "md", "mean", "median", "auc", "r", "rho", "effect", "effect_size", "point_estimate",
            "odds_ratio", "hazard_ratio", "risk_ratio", "rate_ratio", "prevalence", "proportion", "pct", "percent",
            "diff", "difference", "exp(coef)", "exp(b)", "statistic"]
LO_KEYS = ["lo", "low", "lower", "lcl", "lci", "ci_low", "ci_lower", "ci_lo", "ci_l", "conf.low", "conf_low",
           "lower_ci", "lower95", "l95", "lower_95", "ci95_low", "ci.lower", "lower_.95", "2.5_%", "2.5%", "q2.5",
           "lb", "ci_lb", "llci", "ci_lower_95", "lower_bound", "cil"]
HI_KEYS = ["hi", "high", "upper", "ucl", "uci", "ci_high", "ci_upper", "ci_hi", "ci_u", "conf.high", "conf_high",
           "upper_ci", "upper95", "u95", "upper_95", "ci95_high", "ci.upper", "upper_.95", "97.5_%", "97.5%", "q97.5",
           "ub", "ci_ub", "ulci", "ci_upper_95", "upper_bound", "ciu"]
P_KEYS = ["p", "p_value", "pvalue", "p.value", "pval", "p_val", "p-value", "pr(>|z|)", "pr(>|t|)", "pr(>chisq)"]
# a P after multiple-testing correction is a different quantity from the raw P: it is kept as its own facet "q"
Q_KEYS = ["q", "q_value", "qvalue", "q.value", "q-value", "fdr", "padj", "p_adj", "p.adj", "p_adjusted", "adj_p",
          "adj.p.val", "adj_p_val", "p_fdr", "fdr_p", "adjusted_p", "p.adjust", "p_bh", "bh"]
N_KEYS = ["n", "nobs", "n_obs", "n_unweighted"]
CI_KEYS = ["ci", "ci95", "ci_95", "conf_int", "confint", "interval", "95%_ci", "95%ci"]
LABEL_KEYS = ["label", "desc", "description", "meaning", "what"]
ROW_KEYS = ["term", "name", "variable", "var", "label", "outcome", "exposure", "group", "level", "model", "subgroup",
            "stratum", "category", "contrast", "parameter", "feature", "id", "key", "analysis"]
CODE_EXT = {".py", ".r", ".ipynb", ".do", ".sas", ".sql", ".sh", ".jl", ".qmd", ".rmd", ".m", ".ps1"}
IMG_EXT = {".png", ".jpg", ".jpeg", ".tif", ".tiff", ".gif", ".bmp", ".webp", ".svg", ".pdf", ".eps"}


def nkey(k) -> str:
    return re.sub(r"\s+", "_", str(k).strip().lower())


def slug(s) -> str:
    s = re.sub(r"[^\w.\-]+", "_", str(s).strip(), flags=re.UNICODE).strip("_.")
    return s[:80] or "x"


def _isnum(x) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x)


def to_num(s):
    """'5,321' / '1.32' / ' .05 ' -> number; anything else is returned unchanged."""
    if _isnum(s):
        return s
    if isinstance(s, str):
        t = s.strip().replace("−", "-")
        if re.fullmatch(r"-?(?:\d{1,3}(?:,\d{3})+|\d+)?(?:\.\d+)?(?:[eE][-+]?\d+)?", t) and re.search(r"\d", t):
            try:
                return float(t.replace(",", "")) if any(c in t for c in ".eE") else int(t.replace(",", ""))
            except ValueError:
                return s
    return s


def _first(d: dict, keys: list[str]):
    for k in keys:
        if k in d and d[k] is not None and d[k] != "":
            return k, d[k]
    return None, None


def _pair(x):
    if isinstance(x, dict):
        d = {nkey(k): v for k, v in x.items()}
        _, lo = _first(d, LO_KEYS)
        _, hi = _first(d, HI_KEYS)
        return to_num(lo), to_num(hi)
    if isinstance(x, (list, tuple)) and len(x) == 2:
        return to_num(x[0]), to_num(x[1])
    if isinstance(x, str):
        nums = numbers.plain_numbers(x.replace("–", " ").replace("—", " ").replace(" to ", " "))
        if len(nums) == 2:
            return nums[0], nums[1]
    return None, None


def normalize(item: dict) -> dict:
    """One value as the caller wrote it -> the row we store. Raises ValueError with a usable message."""
    if not isinstance(item, dict):
        raise ValueError("each value is an object like {name, value, ci:[lo,hi], p, n, unit, label}")
    d = {nkey(k): v for k, v in item.items()}
    name = d.pop("name", None)
    if name is None or str(name).strip() == "":
        raise ValueError("a value needs a name")
    name = re.sub(r"\s+", "_", str(name).strip())[:120]
    out: dict = {"name": name, "kind": "num", "extra": {}, "num": None, "lo": None, "hi": None, "p": None, "n": None}
    _, label = _first(d, LABEL_KEYS)
    out["label"] = str(label) if label else ""
    out["unit"] = str(d.get("unit") or d.get("units") or "")
    if _isnum(d.get("digits")):
        out["extra"]["digits"] = int(d["digits"])
    if isinstance(d.get("origin"), (dict, str, list)):
        out["origin_in"] = d["origin"]
    for tagk in ("panel", "sweep", "setting"):
        if d.get(tagk) not in (None, ""):
            out[tagk] = str(d[tagk]).strip()
    used = set(LABEL_KEYS) | {"unit", "units", "digits", "origin", "panel", "sweep", "setting"}

    _, formula = _first(d, ["formula", "expr", "expression", "calc"])
    if formula:
        out["formula"] = str(formula)
        return out
    _, table = _first(d, ["table"])
    if table is not None:
        out["kind"], out["body"] = "table", as_table(table)
        return out
    _, fpath = _first(d, ["file", "path", "figure", "fig", "image"])
    if fpath:
        out["kind"], out["body"] = "file", file_body(str(fpath), d.get("sha"))
        return out
    if "text" in d and d["text"] not in (None, ""):
        out["kind"], out["body"] = "text", str(d["text"])
        return out

    ek, est = _first(d, EST_KEYS)
    used.add(ek)
    est = to_num(est)
    if isinstance(est, (list, tuple)) and len(est) == 3 and all(_isnum(to_num(x)) for x in est):
        est, out["lo"], out["hi"] = (to_num(x) for x in est)
    elif isinstance(est, str):
        nums = numbers.plain_numbers(est)
        if len(nums) == 3 and min(nums[1], nums[2]) <= nums[0] <= max(nums[1], nums[2]):
            est, out["lo"], out["hi"] = nums[0], min(nums[1:]), max(nums[1:])
        elif len(nums) == 1 and re.fullmatch(r"[\s\d.,%+\-−eE]+", est):
            if est.strip().endswith("%") and not out["unit"]:
                out["unit"] = "%"
            est = nums[0]
        else:
            out["kind"], out["body"] = "text", est
            return out
    if not _isnum(est):
        raise ValueError(f"'{name}': no numeric value (give value=…, or text=…, table=…, file=…, formula=…)")
    out["num"] = est
    ck, ci = _first(d, CI_KEYS)
    used.add(ck)
    if ci is not None:
        out["lo"], out["hi"] = _pair(ci)
    for facet, keys in (("lo", LO_KEYS), ("hi", HI_KEYS), ("p", P_KEYS), ("n", N_KEYS)):
        k, v = _first(d, keys)
        used.add(k)
        if v is None:
            continue
        v2 = to_num(v)
        if _isnum(v2):
            out[facet] = v2
        elif facet == "p" and isinstance(v, str):
            out["extra"]["p_text"] = v.strip()
    if _isnum(out["lo"]) and _isnum(out["hi"]) and out["lo"] > out["hi"]:
        out["lo"], out["hi"] = out["hi"], out["lo"]
    for facet in ("lo", "hi"):
        if not _isnum(out[facet]):
            out[facet] = None
    extra_in = d.get("extra") if isinstance(d.get("extra"), dict) else {}
    used.add("extra")
    qk, qv = _first({**{nkey(k): v for k, v in extra_in.items()}, **d}, Q_KEYS)
    if qk is not None and _isnum(to_num(qv)):
        out["extra"]["q"] = to_num(qv)
    for k, v in list(d.items()) + list(extra_in.items()):
        if k in used or k == "name" or nkey(k) in Q_KEYS:
            continue
        v2 = to_num(v)
        if _isnum(v2):
            out["extra"][nkey(k)] = v2
    return out


def as_table(t) -> dict:
    if isinstance(t, dict) and "columns" in t and "rows" in t:
        cols, rows = [str(c) for c in t["columns"]], [list(r) for r in t["rows"]]
    elif isinstance(t, list) and t and all(isinstance(r, dict) for r in t):
        cols = list(dict.fromkeys(k for r in t for k in r))
        rows = [[r.get(c) for c in cols] for r in t]
    elif isinstance(t, list) and t and all(isinstance(r, (list, tuple)) for r in t):
        cols, rows = [str(c) for c in t[0]], [list(r) for r in t[1:]]
    else:
        raise ValueError("table must be {columns, rows}, a list of row objects, or a list of rows with a header row")
    if len(rows) > 2000 or len(cols) > 80:
        raise ValueError(f"table is {len(rows)}x{len(cols)}; record a summary table, not row-level data")
    rows = [[to_num(c) if not isinstance(c, (dict, list)) else json.dumps(c) for c in r] for r in rows]
    return {"columns": cols, "rows": rows}


def dhash(blob: bytes) -> str | None:
    """64-bit difference hash: survives re-encoding and resizing of the same picture."""
    try:
        from PIL import Image

        im = Image.open(io.BytesIO(blob)).convert("L").resize((9, 8))
        px = list(im.getdata())
        bits = 0
        for r in range(8):
            for c in range(8):
                bits = (bits << 1) | (1 if px[r * 9 + c] > px[r * 9 + c + 1] else 0)
        return f"{bits:016x}"
    except Exception:
        return None


def file_body(path: str, sha: str | None = None) -> dict:
    p = Path(path)
    if p.is_file():
        blob = p.read_bytes()
        import hashlib

        return {"path": str(p), "sha": hashlib.sha256(blob).hexdigest(), "bytes": len(blob),
                "dhash": dhash(blob) if p.suffix.lower() in IMG_EXT - {".pdf", ".svg", ".eps"} else None}
    if sha:
        return {"path": path, "sha": str(sha), "bytes": None, "dhash": None}
    raise ValueError(f"file not found: {path} (for a file on another machine pass its sha too)")


# ---------------------------------------------------------------- harvesting result files
def as_estimate(d: dict) -> dict | None:
    k = {nkey(a): b for a, b in d.items()}
    ek, est = _first(k, EST_KEYS)
    if ek is None or not _isnum(to_num(est)):
        return None
    has_ci = _first(k, CI_KEYS)[0] or (_first(k, LO_KEYS)[0] and _first(k, HI_KEYS)[0])
    has_p = _first(k, P_KEYS)[0]
    if not (has_ci or has_p or "se" in k or "std_error" in k or "std.error" in k):
        return None
    if any(isinstance(v, (dict, list)) and nkey(a) not in CI_KEYS for a, v in d.items()):
        return None
    out = {a: b for a, b in k.items() if not isinstance(b, (dict, list)) or a in CI_KEYS}
    out["value"] = est
    if ek != "value":
        out.pop(ek, None)
    return out


def harvest_json(obj, prefix: str = "") -> tuple[list[dict], list[str]]:
    out: list[dict] = []
    skipped: list[str] = []

    def walk(x, path):
        if isinstance(x, bool) or x is None or isinstance(x, str):
            return
        if isinstance(x, (int, float)):
            if math.isfinite(x) and path:
                out.append({"name": path, "value": x})
            return
        if isinstance(x, dict):
            est = as_estimate(x)
            if est and path:
                est["name"] = path
                out.append(est)
                return
            for k, v in x.items():
                walk(v, f"{path}.{slug(k)}" if path else slug(k))
            return
        if isinstance(x, list) and x:
            if all(isinstance(i, dict) for i in x):
                if len(x) > 400:
                    skipped.append(f"{path} ({len(x)} rows)")
                    return
                keyf = next((k for k in x[0] if nkey(k) in ROW_KEYS
                             and all(isinstance(r.get(k), (str, int)) and not isinstance(r.get(k), bool) for r in x)
                             and len({str(r.get(k)) for r in x}) == len(x)), None)
                for i, row in enumerate(x):
                    key = slug(row[keyf]) if keyf else str(i)
                    walk({a: b for a, b in row.items() if a != keyf}, f"{path}.{key}" if path else key)
            elif all(_isnum(i) for i in x):
                if len(x) <= 12:
                    for i, v in enumerate(x):
                        walk(v, f"{path}.{i}")
                else:
                    skipped.append(f"{path} (array of {len(x)})")

    walk(obj, prefix.rstrip("."))
    return out, skipped


def harvest_table(columns: list, rows: list[list], name: str, prefix: str = "") -> list[dict]:
    cols = [nkey(c) for c in columns]
    rows = [[to_num(c) for c in r] + [None] * (len(cols) - len(r)) for r in rows if any(str(c).strip() for c in r)]

    def col(keys):
        return next((i for i, c in enumerate(cols) if c in keys), None)

    est_i, lo_i, hi_i, p_i = col(EST_KEYS), col(LO_KEYS), col(HI_KEYS), col(P_KEYS)
    key_is = [i for i, c in enumerate(cols) if rows and
              sum(isinstance(r[i], str) and bool(r[i].strip()) for r in rows) >= 0.8 * len(rows)]
    tidy = est_i is not None and key_is and (p_i is not None or (lo_i is not None and hi_i is not None))
    if not tidy or len(rows) > 400:
        return [{"name": prefix + name, "table": {"columns": [str(c) for c in columns], "rows": rows}}]
    items, seen = [], {}
    for r in rows:
        if not _isnum(r[est_i]):
            continue
        key = ".".join(slug(r[i]) for i in key_is[:3] if str(r[i]).strip())
        seen[key] = seen.get(key, 0) + 1
        if seen[key] > 1:
            key = f"{key}.{seen[key]}"
        item = {"name": prefix + key, "value": r[est_i]}
        for i, c in enumerate(cols):
            if i != est_i and i not in key_is and _isnum(r[i]):
                item[c] = r[i]
        items.append(item)
    return items


def pull_remote(spec: str) -> Path:
    """host:path -> local temp copy (one file, read over ssh)."""
    host, _, rpath = spec.partition(":")
    # stdin is closed on purpose: under MCP the server's stdin is the protocol stream and a child must not read it
    res = subprocess.run(["ssh", "-n", "-o", "BatchMode=yes", "-o", "ConnectTimeout=8", host, "cat", "--", rpath],
                         capture_output=True, timeout=45, stdin=subprocess.DEVNULL)
    if res.returncode != 0:
        raise ValueError(f"ssh {host} could not read {rpath}: {res.stderr.decode('utf-8', 'replace').strip()[:200]}")
    if len(res.stdout) > 30 << 20:
        raise ValueError("remote file is over 30 MB; record a summary instead")
    tmp = HOME / "tmp"
    tmp.mkdir(parents=True, exist_ok=True)
    local = tmp / (re.sub(r"[^\w.-]+", "_", f"{host}_{rpath}")[-120:])
    local.write_bytes(res.stdout)
    return local


def is_remote(spec: str) -> bool:
    return bool(re.match(r"^[A-Za-z0-9_.@-]{2,}:[^\\]", spec)) and not re.match(r"^[A-Za-z]:[\\/]", spec)


def load_file(spec: str, prefix: str = "", name: str = "") -> tuple[list[dict], dict, list[str]]:
    """A results file -> (items, origin, notes). JSON is flattened to dotted names; tidy CSVs become one value per
    row; other tables are kept whole; anything else is recorded as a file (hash)."""
    spec = spec.strip().strip('"')
    shown = spec
    path = pull_remote(spec) if is_remote(spec) else Path(spec)
    if not path.is_file():
        raise ValueError(f"file not found: {spec}")
    sha = sha256_file(path)
    origin = {"file": shown, "sha": sha[:12]}
    ext = Path(spec.rpartition(":")[2] if is_remote(spec) else spec).suffix.lower()
    stem = name or slug(Path(spec.rpartition(":")[2] if is_remote(spec) else spec).stem)
    notes: list[str] = []
    if ext == ".json":
        obj = json.loads(path.read_text(encoding="utf-8-sig"))
        if isinstance(obj, dict) and str(obj.get("schema_version", "")).startswith("medstat."):
            raise ValueError("this is a medstat manifest or response envelope: its effect_table is a 20-row preview rounded "
                             "to 4 digits. Record the run itself — record(file='<run directory or run id>') reads the full tables.")
        if isinstance(obj, dict) and "labev" in obj and isinstance(obj.get("values"), list):
            origin = {**(obj.get("origin") or {}), "file": shown, "sha": sha[:12]}
            items = []
            for it in obj["values"]:
                it = dict(it)
                it["name"] = prefix + str(it.get("name", ""))
                items.append(it)
            return items, origin, notes
        items, skipped = harvest_json(obj, prefix)
        if skipped:
            notes.append("skipped bulk arrays: " + ", ".join(skipped[:6]))
        if len(items) > 3000:
            raise ValueError(f"{len(items)} values in this file; pass a narrower file or a prefix per section")
        return items, origin, notes
    if ext in (".csv", ".tsv", ".tab"):
        from .textio import read_text_file

        text = read_text_file(path)
        try:
            dialect = csv.Sniffer().sniff(text[:4096], delimiters=",\t;|")
        except csv.Error:
            dialect = csv.excel_tab if ext != ".csv" else csv.excel
        table = [r for r in csv.reader(io.StringIO(text), dialect) if r]
        if len(table) < 2:
            raise ValueError("table file has no data rows")
        return harvest_table(table[0], table[1:], stem, prefix), origin, notes
    if ext in (".xlsx", ".xlsm"):
        from openpyxl import load_workbook

        wb = load_workbook(str(path), read_only=True, data_only=True)
        try:        # a read-only workbook keeps the file open until it is closed
            ws = wb.worksheets[0]
            table = [[("" if c is None else c) for c in row] for row in ws.iter_rows(values_only=True)]
            table = [r for r in table if any(str(c).strip() for c in r)]
            if len(wb.worksheets) > 1:
                notes.append(f"read sheet '{ws.title}' only ({len(wb.worksheets)} sheets)")
        finally:
            wb.close()
        if len(table) < 2:
            raise ValueError("sheet has no data rows")
        return harvest_table(table[0], table[1:], stem, prefix), origin, notes
    return [{"name": prefix + stem, "file": str(path) if not is_remote(spec) else shown, "sha": sha}], origin, notes


def make_origin(origin) -> dict:
    """Free text, a path, a list of paths, or a dict -> origin dict; local files are hashed."""
    if not origin:
        return {}
    if isinstance(origin, dict):
        out = dict(origin)
        for k in ("script", "file", "data"):
            v = out.get(k)
            if isinstance(v, str) and Path(v).is_file() and not out.get(f"{k}_sha" if k != "file" else "sha"):
                out[f"{k}_sha" if k != "file" else "sha"] = sha256_file(v)[:12]
        return out
    parts = origin if isinstance(origin, (list, tuple)) else [origin]
    out: dict = {}
    for part in parts:
        s = str(part).strip()
        p = Path(s.strip('"'))
        is_file = False
        try:
            is_file = len(s) < 400 and p.is_file()
        except OSError:
            pass
        if is_file and p.suffix.lower() in CODE_EXT and "script" not in out:
            out["script"], out["script_sha"] = str(p), sha256_file(p)[:12]
        elif is_file:
            out.setdefault("inputs", []).append({"path": str(p), "sha": sha256_file(p)[:12]})
        elif s:
            out["how"] = (out.get("how", "") + " " + s).strip()
    return out


def origin_str(o: dict) -> str:
    if not o:
        return ""
    bits = []
    if o.get("script"):
        bits.append(f"{Path(str(o['script'])).name}@{str(o.get('script_sha', ''))[:8]}".rstrip("@"))
    if o.get("file"):
        bits.append(f"{Path(str(o['file']).rpartition(':')[2]).name}@{str(o.get('sha', ''))[:8]}".rstrip("@"))
    if o.get("host"):
        bits.append(str(o["host"]))
    if o.get("git"):
        bits.append(f"git {str(o['git'])[:9]}")
    if o.get("how"):
        bits.append(str(o["how"])[:70])
    return " · ".join(bits)


# ---------------------------------------------------------------- formatting
def auto_digits(x: float) -> int:
    a = abs(x)
    if float(x).is_integer() and a < 1e15:
        return 0
    if a >= 100:
        return 1
    if a >= 0.1:
        return 2
    if a >= 0.001:
        return 3
    return -1


def fmt_num(x, digits: int | None = None) -> str:
    if x is None:
        return "—"
    if not _isnum(x):
        return str(x)
    d = auto_digits(x) if digits is None else digits
    if d < 0:
        return f"{x:.2g}"
    return f"{x:,.{d}f}"


def fmt_p(p) -> str:
    if p is None:
        return ""
    if p < 0.001:
        return "P<0.001"
    if p < 0.01 or 0.045 <= p < 0.055:
        return f"P={p:.3f}"
    return f"P={p:.2f}"


def fmt_value(v: dict, raw: bool = False) -> str:
    kind = v.get("kind")
    if kind == "text":
        return '"' + str(v.get("body") or "")[:300] + '"'
    if kind == "table":
        b = v.get("body") or {}
        return f"table {len(b.get('rows', []))}×{len(b.get('columns', []))} [{', '.join(map(str, b.get('columns', [])[:6]))}…]"
    if kind == "file":
        b = v.get("body") or {}
        return f"file {Path(str(b.get('path', ''))).name} sha {str(b.get('sha', ''))[:10]}"
    digits = (v.get("extra") or {}).get("digits")
    x = v.get("num")
    if digits is None and x is not None and v.get("lo") is not None:
        digits = max(auto_digits(x), 2 if abs(x) < 100 else 1)
    s = fmt_num(x, digits)
    if v.get("lo") is not None and v.get("hi") is not None:
        sep = " to " if v["lo"] < 0 or v["hi"] < 0 else "–"
        s += f" ({fmt_num(v['lo'], digits)}{sep}{fmt_num(v['hi'], digits)})"
    if v.get("unit"):
        s += v["unit"] if v["unit"] in ("%", "‰") else f" {v['unit']}"
    if v.get("p") is not None:
        s += f", {fmt_p(v['p'])}"
    elif (v.get("extra") or {}).get("p_text"):
        s += f", P{v['extra']['p_text']}"
    if v.get("n") is not None:
        s += f", n={fmt_num(v['n'], 0 if float(v['n']).is_integer() else None)}"
    if raw:
        bits = [f"{x:.7g}" if x is not None else ""]
        if v.get("lo") is not None:
            bits.append(f"{v['lo']:.7g}–{v['hi']:.7g}")
        if v.get("p") is not None:
            bits.append(f"p={v['p']:.3g}")
        rawtxt = ", ".join(b for b in bits if b)
        if x is not None and (fmt_num(x, digits).replace(",", "") != f"{x:.7g}" or v.get("p") is not None):
            s += f"  [raw {rawtxt}]"
    return s


def line(v: dict, raw: bool = True, tail: bool = True) -> str:
    s = f"{v['name']} = {fmt_value(v, raw)}"
    extras = {k: x for k, x in (v.get("extra") or {}).items() if k not in ("digits", "deps", "p_text") and _isnum(x)}
    if extras:
        s += "  {" + ", ".join(f"{k}={x:.3g}" if k == "q" else f"{k}={fmt_num(x)}" for k, x in list(extras.items())[:6]) + "}"
    if v.get("label"):
        s += f"  · {v['label']}"
    if v.get("formula"):
        s += f"  · = {v['formula']}"
    if v.get("panel"):
        s += f"  · panel {v['panel']}"
    if v.get("sweep"):
        s += f"  · sweep {v['sweep']}"
    if not tail:
        return s
    bits = [f"v{v['ver']}", ago(v.get("created"))]
    o = origin_str(v.get("origin") or {})
    if o:
        bits.append(o)
    return s + "  · " + " · ".join(bits)


def table_markdown(v: dict, max_rows: int = 40) -> str:
    b = v.get("body") or {}
    cols, rows = b.get("columns", []), b.get("rows", [])
    out = ["| " + " | ".join(map(str, cols)) + " |", "|" + "---|" * len(cols)]
    for r in rows[:max_rows]:
        out.append("| " + " | ".join("" if c is None else (fmt_num(c) if _isnum(c) and not float(c).is_integer()
                                                           else str(c)) for c in r) + " |")
    if len(rows) > max_rows:
        out.append(f"… {len(rows) - max_rows} more rows")
    return "\n".join(out)


# ---------------------------------------------------------------- facts (what a number in a draft can bind to)
@dataclass
class Fact:
    name: str
    facet: str
    num: float
    ver: int
    current: bool
    label: str = ""
    role: str = "est"   # est lo hi p q n x cell doc
    where: str = ""     # for facts harvested from a reference document
    unit: str = ""      # unit of the recorded value ('' when none was given)
    dec: int | None = None   # precision a reference document shows itself (it backs nothing finer)


def table_facts(v: dict) -> list[tuple[str, float, str]]:
    b = v.get("body") or {}
    cols, out = b.get("columns", []), []
    for ri, r in enumerate(b.get("rows", [])):
        rowlab = next((str(c).strip() for c in r if isinstance(c, str) and c.strip() and not _isnum(to_num(c))),
                      f"row{ri + 1}")
        for ci, cell in enumerate(r):
            col = str(cols[ci]) if ci < len(cols) else f"col{ci + 1}"
            nums = [cell] if _isnum(cell) else numbers.plain_numbers(cell) if isinstance(cell, str) else []
            for k, x in enumerate(nums):
                out.append((f"cell:{rowlab}|{col}|{k}", x, f"{rowlab} {col}"))
    return out


def value_facts(v: dict, current: bool) -> list[Fact]:
    out = []
    base = f"{v['name']} {v.get('label') or ''}"
    if v.get("kind") == "table":
        for facet, x, lab in table_facts(v):
            out.append(Fact(v["name"], facet, x, v["ver"], current, f"{base} {lab}", "cell"))
        return out
    if v.get("kind") != "num":
        return out
    unit = v.get("unit") or ""
    for facet, role in (("num", "est"), ("lo", "lo"), ("hi", "hi"), ("p", "p"), ("n", "n")):
        if _isnum(v.get(facet)):
            out.append(Fact(v["name"], "est" if facet == "num" else facet, v[facet], v["ver"], current, base, role,
                            unit=unit if facet in ("num", "lo", "hi") else ""))
    for k, x in (v.get("extra") or {}).items():
        if k not in ("digits",) and _isnum(x):
            out.append(Fact(v["name"], f"x:{k}", x, v["ver"], current, f"{base} {k}", "q" if k == "q" else "x"))
    return out


def facet_value(v: dict, facet: str):
    if facet == "est":
        return v.get("num")
    if facet in ("lo", "hi", "p", "n"):
        return v.get(facet)
    if facet.startswith("x:"):
        return (v.get("extra") or {}).get(facet[2:])
    if facet.startswith("cell:") and v.get("kind") == "table":
        return next((x for f, x, _ in table_facts(v) if f == facet), None)
    return None


def all_facts(store: Store, pid: str) -> list[Fact]:
    out = []
    for v in store.values(pid, current=True):
        out += value_facts(v, True)
    for v in store.values(pid, current=False):
        out += value_facts(v, False)
    return out


# ---------------------------------------------------------------- calc bridge
def lookup(store: Store, pid: str):
    def get(name: str):
        v = store.value(pid, name)
        if v is None or v.get("kind") != "num" or v.get("num") is None:
            return None
        extra = {k: x for k, x in (v.get("extra") or {}).items() if _isnum(x) and k != "digits"}
        if v.get("lo") is None and v.get("p") is None and v.get("n") is None and not extra:
            return v["num"]
        return calc.Est(v["num"], v.get("lo"), v.get("hi"), v.get("p"), v.get("n"), extra)

    return get


def from_result(res, v: dict) -> dict:
    """Fill a value row from a calc result (number or Est)."""
    if isinstance(res, calc.Est):
        v.update(num=res.est, lo=res.lo, hi=res.hi, p=res.p, n=res.n)
        for k, x in (res.extra or {}).items():
            if _isnum(x):
                v["extra"][k] = x
    elif _isnum(res):
        v.update(num=res)
    else:
        raise ValueError(f"'{v['name']}': formula gave {type(res).__name__}, not a number")
    return v


def _as_operand(v: dict | None):
    """A stored row as what a formula sees: a number, an estimate with its facets, or nothing."""
    if v is None or v.get("kind") != "num" or v.get("num") is None:
        return None
    extra = {k: x for k, x in (v.get("extra") or {}).items() if _isnum(x) and k != "digits"}
    if v.get("lo") is None and v.get("p") is None and v.get("n") is None and not extra:
        return v["num"]
    return calc.Est(v["num"], v.get("lo"), v.get("hi"), v.get("p"), v.get("n"), extra)


def evaluate_into(store: Store, pid: str, v: dict) -> dict:
    ev = calc.Evaluator(lookup(store, pid), lambda: [x["name"] for x in store.values(pid)])
    try:
        res = ev.run(v["formula"])
    except calc.CalcError as exc:
        raise ValueError(f"'{v['name']}': {exc}") from None
    v["extra"] = {k: x for k, x in (v.get("extra") or {}).items() if k == "digits"}
    from_result(res, v)
    v["extra"]["deps"] = [d.lower() for d in ev.deps]
    return v


# ---------------------------------------------------------------- record + ripple
def _delta(old: dict, new: dict) -> str:
    return f"{fmt_value(old)} → {fmt_value(new)}  [v{old['ver']}→v{new['ver']}]"


class Plan:
    """What one record() call will write, worked out before anything is written.

    A formula is evaluated on demand: asking for one of its inputs first brings that input up to date, so every
    formula is computed exactly once, after everything it depends on (a diamond x -> b, x -> a, b -> a gives a from
    the new b).  Meeting a formula that is still being evaluated is a cycle and stops the whole batch.
    """

    def __init__(self, cur: dict[str, dict], rows: list[dict]):
        self.cur = cur                                             # current rows by lower-case name
        self.plain = {r["name"].lower(): r for r in rows if not r.get("formula")}
        self.given = {r["name"].lower(): r for r in rows if r.get("formula")}
        self.done: dict[str, dict] = {}                            # formulas evaluated in this plan
        self.order: list[str] = []                                 # … in the order they finished
        self.stack: list[str] = []
        self.dirty: set[str] = set()
        self._names = sorted({v["name"] for v in cur.values()} | {r["name"] for r in rows})

    def _row(self, name: str) -> dict | None:
        n = name.lower()
        if n in self.done:
            return self.done[n]
        if n in self.stack:
            path = self.stack[self.stack.index(n):] + [n]
            raise ValueError("formulas depend on each other in a circle: " + " → ".join(path))
        if n in self.given or n in self.dirty:
            return self._evaluate(n)
        if n in self.plain:
            return self.plain[n]
        return self.cur.get(n)

    def _evaluate(self, n: str) -> dict:
        self.stack.append(n)
        try:
            src = self.given.get(n)
            if src is None:
                old = self.cur[n]
                src = {"name": old["name"], "kind": "num", "formula": old["formula"], "label": old.get("label"),
                       "unit": old.get("unit"), "panel": old.get("panel"), "sweep": old.get("sweep"),
                       "extra": {k: x for k, x in (old.get("extra") or {}).items() if k == "digits"},
                       "num": None, "lo": None, "hi": None, "p": None, "n": None,
                       "origin": {"how": "formula (recomputed)"}}
            ev = calc.Evaluator(lambda name: _as_operand(self._row(name)), lambda: self._names)
            try:
                res = ev.run(src["formula"])
            except calc.CalcError as exc:
                raise ValueError(f"'{src['name']}': {exc}") from None
            src["extra"] = {k: x for k, x in (src.get("extra") or {}).items() if k == "digits"}
            from_result(res, src)
            src["extra"]["deps"] = [d.lower() for d in ev.deps]
        finally:
            self.stack.pop()
        self.done[n] = src
        self.order.append(n)
        return src

    def _moved(self, n: str, row: dict) -> bool:
        old = self.cur.get(n)
        return old is None or not Store.same_value(old, row)

    def solve(self) -> None:
        # Everything that might move is marked before anything is evaluated, so a formula never reads an input
        # that is about to change, and a new formula that closes a circle through an old one is caught.
        moved = {n for n, r in self.plain.items() if self._moved(n, r)} | set(self.given)
        formulas = {n: set((v.get("extra") or {}).get("deps") or []) for n, v in self.cur.items()
                    if v.get("formula") and n not in self.given and n not in self.plain}
        grew = True
        while grew:
            grew = False
            for n, deps in formulas.items():
                if n not in self.dirty and deps & (moved | self.dirty):
                    self.dirty.add(n)
                    grew = True
        for n in list(self.given) + sorted(self.dirty):
            self._row(n)


def record(store: Store, pid: str, items: list[dict], origin=None, session: str = "", note: str = "",
           panel: str = "", sweep: str = "") -> str:
    """All of `items`, or none of them: the batch is checked as a whole, then written in one short transaction
    together with every formula it moves and the log line."""
    org = make_origin(origin)
    errors: list[str] = []
    rows: list[dict] = []
    for it in items:
        try:
            r = normalize(it)
        except ValueError as exc:
            errors.append(str(exc))
            continue
        r["panel"] = r.get("panel") or (panel or "").strip()
        r["sweep"] = r.get("sweep") or (sweep or "").strip()
        setting = r.pop("setting", "")
        if setting:        # one quantity under several settings: each setting is its own named value of the sweep
            r["name"] = f"{r['name']}@{slug(setting)}"
            r["label"] = f"{r.get('label') or ''} [{setting}]".strip()
        own = r.pop("origin_in", None)
        r["origin"] = make_origin(own) if own else dict(org)
        if r.get("formula"):
            r["origin"] = {**r["origin"], "how": r["origin"].get("how") or "formula"}
        rows.append(r)
    seen: set[str] = set()
    for r in rows:
        if r["name"].lower() in seen:
            errors.append(f"'{r['name']}' appears twice in this batch")
        seen.add(r["name"].lower())
    if errors:
        raise ValueError("nothing was recorded; fix these and send the batch again:\n  " + "\n  ".join(errors[:20]))

    done: list[tuple[str, dict | None, dict]] = []
    cascade: list[tuple[dict, dict]] = []
    with store.tx():
        cur = {v["name"].lower(): v for v in store.values(pid)}
        plan = Plan(cur, rows)
        try:
            plan.solve()
        except ValueError as exc:
            raise ValueError(f"nothing was recorded: {exc}") from None
        for r in rows:
            n = r["name"].lower()
            done.append(store.write_value(pid, cur.get(n), plan.done.get(n, r), session))
        for n in plan.order:
            if n in plan.given:
                continue
            st, old, new = store.write_value(pid, cur.get(n), plan.done[n], session)
            if st == "changed":
                cascade.append((old, new))
        n_new = sum(1 for st, _, _ in done if st == "new")
        n_changed = sum(1 for st, _, _ in done if st == "changed")
        if n_new or n_changed or cascade:
            summary = f"{n_new} new, {n_changed} changed" + (f", {len(cascade)} recomputed" if cascade else "")
            store.event(pid, "record", summary + (f" — {note}" if note else "") + (f" ({origin_str(org)})" if org else ""))
    changed = {new["name"].lower(): (old, new) for st, old, new in done if st == "changed"}
    n_same = sum(1 for st, _, _ in done if st == "same")
    out = [f"recorded {len(done)} value{'s' if len(done) != 1 else ''}: {n_new} new · {len(changed)} changed · "
           f"{n_same} unchanged" + (f"  ({origin_str(org)})" if org else "")]
    news = [new for st, _, new in done if st == "new"]
    for v in news[:12]:
        out.append(f"+ {line(v, raw=False, tail=False)}")
    if len(news) > 12:
        out.append(f"+ … {len(news) - 12} more (ask('{_common_prefix([v['name'] for v in news])}*') lists them)")
    for old, new in list(changed.values())[:25]:
        out.append(f"~ {new['name']}  {_delta(old, new)}")
    if len(changed) > 25:
        out.append(f"~ … {len(changed) - 25} more changed")
    for old, new in cascade:
        out.append(f"  ↳ {new['name']} recomputed  {_delta(old, new)}")
    stale = stale_bindings(store, pid, [new for _, new in changed.values()] + [new for _, new in cascade])
    for path, hits in stale.items():
        locs = ", ".join(f"{h['loc']} shows {h['shown']}" for h in hits[:6])
        out.append(f"! {Path(path).name} now holds {len(hits)} outdated number{'s' if len(hits) != 1 else ''}: {locs}"
                   + (" …" if len(hits) > 6 else "") + f"  → check('{path}')")
    return "\n".join(out)


def _common_prefix(names: list[str]) -> str:
    if not names:
        return ""
    p = names[0]
    for n in names[1:]:
        while p and not n.startswith(p):
            p = p[:-1]
    return p if "." in p else ""


def stale_bindings(store: Store, pid: str, changed: list[dict]) -> dict[str, list[dict]]:
    """Places in checked drafts whose shown number does not match the value it belongs to: numbers that went stale
    after the last check, and numbers that check itself found stale or conflicting ('since': 'check')."""
    out: dict[str, list[dict]] = {}
    if not changed:
        return out
    by_name = {v["name"].lower(): v for v in changed}
    for b in store.bindings(pid, [v["name"] for v in changed]):
        v = by_name.get(b["name"].lower())
        tok = numbers.parse_shown(b["shown"])
        if v is None or tok is None:
            continue
        if b["facet"] in ("p", "x:q"):
            tok.role = "p"
            m = re.match(r"\s*([<>≤≥=])", b["shown"])
            tok.cmp = m.group(1) if m else "="
        if not numbers.tok_matches(tok, facet_value(v, b["facet"]), points=(v.get("unit") or "") in ("%", "％")):
            out.setdefault(b["path"], []).append({"loc": b["loc"], "shown": b["shown"], "name": v["name"],
                                                  "facet": b["facet"], "ver": b["ver"],
                                                  "since": "check" if (b.get("status") or "ok") != "ok" else "edit"})
    return out


def all_stale(store: Store, pid: str) -> dict[str, list[dict]]:
    return stale_bindings(store, pid, store.values(pid))
