"""Dataset introspection for the Research Workbench (runs on GT103, or locally against fixtures).

Subcommands: health | tables <ds> | search <ds> <kw> | vocab <ds> <table> <column>
Every count that reaches the output goes through dua_guard.suppress_count (1..9 -> "<10").
Identifier columns are never profiled.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import re
import sys
from pathlib import Path

from . import ROOT
from .dua_guard import FORBIDDEN_ID_COLS, suppress_count

DUCKDB_KEYS = ("duckdb", "base_duckdb", "echo_duckdb")
DIR_KEYS = ("lake_dir", "parquet_dir")
BIG_PARQUET = 500 * 1024 * 1024
IDENT = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*$")
NUMERIC_TYPES = ("TINYINT", "SMALLINT", "INTEGER", "BIGINT", "HUGEINT", "UTINYINT", "USMALLINT",
                 "UINTEGER", "UBIGINT", "FLOAT", "DOUBLE", "DECIMAL", "REAL")


# ---------------------------------------------------------------- config / helpers
def load_config(path=None) -> dict:
    path = path or os.environ.get("WORKBENCH_CONFIG")
    p = Path(path) if path else ROOT / "datasets.json"
    cfg = json.loads(p.read_text(encoding="utf-8-sig"))
    if "datasets" not in cfg:  # tolerate flat layout: every non-"ssh" key is a dataset
        cfg = {"ssh": cfg.get("ssh", {}), "datasets": {k: v for k, v in cfg.items() if k != "ssh"}}
    cfg.setdefault("reference_dir", str(ROOT / "reference"))
    return cfg


def _ds(cfg, name) -> dict:
    try:
        return cfg["datasets"][name]
    except KeyError:
        raise SystemExit(f"unknown dataset '{name}'. known: {', '.join(cfg['datasets'])}")


def _duckdb():
    import duckdb
    return duckdb


def _connect_ro(path):
    con = _duckdb().connect(str(path), read_only=True)
    con.execute("SET memory_limit='6GB'; SET threads=4;")
    return con


def _mem_con():
    con = _duckdb().connect(":memory:")
    con.execute("SET memory_limit='6GB'; SET threads=4;")
    return con


def _duckdb_paths(ds) -> list[Path]:
    return [Path(ds[k]) for k in DUCKDB_KEYS if ds.get(k)]


def _dir_path(ds):
    for k in DIR_KEYS:
        if ds.get(k):
            return Path(ds[k])
    return None


def _q(s: str) -> str:
    return "'" + str(s).replace("'", "''") + "'"


def md_table(headers, rows) -> str:
    esc = lambda v: str(v).replace("|", "\\|").replace("\n", " ")
    out = ["| " + " | ".join(headers) + " |", "|" + "|".join("---" for _ in headers) + "|"]
    out += ["| " + " | ".join(esc(c) for c in r) + " |" for r in rows]
    return "\n".join(out)


def _pq_meta(path):
    """(num_rows, [(name, type)]) from the parquet footer only."""
    try:
        import pyarrow.parquet as pq
        md = pq.read_metadata(str(path))
        sch = pq.read_schema(str(path))
        return md.num_rows, [(f.name, str(f.type)) for f in sch]
    except ImportError:
        con = _mem_con()
        n = con.execute(f"SELECT sum(num_rows) FROM parquet_file_metadata({_q(path)})").fetchone()[0]
        cols = con.execute(f"DESCRIBE SELECT * FROM read_parquet({_q(path)})").fetchall()
        return int(n), [(c[0], c[1]) for c in cols]


def _table_cols(con) -> dict[str, list[tuple[str, str]]]:
    res: dict[str, list] = {}
    for t, c, ty in con.execute(
            "SELECT table_name, column_name, data_type FROM information_schema.columns "
            "WHERE table_schema NOT IN ('information_schema','pg_catalog') ORDER BY table_name, ordinal_position").fetchall():
        res.setdefault(t, []).append((c, ty))
    return res


# ---------------------------------------------------------------- health
def cmd_health(cfg) -> str:
    rows, all_ok = [], True
    for name, ds in cfg["datasets"].items():
        notes, ok = [], True
        for p in _duckdb_paths(ds):
            if not p.is_file():
                ok = False
                notes.append(f"missing {p.name}")
                continue
            try:
                con = _connect_ro(p)
                n = con.execute("SELECT count(*) FROM information_schema.tables "
                                "WHERE table_schema NOT IN ('information_schema','pg_catalog')").fetchone()[0]
                con.close()
                notes.append(f"{p.name}: {n} tables")
            except Exception as e:  # noqa: BLE001
                ok = False
                notes.append(f"{p.name}: {type(e).__name__}")
        d = _dir_path(ds)
        if d is not None:
            if not d.is_dir():
                ok = False
                notes.append(f"missing dir {d.name}")
            else:
                n = len(list(d.glob("*.parquet")))
                if n == 0:
                    ok = False
                notes.append(f"{d.name}: {n} parquet files")
        if ds.get("registry"):
            r = Path(ds["registry"])
            try:
                json.loads(r.read_text(encoding="utf-8-sig"))
                notes.append("registry ok")
            except Exception as e:  # noqa: BLE001
                ok = False
                notes.append(f"registry {type(e).__name__}")
        all_ok &= ok
        rows.append((name, "OK" if ok else "ERR", "; ".join(notes)))
    return md_table(["dataset", "status", "detail"], rows) + ("\n" if all_ok else "\n\nSome datasets are ERR.\n")


# ---------------------------------------------------------------- tables
def cmd_tables(cfg, name) -> str:
    ds = _ds(cfg, name)
    out = [f"# {name}"]
    for p in _duckdb_paths(ds):
        if not p.is_file():
            out.append(f"\n## {p.name}\nERR: file not found")
            continue
        con = _connect_ro(p)
        out.append(f"\n## DuckDB `{p.name}`")
        for t, cols in _table_cols(con).items():
            n = con.execute(f'SELECT count(*) FROM "{t}"').fetchone()[0]
            out.append(f"\n### {t} ({suppress_count(n)} rows)\n" + md_table(["column", "type"], cols))
        con.close()
    d = _dir_path(ds)
    if d is not None and d.is_dir():
        out.append(f"\n## Parquet `{d}`")
        for f in sorted(d.glob("*.parquet")):
            n, cols = _pq_meta(f)
            big = " [>500MB, count from footer]" if f.stat().st_size > BIG_PARQUET else ""
            out.append(f"\n### {f.name} ({suppress_count(n)} rows){big}\n" + md_table(["column", "type"], cols))
    return "\n".join(out) + "\n"


# ---------------------------------------------------------------- search
def _walk_registry(obj, kw, path="", hits=None, limit=10_000):
    hits = [] if hits is None else hits
    if len(hits) >= limit:
        return hits
    if isinstance(obj, dict):
        for k, v in obj.items():
            here = f"{path}/{k}"
            if kw in str(k).lower():
                hits.append((here, json.dumps(v, ensure_ascii=False)[:160] if not isinstance(v, (str, int, float)) else str(v)[:160]))
            elif isinstance(v, (str, int, float)) and kw in str(v).lower():
                hits.append((here, str(v)[:160]))
            else:
                _walk_registry(v, kw, here, hits, limit)
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            if isinstance(v, (str, int, float)):
                if kw in str(v).lower():
                    hits.append((f"{path}[{i}]", str(v)[:160]))
            else:
                _walk_registry(v, kw, f"{path}[{i}]", hits, limit)
    return hits


def _csv_grep(path: Path, kw: str, limit: int):
    if not path.is_file():
        return None
    with open(path, newline="", encoding="utf-8-sig", errors="replace") as fh:
        rd = csv.reader(fh)
        header = next(rd, [])
        rows = [r for r in rd if any(kw in c.lower() for c in r)]
    return header, rows[:limit], len(rows)


def _search_names(cfg_ds, kw, limit) -> list[tuple]:
    hits = []
    for p in _duckdb_paths(cfg_ds):
        if not p.is_file():
            continue
        con = _connect_ro(p)
        for t, cols in _table_cols(con).items():
            tm = kw in t.lower()
            for c, ty in cols:
                if tm or kw in c.lower():
                    hits.append((p.name, t, c, ty))
        con.close()
    d = _dir_path(cfg_ds)
    if d is not None and d.is_dir():
        for f in sorted(d.glob("*.parquet")):
            _, cols = _pq_meta(f)
            tm = kw in f.stem.lower()
            for c, ty in cols:
                if tm or kw in c.lower():
                    hits.append((f.name, f.stem, c, ty))
    return hits[:limit]


def _search_mimic(cfg, ds, kw, limit) -> str:
    ref = Path(cfg["reference_dir"])
    lake = Path(ds["lake_dir"])
    uc_path = ref / "universe_counts.json"
    uc = json.loads(uc_path.read_text(encoding="utf-8-sig")) if uc_path.is_file() else {}
    n_icu = uc.get("n_icu_stays") or 0
    cov: dict[tuple[str, int], tuple] = {}
    for key, entries in uc.items():
        if not isinstance(entries, list):
            continue
        for e in entries:
            try:
                iid = int(e[0])
            except (ValueError, TypeError):
                continue
            nums = [x for x in e[1:] if isinstance(x, int) and not isinstance(x, bool)]
            n_st = nums[0] if nums else None
            n_rw = nums[1] if len(nums) > 1 else None
            cov[(key, iid)] = (n_st, n_rw)
    like = f"%{kw}%"
    out = [f"# mimic_iv search '{kw}'"]
    con = _mem_con()
    for fname, default_key in (("d_items.parquet", "chart"), ("d_labitems.parquet", "lab")):
        f = lake / fname
        if not f.is_file():
            out.append(f"\n## {fname}\nnot found at {f}")
            continue
        cols = {c[0].lower() for c in con.execute(f"DESCRIBE SELECT * FROM read_parquet({_q(f)})").fetchall()}
        search_cols = [c for c in ("label", "category", "abbreviation") if c in cols]
        show = [c for c in ("itemid", "label", "abbreviation", "category", "linksto", "fluid", "unitname") if c in cols]
        where = " OR ".join(f"lower(CAST({c} AS VARCHAR)) LIKE ?" for c in search_cols)
        res = con.execute(f"SELECT {', '.join(show)} FROM read_parquet({_q(f)}) WHERE {where} "
                          f"ORDER BY itemid LIMIT {int(limit)}", [like] * len(search_cols)).fetchall()
        rows = []
        for r in res:
            rec = dict(zip(show, r))
            key = default_key
            if default_key == "chart":
                lt = str(rec.get("linksto") or "chartevents").lower()
                key = "chart" if lt == "chartevents" else lt
            n_st, n_rw = cov.get((key, int(rec["itemid"])), (None, None))
            pct = f"{100 * n_st / n_icu:.1f}" if (n_st is not None and n_icu) else ""
            rows.append([rec.get(c, "") if c in rec else "" for c in ("itemid", "label", "category", "linksto")]
                        + [suppress_count(n_st) if n_st is not None else "",
                           suppress_count(n_rw) if n_rw is not None else "", pct])
        out.append(f"\n## {fname} ({len(rows)} shown)\n" +
                   md_table(["itemid", "label", "category", "linksto", "n_stays", "n_rows", "pct_stays"], rows))
    gaps = _csv_grep(ref / "dim_element_gaps.csv", kw, limit)
    if gaps:
        header, rows, total = gaps
        keep = [i for i, h in enumerate(header) if h in ("domain", "element", "coverage_pct_icu_stays",
                                                         "papers_as_exposure", "papers_mentioning_anywhere", "gap_flag")]
        out.append(f"\n## dim_element_gaps.csv ({total} matches)\n" +
                   md_table([header[i] for i in keep], [[r[i] for i in keep if i < len(r)] for r in rows]))
    return "\n".join(out) + "\n"


def _search_banpaku(ds, kw, limit) -> str:
    d = Path(ds["parquet_dir"])
    out = [f"# banpaku search '{kw}'"]
    for fname in ("variable_dictionary.csv", "value_dictionary.csv"):
        res = _csv_grep(d / fname, kw, limit) or _csv_grep(d.parent / fname, kw, limit)
        if res is None:
            out.append(f"\n## {fname}\nnot found under {d}")
            continue
        header, rows, total = res
        out.append(f"\n## {fname} ({total} matches)\n" + md_table(header, rows))
    return "\n".join(out) + "\n"


def _search_items_inspire(ds, kw, limit) -> str:
    p = Path(ds["duckdb"])
    if not p.is_file():
        return ""
    con = _connect_ro(p)
    tc = _table_cols(con)
    out = []
    kws = {kw, "lacate"} if kw in ("lactate", "lacate") else {kw}  # source typo
    for t in ("labs", "vitals", "medications"):
        cols = [c for c, _ in tc.get(t, [])]
        col = next((c for c in ("item_name", "subject", "name", "drug_name") if c in cols), None)
        if not col:
            continue
        cond = " OR ".join("lower(CAST(\"%s\" AS VARCHAR)) LIKE ?" % col for _ in kws)
        res = con.execute(f'SELECT "{col}", count(*) AS n FROM "{t}" WHERE {cond} GROUP BY 1 ORDER BY n DESC LIMIT {int(limit)}',
                          [f"%{k}%" for k in kws]).fetchall()
        if res:
            out.append(f"\n## {t}.{col} distinct values\n" + md_table([col, "n"], [(a, suppress_count(b)) for a, b in res]))
    con.close()
    return "\n".join(out)


def cmd_search(cfg, name, keyword, limit=30) -> str:
    ds = _ds(cfg, name)
    kw = keyword.lower()
    if name == "mimic_iv":
        return _search_mimic(cfg, ds, kw, limit)
    if name == "banpaku":
        return _search_banpaku(ds, kw, limit)
    out = [f"# {name} search '{keyword}'"]
    if ds.get("registry"):
        r = Path(ds["registry"])
        if r.is_file():
            hits = _walk_registry(json.loads(r.read_text(encoding="utf-8-sig")), kw)
            out.append(f"\n## registry ({len(hits)} matches, {min(len(hits), limit)} shown)\n" +
                       md_table(["path", "value"], hits[:limit]))
        else:
            out.append(f"\n## registry\nnot found: {r}")
    names = _search_names(ds, kw, limit)
    out.append(f"\n## table/column names ({len(names)} shown)\n" + md_table(["source", "table", "column", "type"], names))
    if name == "inspire":
        out.append(_search_items_inspire(ds, kw, limit))
    return "\n".join(out) + "\n"


# ---------------------------------------------------------------- vocab
def _resolve_source(ds, table):
    """Return (connection, FROM-expression) for a table in DuckDB or parquet dir."""
    if not IDENT.match(table):
        raise SystemExit(f"bad table name: {table}")
    for p in _duckdb_paths(ds):
        if p.is_file():
            con = _connect_ro(p)
            if table in _table_cols(con):
                return con, f'"{table}"'
            con.close()
    d = _dir_path(ds)
    if d is not None and (d / f"{table}.parquet").is_file():
        return _mem_con(), f"read_parquet({_q(d / (table + '.parquet'))})"
    raise SystemExit(f"table '{table}' not found in this dataset")


def vocab_data(cfg, name, table, column, where=None, itemid=None, top=30) -> dict:
    ds = _ds(cfg, name)
    if not IDENT.match(column):
        raise SystemExit(f"bad column name: {column}")
    if column.lower() in FORBIDDEN_ID_COLS:
        raise SystemExit(f"refusing to profile identifier column '{column}' (DUA)")
    if where and ";" in where:
        raise SystemExit("--where must be a single SQL expression (no ';')")
    con, src = _resolve_source(ds, table)
    ctype = None
    for c in con.execute(f"DESCRIBE SELECT * FROM {src}").fetchall():
        if c[0].lower() == column.lower():
            column, ctype = c[0], c[1].upper()
    if ctype is None:
        raise SystemExit(f"column '{column}' not found in {table}")
    conds = []
    if where:
        conds.append(f"({where})")
    if itemid is not None:
        conds.append(f"itemid = {int(itemid)}")
    wh = (" WHERE " + " AND ".join(conds)) if conds else ""
    col = f'"{column}"'
    total, nonnull, ndist = con.execute(
        f"SELECT count(*), count({col}), count(DISTINCT {col}) FROM {src}{wh}").fetchone()
    missing = total - nonnull

    def pct(x):
        # a percentage of a known total would let the reader back-compute a suppressed 1..9 count
        return None if (not total or 1 <= x <= 9) else round(100 * x / total, 2)

    res = {"dataset": name, "table": table, "column": column, "type": ctype,
           "total_rows": suppress_count(total), "n_distinct": suppress_count(ndist)}
    if 1 <= missing <= 9 or 1 <= nonnull <= 9:
        # complementary suppression: total - one visible side would reveal the small side
        for k in ("non_null", "missing"):
            res[k] = "<10 (complementary suppression)"
            res[k + "_pct"] = None
    else:
        res.update({"non_null": nonnull, "non_null_pct": pct(nonnull), "missing": missing, "missing_pct": pct(missing)})
    is_num = ctype.startswith(NUMERIC_TYPES)
    if is_num:
        if nonnull < 10:
            res["quantiles"] = "suppressed (<10 non-null)"
        else:
            qs = [0.05, 0.25, 0.5, 0.75, 0.95]
            sel = ", ".join(f"quantile_cont(CAST({col} AS DOUBLE), {q})" for q in qs)
            mn, mx, *qv = con.execute(f"SELECT min({col}), max({col}), {sel} FROM {src}{wh}").fetchone()
            res["quantiles"] = dict(zip(["min", "P5", "P25", "P50", "P75", "P95", "max"],
                                        [mn, qv[0], qv[1], qv[2], qv[3], qv[4], mx]))
    is_temporal = ctype.startswith(("DATE", "TIME"))  # exact dates/times are quasi-identifiers
    if ((not is_num) and not is_temporal) or ndist <= 30:
        nn = f"{col} IS NOT NULL"
        cond = f"{wh} AND {nn}" if wh else f" WHERE {nn}"
        rows = con.execute(f"SELECT {col}, count(*) AS n FROM {src}{cond} GROUP BY 1 ORDER BY n DESC, 1 LIMIT {int(top)}").fetchall()
        res["top_values"] = [{"value": str(v), "n": suppress_count(n), "pct": pct(n)} for v, n in rows]
    return res


def _fmt(n, pct) -> str:
    return f"{n}" if pct is None else f"{n} ({pct}%)"


def cmd_vocab(cfg, name, table, column, where=None, itemid=None, top=30) -> str:
    r = vocab_data(cfg, name, table, column, where, itemid, top)
    out = [f"# {name}.{table}.{column} ({r['type']})",
           md_table(["metric", "value"],
                    [("total rows", r["total_rows"]), ("non-null", _fmt(r["non_null"], r["non_null_pct"])),
                     ("missing", _fmt(r["missing"], r["missing_pct"])), ("distinct", r["n_distinct"])])]
    if "quantiles" in r:
        q = r["quantiles"]
        out.append("\n## numeric summary\n" + (q if isinstance(q, str) else
                   md_table(list(q), [[("%.6g" % v) if v is not None else "" for v in q.values()]])))
    if "top_values" in r:
        out.append("\n## top values\n" + md_table(["value", "n", "pct"], [(t["value"], t["n"], "" if t["pct"] is None else t["pct"]) for t in r["top_values"]]))
    return "\n".join(out) + "\n"


# ---------------------------------------------------------------- CLI
def build_parser():
    ap = argparse.ArgumentParser(prog="python -m workbench.inspect_ds",
                                 description="Inspect GT103 datasets (read-only, DUA-suppressed output).")
    ap.add_argument("--config", help="path to datasets.json (default: repo datasets.json)")
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("health", help="check every dataset is present and readable")
    t = sub.add_parser("tables", help="list tables / parquet files with columns and row counts")
    t.add_argument("dataset")
    s = sub.add_parser("search", help="search items / variables / registry by keyword")
    s.add_argument("dataset")
    s.add_argument("keyword")
    s.add_argument("--limit", type=int, default=30)
    v = sub.add_parser("vocab", help="profile one column (distribution or top values)")
    v.add_argument("dataset")
    v.add_argument("table")
    v.add_argument("column")
    v.add_argument("--where")
    v.add_argument("--itemid", type=int)
    v.add_argument("--top", type=int, default=30)
    return ap


def main(argv=None) -> int:
    a = build_parser().parse_args(argv)
    cfg = load_config(a.config)
    if a.cmd == "health":
        text = cmd_health(cfg)
        print(text)
        return 1 if "| ERR |" in text else 0
    if a.cmd == "tables":
        print(cmd_tables(cfg, a.dataset))
    elif a.cmd == "search":
        print(cmd_search(cfg, a.dataset, a.keyword, a.limit))
    elif a.cmd == "vocab":
        print(cmd_vocab(cfg, a.dataset, a.table, a.column, a.where, a.itemid, a.top))
    return 0


if __name__ == "__main__":
    sys.exit(main())
