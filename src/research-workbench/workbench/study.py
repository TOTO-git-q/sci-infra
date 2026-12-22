"""Study orchestrator for Research Workbench v2 (local Windows + SSH to GT103).

Subcommands: init | remote-inspect | sync-code | run-probe | run-medstat | set-status | list

Design rules
- Transport is `tar | ssh` over binary pipes (no scp, no shell quoting through cmd.exe).
- Nothing is pulled back from GT103 until `dua_guard check` passes remotely (and again locally).
- `--dry-run` prints every command and executes nothing (no SSH, no filesystem change on the remote).
"""
from __future__ import annotations

import argparse
import json
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
from datetime import datetime
from pathlib import Path

from . import ROOT
from .dua_guard import scan_directory
from .inspect_ds import load_config

ARCHETYPES = ("behavioral", "quasi_exp", "blindspot", "cohort")
STATUSES = ("probe_pending", "go", "killed", "writing", "submitted")
SLUG_RE = re.compile(r"^[a-z0-9][a-z0-9_-]{0,63}$")
CORE_ITEMS = ("workbench", "datasets.json", "reference")
SYNC_ITEMS = CORE_ITEMS + ("PLAYBOOK.md", "templates")
TAR_EXCLUDES = ("--exclude=__pycache__", "--exclude=*.pyc", "--exclude=.pytest_cache")

ARCHETYPE_HINTS = {
    "behavioral": "人的因素：评估者/操作者/班次/习惯如何改变记录或结局；先把『人』与『病人』分开（rater / caregiver / shift 效应）。",
    "quasi_exp": "制度/版本/时间断点：ITS、DiD、RDD、工具变量；找一个与病情无关、却改变暴露的外生冲击。",
    "blindspot": "被当作缺失或噪声的信息：记录行为、未完成原因、测量缺口本身携带的临床信号。",
    "cohort": "传统队列：只有在识别策略清楚（暴露时点明确、有负对照）时才用；禁止裸 X→Y。",
}

FALLBACK_TEMPLATE = """# {{title}}

- slug: {{slug}} | dataset: {{dataset}} | external: {{external}} | archetype: {{archetype}} | created: {{date}}

## 1. 临床痛点 / 直觉
## 2. 识别策略（为什么不是裸 X→Y）
## 3. 阴性对照 / 证伪
## 4. 主要 & 次要结局
## 5. GO / KILL 判据
## 6. 决策日志
| 日期 | 状态 | 说明 |
|---|---|---|
| {{date}} | probe_pending | init |
"""

PROBE_TEMPLATE = '''"""30-minute GO/KILL probe for study __SLUG__ (dataset: __DATASET__, external: __EXTERNAL__).

Runs on GT103 (read-only).  Edit PROBE_SQL, then:  python -m workbench.study run-probe __SLUG__
Only aggregates may leave the box:
  * never SELECT subject_id / hadm_id / stay_id / ... (results containing them are refused);
  * every integer column is treated as a count and 1..9 -> "<10", unless it is listed in NOT_COUNTS.
Outputs: out/probe/PROBE_REPORT.md, out/probe/probe_summary.csv, out/probe/probe_<query>.csv
"""
import csv
import re
import sys
import time
from pathlib import Path

from workbench.dua_guard import FORBIDDEN_ID_COLS, is_count_col, scan_directory, suppress_count
from workbench.inspect_ds import _dir_path, _duckdb_paths, load_config

SLUG = "__SLUG__"
DATASET = "__DATASET__"
OUT = Path(__file__).resolve().parent.parent / "out" / "probe"

# integer columns that are NOT counts (kept as-is); extend as needed
NOT_COUNTS = {"year", "month", "hour", "dow", "itemid", "wave", "cycle", "age", "bin", "era", "decile", "quartile"}

# name -> aggregate SQL.  Tables of the dataset are visible as plain names (parquet files by stem).
# Name count columns n / n_* / *_n so they are obvious.  Examples:
#   "era_counts": "SELECT era, count(*) AS n FROM some_table GROUP BY 1 ORDER BY 1",
#   "negative_control": "SELECT ... ",
PROBE_SQL = {}


def connect(ds):
    import duckdb
    con = duckdb.connect(":memory:")
    con.execute("SET memory_limit='6GB'; SET threads=4;")
    seen = set()
    for i, p in enumerate(_duckdb_paths(ds)):
        if not p.is_file():
            continue
        alias = f"db{i}"
        con.execute(f"ATTACH '{p}' AS {alias} (READ_ONLY)")
        tabs = con.execute("SELECT table_name FROM information_schema.tables WHERE table_catalog = ? "
                           "AND table_schema = 'main'", [alias]).fetchall()
        for (t,) in tabs:
            if t not in seen:
                con.execute(f'CREATE TEMP VIEW "{t}" AS SELECT * FROM {alias}."{t}"')
                seen.add(t)
    d = _dir_path(ds)
    if d is not None and d.is_dir():
        for f in sorted(d.glob("*.parquet")):
            if f.stem not in seen:
                con.execute(f"CREATE TEMP VIEW \\"{f.stem}\\" AS SELECT * FROM read_parquet('{f.as_posix()}')")
                seen.add(f.stem)
    return con, sorted(seen)


def md(cols, rows, limit=50):
    if not rows:
        return "_(no rows)_"
    cell = lambda v: ("" if v is None else str(v)).replace("|", "\\\\|").replace("\\n", " ")
    head = "| " + " | ".join(map(str, cols)) + " |\\n|" + "|".join("---" for _ in cols) + "|\\n"
    body = "\\n".join("| " + " | ".join(cell(v) for v in row) + " |" for row in rows[:limit])
    return head + body + (f"\\n\\n_(first {limit} of {len(rows)} rows)_" if len(rows) > limit else "")


def safe_rows(cols, types, rows):
    int_types = {"TINYINT", "SMALLINT", "INTEGER", "BIGINT", "HUGEINT", "UTINYINT", "USMALLINT", "UINTEGER", "UBIGINT", "NUMBER"}
    mask = []
    for c, ty in zip(cols, types):
        is_int = str(ty).upper() in int_types or any(
            isinstance(r, (int,)) and not isinstance(r, bool) for row in rows for r in [row[cols.index(c)]] if r is not None
        )
        mask.append(is_count_col(c) or (is_int and str(c).lower() not in NOT_COUNTS))
    out = []
    for row in rows:
        out.append([suppress_count(v) if m else v for v, m in zip(row, mask)])
    return out


def write_csv(path: Path, cols, rows):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        for row in rows:
            w.writerow(["" if v is None else v for v in row])


def main():
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    cfg = load_config()
    ds = cfg["datasets"][DATASET]
    con, tables = connect(ds)
    summary, report = [], [f"# PROBE REPORT: {SLUG}", "", f"- dataset: `{DATASET}`", "",
                           "## Dataset landmines", ""] + [f"- {x}" for x in ds.get("landmines", [])]

    inv_rows = []
    for t in tables:
        try:
            n = con.execute(f'SELECT count(*) FROM "{t}"').fetchone()[0]
            inv_rows.append([t, suppress_count(n)])
            summary.append(["inventory", t, suppress_count(n), ""])
        except Exception as e:  # noqa: BLE001
            inv_rows.append([t, None])
            summary.append(["inventory_error", t, None, type(e).__name__])
    report += ["", "## Table inventory", "", md(["item", "n"], inv_rows, 200)]

    failed = 0
    for name, sql in PROBE_SQL.items():
        safe = re.sub(r"[^A-Za-z0-9_-]", "_", name)
        report += ["", f"## Query `{name}`", "", "```sql", sql.strip(), "```", ""]
        try:
            cur = con.execute(sql)
            cols = [d[0] for d in (cur.description or [])]
            types = [d[1] for d in (cur.description or [])]
            rows = cur.fetchall()
            bad = [c for c in cols if str(c).lower() in FORBIDDEN_ID_COLS]
            if bad:
                raise ValueError(f"result contains identifier column(s) {bad}; aggregate first")
            rows = safe_rows(cols, types, rows)
            write_csv(OUT / f"probe_{safe}.csv", cols, rows)
            report.append(md(cols, rows))
            summary.append(["query", name, suppress_count(len(rows)), "ok"])
        except Exception as e:  # noqa: BLE001
            failed += 1
            report.append(f"**FAILED**: {type(e).__name__}: {str(e)[:300]}")
            summary.append(["query", name, None, f"FAILED {type(e).__name__}"])
    if not PROBE_SQL:
        report += ["", "> PROBE_SQL is empty: only the inventory was produced. Edit probe/probe.py."]

    elapsed = time.time() - t0
    report += ["", f"_elapsed: {elapsed:.1f}s (budget: 30 min)_"]
    write_csv(OUT / "probe_summary.csv", ["section", "item", "n", "note"], summary)
    (OUT / "PROBE_REPORT.md").write_text("\\n".join(report) + "\\n", encoding="utf-8", newline="\\n")

    res = scan_directory(OUT)
    print(f"probe done in {elapsed:.1f}s; {failed} failed queries; dua_guard ok={res['ok']}")
    if not res["ok"]:
        print(res["violations"])
        return 2
    return 0  # failed queries are recorded in the report; a crash (non-zero) or a guard hit (2) aborts the pull


if __name__ == "__main__":
    sys.exit(main())
'''


# ---------------------------------------------------------------- local helpers
def _now() -> str:
    return datetime.now().astimezone().isoformat(timespec="seconds")


def _write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8", newline="\n")


def study_dir(root, slug: str) -> Path:
    if not SLUG_RE.match(slug or ""):
        raise SystemExit(f"bad slug '{slug}': use lowercase letters, digits, '-' or '_' (max 64)")
    return Path(root) / "studies" / slug


def _load_meta(root, slug: str) -> tuple[Path, dict]:
    d = study_dir(root, slug)
    mp = d / "meta.json"
    if not mp.is_file():
        raise SystemExit(f"study '{slug}' not found under {Path(root) / 'studies'}")
    return mp, json.loads(mp.read_text(encoding="utf-8"))


def _save_meta(mp: Path, meta: dict) -> None:
    meta["updated"] = _now()
    _write(mp, json.dumps(meta, ensure_ascii=False, indent=2) + "\n")


def render_proposal(meta: dict, landmines: list[str]) -> str:
    tpl_path = ROOT / "templates" / "PROPOSAL.md"
    tpl = tpl_path.read_text(encoding="utf-8") if tpl_path.is_file() else FALLBACK_TEMPLATE
    subs = {
        "slug": meta["slug"], "title": meta["title"], "dataset": meta["dataset"],
        "external": meta["external"] or "none", "archetype": meta["archetype"],
        "archetype_hint": ARCHETYPE_HINTS[meta["archetype"]], "date": meta["created"][:10],
        "landmines": "\n".join(f"- {x}" for x in landmines) or "- (none recorded)",
    }
    for k, v in subs.items():
        tpl = tpl.replace("{{" + k + "}}", v)
    return tpl


def init_study(root, slug, dataset, archetype, external=None, title=None, config=None) -> Path:
    cfg = load_config(config)
    for ds in filter(None, (dataset, external)):
        if ds not in cfg["datasets"]:
            raise SystemExit(f"unknown dataset '{ds}'. known: {', '.join(cfg['datasets'])}")
    if archetype not in ARCHETYPES:
        raise SystemExit(f"unknown archetype '{archetype}'. choose from: {', '.join(ARCHETYPES)}")
    d = study_dir(root, slug)
    if d.exists():
        raise SystemExit(f"study '{slug}' already exists at {d}")
    now = _now()
    meta = {"slug": slug, "title": title or slug, "dataset": dataset, "external": external,
            "archetype": archetype, "status": "probe_pending", "created": now, "updated": now,
            "history": [{"ts": now, "status": "probe_pending", "note": "init"}]}
    for sub in ("analysis", "out/probe", "out/analysis", "paper"):
        (d / sub).mkdir(parents=True, exist_ok=True)
        _write(d / sub / ".gitkeep", "")
    _write(d / "meta.json", json.dumps(meta, ensure_ascii=False, indent=2) + "\n")
    _write(d / "PROPOSAL.md", render_proposal(meta, cfg["datasets"][dataset].get("landmines", [])))
    _write(d / "probe" / "probe.py",
           PROBE_TEMPLATE.replace("__SLUG__", slug).replace("__DATASET__", dataset)
           .replace("__EXTERNAL__", external or "none"))
    return d


def set_status(root, slug, status, note=None) -> dict:
    if status not in STATUSES:
        raise SystemExit(f"bad status '{status}'. choose from: {', '.join(STATUSES)}")
    mp, meta = _load_meta(root, slug)
    meta["status"] = status
    meta.setdefault("history", []).append({"ts": _now(), "status": status, "note": note or ""})
    _save_meta(mp, meta)
    return meta


def list_studies(root) -> list[dict]:
    out = []
    base = Path(root) / "studies"
    if base.is_dir():
        for mp in sorted(base.glob("*/meta.json")):
            try:
                out.append(json.loads(mp.read_text(encoding="utf-8")))
            except (OSError, json.JSONDecodeError):
                out.append({"slug": mp.parent.name, "status": "CORRUPT_META"})
    return out


# ---------------------------------------------------------------- remote transport
class Remote:
    def __init__(self, cfg: dict, dry_run: bool = False):
        s = cfg.get("ssh") or {}
        missing = [k for k in ("host", "remote_root", "remote_python") if not s.get(k)]
        if missing:
            raise SystemExit(f"datasets.json ssh block lacks: {', '.join(missing)}")
        self.host, self.root, self.py = s["host"], s["remote_root"], s["remote_python"]
        self.image, self.medstat_dir = s.get("medstat_image"), s.get("medstat_dir")
        self.dry_run = dry_run

    # command builders (pure; unit-tested)
    def ssh_cmd(self, remote_cmd: str) -> list[str]:
        return ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=20", self.host, remote_cmd]

    def py_cmd(self, args: list[str], cwd: str | None = None, cd: bool = True) -> str:
        pre = f"cd {shlex.quote(cwd or self.root)} && " if cd else ""
        return f"{pre}PYTHONPATH={shlex.quote(self.root)} {shlex.quote(self.py)} " + " ".join(map(shlex.quote, args))

    @staticmethod
    def tar_create_cmd(base: Path, items: list[str]) -> list[str]:
        return ["tar", "czf", "-", *TAR_EXCLUDES, "-C", str(base), *items]

    def tar_extract_remote_cmd(self, dest: str | None = None) -> str:
        d = shlex.quote(dest or self.root)
        return f"mkdir -p {d} && tar xzf - -C {d}"

    def medstat_cmd(self, slug: str, script: str) -> str:
        study = f"{self.root}/studies/{slug}"
        return (f"cd {shlex.quote(study)} && rm -rf out/analysis && mkdir -p out/analysis && "
                f"docker run --rm --network none -u $(id -u):$(id -g) "
                f"-v {shlex.quote(self.medstat_dir)}:/medstat:ro -v {shlex.quote(study)}:/study -w /study "
                f"{shlex.quote(self.image)} Rscript {shlex.quote('analysis/' + script)}")

    # execution
    def _show(self, cmd) -> None:
        print("[dry-run] " + (cmd if isinstance(cmd, str) else " ".join(map(shlex.quote, cmd))))

    def run(self, remote_cmd: str, capture: bool = False) -> subprocess.CompletedProcess:
        cmd = self.ssh_cmd(remote_cmd)
        if self.dry_run:
            self._show(cmd)
            return subprocess.CompletedProcess(cmd, 0, "", "")
        try:
            return subprocess.run(cmd, capture_output=capture, text=capture, encoding="utf-8" if capture else None,
                                  errors="replace" if capture else None)
        except FileNotFoundError:
            raise SystemExit("`ssh` not found on PATH")

    def pipe(self, producer: list[str], consumer: list[str]) -> int:
        """producer | consumer over a binary pipe; returns 0 only if both succeed."""
        if self.dry_run:
            self._show(producer)
            self._show("   | " + " ".join(map(shlex.quote, consumer)))
            return 0
        try:
            p1 = subprocess.Popen(producer, stdout=subprocess.PIPE)
            p2 = subprocess.Popen(consumer, stdin=p1.stdout)
        except FileNotFoundError as e:
            raise SystemExit(f"command not found: {e.filename}")
        p1.stdout.close()
        rc2 = p2.wait()
        rc1 = p1.wait()
        return rc1 or rc2

    def push(self, base: Path, items: list[str], dest: str | None = None) -> None:
        present = [i for i in items if (Path(base) / i).exists()]
        if not present:
            raise SystemExit(f"nothing to push from {base}")
        rc = self.pipe(self.tar_create_cmd(Path(base), present), self.ssh_cmd(self.tar_extract_remote_cmd(dest)))
        if rc:
            raise SystemExit(f"push failed (rc={rc}): {', '.join(present)}")

    def pull(self, remote_dir: str, item: str, dest_dir: Path) -> None:
        dest_dir.mkdir(parents=True, exist_ok=True)
        prod = self.ssh_cmd(f"tar czf - -C {shlex.quote(remote_dir)} {shlex.quote(item)}")
        rc = self.pipe(prod, ["tar", "xzf", "-", "-C", str(dest_dir)])
        if rc:
            raise SystemExit(f"pull failed (rc={rc}): {remote_dir}/{item}")


def _swap_in(tmp_root: Path, rel: str, final: Path) -> None:
    """Replace `final` with tmp_root/rel after validating it locally."""
    src = tmp_root / rel
    if not src.is_dir():
        raise SystemExit(f"pulled archive lacks {rel}")
    res = scan_directory(src)
    if not res["ok"]:
        print(json.dumps(res, ensure_ascii=False, indent=2))
        raise SystemExit("local dua_guard re-check FAILED on pulled files; nothing installed")
    if final.exists():
        shutil.rmtree(final)
    final.parent.mkdir(parents=True, exist_ok=True)
    shutil.move(str(src), str(final))


def _remote_guard(remote: Remote, remote_dir: str, rel: str) -> bool:
    r = remote.run(remote.py_cmd(["-m", "workbench.dua_guard", "check", rel], cwd=remote_dir), capture=True)
    if r.returncode != 0:
        print(f"DUA GUARD FAILED on GT103 for {rel} (rc={r.returncode}); NOTHING was pulled.")
        print(r.stdout or "")
        print(r.stderr or "", file=sys.stderr)
        return False
    return True


def run_probe(root, slug, cfg, dry_run=False) -> int:
    _, meta = _load_meta(root, slug)
    d = study_dir(root, slug)
    if not (d / "probe" / "probe.py").is_file():
        raise SystemExit(f"{d / 'probe' / 'probe.py'} missing")
    remote = Remote(cfg, dry_run)
    rdir = f"{remote.root}/studies/{slug}"
    remote.push(ROOT, list(CORE_ITEMS))
    remote.push(Path(root), [f"studies/{slug}/probe"])
    r = remote.run(f"cd {shlex.quote(rdir)} && rm -rf out/probe && mkdir -p out/probe && "
                   + remote.py_cmd(["probe/probe.py"], cd=False), capture=True)
    print(r.stdout or "", end="")
    if r.returncode != 0:
        print(f"probe exited with rc={r.returncode}\n{r.stderr or ''}", file=sys.stderr)
        if r.returncode != 2:  # 2 = guard violation found by the probe itself; fall through so the guard reports it
            return r.returncode
    if not _remote_guard(remote, rdir, "out/probe"):
        return 2
    if r.returncode:
        return r.returncode  # unreachable in practice: rc 2 implies the guard failed above
    with tempfile.TemporaryDirectory(dir=d) as tmp:
        remote.pull(rdir, "out/probe", Path(tmp))
        if not dry_run:
            _swap_in(Path(tmp), "out/probe", d / "out" / "probe")
    rep = d / "out" / "probe" / "PROBE_REPORT.md"
    if not dry_run and rep.is_file():
        print("\n" + rep.read_text(encoding="utf-8"))
    return 0


def run_medstat(root, slug, script, cfg, dry_run=False) -> int:
    _load_meta(root, slug)
    d = study_dir(root, slug)
    sp = Path(script)
    if sp.is_absolute() or ".." in sp.parts or not script.strip():
        raise SystemExit("--script must be a relative path under analysis/ (no '..')")
    if not (d / "analysis" / sp).is_file():
        raise SystemExit(f"{d / 'analysis' / sp} not found")
    remote = Remote(cfg, dry_run)
    if not (remote.image and remote.medstat_dir):
        raise SystemExit("datasets.json ssh block lacks medstat_image / medstat_dir")
    rdir = f"{remote.root}/studies/{slug}"
    remote.push(Path(root), [f"studies/{slug}/analysis"])
    r = remote.run(remote.medstat_cmd(slug, sp.as_posix()), capture=True)
    print(r.stdout or "", end="")
    if r.returncode != 0:
        print(f"medstat run failed rc={r.returncode}\n{r.stderr or ''}", file=sys.stderr)
        return r.returncode
    if not _remote_guard(remote, rdir, "out/analysis"):
        return 2
    with tempfile.TemporaryDirectory(dir=d) as tmp:
        remote.pull(rdir, "out/analysis", Path(tmp))
        if not dry_run:
            _swap_in(Path(tmp), "out/analysis", d / "out" / "analysis")
    return 0


# ---------------------------------------------------------------- CLI
def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(prog="python -m workbench.study",
                                 description="Research Workbench v2 study orchestrator (local + GT103 over SSH).")
    ap.add_argument("--config", help="path to datasets.json (default: repo datasets.json or $WORKBENCH_CONFIG)")
    sub = ap.add_subparsers(dest="cmd", required=True)

    def add_root(p):
        p.add_argument("--root", default=str(ROOT), help="workbench root holding studies/ (default: repo root)")

    def add_dry(p):
        p.add_argument("--dry-run", action="store_true", help="print commands, execute nothing")

    p = sub.add_parser("init", help="create studies/<slug>/ with PROPOSAL.md and a starter probe")
    p.add_argument("slug")
    p.add_argument("--dataset", required=True)
    p.add_argument("--external")
    p.add_argument("--archetype", required=True, choices=ARCHETYPES)
    p.add_argument("--title")
    add_root(p)

    p = sub.add_parser("remote-inspect", help="run workbench.inspect_ds on GT103 (args after the subcommand)")
    p.add_argument("args", nargs=argparse.REMAINDER)
    add_dry(p)

    p = sub.add_parser("sync-code", help="push workbench/, datasets.json, reference/, PLAYBOOK.md, templates/ to GT103")
    add_dry(p)

    p = sub.add_parser("run-probe", help="push probe, run on GT103, guard, pull ONLY out/probe/")
    p.add_argument("slug")
    add_root(p)
    add_dry(p)

    p = sub.add_parser("run-medstat", help="run an R script in the MedStat docker image on GT103")
    p.add_argument("slug")
    p.add_argument("--script", required=True, help="path relative to studies/<slug>/analysis/")
    add_root(p)
    add_dry(p)

    p = sub.add_parser("set-status", help="set study status")
    p.add_argument("slug")
    p.add_argument("status", choices=STATUSES)
    p.add_argument("--note")
    add_root(p)

    p = sub.add_parser("list", help="list studies")
    add_root(p)
    return ap


def main(argv=None) -> int:
    try:
        sys.stdout.reconfigure(errors="replace")
        sys.stderr.reconfigure(errors="replace")
    except (AttributeError, ValueError):
        pass
    a = build_parser().parse_args(argv)
    if a.cmd == "init":
        d = init_study(a.root, a.slug, a.dataset, a.archetype, a.external, a.title, a.config)
        print(f"created {d}\nnext: edit PROPOSAL.md, edit probe/probe.py (PROBE_SQL), "
              f"then `python -m workbench.study run-probe {a.slug}`")
        return 0
    if a.cmd == "set-status":
        m = set_status(a.root, a.slug, a.status, a.note)
        print(f"{m['slug']}: {m['status']}")
        return 0
    if a.cmd == "list":
        rows = list_studies(a.root)
        if not rows:
            print("(no studies)")
            return 0
        print("| slug | status | dataset | archetype | updated | title |\n|---|---|---|---|---|---|")
        for m in rows:
            print(f"| {m.get('slug')} | {m.get('status')} | {m.get('dataset', '')}"
                  f"{('+' + m['external']) if m.get('external') else ''} | {m.get('archetype', '')} "
                  f"| {str(m.get('updated', ''))[:10]} | {m.get('title', '')} |")
        return 0

    cfg = load_config(a.config)
    if a.cmd == "remote-inspect":
        args = [x for x in a.args if x != "--"]
        if not args:
            raise SystemExit("usage: remote-inspect <health|tables|search|vocab> ...")
        remote = Remote(cfg, a.dry_run)
        r = remote.run(remote.py_cmd(["-m", "workbench.inspect_ds", *args]))
        if r.returncode:
            print("(if the remote says 'No module named workbench', run: python -m workbench.study sync-code)",
                  file=sys.stderr)
        return r.returncode
    if a.cmd == "sync-code":
        Remote(cfg, a.dry_run).push(ROOT, list(SYNC_ITEMS))
        print("synced: " + ", ".join(i for i in SYNC_ITEMS if (ROOT / i).exists()))
        return 0
    if a.cmd == "run-probe":
        return run_probe(a.root, a.slug, cfg, a.dry_run)
    if a.cmd == "run-medstat":
        return run_medstat(a.root, a.slug, a.script, cfg, a.dry_run)
    return 1


if __name__ == "__main__":
    sys.exit(main())
