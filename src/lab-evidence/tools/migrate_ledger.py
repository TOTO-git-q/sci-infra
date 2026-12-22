"""Bring a version-3 ledger to version 4, once, behind a verified backup.

    python tools/migrate_ledger.py <evidence.db> [--non-dua PROJECT ...] [--backup-dir DIR] [--report FILE]

What it does, in this order:
  1. checks the old file (nothing that would make the new uniqueness rules fail);
  2. takes an online backup next to it (or in --backup-dir) and checks the backup;
  3. upgrades the file in one transaction;
  4. recomputes the ledger's own vectors one text at a time (the old ones were computed in batches, which this
     quantised model does not reproduce exactly) and stores each next to the digest of its text; the rows stay the
     same rows, the report says how close the old vectors were;
  5. compares the upgraded file with the backup, table by table, row by row;
  6. proves that a connection without the version-4 guard can no longer write.
If step 5 or 6 fails the backup is put back and the exit code is 2.

Every project is DUA-restricted after the upgrade.  --non-dua names the projects that hold no restricted data.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sqlite3
import sys
import time
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.dont_write_bytecode = True

from labev import embed, search, store as S  # noqa: E402

V3 = {
    "project": ["id", "question", "root", "created", "updated"],
    "source": ["id", "doi", "pmid", "pmcid", "arxiv", "url", "path", "sha", "title", "authors", "year", "venue", "volume",
               "issue", "pages", "kind", "abstract", "cited_by", "oa_url", "text_status", "text_origin", "fetched", "meta"],
    "project_source": ["project", "source_id", "added"],
    "passage": ["id", "source_id", "idx", "section", "kind", "text"],
    "vec": ["kind", "ref", "v"],
    "value": ["id", "project", "name", "ver", "current", "kind", "num", "lo", "hi", "p", "n", "extra", "unit", "label",
              "body", "formula", "origin", "created", "session"],
    "note": ["id", "project", "kind", "text", "status", "created", "closed", "session"],
    "event": ["id", "project", "ts", "kind", "text"],
    "draft": ["project", "path", "checked", "sha", "summary"],
    "binding": ["project", "path", "loc", "shown", "name", "facet", "ver"],
    "cache": ["key", "data", "ts"],
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def ro(path: Path) -> sqlite3.Connection:
    c = sqlite3.connect(f"file:{path.as_posix()}?mode=ro", uri=True)
    c.row_factory = sqlite3.Row
    return c


def rows(c: sqlite3.Connection, table: str) -> Counter:
    cols = ",".join(V3[table])
    return Counter(tuple(r) for r in c.execute(f"SELECT {cols} FROM {table}"))


def precheck(c: sqlite3.Connection) -> list[str]:
    bad = []
    if c.execute("PRAGMA user_version").fetchone()[0] != 0:
        bad.append("not a version-3 ledger (user_version is not 0)")
        return bad
    for k in S.STRONG_IDS:
        seen: dict[str, list[int]] = {}
        for sid, raw in c.execute(f"SELECT id, {k} FROM source"):
            n = S.norm_id(k, raw)
            if raw not in (None, "") and n is None:
                bad.append(f"S{sid}: {k} '{raw}' is not a valid {k}")
            if n:
                seen.setdefault(n, []).append(sid)
        for n, sids in seen.items():
            if len(sids) > 1:
                bad.append(f"{k} {n} is on several sources: {', '.join('S%d' % s for s in sids)}")
    n = c.execute("SELECT count(*) FROM (SELECT 1 FROM passage GROUP BY source_id, idx HAVING count(*)>1)").fetchone()[0]
    if n:
        bad.append(f"{n} passage numbers are used twice within a source")
    n = c.execute("SELECT count(*) FROM (SELECT 1 FROM value WHERE current=1 GROUP BY project, name HAVING count(*)>1)").fetchone()[0]
    if n:
        bad.append(f"{n} value names have more than one current version")
    return bad


def recompute_vectors(c: sqlite3.Connection, st: S.Store) -> dict:
    prof = embed.profile_id()
    out: dict = {"profile": prof, "recomputed": 0, "old_vs_new_cosine": {}}
    if not prof:
        out["note"] = "embedding model not available: vectors left as they were (they will be recomputed when needed)"
        return out
    t0 = time.perf_counter()
    for kind in ("p", "v", "n"):
        refs = [r[0] for r in c.execute("SELECT ref FROM vec WHERE kind=? ORDER BY ref", (kind,))]
        texts = search.texts_for(st, kind, refs)
        refs = [r for r in refs if r in texts]
        if not refs:
            continue
        cos = []
        for i in range(0, len(refs), 64):
            part = refs[i:i + 64]
            fresh = embed.encode([texts[r] for r in part])
            olds = {r["ref"]: r["v"] for r in c.execute(
                f"SELECT ref, v FROM vec WHERE kind=? AND ref IN ({','.join('?' * len(part))})", [kind] + part)}
            cos += [float(embed.unpack(olds[r]) @ v) for r, v in zip(part, fresh)]
            st.put_vecs(kind, {r: (embed.pack(v), embed.digest(texts[r])) for r, v in zip(part, fresh)}, prof)
        out["recomputed"] += len(refs)
        out["old_vs_new_cosine"][kind] = {"n": len(cos), "min": round(min(cos), 4), "mean": round(sum(cos) / len(cos), 4)}
    out["seconds"] = round(time.perf_counter() - t0, 1)
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ledger", type=Path)
    ap.add_argument("--non-dua", nargs="*", default=[], metavar="PROJECT")
    ap.add_argument("--backup-dir", type=Path)
    ap.add_argument("--report", type=Path)
    a = ap.parse_args()
    ledger: Path = a.ledger.resolve()
    report: dict = {"ledger": str(ledger), "started": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "ok": False}

    def finish(code: int) -> int:
        text = json.dumps(report, ensure_ascii=False, indent=1)
        if a.report:
            a.report.write_bytes(text.encode("utf-8"))
        print(text)
        return code

    with ro(ledger) as c:
        problems = precheck(c)
    if problems:
        report["precheck"] = problems
        return finish(2)
    report["precheck"] = "clean"

    backup = (a.backup_dir or ledger.parent / "backups") / f"{ledger.stem}.pre_v4.{time.strftime('%Y%m%d-%H%M%S')}.db"
    backup.parent.mkdir(parents=True, exist_ok=True)
    src = sqlite3.connect(f"file:{ledger.as_posix()}?mode=ro", uri=True, timeout=30)
    dst = sqlite3.connect(backup)
    with dst:
        src.backup(dst, pages=4096, sleep=0.01)
    dst.execute("PRAGMA journal_mode=DELETE")
    ok = dst.execute("PRAGMA integrity_check").fetchone()[0]
    dst.close()
    src.close()
    report["backup"] = {"path": str(backup), "bytes": backup.stat().st_size, "sha256": sha256(backup), "integrity_check": ok}
    if ok != "ok":
        return finish(2)

    with ro(backup) as b:
        before = {t: rows(b, t) for t in V3}
        fts_before = b.execute("SELECT count(*) FROM passage_fts").fetchone()[0]

    c = S.connect(ledger)
    try:
        S.upgrade(c, came_from="v3")
        for pid in a.non_dua:
            n = c.execute("UPDATE project SET dua=0 WHERE id=? COLLATE NOCASE", (pid,)).rowcount
            report.setdefault("non_dua", {})[pid] = "cleared" if n else "no such project"
    finally:
        c.close()
    st = S.Store(ledger)
    vec_keys_before = {(r[0], r[1]) for r in before["vec"]}
    report["vectors"] = recompute_vectors(st.db, st)

    checks: dict = {}
    after_c = st.db
    for t in V3:
        after = rows(after_c, t)
        if t == "vec":         # same rows (kind, ref); the vectors themselves were recomputed, see report["vectors"]
            same = {(r[0], r[1]) for r in after} == vec_keys_before
        elif t == "source":    # identifiers are stored in canonical spelling from now on; compare them that way
            def canon(row):
                d = dict(zip(V3["source"], row))
                for k in S.STRONG_IDS:
                    d[k] = S.norm_id(k, d[k])
                return tuple(d[k] for k in V3["source"])
            same = Counter(canon(r) for r in before[t]) == Counter(canon(r) for r in after)
        elif t != "vec":
            same = before[t] == after
        checks[t] = {"rows_before": sum(before[t].values()), "rows_after": sum(after.values()), "identical": bool(same)}
    checks["passage_fts"] = {"rows_before": fts_before, "rows_after": after_c.execute("SELECT count(*) FROM passage_fts").fetchone()[0]}
    checks["dangling_bindings"] = after_c.execute(
        "SELECT count(*) FROM binding b WHERE NOT EXISTS (SELECT 1 FROM value v WHERE v.project=b.project AND v.name=b.name "
        "AND v.ver=b.ver)").fetchone()[0]
    checks["duplicate_binding_rows"] = after_c.execute(
        "SELECT coalesce(sum(n-1),0) FROM (SELECT count(*) n FROM binding GROUP BY project,path,loc,shown,name,facet,ver "
        "HAVING count(*)>1)").fetchone()[0]
    checks["editions"] = {"sources_with_text": after_c.execute("SELECT count(DISTINCT source_id) FROM passage").fetchone()[0],
                          "editions": after_c.execute("SELECT count(*) FROM edition").fetchone()[0],
                          "passages_covered": after_c.execute("SELECT coalesce(sum(n),0) FROM edition").fetchone()[0]}
    checks["current_and_history"] = dict(zip(("current", "history", "formulas"), after_c.execute(
        "SELECT sum(current=1), sum(current=0), sum(current=1 AND coalesce(formula,'')<>'') FROM value").fetchone()))
    checks["projects_dua"] = {r["id"]: r["dua"] for r in after_c.execute("SELECT id, dua FROM project")}
    checks["user_version"] = after_c.execute("PRAGMA user_version").fetchone()[0]
    checks["integrity_check"] = after_c.execute("PRAGMA integrity_check").fetchone()[0]
    st.close()

    old = sqlite3.connect(ledger)
    n0 = old.execute("SELECT count(*) FROM event").fetchone()[0]
    refused = []
    for sql in ("INSERT INTO event(project,ts,kind,text) VALUES('x','t','k','v3 writer')",
                "UPDATE value SET current=0 WHERE id=(SELECT min(id) FROM value)",
                "DELETE FROM binding WHERE rowid=(SELECT min(rowid) FROM binding)",
                "DELETE FROM passage WHERE id=(SELECT min(id) FROM passage)"):
        try:
            old.execute(sql)
            old.commit()
            refused.append(f"NOT REFUSED: {sql}")
        except sqlite3.DatabaseError as exc:
            refused.append(str(exc))
    checks["old_writer"] = {"answers": sorted(set(refused)), "events_unchanged": old.execute("SELECT count(*) FROM event").fetchone()[0] == n0}
    old.close()
    report["checks"] = checks

    good = (all(v.get("identical", True) and v.get("rows_before") == v.get("rows_after") for k, v in checks.items()
                if isinstance(v, dict) and "rows_before" in v)
            and checks["dangling_bindings"] == 0 and checks["user_version"] == S.SCHEMA_VERSION
            and checks["integrity_check"] == "ok" and checks["old_writer"]["events_unchanged"]
            and all(S.GUARD in x or "immutable" in x or "never deleted" in x for x in checks["old_writer"]["answers"])
            and checks["editions"]["sources_with_text"] == checks["editions"]["editions"]
            and checks["editions"]["passages_covered"] == checks["passage"]["rows_after"])
    report["ok"] = bool(good)
    if not good:
        back = sqlite3.connect(backup)
        live = sqlite3.connect(ledger)
        with live:
            back.backup(live)
        live.close()
        back.close()
        report["restored_from_backup"] = True
        return finish(2)
    return finish(0)


if __name__ == "__main__":
    raise SystemExit(main())
