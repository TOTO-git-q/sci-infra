"""Engram v5 CLI: recall, inspection, writes, migration, embedding, calibration and audited corrections."""
from __future__ import annotations

import argparse
import json
import sqlite3
import sys
import time

from .config import SYSTEMS, VALID_KINDS, default_config
from .render import render_recall
from .store import EngramStore, migrate_db


def main(argv: list[str] | None = None) -> int:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    ap = argparse.ArgumentParser(prog="engram", description="Engram v5 CLI")
    sub = ap.add_subparsers(dest="cmd", required=True)

    p = sub.add_parser("recall", help="Calibrated recall over the three memory systems")
    p.add_argument("query")
    p.add_argument("-n", "--limit", type=int, default=8)
    p.add_argument("-k", "--kind", choices=VALID_KINDS)
    p.add_argument("-m", "--memory", choices=SYSTEMS)
    p.add_argument("--history", action="store_true")
    p.add_argument("--loose", action="store_true")

    p = sub.add_parser("inspect", help="Show now.md (no args), full card(s) by id, or list by filter")
    p.add_argument("ids", nargs="*")
    p.add_argument("-p", "--project")
    p.add_argument("-k", "--kind", choices=VALID_KINDS)
    p.add_argument("-s", "--status", default="active")
    p.add_argument("-n", "--limit", type=int, default=20)

    p = sub.add_parser("remember", help="Write a memory card immediately")
    p.add_argument("--title", required=True)
    p.add_argument("--content", required=True)
    p.add_argument("-k", "--kind", choices=VALID_KINDS, default="fact")
    p.add_argument("-p", "--project", default="global")
    p.add_argument("--tags", nargs="*")
    p.add_argument("--supersedes")
    p.add_argument("--agent", default="cli")

    p = sub.add_parser("forget", help="Archive or mark card(s) superseded")
    p.add_argument("ids", nargs="+")
    p.add_argument("--reason", default="")
    p.add_argument("--replaced-by")

    sub.add_parser("stats", help="Show engine, GPU worker, and database health")
    sub.add_parser("embed", help="Embed all active cards missing unit vectors")

    p = sub.add_parser("migrate", help="Idempotently migrate database to the current schema")
    p.add_argument("--keep-linshu", action="store_true", help="Do not archive migrated-linshu rows")

    sub.add_parser("calibrate", help="Measure the null law of recall statistics on the shipped unrelated questions")

    p = sub.add_parser("correct", help="Apply an audited kind / event_date correction file to active cards")
    p.add_argument("file", help='JSON {"note": str, "kinds": {id: kind}, "event_dates": {id: date}}')

    p = sub.add_parser("audit", help="Check active cards against the harnesses' live configs and the disk")
    p.add_argument("--keep", nargs="*", default=[], help="Card ids reviewed and still true")
    p.add_argument("--note", default="", help="Why the kept cards still hold")
    p.add_argument("-n", "--limit", type=int, default=40)
    p.add_argument(
        "--learn-registry", nargs="*", default=[], metavar="FILE",
        help="Old MCP registry files (.claude.json, .mcp.json, mcp_config.json, config.toml) whose servers to remember",
    )

    args = ap.parse_args(argv)
    cfg = default_config()

    if args.cmd == "migrate":
        cfg.db_path.parent.mkdir(parents=True, exist_ok=True)
        con = sqlite3.connect(str(cfg.db_path), isolation_level=None)
        con.execute("PRAGMA journal_mode=WAL")
        steps = migrate_db(con, archive_linshu=not args.keep_linshu)
        con.close()
        for line in steps or ["already at the current schema"]:
            print(line)
        return 0

    need_gpu = args.cmd in ("recall", "embed", "calibrate")
    st = EngramStore(cfg, enable_gpu_worker=need_gpu, enable_reranker=args.cmd in ("recall", "calibrate"))
    try:
        if args.cmd == "recall":
            res = st.recall(
                args.query, limit=args.limit, kind=args.kind, memory=args.memory, history=args.history, loose=args.loose
            )
            print(render_recall(res))
        elif args.cmd == "inspect":
            joined = " ".join(args.ids).strip() if args.ids else None
            print(st.inspect(id=joined, project=args.project, kind=args.kind, status=args.status, limit=args.limit))
        elif args.cmd == "remember":
            print(
                st.remember(
                    args.title,
                    args.content,
                    kind=args.kind,
                    project=args.project,
                    tags=args.tags,
                    supersedes=args.supersedes,
                    source_agent=args.agent,
                )
            )
        elif args.cmd == "forget":
            print(st.forget(args.ids, reason=args.reason, replaced_by=args.replaced_by))
        elif args.cmd == "calibrate":
            t0 = time.perf_counter()
            cal = st.calibrate()
            print(f"calibrated on {cal.n_ref} active cards in {time.perf_counter() - t0:.1f}s: {cal.to_json()}")
        elif args.cmd == "correct":
            spec = json.loads(open(args.file, encoding="utf-8").read())
            audit = st.apply_corrections(kinds=spec.get("kinds"), event_dates=spec.get("event_dates"), note=spec["note"])
            print(
                f"kind changed {len(audit['kind'])} · event_date changed {len(audit['event_date'])} · "
                f"skipped {len(audit['skipped'])} (recorded in meta correction:{audit['at']})"
            )
        elif args.cmd == "audit":
            if args.learn_registry:
                added = st.learn_registry(args.learn_registry)
                print(f"remembered {len(added)} MCP server names: {', '.join(added) or '-'}")
            print(st.audit(keep=args.keep, note=args.note, agent="cli", limit=args.limit))
        elif args.cmd == "stats":
            print(st.stats_text())
        elif args.cmd == "embed":
            t0 = time.perf_counter()
            n = st.embed_missing(progress=lambda d, tot: print(f"\rEmbedded {d}/{tot} cards", end="", flush=True))
            print(f"\nDone: {n} cards embedded in {time.perf_counter() - t0:.1f}s")
            print(st.stats_text())
    finally:
        st.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
