#!/usr/bin/env python3
"""Validate skills/omicstat/pipelines.json against the module registry.

Every pipeline step must name installed modules, declared planned gaps or
upstream work; every edge must join installed modules of its pipeline, run with
the step order, and (for from_run edges) carry a handoff type the upstream
module emits and the downstream module accepts.  Edges into modules whose
module.json does not yet declare handoff.inputs are reported as warnings.

The registry is compiled from skills/*/module.json in memory, so this check
never depends on a stale registry.json.  Exit 1 on any error (or any warning
with --strict).
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from omicstat_core.spec import build_registry, load_pipelines, module_records, validate_pipelines  # noqa: E402


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--strict", action="store_true", help="fail on warnings too")
    parser.add_argument("--quiet", action="store_true", help="print only the summary line")
    args = parser.parse_args()
    registry = build_registry(module_records(ROOT), ROOT)
    pipelines = load_pipelines(ROOT / "skills/omicstat/pipelines.json")
    errors, warnings = validate_pipelines(pipelines, registry)
    status = {m["name"]: m.get("status") for m in module_records(ROOT)}
    for name in pipelines.get("candidate_modules") or {}:
        if status.get(name) != "candidate":
            errors.append("candidate_modules: %s has no module.json with status candidate" % name)
    if not args.quiet:
        for line in errors:
            print("ERROR  " + line)
        for line in warnings:
            print("WARN   " + line)
    steps = sum(len(p.get("steps", [])) for p in pipelines["pipelines"])
    edges = sum(len(p.get("edges", [])) for p in pipelines["pipelines"]) + len(pipelines.get("empirical_edges", []))
    failed = bool(errors) or (args.strict and bool(warnings))
    print("%s: %d pipelines, %d steps, %d edges checked against %d modules; %d error(s), %d warning(s)"
          % ("FAIL" if failed else "PASS", len(pipelines["pipelines"]), steps, edges, registry["count"],
             len(errors), len(warnings)))
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
