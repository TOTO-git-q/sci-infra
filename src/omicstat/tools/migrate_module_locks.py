#!/usr/bin/env python3
"""Convert module_lock.json v1 to v2 without re-sealing anything.

A lock is converted only when every blocking file of its v1 inventory
(executable code, calls registry, golden manifest, and the shared runtime files
of Python-lane locks) still has the sealed bytes; advisory drift (prose,
sealing tools, env definitions) is kept as recorded and reported.  The v2 record
keeps the same hashes, split into blocking code_hashes and advisory doc_hashes,
and adds the shared-runtime fingerprint of the current tree, which is the
runtime the goldens were produced with (git: no shared-runtime change after the
I5 reseal).  --check reports what would change and writes nothing.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "mcp"))
from module_seal import LOCK_V1, _check_inventory, build_v2, is_doc_path  # noqa: E402


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="report only; write nothing")
    args = parser.parse_args()
    converted, refused, advisory = [], [], []
    for path in sorted((ROOT / "skills").glob("*/module_lock.json")):
        record = json.loads(path.read_text())
        module = path.parent.name
        if record.get("schema") != LOCK_V1:
            continue
        problems: list = []
        drift = _check_inventory(ROOT, record.get("files"), problems)
        blocking = [d for d in drift if not is_doc_path(d.split(": ", 1)[1])]
        if problems or blocking:
            refused.append((module, (problems + blocking)[:3]))
            continue
        if len(drift) > len(blocking):
            advisory.append((module, len(drift) - len(blocking)))
        if not args.check:
            path.write_text(json.dumps(build_v2(ROOT, module, record), indent=2, sort_keys=True) + chr(10),
                            encoding="utf-8")
        converted.append(module)
    print("%s %d lock(s); refused %d" % ("would convert" if args.check else "converted", len(converted), len(refused)))
    for module, count in advisory:
        print("  advisory drift kept in doc_hashes %s: %d file(s)" % (module, count))
    for module, why in refused:
        print("  REFUSED %s: %s" % (module, "; ".join(why)))
    return 1 if refused else 0


if __name__ == "__main__":
    raise SystemExit(main())
