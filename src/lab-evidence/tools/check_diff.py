"""Compare two dumps made by tests/baselines/make_check_baseline.py, number by number.

    python tools/check_diff.py <dir A (v3)> <dir B (v4)> [run name ...] [--json out.json]

For every number of every draft: was it read the same way, did its verdict change, is it tied to the same value.
Nothing is judged here; the output is the raw list of differences to be classified by a person.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

args = [a for a in sys.argv[1:] if not a.startswith("--")]
out_json = sys.argv[sys.argv.index("--json") + 1] if "--json" in sys.argv else ""
if out_json:
    args.remove(out_json)
A, B = Path(args[0]), Path(args[1])
names = args[2:] or [p.stem for p in sorted(A.glob("*.json")) if p.stem != "INDEX"]


def fact_key(f):
    return None if not f else (f["name"].lower(), f["facet"]) if f.get("role") != "doc" else ("doc", f.get("where") or f["name"])


def fact_str(f):
    if not f:
        return "—"
    if f.get("role") == "doc":
        return f"doc:{f.get('where') or f['name']}"
    return f"{f['name']}.{f['facet']} v{f['ver']}"


report = {}
for name in names:
    a = json.loads((A / f"{name}.json").read_bytes().decode("utf-8"))
    b = json.loads((B / f"{name}.json").read_bytes().decode("utf-8"))
    ka = {(m["seg"], m["start"], m["end"]): m for m in a["marks"]}
    kb = {(m["seg"], m["start"], m["end"]): m for m in b["marks"]}
    rows = []
    for k in sorted(set(ka) | set(kb)):
        ma, mb = ka.get(k), kb.get(k)
        if ma and not mb:
            kind = "only_a"
        elif mb and not ma:
            kind = "only_b"
        elif ma["status"] != mb["status"]:
            kind = "status"
        elif fact_key(ma["fact"]) != fact_key(mb["fact"]):
            kind = "binding"
        elif (ma["role"], ma["value"]) != (mb["role"], mb["value"]):
            kind = "reading"
        else:
            continue
        m = mb or ma
        rows.append({"kind": kind, "loc": m["loc"], "text": m["text"],
                     "a": None if not ma else {"status": ma["status"], "role": ma["role"], "value": ma["value"], "fact": fact_str(ma["fact"]), "strong": ma["strong"]},
                     "b": None if not mb else {"status": mb["status"], "role": mb["role"], "value": mb["value"], "fact": fact_str(mb["fact"]), "strong": mb["strong"], "note": mb.get("note", "")},
                     "context": m["context"]})
    ia = {(i["kind"], i["loc"], i["snippet"]) for i in a["issues"]}
    ib = {(i["kind"], i["loc"], i["snippet"]) for i in b["issues"]}
    report[name] = {"counts_a": a["counts"], "counts_b": b["counts"], "issues_a": len(a["issues"]), "issues_b": len(b["issues"]),
                    "marks": rows,
                    "issues_only_a": [i for i in a["issues"] if (i["kind"], i["loc"], i["snippet"]) not in ib],
                    "issues_only_b": [i for i in b["issues"] if (i["kind"], i["loc"], i["snippet"]) not in ia]}
    by = {}
    for r in rows:
        key = (r["kind"], (r["a"] or {}).get("status"), (r["b"] or {}).get("status"))
        by[key] = by.get(key, 0) + 1
    print(f"\n===== {name}: A {a['counts']} issues {len(a['issues'])}  |  B {b['counts']} issues {len(b['issues'])}")
    print("   differing numbers:", len(rows), {f"{k[0]}:{k[1]}->{k[2]}": v for k, v in sorted(by.items(), key=lambda x: -x[1])})
    for r in rows[:int(next((x.split('=')[1] for x in sys.argv if x.startswith('--show=')), 14))]:
        sa = f"{r['a']['status']}/{r['a']['role']}[{r['a']['fact']}]" if r["a"] else "(not read)"
        sb = f"{r['b']['status']}/{r['b']['role']}[{r['b']['fact']}]" if r["b"] else "(not read)"
        print(f"   {r['kind']:8} {r['loc']:7} {r['text']!r:12} {sa}  ->  {sb}   | {r['context'][:90]}")
    for i in report[name]["issues_only_b"][:6]:
        print(f"   + issue only in B: {i['kind']} {i['loc']} {i['snippet'][:50]!r} -> {i['msg'][:110]}")
    for i in report[name]["issues_only_a"][:6]:
        print(f"   - issue only in A: {i['kind']} {i['loc']} {i['snippet'][:50]!r} -> {i['msg'][:110]}")
if out_json:
    Path(out_json).write_bytes(json.dumps(report, ensure_ascii=False, indent=1).encode("utf-8"))
