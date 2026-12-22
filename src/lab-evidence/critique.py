"""critique.py — a blind scientific review of a project by a model of another family.  A command, not an MCP tool:
a review takes minutes, and an MCP tool call has sixty seconds and cannot be cancelled.

    python critique.py --project <id> --stage design|manuscript [--target <docx|pptx|md|pdf>] [--effort high|max]
                       [--dry-run] [--timeout 1500]

What leaves this machine: the project's recorded results (names, numbers, labels), its notes, the citations of its
sources, the text of --target if one is given, and short methods / limitations excerpts of open papers near the
question (limitations only where a paper has such a section).  It is written to <project root>/reviews/ first, so it
can be read before and after.

A DUA-restricted project is refused before anything is assembled: no packet, no file, no process.  Every project is
restricted unless it was cleared with brief(dua=false).

The review comes back as strict JSON in <project root>/reviews/<time>_<stage>.json.  It is asked for the things a
bench scientist would attack: mechanisms the data do not establish, controls that are missing (a tag-only or
carrier-only arm, the coating antigen in an ELISA, an isotype control), batch and cell-composition confounding,
statistics that count the same animal twice, and conclusions that go beyond what was measured.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sqlite3
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.dont_write_bytecode = True

MODEL = "gpt-6.3-astra"
CODEX_BATCH = Path(os.environ.get("LABEV_CODEX_BATCH") or Path(__file__).resolve().parents[2] / "skills/call-gpt/scripts/codex_batch.py")
EFFORTS = ("high", "max")

SCHEMA = {
    "type": "object", "additionalProperties": False,
    "required": ["verdict", "summary", "concerns", "not_assessed", "questions"],
    "properties": {
        "verdict": {"type": "string", "enum": ["sound", "concerns", "serious-concerns"]},
        "summary": {"type": "string"},
        "concerns": {"type": "array", "items": {
            "type": "object", "additionalProperties": False,
            "required": ["id", "severity", "category", "claim", "basis", "problem", "what_would_resolve", "confidence"],
            "properties": {
                "id": {"type": "string"},
                "severity": {"type": "string", "enum": ["P1", "P2", "P3"]},
                "category": {"type": "string", "enum": ["mechanism", "controls", "confounding", "statistics", "overreach",
                                                        "reproducibility", "other"]},
                "claim": {"type": "string"},
                "basis": {"type": "array", "items": {"type": "string"}},
                "problem": {"type": "string"},
                "what_would_resolve": {"type": "string"},
                "confidence": {"type": "string", "enum": ["high", "medium", "low"]}}}},
        "not_assessed": {"type": "array", "items": {"type": "string"}},
        "questions": {"type": "array", "items": {"type": "string"}}}}

FOCUS = [
    "biological mechanism: which step of the proposed mechanism is shown and which is assumed",
    "missing wet-lab controls: tag-only / carrier-only / vehicle arms, the coating antigen and its tag in an ELISA, "
    "isotype and secondary-only controls, a non-targeting construct",
    "confounding: batch, plate, litter, cage, sex, age, cell composition, sequencing depth",
    "statistics: the unit of replication (animals, not wells or cells), multiplicity, a P value without an effect size",
    "conclusions that go beyond what was measured (species, dose, time point, in vitro to in vivo)",
]
RULES = [
    "Judge only from the material in this packet. Do not browse, do not run anything.",
    "Every concern names what it rests on: result names from `results`, or a quoted passage from `target_text` or `neighbours`.",
    "For every concern say which observation or control would settle it.",
    "No comments on wording, formatting or style. No praise.",
    "If the packet does not let you assess something, list it under not_assessed instead of guessing.",
]


def ledger(path: Path) -> sqlite3.Connection:
    c = sqlite3.connect(f"file:{path.as_posix()}?mode=ro", uri=True, timeout=10)
    c.row_factory = sqlite3.Row
    return c


def project_row(c: sqlite3.Connection, pid: str) -> dict | None:
    cols = [r[1] for r in c.execute("PRAGMA table_info(project)")]
    r = c.execute("SELECT * FROM project WHERE id=? COLLATE NOCASE", (pid,)).fetchone()
    if r is None:
        return None
    d = dict(r)
    d["dua"] = d["dua"] if "dua" in cols else 1      # a ledger without the flag cannot say a project is clear
    return d


def results(c: sqlite3.Connection, pid: str, cap: int = 400) -> list[dict]:
    out = []
    for r in c.execute("SELECT name, kind, num, lo, hi, p, n, extra, unit, label, body, formula, panel, sweep, ver "
                       "FROM value WHERE project=? AND current=1 ORDER BY name LIMIT ?", (pid, cap)):
        d = {"name": r["name"]}
        if r["kind"] == "num":
            d.update({k: r[k] for k in ("num", "lo", "hi", "p", "n") if r[k] is not None})
            extra = {k: v for k, v in (json.loads(r["extra"] or "{}")).items() if k not in ("digits", "deps") and isinstance(v, (int, float))}
            if extra:
                d["more"] = extra
        elif r["kind"] == "text":
            d["text"] = (r["body"] or "")[:400]
        elif r["kind"] == "table":
            b = json.loads(r["body"] or "{}")
            d["table"] = {"columns": b.get("columns", [])[:12], "rows": b.get("rows", [])[:12], "n_rows": len(b.get("rows", []))}
        else:
            d["file"] = Path(str(json.loads(r["body"] or "{}").get("path", ""))).name
        for k in ("unit", "label", "formula", "panel", "sweep"):
            if r[k]:
                d[k] = r[k]
        out.append(d)
    return out


def neighbours(question: str, k: int = 6) -> tuple[list[dict], str]:
    """Open papers near the question, with a methods excerpt and (only where the paper has one) its limitations."""
    try:
        from labev import corpus, search

        cp = corpus.get()
        if not cp.available() or not cp.usable_vectors():
            return [], ""
        qv = search.query_vec(question)
        if qv is None:
            return [], ""
        ids = list(dict.fromkeys([i for i, _ in cp.neighbours(qv, "topic", k)] + [i for i, _ in cp.neighbours(qv, "methods", k)]))[:k]
        papers = cp.papers(ids)
        out = []
        for i in ids:
            p = papers[i]
            item = {"title": p["title"], "year": p["year"], "journal": p["journal"], "id": p["pmcid"] or p["pmid"] or p["doi"]}
            for kind, cap in (("methods", 900), ("limitations", 700)):
                row = cp.db.execute("SELECT text FROM sections WHERE paper_id=? AND kind=? AND coalesce(text,'')<>'' "
                                    "ORDER BY char_len DESC LIMIT 1", (i, kind)).fetchone()
                if row:
                    item[kind] = row[0][:cap]
            out.append(item)
        return out, cp.meta().get("corpus_version", "")
    except Exception as exc:  # the review can run without neighbours; say so in the packet
        return [{"note": f"neighbours unavailable: {type(exc).__name__}: {exc}"}], ""


def build_packet(c: sqlite3.Connection, proj: dict, stage: str, target: str) -> dict:
    pid = proj["id"]
    notes = [{"kind": r["kind"], "status": r["status"], "text": r["text"][:600]} for r in
             c.execute("SELECT kind, status, text FROM note WHERE project=? ORDER BY id", (pid,))]
    sources = [{"title": r["title"], "year": r["year"], "venue": r["venue"], "id": r["pmcid"] or r["pmid"] or r["doi"] or r["url"]}
               for r in c.execute("SELECT s.* FROM source s JOIN project_source ps ON ps.source_id=s.id WHERE ps.project=? "
                                  "ORDER BY ps.added", (pid,))]
    near, corpus_version = neighbours(proj["question"] or pid)
    packet = {
        "task": ("Blind review of a study DESIGN before the experiments are run: find what would make the planned result "
                 "uninterpretable." if stage == "design" else
                 "Blind review of a MANUSCRIPT's scientific content against the results it was written from."),
        "stage": stage, "project": {"id": pid, "question": proj["question"]},
        "focus": FOCUS, "rules": RULES,
        "results": results(c, pid), "notes": notes, "sources": sources, "neighbours": near,
        "deliver": "Fill the schema. Order concerns by severity: P1 would change the conclusion, P2 weakens it, P3 is worth a sentence.",
    }
    if target:
        from labev import textio

        segs, _ = textio.load_segments(target)
        text = "\n".join(f"[{s.loc}] {s.text}" for s in segs)
        packet["target_text"] = text[:60000]
        packet["target_truncated"] = len(text) > 60000
        packet["target_name"] = Path(target).name
    packet["_corpus_version"] = corpus_version
    return packet


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--project", required=True)
    ap.add_argument("--stage", required=True, choices=["design", "manuscript"])
    ap.add_argument("--target", default="")
    ap.add_argument("--effort", default="high", choices=EFFORTS)
    ap.add_argument("--timeout", type=int, default=1500)
    ap.add_argument("--ledger", type=Path, default=Path(os.environ.get("LABEV_HOME") or HERE / "state") / "evidence.db")
    ap.add_argument("--dry-run", action="store_true", help="assemble the packet and stop; nothing is sent")
    a = ap.parse_args(argv)

    if not a.ledger.is_file():
        print(f"no ledger at {a.ledger}", file=sys.stderr)
        return 2
    c = ledger(a.ledger)
    try:
        proj = project_row(c, a.project)
        if proj is None:
            print(f"no project '{a.project}'", file=sys.stderr)
            return 2
        if proj["dua"] != 0:
            # The one hard stop.  Nothing has been read beyond the project row and nothing is written or started.
            print(f"refused: project '{proj['id']}' is DUA-restricted, so nothing about it is sent to an outside model. "
                  f"(A project is restricted unless it was cleared with brief(project='{proj['id']}', dua=false).)", file=sys.stderr)
            return 3
        if a.target and not Path(a.target).is_file():
            print(f"target not found: {a.target}", file=sys.stderr)
            return 2
        packet = build_packet(c, proj, a.stage, a.target)
        ledger_sha = hashlib.sha256(a.ledger.read_bytes()).hexdigest()
    finally:
        c.close()
    corpus_version = packet.pop("_corpus_version", "")
    root = Path(proj["root"]) if proj.get("root") and Path(proj["root"]).is_dir() else a.ledger.parent / "reviews" / proj["id"]
    stamp = time.strftime("%Y%m%d-%H%M%S")
    run = root / "reviews" / f"{stamp}_{a.stage}" if root != a.ledger.parent / "reviews" / proj["id"] else root / f"{stamp}_{a.stage}"
    run.mkdir(parents=True, exist_ok=True)
    payload = run / "payload.json"
    schema = run / "schema.json"
    payload.write_bytes(json.dumps(packet, ensure_ascii=False, indent=1).encode("utf-8"))
    schema.write_bytes(json.dumps(SCHEMA, indent=1).encode("utf-8"))
    meta = {"project": proj["id"], "stage": a.stage, "target": a.target, "model": MODEL, "effort": a.effort,
            "packet": str(payload), "packet_sha256": hashlib.sha256(payload.read_bytes()).hexdigest(),
            "ledger_sha256": ledger_sha, "corpus_version": corpus_version, "started": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
            "results_sent": len(packet["results"]), "neighbours_sent": len(packet["neighbours"])}
    if a.dry_run:
        print(json.dumps({**meta, "dry_run": True}, ensure_ascii=False, indent=1))
        return 0
    if not CODEX_BATCH.is_file():
        print(f"call-gpt is not where it is expected: {CODEX_BATCH}", file=sys.stderr)
        return 2
    out_dir = run / "out"
    cmd = [sys.executable, str(CODEX_BATCH), "review", "--model", MODEL, "--effort", a.effort, "--cwd", str(run),
           "--schema", str(schema), "--payload", str(payload), "--out", str(out_dir), "--timeout", str(a.timeout)]
    t0 = time.monotonic()
    try:
        proc = subprocess.run(cmd, stdin=subprocess.DEVNULL, capture_output=True, timeout=a.timeout + 120)
    except subprocess.TimeoutExpired:
        print(f"the review did not come back within {a.timeout + 120} s (run directory: {run})", file=sys.stderr)
        return 4
    meta["seconds"] = round(time.monotonic() - t0, 1)
    line = (proc.stdout.decode("utf-8", "replace").strip().splitlines() or ["{}"])[-1]
    try:
        meta["codex_batch"] = json.loads(line)
    except ValueError:
        meta["codex_batch"] = {"raw": line[:400]}
    result = out_dir / "output.json"
    if proc.returncode != 0 or not result.is_file():
        print(f"the review failed (exit {proc.returncode}): {line[:300]}\nrun directory: {run}", file=sys.stderr)
        return 4
    review = json.loads(result.read_bytes().decode("utf-8-sig"))
    missing = [k for k in SCHEMA["required"] if k not in review]
    if missing:
        print(f"the review came back without {missing}; raw output kept in {result}", file=sys.stderr)
        return 4
    final = run.parent / f"{stamp}_{a.stage}.json"
    final.write_bytes(json.dumps({"meta": meta, "review": review}, ensure_ascii=False, indent=1).encode("utf-8"))
    sev = {s: sum(1 for x in review["concerns"] if x["severity"] == s) for s in ("P1", "P2", "P3")}
    print(json.dumps({"ok": True, "review": str(final), "verdict": review["verdict"], "concerns": sev,
                      "seconds": meta["seconds"], "model": MODEL, "effort": a.effort}, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
