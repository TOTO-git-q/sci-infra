"""Compare newly arrived atoms with the rest of their library and record signals."""
from __future__ import annotations

import argparse
import json
import math
from collections import defaultdict
from contextlib import closing
from pathlib import Path
from statistics import median

from . import db, ids

CONTEXT_TYPES = {"organism", "modality", "stage", "population"}
FIRST_SEEN_TYPES = {"tool", "method", "dataset", "platform", "adjuvant", "target"}

_KINDS = ("conflict", "outlier", "first_seen", "gap_answered")
_LAST_ATOM_ID = "collide_last_atom_id"
_HOOK_TYPE = "substr(mine.hook_key, 1, instr(mine.hook_key || ':', ':') - 1)"
_OPPOSING_DIRECTIONS = {
    "increase": ("decrease", "none"),
    "decrease": ("increase", "none"),
    "none": ("increase", "decrease"),
}


def _first_seen(con, atom):
    rows = con.execute(
        f"""
        SELECT DISTINCT mine.hook_key, h.label
        FROM atom_hooks AS mine JOIN hooks AS h USING (hook_key)
        WHERE mine.atom_id = ? AND mine.role IN ('subject', 'object')
          AND {_HOOK_TYPE} IN (?, ?, ?, ?, ?, ?)
          AND NOT EXISTS (
              SELECT 1 FROM atom_hooks AS ah JOIN atoms AS a USING (atom_id)
              WHERE ah.hook_key = mine.hook_key AND a.paper_key <> ?
          )
          AND NOT EXISTS (
              SELECT 1 FROM signals AS s JOIN atoms AS a USING (atom_id)
              WHERE s.kind = 'first_seen' AND s.hook_key = mine.hook_key AND a.paper_key = ?
          )
        ORDER BY mine.hook_key
        """,
        (atom["atom_id"], *sorted(FIRST_SEEN_TYPES), atom["paper_key"], atom["paper_key"]),
    )
    for hook_key, label in rows:
        yield "first_seen", hook_key, None, {"label": label}


def _number(value):
    try:
        number = float(str(value).strip().replace(",", "").removesuffix("%"))
    except ValueError:
        return None
    return number if math.isfinite(number) else None


def _parameter_key(atom):
    return ids.slug(atom["subject"]), ids.slug(atom["relation"])


def _unit(atom):
    return (atom["unit"] or "").strip().casefold()


def _numeric_did_atoms(con):
    candidates = defaultdict(list)
    for row in con.execute(
        "SELECT atom_id, paper_key, subject, relation, value, unit FROM atoms WHERE kind = 'did'"
    ):
        value = _number(row["value"])
        if value is not None:
            candidates[_parameter_key(row)].append((row["paper_key"], _unit(row), value, row["atom_id"]))
    return candidates


def _finite_median(numbers):
    middle = median(numbers)
    if math.isinf(middle):
        # The sum of two finite middle values can overflow before averaging.
        return 2 * median(number / 2 for number in numbers)
    return middle


def _outlier(atom, value, candidates):
    key = _parameter_key(atom)
    unit = _unit(atom)
    others = [(paper, number, atom_id) for paper, other_unit, number, atom_id in candidates.get(key, ())
              if paper != atom["paper_key"] and unit == other_unit]
    per_paper = defaultdict(list)
    for paper, number, _ in others:
        per_paper[paper].append(number)
    if len(per_paper) < 5:
        return None

    _, low, low_atom = min(others, key=lambda other: (other[1], other[2]))
    _, high, high_atom = max(others, key=lambda other: (other[1], -other[2]))
    if low <= value <= high:
        return None
    return "outlier", f"param:{key[0]}.{key[1]}", low_atom if value < low else high_atom, {
        "value": value,
        "unit": atom["unit"],
        "min": low,
        "max": high,
        "median": _finite_median([_finite_median(numbers) for numbers in per_paper.values()]),
        "n_papers": len(per_paper),
    }


def _context_diff(context_a, context_b):
    a = json.loads(context_a) if context_a else {}
    b = json.loads(context_b) if context_b else {}
    differences = {}
    for key in sorted(a.keys() | b.keys()):
        left, right = a.get(key), b.get(key)
        if str(left).strip().casefold() != str(right).strip().casefold():
            differences[key] = [left, right]
    return differences


def _conflicts(con, atom):
    evidence = json.loads(atom["evidence_json"]) if atom["evidence_json"] else {}
    direction = evidence.get("direction")
    if not isinstance(direction, str) or direction not in _OPPOSING_DIRECTIONS:
        return
    rows = con.execute(
        f"""
        SELECT b.atom_id, b.context_json, json_extract(b.evidence_json, '$.direction') AS direction,
               min(CASE WHEN mine.role = 'object' THEN mine.hook_key END) AS object_key,
               json_group_array(DISTINCT mine.hook_key) AS shared
        FROM atom_hooks AS mine
        JOIN atom_hooks AS matched ON matched.hook_key = mine.hook_key AND matched.role = mine.role
        JOIN atoms AS b ON b.atom_id = matched.atom_id
        WHERE mine.atom_id = ? AND mine.role IN ('subject', 'object')
          AND {_HOOK_TYPE} NOT IN (?, ?, ?, ?)
          AND b.kind = 'found' AND b.paper_key <> ? AND direction IN (?, ?)
        GROUP BY b.atom_id
        HAVING count(DISTINCT mine.role) = 2
        ORDER BY b.atom_id DESC
        LIMIT 10
        """,
        (atom["atom_id"], *sorted(CONTEXT_TYPES), atom["paper_key"], *_OPPOSING_DIRECTIONS[direction]),
    )
    for row in rows:
        other_direction = row["direction"]
        yield "conflict", row["object_key"], row["atom_id"], {
            "type": "null_vs_effect" if "none" in (direction, other_direction) else "opposite",
            "directions": [direction, other_direction],
            "shared": sorted(json.loads(row["shared"])),
            "context_diff": _context_diff(atom["context_json"], row["context_json"]),
        }


def _gaps_answered(con, atom):
    rows = con.execute(
        f"""
        SELECT g.atom_id, json_group_array(DISTINCT mine.hook_key) AS shared
        FROM atom_hooks AS mine
        JOIN atom_hooks AS matched ON matched.hook_key = mine.hook_key
        JOIN atoms AS g ON g.atom_id = matched.atom_id
        JOIN papers AS p ON p.paper_key = g.paper_key
        WHERE mine.atom_id = ? AND {_HOOK_TYPE} NOT IN (?, ?, ?, ?)
          AND g.kind = 'gap' AND g.paper_key <> ?
          AND (? IS NULL OR p.year IS NULL OR p.year <= ?)
        GROUP BY g.atom_id
        HAVING count(DISTINCT mine.hook_key) >= 2
        ORDER BY count(DISTINCT mine.hook_key) DESC, g.atom_id DESC
        LIMIT 5
        """,
        (atom["atom_id"], *sorted(CONTEXT_TYPES), atom["paper_key"], atom["year"], atom["year"]),
    )
    for atom_id, shared_json in rows:
        shared = sorted(json.loads(shared_json))
        yield "gap_answered", shared[0], atom_id, {"shared": shared}


def collide_atoms(con, atom_ids, *, now: str | None = None) -> dict:
    """Returns {"counts": {"conflict", "outlier", "first_seen", "gap_answered": signals created now},
    "signals": [{"signal_id", "kind", "hook_key", "atom_id", "other_atom_id", "detail"}]} where signals lists
    every signal row whose atom_id is one of atom_ids (created now or earlier), ordered by signal_id."""
    requested = json.dumps(list(atom_ids))
    now = now or db.now_iso()
    counts = dict.fromkeys(_KINDS, 0)
    numeric_did = None
    with con:
        if not con.in_transaction:
            # Keep the first-seen existence check and insert under the same write lock.
            con.execute("BEGIN IMMEDIATE")
        atoms = con.execute(
            "SELECT a.*, p.year FROM atoms AS a JOIN papers AS p USING (paper_key)"
            " WHERE a.atom_id IN (SELECT value FROM json_each(?)) ORDER BY a.atom_id",
            (requested,),
        )
        for atom in atoms:
            signals = list(_first_seen(con, atom))
            if atom["kind"] == "did":
                relation = (atom["relation"] or "").strip().casefold()
                value = _number(atom["value"])
                if relation and relation != "uses" and value is not None:
                    if numeric_did is None:
                        numeric_did = _numeric_did_atoms(con)
                    outlier = _outlier(atom, value, numeric_did)
                    if outlier is not None:
                        signals.append(outlier)
            if atom["kind"] == "found":
                signals.extend(_conflicts(con, atom))
            if atom["kind"] in ("did", "found"):
                signals.extend(_gaps_answered(con, atom))

            for kind, hook_key, other_atom_id, detail in signals:
                inserted = con.execute(
                    "INSERT OR IGNORE INTO signals(kind, hook_key, atom_id, other_atom_id, detail_json, created_at)"
                    " VALUES (?, ?, ?, ?, ?, ?)",
                    (kind, hook_key, atom["atom_id"], other_atom_id, json.dumps(detail), now),
                )
                counts[kind] += inserted.rowcount

        rows = con.execute(
            "SELECT signal_id, kind, hook_key, atom_id, other_atom_id, detail_json FROM signals"
            " WHERE atom_id IN (SELECT value FROM json_each(?)) ORDER BY signal_id",
            (requested,),
        )
        result = []
        for row in rows:
            signal = dict(row)
            detail_json = signal.pop("detail_json")
            signal["detail"] = json.loads(detail_json) if detail_json else {}
            result.append(signal)
    return {"counts": counts, "signals": result}


def run(con, *, now=None) -> dict:
    run_id = db.start_run(con, "collide")
    try:
        with con:
            con.execute("BEGIN IMMEDIATE")
            checkpoint = con.execute("SELECT value FROM meta WHERE key = ?", (_LAST_ATOM_ID,)).fetchone()
            if checkpoint is None:
                last_atom_id = con.execute("SELECT coalesce(max(atom_id), 0) FROM atoms").fetchone()[0]
                con.execute("INSERT INTO meta(key, value) VALUES (?, ?)", (_LAST_ATOM_ID, last_atom_id))
        if checkpoint is None:
            db.finish_run(con, run_id, "ok", {"baseline": last_atom_id})
            return {"status": "baseline", "last_atom_id": last_atom_id}

        last_atom_id = int(checkpoint[0])
        processed = 0
        counts = dict.fromkeys(_KINDS, 0)
        while batch := [row[0] for row in con.execute(
            "SELECT atom_id FROM atoms WHERE atom_id > ? ORDER BY atom_id LIMIT 500", (last_atom_id,)
        )]:
            result = collide_atoms(con, batch, now=now)
            processed += len(batch)
            for kind, count in result["counts"].items():
                counts[kind] += count
            last_atom_id = batch[-1]
            with con:
                con.execute(
                    "UPDATE meta SET value = max(CAST(value AS INTEGER), ?) WHERE key = ?",
                    (last_atom_id, _LAST_ATOM_ID),
                )
        db.finish_run(con, run_id, "ok", {**counts, "atoms": processed})
        return {"status": "ok", "atoms": processed, "counts": counts}
    except Exception as exc:
        con.rollback()
        db.finish_run(con, run_id, "failed", note=str(exc))
        raise


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--library", choices=("all", *db.LIBRARIES), default="all")
    args = parser.parse_args(argv)
    libraries = db.LIBRARIES if args.library == "all" else (args.library,)
    for library in libraries:
        path = args.root.expanduser() / "libs" / f"{library}.sqlite"
        if path.is_file():
            with closing(db.open_library(path, library)) as con:
                print(json.dumps({"library": library, **run(con)}))


if __name__ == "__main__":
    main()
