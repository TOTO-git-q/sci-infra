"""Turn a paper into verified evidence items with one model call."""
from __future__ import annotations

import argparse
import json
import re
import sqlite3
import sys
import time
from collections import Counter
from contextlib import closing
from datetime import datetime, timedelta, timezone
from pathlib import Path
from typing import Callable

from . import config as settings, db, ids

STOP_KINDS = frozenset({"daily_budget", "quota", "auth", "permission", "cancelled", "privacy_class_refused"})
HOOK_TYPES = ("tool", "method", "module", "param", "stage", "stat", "modality", "organism",
              "dataset", "outcome", "population", "target", "platform", "adjuvant", "category", "other")

Runner = Callable[[str], tuple[str, dict]]

_PROMPTS = Path(__file__).with_name("prompts")
_TIERS = ("manual", "queried", "new", "backlog")


class RunnerError(Exception):
    def __init__(self, kind: str):
        super().__init__(kind)
        self.kind = kind


def default_runner(root, config: dict) -> Runner:
    """prompt -> (answer text, receipt) through the host's shared model helper; raises RunnerError."""
    policy_root = Path(config["policy_root"]).expanduser()
    policy_path = str(policy_root)
    if policy_path in sys.path:
        sys.path.remove(policy_path)
    sys.path.insert(0, policy_path)
    from research_automation import llm

    if config.get("model"):
        # The extraction model is this project's choice (config/extract.json "model"; the user chose gpt-6.2-sol
        # on 2026-12-20).  The shared helper builds its command from, and checks every receipt against, its
        # module-level MODEL, so it is set for this process; a receipt naming another model is refused there.
        llm.MODEL = config["model"]
    budget_path = policy_root / ".agent" / "model-budget.sqlite"
    receipt_dir = Path(root) / "logs" / "model-calls"

    def call(prompt):
        if budget_path.exists():
            with closing(sqlite3.connect(budget_path.resolve().as_uri() + "?mode=ro", uri=True)) as budget:
                day = datetime.now(timezone.utc).date().isoformat()
                try:
                    used = budget.execute("SELECT count(*) FROM calls WHERE day = ?", (day,)).fetchone()[0]
                except sqlite3.OperationalError as exc:
                    if str(exc) != "no such table: calls":
                        raise
                    used = 0
            if used >= llm.POLICY["max_calls_per_utc_day"] - config["reserve_calls"]:
                raise RunnerError("daily_budget")
        try:
            return llm.complete(prompt, config["role"], data_class="public_literature", receipt_dir=receipt_dir)
        except llm.CallCancelled as exc:
            raise RunnerError("cancelled") from exc
        except llm.ModelError as exc:
            raise RunnerError(exc.kind) from exc

    return call


def library_version(config: dict, library: str) -> str:
    """The prompt version of one library: its entry in config["library_versions"], else
    config["prompt_version"].  Extraction rows and atom sources record it and plan() compares it, so
    changing one library's prompt (and bumping that library's entry only) re-queues that library alone.
    Its part before "+" names the template file: "extract-v2+clinical.3" -> prompts/extract_v2.txt."""
    return (config.get("library_versions") or {}).get(library) or config["prompt_version"]


def _citation(paper):
    title = (paper["title"] or "").strip() or "(untitled)"
    journal_year = ", ".join(str(value) for value in (paper["journal"], paper["year"]) if value)
    identifier = next((f"{field.upper()} {paper[field]}" for field in ("pmcid", "pmid", "doi")
                       if paper[field]), "")
    return ". ".join(part for part in (title, journal_year, identifier) if part)


def build_prompt(con, paper_key, *, library, config, sections=None):
    """Render the prompt and retain original section texts for quote verification."""
    template_name = library_version(config, library).partition("+")[0].replace("-", "_")
    template = (_PROMPTS / f"{template_name}.txt").read_text(encoding="utf-8")
    guidance = (_PROMPTS / f"guidance_{library}.txt").read_text(encoding="utf-8")
    labels = [row[0] for row in con.execute(
        "SELECT label FROM hooks WHERE substr(hook_key, 1, 7) = 'module:' ORDER BY hook_key")]
    guidance = guidance.replace("<<MODULES>>", ", ".join(sorted(labels, key=str.casefold)) or "(none)")
    paper =con.execute("SELECT title, journal, year, pmcid, pmid, doi FROM papers WHERE paper_key = ?",
                        (paper_key,)).fetchone()
    fields = {"LIBRARY_TITLE": config["library_titles"][library], "LIBRARY_GUIDANCE": guidance,
              "CITATION": _citation(paper)}
    before, _, after = template.partition("<<SECTIONS>>")
    before, after = (re.sub(r"<<(\w+)>>", lambda match: fields[match[1]], part)
                     for part in (before, after))
    available = config["max_prompt_chars"] - len(before) - len(after)

    if sections is None:
        sections = con.execute(
            "SELECT section_id, kind, heading, text FROM sections"
            " WHERE paper_key = ? AND text IS NOT NULL ORDER BY ord", (paper_key,))
    order = {kind: i for i, kind in enumerate(config["section_order"][library])}
    selected = sorted((section for section in sections if section["kind"] in order and section["text"]),
                      key=lambda section: order[section["kind"]])

    kept, names, block = [], Counter(), ""
    truncated = available < 0
    for section in selected:
        text = section["text"]
        name = (section["heading"] or "").strip() or section["kind"].capitalize()
        names[name] += 1
        if names[name] > 1:
            name = f"{name} ({names[name]})"
        heading = f"=== {name} ===\n"
        room = available - len(block) - len(heading)
        if len(text.rstrip()) > room:
            truncated = True
            if room > 0:
                paragraph = text.rfind("\n\n", 0, room + 2)
                fragment = text[:paragraph if paragraph > 0 else room].rstrip()
                if fragment:
                    block += heading + fragment
                    kept.append(dict(section, name=name))
            break
        block += heading + text + "\n\n"
        kept.append(dict(section, name=name))
    return before + block.rstrip() + after, kept, truncated


def _save_extraction(con, paper_key, prompt_version, *, status, note=None, model=None,
                     atoms_added=0, atoms_dropped=0):
    con.execute(
        """INSERT INTO extractions(paper_key, prompt_version, model, status, atoms_added, atoms_dropped,
                                   attempts, note, updated_at)
           VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)
           ON CONFLICT(paper_key) DO UPDATE SET
               prompt_version = excluded.prompt_version, model = excluded.model, status = excluded.status,
               atoms_added = excluded.atoms_added, atoms_dropped = excluded.atoms_dropped,
               attempts = CASE
                   WHEN excluded.status = 'skipped' THEN extractions.attempts
                   WHEN extractions.prompt_version = excluded.prompt_version THEN extractions.attempts + 1
                   ELSE 1
               END,
               note = excluded.note, updated_at = excluded.updated_at""",
        (paper_key, prompt_version, model, status, atoms_added, atoms_dropped, int(status != "skipped"),
         note, db.now_iso()))


def _parse_atoms(answer):
    answer = answer.strip()
    if answer.startswith("```"):
        _, _, answer = answer.partition("\n")
    answer = answer.removesuffix("```")
    try:
        payload = json.loads(answer[answer.index("{"):answer.rindex("}") + 1])
    except ValueError:
        return None
    atoms = payload.get("atoms") if isinstance(payload, dict) else None
    return atoms if isinstance(atoms, list) else None


def _locate_quote(sections, name, quote):
    candidates = sections
    if isinstance(name, str):
        preferred = next((section for section in sections if section["name"] == name), None)
        if preferred is None:
            preferred = next((section for section in sections if section["name"].casefold() == name.casefold()),
                             None)
        if preferred is not None:
            candidates = [preferred, *(section for section in sections if section is not preferred)]
    for section in candidates:
        span = ids.find_quote(section["text"], quote)
        if span is not None:
            return section, *span
    return None


def _text(value, limit):
    return (value.strip()[:limit] or None) if isinstance(value, str) else None


def _value(value):
    if value is None:
        return None
    if isinstance(value, str):
        return value.strip()[:200]
    if isinstance(value, (dict, list, bool)):
        return json.dumps(value, ensure_ascii=False, separators=(",", ":"))[:200]
    return str(value)[:200]


def _link_hooks(con, atom_id, hooks):
    """Link the first 4 well-formed hooks.  A "param" hook is not linked: a parameter's name stays in its
    atom's own relation, as the paper words it (SPEC3 section 8)."""
    if not isinstance(hooks, list):
        return
    valid = []
    for hook in hooks:
        if isinstance(hook, dict) and isinstance(hook.get("text"), str):
            label = hook["text"].strip()
            if 1 <= len(label) <= 80:
                valid.append((hook.get("type"), label, hook.get("role")))
    for kind, label, role in valid[:4]:
        kind = kind if kind in HOOK_TYPES else "other"
        if kind == "param":
            continue
        role = role if role in ("subject", "object", "context") else "context"
        db.link_hook(con, atom_id, kind, label, role)


def _store_atoms(con, paper_key, atoms, kept, source, max_atoms):
    atom_ids, drops = [], Counter()
    if len(atoms) > max_atoms:
        drops["over_limit"] = len(atoms) - max_atoms
    limit = db.quote_limit(con, paper_key)
    for atom in atoms[:max_atoms]:
        if not isinstance(atom, dict):
            drops["bad_atom"] += 1
            continue
        kind = atom.get("kind")
        if kind not in ("did", "found", "gap"):
            drops["bad_kind"] += 1
            continue
        statement = _text(atom.get("statement"), 500)
        if not statement:
            drops["no_statement"] += 1
            continue
        quote = atom.get("quote")
        if not isinstance(quote, str) or not quote.strip():
            drops["no_quote"] += 1
            continue
        location = _locate_quote(kept, atom.get("section"), quote)
        if location is None:
            drops["quote_not_found"] += 1
            continue
        section, start, end = location
        end = min(end, start + limit)
        context, evidence = atom.get("context"), atom.get("evidence")
        context = context if isinstance(context, dict) else {}
        evidence = evidence.copy() if isinstance(evidence, dict) else {}
        if kind == "found" and evidence.get("direction") not in ("increase", "decrease", "none", "mixed"):
            evidence.pop("direction", None)
        subject = _text(atom.get("subject"), 200)
        atom_id, created = db.insert_atom(
            con, paper_key=paper_key, kind=kind, statement=statement, status="verified", source=source,
            subject=subject, relation=_text(atom.get("relation"), 200), object=_text(atom.get("object"), 200),
            value=_value(atom.get("value")), unit=_text(atom.get("unit"), 200), context=context or None,
            evidence=evidence or None, quote=section["text"][start:end], section_id=section["section_id"],
            quote_start=start, quote_end=end, section_path=section["name"])
        if created:
            atom_ids.append(atom_id)
            _link_hooks(con, atom_id, atom.get("hooks"))
        else:
            drops["duplicate"] += 1
    return atom_ids, dict(drops)


def model_call(receipt: dict) -> dict:
    """The one model call of an extraction, from its receipt (logs/model-calls/<receipt>.json)."""
    return {"requested_model": receipt.get("requested_model"), "effective_model": receipt.get("effective_model"),
            "effort": receipt.get("effective_effort") or receipt.get("requested_effort"),
            "receipt": receipt.get("id"), "duration_s": receipt.get("seconds"), "tokens": receipt.get("reported_tokens")}


def extract_paper(con, paper_key: str, *, library: str, runner: Runner, config: dict,
                  sections: list[dict] | None = None) -> dict:
    """Extract, verify and store the atoms of one paper.

    Returns {"paper_key", "library", "status": "done" | "failed" | "skipped", "atoms_added", "atoms_dropped",
    "drops": {reason: n}, "atom_ids": [...], "model": str | None, "model_call": dict | None, "note": str | None}.
    Raises RunnerError (and writes nothing) when the runner fails with a kind in STOP_KINDS or
    "concurrency_budget"."""
    version = library_version(config, library)
    prompt, kept, truncated = build_prompt(con, paper_key, library=library, config=config, sections=sections)
    model, atoms, call = None, None, None
    if not kept:
        status, note = "skipped", "no_text"
    else:
        try:
            answer, receipt = runner(prompt)
        except RunnerError as exc:
            if exc.kind in STOP_KINDS or exc.kind == "concurrency_budget":
                raise
            status, note = "failed", exc.kind
        else:
            model = receipt.get("effective_model") or receipt.get("requested_model") or "unknown"
            call = model_call(receipt)
            atoms = _parse_atoms(answer)
            if atoms is None:
                status, note = "failed", "bad_output"
            else:
                status, note = "done", "truncated" if truncated else None

    atom_ids, drops = [], {}
    with con:
        if atoms:
            atom_ids, drops = _store_atoms(con, paper_key, atoms, kept,
                                          f"extract:{model}:{version}", config["max_atoms"])
        added = len(atom_ids)
        dropped = sum(drops.values()) - drops.get("duplicate", 0)
        _save_extraction(con, paper_key, version, status=status, note=note, model=model,
                         atoms_added=added, atoms_dropped=dropped)
    return {"paper_key": paper_key, "library": library, "status": status, "atoms_added": added,
            "atoms_dropped": dropped, "drops": drops, "atom_ids": atom_ids, "model": model, "model_call": call,
            "note": note}


def _query_hits(query_log, now, days):
    upper = datetime.fromisoformat(now)
    lower = upper - timedelta(days=days)
    hits = {}
    try:
        stream = Path(query_log).open(encoding="utf-8")
    except FileNotFoundError:
        return hits
    with stream:
        for line in stream:
            try:
                entry = json.loads(line)
                stamp = datetime.fromisoformat(entry["ts"])
                papers = entry["papers"]
            except (ValueError, KeyError, TypeError):
                continue
            if stamp.tzinfo is None or not lower <= stamp <= upper or not isinstance(papers, list):
                continue
            for paper_key in {key for key in papers if isinstance(key, str)}:
                count, latest = hits.get(paper_key, (0, stamp))
                hits[paper_key] = (count + 1, max(latest, stamp))
    return hits


def plan(cons, *, config, query_log, now=None) -> list[tuple[str, str, str]]:
    hits = _query_hits(query_log, now or db.now_iso(), config["query_hit_days"])
    candidates = {tier: [] for tier in _TIERS}
    library_order = {library: i for i, library in enumerate(config["libraries"])}
    for library, con in cons.items():
        kinds = config["section_order"][library]
        placeholders = ", ".join("?" for _ in kinds)
        papers = con.execute(
            f"""SELECT p.paper_key, p.origin, p.added_at, p.year, p.pub_date FROM papers p
                LEFT JOIN extractions e USING (paper_key)
                WHERE (e.paper_key IS NULL OR e.prompt_version != ?
                       OR (e.status = 'failed' AND e.attempts < ?))
                AND EXISTS (SELECT 1 FROM sections s WHERE s.paper_key = p.paper_key
                            AND s.text IS NOT NULL AND s.kind IN ({placeholders}))""",
            (library_version(config, library), config["max_attempts"], *kinds))
        for paper in papers:
            key, origin = paper["paper_key"], paper["origin"]
            if origin == "manual":
                tier, priority = "manual", (paper["added_at"],)
            elif key in hits:
                tier, priority = "queried", hits[key]
            elif origin.startswith("watch:"):
                tier, priority = "new", (paper["added_at"],)
            else:
                tier = "backlog"
                priority = (paper["year"] is not None, paper["year"], paper["pub_date"] or "", paper["added_at"])
            candidates[tier].append((priority, library, key))

    ordered = []
    for tier, papers in candidates.items():
        papers.sort(key=lambda item: (library_order.get(item[1], len(library_order)), item[2]))
        papers.sort(key=lambda item: item[0], reverse=True)
        ordered.extend((library, key, tier) for _, library, key in papers)
    return ordered


def run(root, *, config, runner=None, libraries=None, max_papers=None, max_minutes=None, query_log=None,
        clock=time.monotonic, sleep=time.sleep, now=None) -> dict:
    root = Path(root)
    max_papers = config["daily_papers"] if max_papers is None else max_papers
    max_minutes = config["max_minutes"] if max_minutes is None else max_minutes
    if query_log is None:
        query_log = root / "logs" / "queries.jsonl"
    deadline = clock() + max_minutes * 60
    connections, run_ids, counts = {}, {}, {}
    status, stopped = "ok", None
    try:
        for library in dict.fromkeys(libraries or config["libraries"]):
            path = root / "libs" / f"{library}.sqlite"
            if path.is_file():
                con = connections[library] = db.open_library(path, library)
                counts[library] = dict(attempted=0, done=0, failed=0, skipped=0, atoms_added=0,
                                       atoms_dropped=0, tiers={})
                run_ids[library] = db.start_run(con, "extract")
        if runner is None:
            runner = default_runner(root, config)
        attempted, waits = 0, 0
        for library, key, tier in plan(connections, config=config, query_log=query_log, now=now):
            if attempted >= max_papers:
                stopped = "max_papers"
                break
            con = connections[library]
            while True:
                if clock() >= deadline:
                    stopped = "deadline"
                    break
                try:
                    result = extract_paper(con, key, library=library, runner=runner, config=config)
                except Exception as exc:
                    if isinstance(exc, RunnerError):
                        if exc.kind in STOP_KINDS:
                            stopped = exc.kind
                            break
                        if exc.kind == "concurrency_budget":
                            if waits >= config["concurrency_waits"]:
                                stopped = exc.kind
                                break
                            sleep(60)
                            waits += 1
                            continue
                    con.rollback()
                    with con:
                        _save_extraction(con, key, library_version(config, library), status="failed",
                                         note=f"error: {type(exc).__name__}")
                    result = {"status": "failed", "atoms_added": 0, "atoms_dropped": 0}
                break
            if stopped is not None:
                break
            count = counts[library]
            outcome = result["status"]
            count[outcome] += 1
            if outcome != "skipped":
                count["attempted"] += 1
                attempted += 1
            count["atoms_added"] += result["atoms_added"]
            count["atoms_dropped"] += result["atoms_dropped"]
            count["tiers"][tier] = count["tiers"].get(tier, 0) + 1
        if stopped is not None:
            status = "partial"
    except Exception as exc:
        status, stopped = "failed", str(exc)
        raise
    finally:
        try:
            for library, run_id in run_ids.items():
                db.finish_run(connections[library], run_id, status, counts[library], note=stopped)
        finally:
            for con in connections.values():
                con.close()
    return {"status": status, "stopped": stopped, "libraries": counts}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--libraries", type=lambda names: names.split(","))
    parser.add_argument("--max-papers", type=int)
    parser.add_argument("--max-minutes", type=float)
    args = parser.parse_args()
    config = settings.load(args.root, "extract")
    print(json.dumps(run(args.root, config=config, libraries=args.libraries, max_papers=args.max_papers,
                         max_minutes=args.max_minutes)))


if __name__ == "__main__":
    main()
