"""Manually add a paper or a crawl watch (SPEC2.md section 6)."""
import hashlib
import json
import re
from contextlib import closing
from pathlib import Path

from . import collide, config, db, epmc, extract, ids, store


def parse_identifier(text) -> dict:
    match = re.search(r"PMC\d+", text, re.IGNORECASE)
    if match:
        return {"pmcid": ids.normalize_pmcid(match[0])}
    match = re.search(r'10\.\d{4,9}/[^\s"<>]+', text)
    if match:
        doi = ids.normalize_doi(match[0].rstrip(".,;)]"))
        return {"doi": doi} if doi else {}
    match = (re.search(r"pubmed\.ncbi\.nlm\.nih\.gov/(\d+)", text, re.IGNORECASE)
             or re.search(r"pmid[:\s]*(\d+)", text, re.IGNORECASE)
             or re.fullmatch(r"(\d+)", text.strip()))
    pmid = ids.normalize_pmid(match[1]) if match else None
    return {"pmid": pmid} if pmid else {}


def _paper_summary(con, paper_key):
    row = con.execute("SELECT paper_key, pmcid, pmid, doi, title, journal, year, license_class"
                      " FROM papers WHERE paper_key=?", (paper_key,)).fetchone()
    return dict(row)


def _existing_paper(con, library, paper_key):
    atoms = con.execute("SELECT count(*) FROM atoms WHERE paper_key=?", (paper_key,)).fetchone()[0]
    extraction = con.execute("SELECT * FROM extractions WHERE paper_key=?", (paper_key,)).fetchone()
    return {"status": "already_in_library", "library": library, "paper": _paper_summary(con, paper_key),
            "atoms": atoms, "extraction": dict(extraction) if extraction else None}


def _atom_brief(con, atom_id, paper_key):
    row = con.execute("SELECT atom_id, paper_key, statement, quote, section_path, context_json"
                      " FROM atoms WHERE atom_id=?", (atom_id,)).fetchone()
    brief = {"atom_id": row["atom_id"], "statement": row["statement"], "quote": row["quote"],
             "section": row["section_path"], "context": json.loads(row["context_json"] or "{}") or {}}
    if row["paper_key"] != paper_key:
        brief["paper"] = _paper_summary(con, row["paper_key"])
    return brief


def _signal_receipt(con, paper_key, signals):
    receipt = {"conflicts": [], "outliers": [], "first_seen": [], "gaps_answered": []}
    for signal in signals:
        kind = signal["kind"]
        detail = signal["detail"]
        new = _atom_brief(con, signal["atom_id"], paper_key)
        if kind == "first_seen":
            receipt["first_seen"].append({"hook_key": signal["hook_key"], "label": detail["label"], "new": new})
            continue
        other = _atom_brief(con, signal["other_atom_id"], paper_key)
        if kind == "conflict":
            receipt["conflicts"].append({"new": new, "existing": other, "type": detail["type"],
                                         "directions": detail["directions"], "context_diff": detail["context_diff"]})
        elif kind == "outlier":
            receipt["outliers"].append({"new": new, "value": detail["value"], "unit": detail["unit"],
                                        "library_min": detail["min"], "library_max": detail["max"],
                                        "median": detail["median"], "n_papers": detail["n_papers"], "extreme": other})
        elif kind == "gap_answered":
            receipt["gaps_answered"].append({"new": new, "gap": other, "shared": detail["shared"]})
    return receipt


def _ingest_paper(con, root, library, identifier, wanted, *, client, runner, extract_config, now, run_counts):
    paper_key = db.find_paper(con, **wanted)
    if paper_key:
        return _existing_paper(con, library, paper_key)

    client = client or epmc.EpmcClient()
    rec = client.lookup(next(iter(wanted.values())))
    if rec is None:
        return {"status": "not_found", "identifier": identifier}
    paper_key = db.find_paper(con, **epmc.record_ids(rec))
    if paper_key:
        return _existing_paper(con, library, paper_key)

    out = store.store_record(con, rec, library=library, root=root, client=client, origin="manual",
                             check_seen=False, require_storable=False, gate=None)
    outcome = out["outcome"]
    if outcome != "stored":
        message = outcome
        if outcome == "no_fulltext":
            message = "Europe PMC has no open-access full text for this paper; nothing was stored."
        return {"status": outcome, "identifier": identifier, "message": message}

    paper_key = out["paper_key"]
    paper = _paper_summary(con, paper_key)
    call = None
    try:
        extract_config = extract_config or config.load(root, "extract")
        runner = runner or extract.default_runner(root, extract_config)
        ex = extract.extract_paper(con, paper_key, library=library, runner=runner, config=extract_config,
                                   sections=out["sections"])
    except extract.RunnerError as exc:
        reason = exc.kind
    else:
        call = ex.get("model_call")
        if ex["status"] == "done":
            col = collide.collide_atoms(con, ex["atom_ids"], now=now)
            run_counts.update(col["counts"], atoms_added=ex["atoms_added"])
            return {"status": "ingested", "library": library, "paper": paper, "text_stored": out["text_stored"],
                    "atoms_added": ex["atoms_added"], "atoms_dropped": ex["atoms_dropped"], "drops": ex["drops"],
                    "model_call": call, **_signal_receipt(con, paper_key, col["signals"])}
        reason = ex["note"]
    return {"status": "stored_not_extracted", "paper": paper, "reason": reason, "model_call": call,
            "message": "Stored; the nightly extraction will retry."}


def ingest(root, library, identifier, *, client=None, runner=None, extract_config=None, now=None) -> dict:
    if library not in db.LIBRARIES:
        return {"status": "error", "error": f"unknown library: {library}"}
    wanted = parse_identifier(identifier)
    if not wanted:
        return {"status": "bad_identifier", "identifier": identifier}

    with closing(db.open_library(Path(root) / "libs" / f"{library}.sqlite", library)) as con:
        run = db.start_run(con, "ingest", note=identifier[:200])
        counts = {}
        try:
            result = _ingest_paper(con, root, library, identifier, wanted, client=client, runner=runner,
                                   extract_config=extract_config, now=now, run_counts=counts)
            db.finish_run(con, run, "ok", {"status": result["status"], **counts})
        except Exception as exc:
            con.rollback()
            db.finish_run(con, run, "failed", note=str(exc))
            raise
        return result


def add_watch(root, library, query, *, daily_cap=5, now=None) -> dict:
    if library not in db.LIBRARIES:
        return {"status": "error", "error": f"unknown library: {library}"}
    query = query.strip()
    if not 1 <= len(query) <= 500:
        return {"status": "error", "error": "query must contain 1 to 500 characters"}

    normalized = " ".join(query.lower().split())
    watch_id = "manual:" + hashlib.sha1(normalized.encode("utf-8")).hexdigest()[:12]
    spec = json.dumps({"query": query, "manual": True}, ensure_ascii=False)
    daily_cap = max(1, min(20, daily_cap))
    with closing(db.open_library(Path(root) / "libs" / f"{library}.sqlite", library)) as con:
        con.execute("INSERT INTO watch(watch_id, kind, spec_json, daily_cap, enabled, created_at)"
                    " VALUES (?, 'query', ?, ?, 1, ?)"
                    " ON CONFLICT(watch_id) DO UPDATE SET spec_json=excluded.spec_json,"
                    " daily_cap=excluded.daily_cap, enabled=1", (watch_id, spec, daily_cap, now or db.now_iso()))
        con.commit()
    return {"status": "watching", "watch_id": watch_id, "library": library, "query": query, "daily_cap": daily_cap}
