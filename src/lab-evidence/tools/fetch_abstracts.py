"""Abstracts for papers whose topic vector would otherwise rest on the title alone.

Measured before anything was built (2026-12-16): 2,063 of 4,705 topic vectors were computed from a title and nothing
else, and for 1,664 of those papers the only text on disk is the methods section. The omics library was harvested
for how work was done, not for what it was about, so nothing local can fill the gap: the abstract has to come from a
public index. (The same measurement ruled out the other idea, checking the 23,930 "legacy" evidence items against
their quotes: 97% of them carry no quote at all. Measuring first cost four seconds and saved building that.)

    python tools/fetch_abstracts.py [--state DIR]      # resumable; asks only for what is still missing

It asks PubMed by PMID (150 papers a request), then OpenAlex by DOI (50 a request) for what PubMed did not have.
Europe PMC was the first choice and was dropped after being timed from this machine: 50 seconds for one query of
five DOIs. Nothing but identifiers is sent and no model is involved. Found abstracts are appended to
state/abstracts/abstracts.jsonl, one line each, with the identifiers asked by, the index that answered and the day;
identifiers no index had an abstract for are remembered in not_found.json and not asked again for 30 days.

Then, to put them into the terrain:
    python build_corpus.py abstracts      # into the assembled work file (no re-assembly needed)
    python build_corpus.py embed          # only the topic texts that changed are computed
    python build_corpus.py finish         # verify and publish a new version; "topic_from_title_alone" must go down
"""
from __future__ import annotations

import argparse
import datetime as _dt
import json
import re
import sqlite3
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from labev import lit  # noqa: E402
from labev.store import norm_id  # noqa: E402

MIN_CHARS = 200            # shorter than this is a stub ("No abstract available."), not an abstract
RETRY_AFTER_DAYS = 30
_TAG = re.compile(r"<[^>]+>")
_WS = re.compile(r"\s+")


def clean(text) -> str:
    return _WS.sub(" ", _TAG.sub(" ", str(text or ""))).strip()


def wanted(work: Path) -> list[dict]:
    """Papers for which no library holds an abstract: (paper_id, doi, pmid)."""
    c = sqlite3.connect(f"file:{work.as_posix()}?mode=ro", uri=True)
    try:
        rows = c.execute(
            "SELECT p.paper_id, p.doi, p.pmid FROM papers p WHERE NOT EXISTS (SELECT 1 FROM sections s "
            "WHERE s.paper_id=p.paper_id AND s.kind='abstract' AND coalesce(s.text,'')<>'')").fetchall()
    finally:
        c.close()
    return [{"paper_id": r[0], "doi": norm_id("doi", r[1]) or "", "pmid": norm_id("pmid", r[2]) or ""} for r in rows]


def pubmed(batch: list[dict]) -> dict[str, tuple[str, dict]]:
    """-> {pmid: (abstract, ids)} for the papers of this batch PubMed holds an abstract for."""
    out = {}
    for rec in lit.pubmed_fetch([p["pmid"] for p in batch if p["pmid"]]):
        text = clean(rec.get("abstract"))
        if len(text) >= MIN_CHARS:
            out[str(rec["pmid"])] = (text, {"doi": rec.get("doi") or "", "pmid": str(rec["pmid"]), "pmcid": rec.get("pmcid") or ""})
    return out


def openalex(batch: list[dict]) -> dict[str, tuple[str, dict]]:
    """-> {doi: (abstract, ids)}.  OpenAlex stores an abstract as word -> positions; it is put back in order."""
    dois = [p["doi"] for p in batch if p["doi"]]
    if not dois:
        return {}
    r = lit.get("https://api.openalex.org/works",
                {"filter": "doi:" + "|".join(dois), "select": "doi,abstract_inverted_index", "per-page": 50}, timeout=30)
    if r.status_code != 200:
        raise ConnectionError(f"openalex answered {r.status_code}")
    out = {}
    for rec in r.json().get("results") or []:
        index = rec.get("abstract_inverted_index") or {}
        words = sorted((pos, word) for word, places in index.items() for pos in places)
        text = clean(" ".join(w for _, w in words))
        doi = norm_id("doi", rec.get("doi")) or ""
        if doi and len(text) >= MIN_CHARS:
            out[doi] = (text, {"doi": doi, "pmid": "", "pmcid": ""})
    return out


SOURCES = (("pubmed", pubmed, "pmid", 150), ("openalex", openalex, "doi", 50))      # (index, how to ask, asked by, per request)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--state", type=Path, default=ROOT / "state")
    ns = ap.parse_args()
    folder = ns.state / "abstracts"
    folder.mkdir(parents=True, exist_ok=True)
    found_file, missed_file = folder / "abstracts.jsonl", folder / "not_found.json"
    have: set[str] = set()
    if found_file.is_file():
        for line in found_file.read_text(encoding="utf-8").splitlines():
            rec = json.loads(line)
            have.update(k for k in (rec.get("asked_doi"), rec.get("asked_pmid")) if k)
    try:
        missed = json.loads(missed_file.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        missed = {}
    today = _dt.date.today()
    recent = {k for k, day in missed.items() if (today - _dt.date.fromisoformat(day)).days < RETRY_AFTER_DAYS}
    papers = wanted(ns.state / "build" / "corpus.work.db")
    todo = [p for p in papers if (p["doi"] or p["pmid"]) and not ({p["doi"], p["pmid"]} - {""}) & (have | recent)]
    no_id = sum(1 for p in papers if not (p["doi"] or p["pmid"]))
    print(f"{len(papers)} papers have no abstract in any library · {len(papers) - len(todo) - no_id} already asked · "
          f"{no_id} have no DOI or PMID to ask by · asking for {len(todo)}", flush=True)
    counts = {name: 0 for name, *_ in SOURCES}
    unasked = 0
    with open(found_file, "a", encoding="utf-8", newline="\n") as out:
        for name, ask, key, per in SOURCES:
            mine = [p for p in todo if p[key]]
            left = [p for p in todo if not p[key]]
            for i in range(0, len(mine), per):
                batch = mine[i:i + per]
                try:
                    got = ask(batch)
                except (ConnectionError, OSError, ValueError) as exc:       # not asked is not "has none": ask again next run
                    print(f"  {name}: request {i // per + 1} not answered ({str(exc)[:80]}); those {len(batch)} stay unasked", flush=True)
                    unasked += len(batch) if name == SOURCES[-1][0] else 0
                    left += batch if name != SOURCES[-1][0] else []
                    time.sleep(2)
                    continue
                for p in batch:
                    hit = got.get(p[key])
                    if hit is None:
                        left.append(p)
                        continue
                    text, ids = hit
                    out.write(json.dumps({"asked_doi": p["doi"], "asked_pmid": p["pmid"], **ids, "abstract": text,
                                          "source": name, "fetched_at": today.isoformat()}, ensure_ascii=False) + "\n")
                    counts[name] += 1
                out.flush()
                time.sleep(0.4)
            print(f"  {name}: {counts[name]} abstracts", flush=True)
            todo = left
    for p in todo:                                   # asked everywhere that could be asked, and nobody had one
        missed[p["doi"] or p["pmid"]] = today.isoformat()
    missed_file.write_bytes(json.dumps(missed, indent=0).encode("utf-8"))
    print(" · ".join(f"{n} from {name}" for name, n in counts.items()) + f" · {len(todo)} have no abstract in either index"
          + (f" · {unasked} could not be asked this time" if unasked else "") + f" · {found_file}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
