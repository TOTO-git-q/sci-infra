"""Import sections from writing-corpus SQLite files."""

import argparse
import json
from collections import Counter
from contextlib import closing
from itertools import batched
from pathlib import Path

from . import db, ids, sections
from .chunking import insert_chunks, paragraph_spans


def _add_section(con, counts, paper_key, order, kind, heading, paragraphs):
    text, spans = paragraph_spans(paragraphs)
    section_id, created = db.add_section(con, paper_key, ord=order, kind=kind, heading=heading, text=text)
    counts["sections"] += created
    if db.paper_may_store_text(con, paper_key):
        counts["chunks"] += insert_chunks(con, paper_key, section_id, text, spans)


def _migrate_paper(src, dst, counts, track, paper):
    doi, pmid, pmcid = paper["doi"], paper["pmid"], paper["pmcid"]
    if ids.paper_key(doi, pmid, pmcid) is None:
        counts["skipped_no_id"] += 1
        return

    existing = db.find_paper(dst, doi, pmid, pmcid)
    if existing and dst.execute("SELECT 1 FROM sections WHERE paper_key=? LIMIT 1", (existing,)).fetchone():
        counts["skipped_existing"] += 1
        return

    extra = {key: paper[key] for key in ("job_id", "research_type", "subject", "design", "journal_norm",
                                        "source_route", "n_figures", "n_tables")}
    extra["track"] = track
    paper_key, created = db.upsert_paper(
        dst, origin=f"migrated:writing-corpus:{track}", doi=doi, pmid=pmid, pmcid=pmcid,
        title=paper["title"], journal=paper["journal"], year=paper["year"],
        license_url=paper["license"], extra=extra,
    )
    counts["papers"] += created
    job = (paper["job_id"],)
    abstracts = [f"{label}: {text or ''}" if label else text or "" for label, text in src.execute(
        "SELECT label, text FROM abstracts WHERE job_id=? ORDER BY source, ord", job
    )]
    if abstracts:
        _add_section(dst, counts, paper_key, 0, "abstract", "Abstract", abstracts)

    groups = {}
    for source_id, heading, text in src.execute(
        "SELECT section_id, heading, text FROM sections WHERE job_id=? ORDER BY ord, section_id, paragraph_id", job
    ):
        groups.setdefault(source_id, (heading, []))[1].append(text or "")
    for order, (heading, paragraphs) in enumerate(groups.values(), 1):
        _add_section(dst, counts, paper_key, order, sections.classify_heading(heading), heading, paragraphs)

    captions = [f"{label or ''}: {caption or ''}" for label, caption in src.execute(
        "SELECT label, caption FROM visuals WHERE job_id=? ORDER BY candidate_id", job
    )]
    if captions:
        _add_section(dst, counts, paper_key, len(groups) + 1, "captions", "Figure and table captions", captions)


def migrate(sources, dst_path, limit=None):
    dest = Path(dst_path).resolve()
    if any(Path(path).resolve() == dest or (dest.exists() and Path(path).exists() and dest.samefile(path))
           for path in sources):
        raise ValueError("source and destination must be different files")
    counts = Counter(papers=0, paper_ids=0, sections=0, chunks=0, skipped_existing=0, skipped_no_id=0)
    with closing(db.open_library(dst_path, "clinical")) as dst:
        run = db.start_run(dst, "migrate:clinical")
        try:
            for path in sources:
                if limit == 0:
                    break
                with closing(db.open_library(path, readonly=True)) as src:
                    src.execute("BEGIN")
                    papers = src.execute("SELECT * FROM papers ORDER BY job_id LIMIT ?",
                                         (-1 if limit is None else limit,))
                    for batch in batched(papers, 200):
                        added = Counter()
                        with dst:
                            dst.execute("BEGIN IMMEDIATE")
                            before = dst.execute("SELECT count(*) FROM paper_ids").fetchone()[0]
                            for paper in batch:
                                _migrate_paper(src, dst, added, Path(path).stem, paper)
                            added["paper_ids"] = dst.execute("SELECT count(*) FROM paper_ids").fetchone()[0] - before
                        counts.update(added)
                        if limit is not None:
                            limit -= len(batch)
        except Exception as exc:
            db.finish_run(dst, run, "failed", counts, note=str(exc))
            raise
        db.finish_run(dst, run, "ok", counts)
    return dict(counts)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--src", action="append", type=Path, required=True)
    parser.add_argument("--dst", type=Path, required=True)
    parser.add_argument("--limit", type=int)
    args = parser.parse_args(argv)
    if args.limit is not None and args.limit < 0:
        parser.error("--limit must be non-negative")
    print(json.dumps(migrate(args.src, args.dst, args.limit)))


if __name__ == "__main__":
    main()
