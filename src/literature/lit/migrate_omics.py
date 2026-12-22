"""Import the omicstat pipeline corpus and its method evidence."""

import argparse
import hashlib
import json
import os
from collections import Counter
from contextlib import closing
from itertools import batched
from pathlib import Path
from tempfile import NamedTemporaryFile

from . import db, ids
from .chunking import chunk_spans, insert_chunks


_LINK_TABLES = ("paper_ids", "hooks", "atom_hooks")
_STATS = ("batch_handling", "multiple_testing", "pairing_or_repeated", "pseudoreplication_handling")


def _identifier(name):
    return '"' + name.replace('"', '""') + '"'


def _copy_table(src, dst, source, target, key, selection, counts):
    columns = [row for row in src.execute(f"PRAGMA table_info({_identifier(source)})")
               if row["name"] != "methods_text" or source != "papers"]
    names = ", ".join(_identifier(row["name"]) for row in columns)
    declarations = ", ".join(
        _identifier(row["name"]) + (f" {_identifier(row['type'])}" if row["type"] else "")
        for row in columns
    )
    target_sql, key_sql = _identifier(target), _identifier(key)
    dst.execute(f"CREATE TABLE IF NOT EXISTS {target_sql} ({declarations}, PRIMARY KEY ({key_sql}))")
    marks = ", ".join("?" for _ in columns)
    sql = f"INSERT INTO {target_sql} ({names}) VALUES ({marks}) ON CONFLICT({key_sql}) DO NOTHING"
    where, args = selection
    for batch in batched(src.execute(f"SELECT {names} FROM {_identifier(source)} {where}", args), 200):
        with dst:
            n = dst.executemany(sql, batch).rowcount
        counts[target] += n


def _copy_xml(src_dir, root, xml_relpath):
    source = src_dir / xml_relpath
    if not source.is_file():
        return {}, False
    data = source.read_bytes()
    relative = Path("fulltext") / "omics" / source.name
    dest = root / relative
    copied = not dest.is_file() or dest.read_bytes() != data
    if copied:
        dest.parent.mkdir(parents=True, exist_ok=True)
        with NamedTemporaryFile(dir=dest.parent, delete=False) as temp:
            temp_path = Path(temp.name)
            try:
                temp.write(data)
                temp.close()
                os.replace(temp_path, dest)
            finally:
                temp.close()
                temp_path.unlink(missing_ok=True)
    return {"fulltext_relpath": relative.as_posix(), "fulltext_sha256": hashlib.sha256(data).hexdigest()}, copied


def _as_text(value):
    if value is None or isinstance(value, (bool, list, dict)):
        return json.dumps(value, ensure_ascii=False, separators=(",", ":"))
    return str(value)


def _quote_containing(quotes, needle):
    return next((quote for quote in quotes if needle.casefold() in quote.casefold()), None) if needle else None


def _insert_evidence(con, counts, paper_key, section_id, methods, section_path, quote, hooks, **atom):
    offsets = ids.find_quote(methods, quote)
    limit = db.quote_limit(con, paper_key)
    if offsets and len(quote) > limit:
        # Keep offsets aligned with the quote that insert_atom will actually retain.
        start, end = offsets
        prefix = ids.find_quote(methods[start:end], quote[:limit])
        offsets = (start + prefix[0], start + prefix[1]) if prefix else None
    start, end = offsets or (None, None)
    atom_id, created = db.insert_atom(
        con, paper_key=paper_key, kind="did", status="verified" if offsets else "legacy",
        section_path=section_path, section_id=section_id if offsets else None, quote=quote,
        quote_start=start, quote_end=end, **atom,
    )
    counts["atoms"] += created
    for hook_type, label, role, key in hooks:
        db.link_hook(con, atom_id, hook_type, label, role, key=key)


def _nonempty(values):
    return {key: value for key, value in values.items() if value not in (None, "", [], {})}


def _migrate_pipeline(con, counts, paper_key, section_id, methods, pipeline):
    pipeline_id = pipeline["pipeline_id"]
    modality, organism = pipeline["modality"], pipeline["organism"]
    provenance = json.loads(pipeline["provenance_json"] or "{}") or {}
    quotes = provenance.get("verbatim_quotes") or []
    base_context = _nonempty({"modality": modality, "organism": organism, "pipeline_id": pipeline_id,
                              "study_design": (pipeline["study_design"] or "")[:300]})
    evidence = (con, counts, paper_key, section_id, methods, provenance.get("section_path"))
    for step in json.loads(pipeline["steps_json"] or "[]") or []:
        stage, tool, order = step["stage"], step["tool_canonical"], step["order"]
        module, version = step.get("mapped_omicstat_module"), step.get("version")
        context = {**base_context, **_nonempty({"input_type": step.get("input_type"),
                   "output_type": step.get("output_type"), "module": module, "step_order": order})}
        source = f"migrated:extracted_pipelines:{pipeline_id}#{order}"
        hooks = [("tool", tool, "subject", None), ("stage", stage, "context", None),
                 ("modality", modality, "context", None)]
        if organism:
            hooks.append(("organism", organism, "context", None))
        if module is not None:
            hooks.append(("module", module, "context", None))
        tool_quote = _quote_containing(quotes, tool)
        _insert_evidence(
            *evidence, tool_quote, hooks, subject=stage, relation="uses", object=tool,
            statement=f"{stage}: uses {tool}{' ' + version if version else ''}", context=context, source=source,
        )
        for name, raw_value in (step.get("params") or {}).items():
            value = _as_text(raw_value)
            quote = (_quote_containing(quotes, value) if len(value) >= 2 else None) or tool_quote
            group = stage if module is None else module
            param_key = f"param:{ids.slug(group)}.{ids.slug(name)}"
            param_hooks = [*hooks, ("param", f"{group}.{name}", "object", param_key)]
            _insert_evidence(
                *evidence, quote, param_hooks, subject=f"{stage}:{tool}", relation=name, value=value,
                statement=f"{stage} ({tool}): {name} = {value}", context=context, source=source,
            )

    statistics = json.loads(pipeline["statistics_json"] or "{}") or {}
    entries = [(key, statistics.get(key)) for key in _STATS]
    entries.extend(("test", value) for value in (statistics.get("tests") or []))
    for relation, raw_value in entries:
        if raw_value in (None, "", [], {}):
            continue
        value = _as_text(raw_value)[:500]
        quote = _quote_containing(quotes, value[:40])
        hooks = [("stat", relation, "subject", None), ("modality", modality, "context", None)]
        _insert_evidence(
            *evidence, quote, hooks, subject="statistics", relation=relation, value=value,
            statement=f"statistics: {relation} = {value}", context=base_context,
            source=f"migrated:extracted_pipelines:{pipeline_id}#stats",
        )


def _migrate_paper(con, counts, paper, src_dir, root, no_fulltext):
    doi, pmid, pmcid = paper["doi"], paper["pmid"], paper["pmcid"]
    if ids.paper_key(doi, pmid, pmcid) is None:
        counts["skipped_no_id"] += 1
        return
    fields = dict(origin="migrated:omicstat-corpus", doi=doi, pmid=pmid, pmcid=pmcid, title=paper["title"],
                  journal=paper["journal"], year=paper["year"], license_url=paper["license"])
    extra = {key: json.loads(paper[f"{key}_json"] or "null") for key in ("source_tags", "matched_modules", "raw_tokens")}
    extra.update(src_paper_id=paper["paper_id"], coarse_modality=paper["coarse_modality"],
                 fetch_status=paper["fetch_status"])
    paper_key, created = db.upsert_paper(con, **fields, extra=extra)
    counts["papers"] += created
    if (not no_fulltext and paper["xml_relpath"] and ids.may_store_fulltext(ids.license_class(paper["license"]))
            and db.paper_may_store_text(con, paper_key)):
        xml_fields, copied = _copy_xml(src_dir, root, paper["xml_relpath"])
        if xml_fields:
            db.upsert_paper(con, **fields, **xml_fields)
        counts["fulltext"] += copied

    # Quotes are verified against the paper's own methods text even when its licence keeps that text out
    # of the library: "verified" says the quote is verbatim in the paper, not that we store the paper.
    section_id, methods = None, paper["methods_text"]
    if methods:
        section_id, created = db.add_section(con, paper_key, ord=0, kind="methods", heading="Methods",
                                             text=methods)
        counts["sections"] += created
        stored = con.execute("SELECT text FROM sections WHERE section_id=?", (section_id,)).fetchone()[0]
        if stored:
            counts["chunks"] += insert_chunks(con, paper_key, section_id, stored, chunk_spans(stored))
    for pipeline in con.execute("SELECT * FROM extracted_pipelines WHERE paper_id=? ORDER BY pipeline_id",
                                (paper["paper_id"],)):
        _migrate_pipeline(con, counts, paper_key, section_id, methods, pipeline)


def _link_counts(con):
    return {table: con.execute(f"SELECT count(*) FROM {table}").fetchone()[0] for table in _LINK_TABLES}


def migrate(src_path, src_dir, dst_path, root, limit=None, no_fulltext=False):
    source, dest = Path(src_path).resolve(), Path(dst_path).resolve()
    if source == dest or (source.exists() and dest.exists() and dest.samefile(source)):
        raise ValueError("source and destination must be different files")
    counts = Counter(papers=0, paper_ids=0, sections=0, chunks=0, atoms=0, hooks=0, atom_hooks=0,
                     fulltext=0, skipped_no_id=0, src_papers=0, extracted_pipelines=0, canonical_pipelines=0)
    with (closing(db.open_library(src_path, readonly=True)) as src,
          closing(db.open_library(dst_path, "omics")) as dst):
        run = db.start_run(dst, "migrate:omics")
        try:
            # Keep source copies and library rows on the same read-only source snapshot.
            src.execute("BEGIN")
            selected = ("ORDER BY paper_id LIMIT ?", (-1 if limit is None else limit,))
            pipelines = ("", ()) if limit is None else (
                "WHERE paper_id IN (SELECT paper_id FROM papers ORDER BY paper_id LIMIT ?)", (limit,)
            )
            _copy_table(src, dst, "papers", "src_papers", "paper_id", selected, counts)
            _copy_table(src, dst, "extracted_pipelines", "extracted_pipelines", "pipeline_id", pipelines, counts)
            _copy_table(src, dst, "canonical_pipelines", "canonical_pipelines", "canon_id", ("", ()), counts)
            dst.execute("CREATE INDEX IF NOT EXISTS idx_extracted_pipelines_paper ON extracted_pipelines(paper_id)")
            for batch in batched(src.execute(f"SELECT * FROM papers {selected[0]}", selected[1]), 200):
                added = Counter()
                with dst:
                    dst.execute("BEGIN IMMEDIATE")
                    before = _link_counts(dst)
                    for paper in batch:
                        _migrate_paper(dst, added, paper, src_dir, root, no_fulltext)
                    for name, total in _link_counts(dst).items():
                        added[name] = total - before[name]
                counts.update(added)
        except Exception as exc:
            db.finish_run(dst, run, "failed", counts, note=str(exc))
            raise
        db.finish_run(dst, run, "ok", counts)
    return dict(counts)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("src", "src-dir", "dst", "root"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--limit", type=int)
    parser.add_argument("--no-fulltext", action="store_true")
    args = parser.parse_args(argv)
    if args.limit is not None and args.limit < 0:
        parser.error("--limit must be non-negative")
    print(json.dumps(migrate(args.src, args.src_dir, args.dst, args.root, args.limit, args.no_fulltext)))


if __name__ == "__main__":
    main()
