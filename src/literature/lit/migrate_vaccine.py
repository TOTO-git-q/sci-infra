"""Import the four agy vaccine knowledge-base JSON files."""

import argparse
import json
from collections import Counter
from contextlib import closing
from itertools import batched, islice
from pathlib import Path

from . import db, ids


_TABLES = (
    ("aging_targets_kb", "found", ("gene_symbol", "target_class", "species"),
     (("gene_symbol", "target"), ("target_class", "category"), ("species", "organism"))),
    ("self_antigen_vaccine_formulations_kb", "did",
     ("target_antigen", "carrier_or_platform", "adjuvant", "dose_and_schedule"),
     (("target_antigen", "target"), ("carrier_or_platform", "platform"), ("adjuvant", "adjuvant"),
      ("epitope_type", "category"))),
    ("aged_host_adjuvant_rescue_kb", "found",
     ("antigen_or_vaccine", "adjuvant_or_intervention", "immune_readout_metric"),
     (("antigen_or_vaccine", "target"), ("adjuvant_or_intervention", "adjuvant"),
      ("animal_species_strain_sex", "organism"))),
    ("ai_vaccine_methodology_kb", "did", ("method_or_platform_name", "category", "validation_level"),
     (("method_or_platform_name", "method"), ("category", "category"))),
)
_IDENTITY_FIELDS = {"paper_citation", "paper_doi", "provenance"}
_LINK_TABLES = ("paper_ids", "hooks", "atom_hooks")


def _identifier(name):
    return '"' + name.replace('"', '""') + '"'


def _as_text(value):
    return value if isinstance(value, str) else json.dumps(value, ensure_ascii=False, separators=(",", ":"))


def _prepare_copy(con, table, records):
    fields = dict.fromkeys(field for record in records for field in record if field != "provenance")
    columns = [*fields, "provenance_json"]
    sql_table = _identifier(table)
    declarations = ", ".join(f"{_identifier(field)} TEXT" for field in columns)
    con.execute(f"CREATE TABLE IF NOT EXISTS {sql_table} (record_no INTEGER PRIMARY KEY, {declarations})")
    existing = {row["name"].lower() for row in con.execute(f"PRAGMA table_info({sql_table})")}
    for field in columns:
        if field.lower() not in existing:
            con.execute(f"ALTER TABLE {sql_table} ADD COLUMN {_identifier(field)} TEXT")
    names = ", ".join(map(_identifier, columns))
    marks = ", ".join("?" for _ in range(len(columns) + 1))
    return fields, (f"INSERT INTO {sql_table}(record_no, {names}) VALUES ({marks})"
                    " ON CONFLICT(record_no) DO NOTHING")


def _migrate_record(con, counts, table, kind, statement_fields, hook_fields, record_no, record):
    doi = ids.normalize_doi(record.get("paper_doi"))
    if doi is None:
        counts["skipped_no_doi"] += 1
        return
    provenance = record.get("provenance") or {}
    paper_key, created = db.upsert_paper(
        con, origin="migrated:agy-c58d99f7", doi=doi,
        extra={"citation": record.get("paper_citation"), "agy_paper_id": provenance.get("paper_id")},
    )
    counts["papers"] += created
    context = {key: value for key, value in record.items()
               if key not in _IDENTITY_FIELDS and value not in (None, "", [], {})}
    values = {key: _as_text(value) for key, value in context.items()}
    statement = " | ".join(values[field][:120] for field in statement_fields if field in values)
    subject = record.get(statement_fields[0])
    section_path = str(provenance.get("source_type") or "")
    if page := provenance.get("page_number"):
        section_path += f" p.{page}"
    atom_id, created = db.insert_atom(
        con, paper_key=paper_key, kind=kind, statement=statement, subject=_as_text(subject) if subject is not None else None,
        relation=table, context=context, quote=provenance.get("target_text"), section_path=section_path,
        status="legacy", source=f"migrated:{table}:{record_no}",
    )
    counts["atoms"] += created
    for order, (field, hook_type) in enumerate(hook_fields):
        if (value := values.get(field)) and len(value) <= 60:
            db.link_hook(con, atom_id, hook_type, value, role="subject" if order == 0 else "context")


def _link_counts(con):
    return {table: con.execute(f"SELECT count(*) FROM {table}").fetchone()[0] for table in _LINK_TABLES}


def migrate(src_dir, dst_path, limit=None):
    counts = Counter(papers=0, paper_ids=0, atoms=0, hooks=0, atom_hooks=0, skipped_no_doi=0)
    counts.update({f"src_{table}": 0 for table, *_ in _TABLES})
    with closing(db.open_library(dst_path, "vaccine")) as con:
        run = db.start_run(con, "migrate:vaccine")
        try:
            for table, kind, statement_fields, hook_fields in _TABLES:
                records = json.loads((src_dir / f"{table}.json").read_text(encoding="utf-8"))
                with con:
                    con.execute("BEGIN IMMEDIATE")
                    fields, copy_sql = _prepare_copy(con, f"src_{table}", records)
                selected = islice(enumerate(records), limit)
                for batch in batched(selected, 200):
                    added = Counter()
                    with con:
                        con.execute("BEGIN IMMEDIATE")
                        before = _link_counts(con)
                        for index, record in batch:
                            values = [_as_text(record[field]) if field in record else None for field in fields]
                            copied = con.execute(copy_sql, (index, *values, _as_text(record["provenance"])))
                            added[f"src_{table}"] += copied.rowcount
                            _migrate_record(con, added, table, kind, statement_fields, hook_fields, index, record)
                        for name, total in _link_counts(con).items():
                            added[name] = total - before[name]
                    counts.update(added)
                    if limit is not None:
                        limit -= len(batch)
        except Exception as exc:
            db.finish_run(con, run, "failed", counts, note=str(exc))
            raise
        db.finish_run(con, run, "ok", counts)
    return dict(counts)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--src-dir", type=Path, required=True)
    parser.add_argument("--dst", type=Path, required=True)
    parser.add_argument("--limit", type=int)
    args = parser.parse_args(argv)
    if args.limit is not None and args.limit < 0:
        parser.error("--limit must be non-negative")
    print(json.dumps(migrate(args.src_dir, args.dst, args.limit)))


if __name__ == "__main__":
    main()
