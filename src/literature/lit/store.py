"""Judge and store one Europe PMC record in a library."""
from __future__ import annotations

import gzip
import hashlib
import os
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path

from . import chunking, db, epmc, ids as identifiers, jats

OUTCOMES = ("stored", "duplicate", "licence", "gate", "no_fulltext", "seen", "no_id")


def _source_ids(ids):
    for kind, normalize in (("pmcid", identifiers.normalize_pmcid),
                            ("pmid", identifiers.normalize_pmid),
                            ("doi", identifiers.normalize_doi)):
        value = normalize(ids.get(kind))
        if value is not None:
            yield f"{kind}:{value}"


def seen(con, ids: dict) -> bool:
    """True when any identifier form of ids ({"doi", "pmid", "pmcid"}) is already in crawl_seen."""
    return any(con.execute("SELECT 1 FROM crawl_seen WHERE source_id=?", (source_id,)).fetchone()
               for source_id in _source_ids(ids))


def mark_seen(con, ids: dict, outcome: str, *, watch_id: str | None = None, detail: str | None = None) -> None:
    """Record a judged candidate in crawl_seen under every identifier form it has."""
    at = db.now_iso()
    con.executemany(
        "INSERT OR REPLACE INTO crawl_seen(source_id, watch_id, outcome, detail, at) VALUES (?,?,?,?,?)",
        ((source_id, watch_id, outcome, detail, at) for source_id in _source_ids(ids)),
    )


def _write_fulltext(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as handle:
            temporary = Path(handle.name)
            handle.write(data)
        os.replace(temporary, path)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def _section_texts(parsed):
    if parsed["abstract"]:
        yield "abstract", "Abstract", parsed["abstract"]
    for section in parsed["sections"]:
        yield section["kind"], section["heading"] or None, section["text"]
    if parsed["captions"]:
        yield "captions", "Figure and table captions", "\n\n".join(parsed["captions"])


def store_record(con, rec: dict, *, library: str, root, client, origin: str, watch_id: str | None = None,
                 gate=None, filters=None, check_seen: bool = True, require_storable: bool = True) -> dict:
    """Judge one Europe PMC core record and store it when it passes.

    filters (a gate.WatchFilters): its record check runs where the vector gate does, its text check on the
    parsed full text before anything is stored; a rejection is outcome "gate" with the reason as detail.

    Returns {"outcome": one of OUTCOMES, "paper_key": str | None, "score": float | None,
    "text_stored": bool, "sections": [{"section_id", "kind", "heading", "text"}], "fetched": int}."""
    rid = epmc.record_ids(rec)
    result = {"outcome": None, "paper_key": None, "score": None, "text_stored": False,
              "sections": [], "fetched": 0}

    def finish(outcome, *, detail=None):
        result["outcome"] = outcome
        if outcome not in ("seen", "no_id"):
            mark_seen(con, rid, outcome, watch_id=watch_id, detail=detail)
            con.commit()
        return result

    if not any(rid.values()):
        return finish("no_id")
    if check_seen and seen(con, rid):
        return finish("seen")
    existing = db.find_paper(con, **rid)
    if existing is not None:
        result["paper_key"] = existing
        return finish("duplicate")

    license_text, license_class = epmc.record_license(rec)
    if (require_storable and not identifiers.may_store_fulltext(license_class)
            and rec.get("isOpenAccess") != "Y"):
        return finish("licence", detail=license_class)

    meta = epmc.record_meta(rec)
    if gate is not None:
        ok, result["score"] = gate.check(meta["title"] or "")
        if not ok:
            return finish("gate", detail=f'{result["score"]:.4f}')
    if filters is not None and (reason := filters.check_record(rec)) is not None:
        return finish("gate", detail=reason)

    pmcid = rid["pmcid"]
    if pmcid is None:
        return finish("no_fulltext", detail="no_pmcid")
    # One unreadable paper must not stop the run: the next night would meet the same record again.
    try:
        xml = client.fulltext_xml(pmcid)
    except epmc.EpmcError as exc:
        return finish("no_fulltext", detail=f"fetch_error: {exc}"[:300])
    result["fetched"] = 1
    if xml is None:
        return finish("no_fulltext")
    try:
        parsed = jats.parse_jats(xml)
    except ET.ParseError as exc:
        return finish("no_fulltext", detail=f"bad_xml: {exc}"[:300])
    if not parsed["abstract"] and not parsed["sections"]:
        return finish("no_fulltext", detail="empty_body")

    jats_license = parsed["license"] or {}
    jats_url, jats_text = jats_license.get("url"), jats_license.get("text")
    jats_class = identifiers.license_class(" ".join(filter(None, (jats_url, jats_text))))
    if jats_class != "unknown":
        license_class = jats_class
    license_url = jats_url or license_text or (jats_text or "")[:300] or None
    text_ok = identifiers.may_store_fulltext(license_class)
    if require_storable and not text_ok:
        return finish("licence", detail=license_class)
    if filters is not None and (reason := filters.check_text(parsed)) is not None:
        return finish("gate", detail=reason)

    relpath = digest = None
    if text_ok:
        relpath = f"fulltext/{library}/{pmcid}.xml.gz"
        compressed = xml if xml.startswith(b"\x1f\x8b") else gzip.compress(xml, mtime=0)
        digest = hashlib.sha256(compressed).hexdigest()
    extra = {key: value for key, value in
             (("first_index_date", meta["first_index_date"]), ("watch_id", watch_id))
             if value is not None}

    with con:
        paper_key, _ = db.upsert_paper(
            con, origin=origin, **rid, title=meta["title"] or parsed["title"],
            journal=meta["journal"], year=meta["year"], pub_date=meta["pub_date"],
            license_url=license_url, license_class=license_class, fulltext_relpath=relpath,
            fulltext_sha256=digest, extra=extra or None,
        )
        for order, (kind, heading, text) in enumerate(_section_texts(parsed)):
            section_id, _ = db.add_section(con, paper_key, ord=order, kind=kind, heading=heading, text=text)
            stored_text = con.execute("SELECT text FROM sections WHERE section_id=?", (section_id,)).fetchone()[0]
            if stored_text is not None:
                chunking.insert_chunks(con, paper_key, section_id, stored_text, chunking.chunk_spans(stored_text))
            result["sections"].append({"section_id": section_id, "kind": kind, "heading": heading, "text": text})
        if text_ok:
            _write_fulltext(Path(root) / relpath, compressed)
        result.update(paper_key=paper_key, text_stored=text_ok)
        return finish("stored")
