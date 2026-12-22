"""find (the outside literature) and read (inside a source): the two ways text enters a project."""
from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

import numpy as np

from . import corpus, embed, fulltext, lit, search, textio
from .store import STRONG_IDS, SourceConflict, Store, now, sha256_file


def tag(src: dict) -> str:
    return f"S{src['id']}"


def ids_line(src: dict) -> str:
    bits = []
    if src.get("pmid"):
        bits.append(f"pmid:{src['pmid']}")
    if src.get("doi"):
        bits.append(f"doi:{src['doi']}")
    if src.get("pmcid"):
        bits.append(src["pmcid"])
    if src.get("arxiv"):
        bits.append(f"arXiv:{src['arxiv']}")
    if not bits and src.get("url"):
        bits.append(src["url"][:90])
    if not bits and src.get("path"):
        bits.append(src["path"])
    return " · ".join(bits)


def head(src: dict) -> str:
    cited = f"cited {src['cited_by']:,}" if src.get("cited_by") else ""
    meta = " · ".join(b for b in (lit.cite_short(src), cited, ids_line(src)) if b)
    return f"{tag(src)}  {src.get('title') or '(untitled)'}\n     {meta}"


# ---------------------------------------------------------------- resolving pointers
def resolve(store: Store, pointer: str) -> tuple[dict | None, str]:
    """Any pointer (S12, DOI, PMID, PMCID, arXiv id, URL, file path) -> source row (created if new)."""
    kind, val = lit.parse_key(pointer)
    if kind == "sid":
        src = store.source(int(val))
        return src, "" if src else f"no source S{val}"
    if kind in ("doi", "pmid", "pmcid", "arxiv"):
        src = store.find_source(**{kind: val})
        if src and src.get("title") and (src.get("authors") or kind == "arxiv"):
            return src, ""
        held = _from_terrain(kind, val)
        try:
            rec = lit.resolve(kind, val)
        except ConnectionError as exc:
            if held is not None:      # the terrain holds the paper: it can be opened without the network
                return store.source(store.upsert_source(held)), ""
            return src, "" if src else f"could not reach the metadata service for {pointer} ({exc})"
        if rec is None and held is not None:
            rec = held
        if rec is None:
            return src, "" if src else f"{kind} {val} not found in PubMed/Crossref/arXiv"
        rec.setdefault(kind, val)
        try:
            return store.source(store.upsert_source(rec)), ""
        except SourceConflict as exc:
            # the record's other identifiers belong to another source: keep to the one that was asked for
            sid = store.upsert_source({kind: val, **{k: v for k, v in rec.items() if k not in STRONG_IDS}})
            return store.source(sid), f"({exc})"
    if kind == "url":
        src = store.find_source(url=val)
        return (src or store.source(store.upsert_source({"url": val, "title": val, "kind": "web"}))), ""
    if kind == "file":
        sha = hashlib.sha256(Path(val).read_bytes()).hexdigest()
        src = store.find_source(sha=sha)
        if src is None:
            src = store.source(store.upsert_source({"path": val, "sha": sha, "title": Path(val).stem, "kind": "file"}))
        elif src.get("path") != val:
            store.db.execute("UPDATE source SET path=? WHERE id=?", (val, src["id"]))
            src = store.source(src["id"])
        return src, ""
    return None, (f"'{pointer[:60]}' is not an S-id, DOI, PMID, PMCID, arXiv id, URL or existing file "
                  f"— use find() to search by words")


def attach_file(store: Store, pid: str, src: dict, file: str) -> str:
    """A local document as the full text of `src`, for this project only.  The shared source row is not touched and
    no earlier passage changes: the file's text becomes a new private edition with its own passage numbers."""
    fp = Path(file.strip().strip('"'))
    if not fp.is_file():
        raise FileNotFoundError(f"file not found: {file}")
    passages, _ = fulltext.from_file(str(fp))
    if not passages:
        raise ValueError(f"no text could be read from {fp.name}")
    ed = store.add_edition(src["id"], passages, "full", f"file:{fp.suffix.lstrip('.').lower()}", scope=pid,
                           path=str(fp), file_sha=sha256_file(fp))
    if ed["added"]:
        search.embed_later(store, "p", [r["id"] for r in store.q(
            "SELECT id FROM passage WHERE source_id=? AND scope=? AND rev=?", (src["id"], pid, ed["rev"]))])
        return f"attached {fp.name} to {tag(src)} for this project: ¶{ed['first_idx']}–{ed['last_idx']}"
    return f"{fp.name} is already attached to {tag(src)} (¶{ed['first_idx']}–{ed['last_idx']})"


def _from_terrain(kind: str, val: str) -> dict | None:
    cp = corpus.get()
    if kind == "arxiv" or not cp.available():
        return None
    pid = cp.identify(**{kind: val})
    if pid is None:
        return None
    p = cp.paper(pid)
    return {k: v for k, v in (("doi", p["doi"]), ("pmid", p["pmid"]), ("pmcid", p["pmcid"]), ("title", p["title"]),
                              ("year", p["year"]), ("venue", p["journal"])) if v}


_RECORD = re.compile(r"^(atom|item|chunk|passage|pipeline|canonical):(.+)$", re.I)


def terrain_record(pointer: str) -> str | None:
    """A single record of the terrain by its own id: 'item:123' (an evidence item), 'chunk:456', 'pipeline:<id>',
    'canonical:<id>'.  Read-only; nothing is added to a project."""
    m = _RECORD.match(pointer.strip())
    if not m:
        return None
    cp = corpus.get()
    if not cp.available():
        return "no terrain on this machine"
    kind, rid = m.group(1).lower(), m.group(2).strip()
    if kind in ("atom", "item"):
        row = cp.atom_rows([int(rid)]).get(int(rid)) if rid.isdigit() else None
        if row is None:
            return f"no evidence item {rid}"
        hooks = [r[0] for r in cp.db.execute("SELECT DISTINCT hook_key FROM atom_hooks WHERE atom_id=? ORDER BY 1", (int(rid),))]
        where = row["p_pmcid"] or row["p_pmid"] or row["p_doi"]
        out = [f"evidence item {rid} · {row['kind']} · {'✓ verified: the sentence is in the paper verbatim' if row['status'] == 'verified' else '~ legacy: the sentence was not checked against the paper'}",
               f"{where} ({row['p_year'] or 'n.d.'}) {row['p_title'] or ''}", row["statement"]]
        if row["quote"]:
            out.append(f'"{row["quote"]}"')
        for k in ("subject", "relation", "object", "value", "unit"):
            if row[k] not in (None, ""):
                out.append(f"  {k}: {row[k]}")
        for k in ("context_json", "evidence_json"):
            if row[k] and row[k] != "{}":
                out.append(f"  {k[:-5]}: {row[k]}")
        if hooks:
            out.append("  hooks: " + ", ".join(hooks[:20]))
        for sg in row.get("signals") or []:
            out.append(f"  ⚡ {sg['kind']}" + (f" with item:{sg['other_atom_id']}" if sg.get("other_atom_id") else "") + f" {sg['detail_json'] or ''}"[:300])
        return "\n".join(out)
    if kind in ("chunk", "passage"):
        row = cp.chunk_rows([int(rid)]).get(int(rid)) if rid.isdigit() else None
        if row is None:
            return f"no chunk {rid}"
        where = row["pmcid"] or row["pmid"] or row["doi"]
        return f"chunk {rid} · {where} ({row['year'] or 'n.d.'}) [{row['heading'] or row['kind']}]\n\"{row['text']}\""
    table, key = ("extracted_pipelines", "pipeline_id") if kind == "pipeline" else ("canonical_pipelines", "canon_id")
    row = cp.db.execute(f"SELECT * FROM {table} WHERE {key}=?", (rid,)).fetchone()
    if row is None:
        return f"no {kind} {rid}"
    out = [f"{kind} {rid}"]
    for k in row.keys():
        v = row[k]
        if v not in (None, "", "[]", "{}"):
            out.append(f"  {k}: {str(v)[:1200]}")
    return "\n".join(out)


def ensure_text(store: Store, src: dict, force: bool = False, pid: str = "") -> dict:
    """Fetch and index the text of a source once (again if only the abstract was found more than a day ago).
    New text is appended as a new edition; passages already held keep their numbers and their words."""
    tried = (src.get("meta") or {}).get("tried")
    if pid and store.text_status(src["id"], pid)[0] == "full":
        return src
    stale_abstract = src.get("text_status") == "abstract" and (not tried or tried[:10] != now()[:10])
    if not force and src.get("text_status") == "full":
        return src
    if not force and src.get("text_status") == "abstract" and not stale_abstract:
        return src
    passages, status, origin, extra = fulltext.acquire(src)
    if extra:
        upd = {k: v for k, v in extra.items() if v}
        for k in ("doi", "pmid", "pmcid", "arxiv", "sha"):
            if src.get(k):
                upd[k] = src[k]
        if src.get("title") and src["title"] not in (src.get("url"), Path(str(src.get("path") or "x")).stem):
            upd.pop("title", None)
        elif upd.get("title"):
            store.db.execute("UPDATE source SET title=? WHERE id=?", (upd["title"], src["id"]))
        if any(k in upd for k in ("doi", "pmid", "pmcid", "arxiv", "sha", "url", "path")):
            try:
                store.upsert_source(upd)
            except SourceConflict:
                pass     # the fetched text names an identifier that belongs to another source: nothing is merged
    if passages and (status == "full" or src.get("text_status") in (None, "none", "abstract")):
        ed = store.add_edition(src["id"], passages, status, origin)
        if ed["added"]:
            search.embed_later(store, "p", [r["id"] for r in store.q(
                "SELECT id FROM passage WHERE source_id=? AND scope='' AND rev=?", (src["id"], ed["rev"]))])
    meta = dict(src.get("meta") or {})
    meta["tried"] = now()
    store.db.execute("UPDATE source SET meta=? WHERE id=?", (json.dumps(meta, ensure_ascii=False), src["id"]))
    return store.source(src["id"])


# ---------------------------------------------------------------- read
def outline(passages: list[dict], max_lines: int = 26) -> list[str]:
    groups: list[list] = []
    for p in passages:
        sec = p["section"] or "(no heading)"
        if groups and groups[-1][0] == sec:
            groups[-1][2] = p["idx"]
        else:
            groups.append([sec, p["idx"], p["idx"]])
    if len(groups) > max_lines:  # collapse to top-level sections
        top: list[list] = []
        for sec, a, b in groups:
            t = sec.split(" > ")[0]
            if top and top[-1][0] == t:
                top[-1][2] = b
            else:
                top.append([t, a, b])
        groups = top
    lines = [f"  ¶{a}–{b}".ljust(12) + sec if a != b else f"  ¶{a}".ljust(12) + sec for sec, a, b in groups[:max_lines]]
    if len(groups) > max_lines:
        lines.append(f"  … {len(groups) - max_lines} more sections")
    return lines


def card(store: Store, src: dict, pid: str = "") -> str:
    ps = store.passages(src["id"], pid=pid)
    out = [head(src)]
    status, origin = store.text_status(src["id"], pid)
    if status == "full":
        eds = store.editions(src["id"], pid)
        out.append(f"     text: full ({origin}) · {len(ps)} passages"
                   + (f" · {len(eds)} editions held, earlier passage numbers still resolve" if len(eds) > 1 else ""))
        out += outline(ps)
    elif status == "abstract":
        out.append("     text: abstract only — full text not openly retrievable; attach a PDF with "
                   f"read(source='{tag(src)}', file='…pdf') if you have one")
        for p in ps:
            out.append(f"  ¶{p['idx']} \"{p['text']}\"")
    else:
        out.append("     text: none held (no abstract or full text could be fetched)")
    return "\n".join(out)


def quote_block(src_tag: str, p: dict) -> str:
    sec = f" [{p['section']}]" if p.get("section") else ""
    kind = f" ({p['kind']})" if p.get("kind") not in ("p", None) else ""
    return f"{src_tag}¶{p['idx']}{sec}{kind}\n\"{p['text']}\""


NAMED_MAX = 12      # a name that fits more of the project's sources than this says too little to pick from


def named_sources(store: Store, pid: str, text: str) -> list[dict]:
    """The sources of this project that a few words name — an author's family name, words of the title, the year —
    e.g. 'Outhwaite' or 'Haberstroh 2022'.  Every word has to be one of the source's own words."""
    words = set(re.findall(r"\w+", text.casefold()))
    if not pid or not words or len(text) > 120:
        return []
    hits = []
    for src in store.project_sources(pid):
        names = " ".join((a.get("family") or a.get("name") or "") if isinstance(a, dict) else str(a)
                         for a in src.get("authors") or [])
        own = set(re.findall(r"\w+", f"{names} {src.get('title') or ''} {src.get('year') or ''}".casefold()))
        if words <= own:
            hits.append(src)
    return hits


def _pointers(source) -> list[str]:
    if not source:
        return []
    if isinstance(source, (list, tuple)):
        return [str(s) for s in source if str(s).strip()]
    s = str(source).strip()
    try:
        if Path(s.strip('"')).is_file():
            return [s]
    except OSError:
        pass
    if re.match(r"https?://", s) and " " not in s:
        return [s]
    parts = [x for x in re.split(r"[,\s;]+", s) if x]
    return parts if all(lit.parse_key(x)[0] for x in parts) else [s]  # words that are not identifiers stay one pointer


def read(store: Store, pid: str, source="", question: str = "", quote: str = "", section: str = "", k: int = 6,
         file: str = "") -> str:
    notes: list[str] = []
    srcs: list[dict] = []
    pointers = _pointers(source)
    if len(pointers) == 1 and _RECORD.match(pointers[0].strip()):
        return terrain_record(pointers[0])
    if file and len(pointers) > 1:
        return "attach a file to one source at a time"
    if file and not pointers:
        pointers = [file]
        file = ""
    for ptr in pointers:
        if not lit.parse_key(ptr)[0] and not file:
            # not an identifier: words that name one of this project's sources are read as that source
            named = named_sources(store, pid, ptr)
            if 0 < len(named) <= NAMED_MAX:
                notes.append(f"'{ptr[:60]}' read as " + ", ".join(f"{tag(s)} {lit.cite_short(s)}" for s in named))
                srcs += [ensure_text(store, s, pid=pid) for s in named if s["id"] not in {x["id"] for x in srcs}]
                continue
        src, err = resolve(store, ptr)
        if src is None:
            notes.append(err)
            continue
        if file:
            try:
                notes.append(attach_file(store, pid, src, file))
            except (FileNotFoundError, ValueError) as exc:
                return str(exc)
        else:
            src = ensure_text(store, src, pid=pid)
        if store.link_source(pid, src["id"]):
            store.event(pid, "source", f"added {tag(src)} {(src.get('title') or '')[:80]}")
        srcs.append(src)
    if not pointers:
        srcs = store.project_sources(pid)
        if not srcs:
            return "no sources in this project yet — read(source='<DOI | PMID | PMCID | arXiv id | URL | file>') adds one"
    if not srcs:
        return "\n".join(notes)

    full = {s["id"]: store.text_status(s["id"], pid)[0] == "full" for s in srcs}
    if quote:
        rows = store.passages_of([s["id"] for s in srcs], pid, every_edition=True)
        if not rows:
            return "no text held for these sources, so the quote cannot be checked"
        res = search.locate_quote(rows, quote)
        if res["verdict"] == "short":
            # under 4 words is no quotation to certify, but where the words stand is still what was asked for
            needle = " ".join(quote.split()).casefold()
            found = [r for r in store.passages_of([s["id"] for s in srcs], pid)
                     if needle in " ".join(r["text"].split()).casefold()]
            if not found:
                return "\n".join([f"too short to check as a quote (under 4 words), and no passage of "
                                  f"{', '.join(tag(s) for s in srcs[:8])} contains it"] + notes)
            shown = found[:max(1, min(k, 20))]
            return "\n".join([f"too short to check as a quote (under 4 words); it stands in {len(found)} "
                              f"passage{'s' if len(found) > 1 else ''}" + (f", first {len(shown)}:" if len(shown) < len(found) else ":")]
                             + [quote_block(f"S{r['source_id']}", r) for r in shown] + notes)
        if res["verdict"] == "absent":
            near, _ = search.passages(store, [s["id"] for s in srcs], quote, 2, pid)
            out = ["✗ not found in the text held" + (f" (best overlap {res['ratio']:.0%})" if res["ratio"] else "")]
            only_abs = [tag(s) for s in srcs if not full[s["id"]]]
            if only_abs:
                out.append(f"  note: only the abstract is held for {', '.join(only_abs[:8])}")
            out += ["closest passages:"] + [quote_block(f"S{p['source_id']}", p) for p in near]
            return "\n".join(out + notes)
        p = res["row"]
        label = {"verbatim": "✓ verbatim", "near": f"≈ near-verbatim ({res['ratio']:.0%} of words match)",
                 "altered": "✗ altered — the wording is the source's, but a number or a comparison sign is not",
                 "partial": f"~ partial ({res['ratio']:.0%} of words match) — treat as paraphrase, not a quote"}[res["verdict"]]
        out = [f"{label} at S{p['source_id']}¶{p['idx']}"]
        out += [f"  {d}" for d in res.get("diff", [])]
        out += [quote_block(f"S{r['source_id']}", r) for r in res.get("rows", [p])]
        return "\n".join(out + notes)

    if question:
        hits, note = search.passages(store, [s["id"] for s in srcs], question, max(1, min(k, 20)), pid)
        if not hits:
            return "no passage matches" + (f" ({note})" if note else "") + (
                "; none of these sources has text held" if not store.passages_of([s["id"] for s in srcs], pid) else "")
        by_id = {s["id"]: s for s in srcs}
        out = []
        for h in hits:
            out.append(quote_block(f"S{h['source_id']}", h))
        used = sorted({h["source_id"] for h in hits})
        out.append("— " + " | ".join(f"S{i} {lit.cite_short(by_id[i])}" for i in used))
        thin = [tag(s) for s in srcs if not full[s["id"]]]
        if thin:
            out.append(f"(abstract only: {', '.join(thin[:10])}{' …' if len(thin) > 10 else ''})")
        if note:
            out.append(f"({note})")
        return "\n".join(out + notes)

    if section:
        if len(srcs) != 1:
            return "section= reads one source at a time"
        src = srcs[0]
        ps = store.passages(src["id"], pid=pid)
        m = re.fullmatch(r"\s*¶?(\d+)\s*(?:[-–]\s*¶?(\d+))?\s*", section)
        if m:
            lo, hi = int(m.group(1)), int(m.group(2) or m.group(1))
            chosen = store.passages(src["id"], lo, hi, pid)     # by number: also passages of an earlier edition
        else:
            want = section.strip().lower()
            chosen = [p for p in ps if want in (p["section"] or "").lower()]
            if not chosen:
                secs = list(dict.fromkeys(p["section"] for p in ps if p["section"]))
                return f"no section matching '{section}' in {tag(src)}. sections: " + " | ".join(secs[:30])
        out, words = [f"{tag(src)} {lit.cite_short(src)}"], 0.0
        for i, p in enumerate(chosen):
            if words > 1500 and i < len(chosen) - 1:
                out.append(f"… {len(chosen) - i} more passages — continue with section='{p['idx']}-{chosen[-1]['idx']}'")
                break
            out.append(quote_block(tag(src), p))
            words += textio.wlen(p["text"])
        return "\n".join(out + notes)

    if len(srcs) == 1 and pointers:
        return "\n".join([card(store, srcs[0], pid)] + notes)
    lines = []
    for s in srcs:
        n = len(store.passages(s["id"], pid=pid))
        lines.append(f"{head(s)}\n     text: {store.text_status(s['id'], pid)[0]}" + (f" · {n} passages" if n else ""))
    return "\n".join(lines + notes)


# ---------------------------------------------------------------- find
def _why(abstract: str, qtok: set[str]) -> str:
    sents = textio.split_sentences(abstract.replace("\n", " "))
    if not sents:
        return ""
    best = max(sents, key=lambda s: len(qtok & textio.content_tokens(s)))
    if not qtok & textio.content_tokens(best):
        best = sents[-1]
    return best if len(best) <= 260 else best[:257] + "…"


NOT_ENGLISH = ("note: this query has no English words. The terrain and the public indexes are in English, keyword recall "
               "finds nothing for it, and the local embedding model matches across languages poorly (measured on eight "
               "questions: a Chinese wording shares 0.5 of the 10 best evidence items with its English wording; "
               "tests/measure_crosslingual.py). "
               "Ask again in English.\n")


def not_english(query: str) -> bool:
    """No Latin word of three letters or more, and at least one letter of another script."""
    return not re.search(r"[A-Za-z]{3,}", query or "") and any(ord(ch) > 0x2E7F for ch in query or "")


RERANK = 24      # records re-ranked by meaning per list: each costs one inference (texts are embedded one at a time)


def _rank(records: list[dict], ranks: list[list[int]], query: str) -> list[int]:
    score = np.zeros(len(records))
    for lst in ranks:
        seen = set()
        for r, idx in enumerate(lst):
            if idx not in seen:
                score[idx] += 1 / (60 + r)
                seen.add(idx)
    texts = [f"{r.get('title') or ''}. {(r.get('abstract') or '')[:320]}" for r in records]
    qtok = textio.content_tokens(query) if query else set()
    shared = [len(qtok & textio.content_tokens(t)) for t in texts] if qtok else [0] * len(records)
    # who is looked at: the indexes' own ranking first, shared words second (all there is when a list has no ranking)
    first = sorted(range(len(records)), key=lambda i: (-score[i], -shared[i], i))
    if query and embed.available() and records:
        head = first[:RERANK]          # meaning then orders those
        sims = search.similarity([query], [texts[i] for i in head])
        if sims is not None:
            for r, j in enumerate(np.argsort(-sims[0])):
                score[head[j]] += 2.0 / (60 + r)
            best = sorted(head, key=lambda i: -score[i])
            return best + first[RERANK:]
    return first


def _format_hits(store: Store, pid: str, records: list[dict], order: list[int], limit: int, query: str) -> list[str]:
    mine = {s["id"] for s in store.project_sources(pid)} if pid else set()
    qtok = textio.content_tokens(query)
    cp = corpus.get()
    held = cp.available()
    out = []
    for idx in order[:limit]:
        rec = records[idx]
        try:
            sid = store.upsert_source(rec)
        except SourceConflict as exc:      # shown, not stored: its identifiers belong to different sources here
            out.append(f"—   {rec.get('title') or '(untitled)'}\n     {lit.cite_short(rec)} · ⚠ {exc}")
            continue
        src = store.source(sid)
        in_terrain = held and cp.identify(src.get("doi"), src.get("pmid"), src.get("pmcid")) is not None
        flags = ["in project" if sid in mine else "in terrain" if in_terrain else "world only"]
        if sid in mine and in_terrain:
            flags.append("in terrain")
        if (rec.get("meta") or {}).get("same_title_as") is not None:
            flags.append("same title as another hit")
        if src.get("text_status") == "full":
            flags.append("full text held")
        elif src.get("pmcid") or src.get("arxiv"):
            flags.append("open full text")
        elif src.get("oa_url"):
            flags.append("OA link")
        if src.get("kind") in ("review", "preprint"):
            flags.append(src["kind"])
        line = head(src) + (f" · [{', '.join(flags)}]" if flags else "")
        why = _why(src.get("abstract") or "", qtok)
        out.append(line + (f"\n     ↳ {why}" if why else ""))
    return out


def _paper_line(store: Store, pid: str, mine: set[int], p: dict, extra: str = "") -> str:
    """One terrain paper as a hit that read() can open: it gets a source id the first time it is shown."""
    rec = {k: p[k] for k in ("doi", "pmid", "pmcid", "title", "year") if p.get(k)}
    rec["venue"] = p.get("journal")
    try:
        sid = store.upsert_source(rec)
        tagged = f"S{sid}"
        flag = "in project · in terrain" if sid in mine else "in terrain"
    except SourceConflict as exc:
        tagged, flag = "—", f"in terrain · ⚠ {exc}"
    ids = " · ".join(x for x in (p.get("pmcid"), f"pmid:{p['pmid']}" if p.get("pmid") else "", f"doi:{p['doi']}" if p.get("doi") else "") if x)
    meta = " · ".join(str(x) for x in (p.get("year"), p.get("journal"), ids) if x)
    return f"{tagged}  {p.get('title') or '(no title held)'}\n     {meta} · [{flag}]{extra}"


def _terrain(store: Store, pid: str, query: str, limit: int, axis: str) -> list[str]:
    cp = corpus.get()
    if not cp.available():
        return ["(no terrain on this machine yet — build_corpus.py makes it)"]
    out = [cp.coverage_line()]
    mine = {s["id"] for s in store.project_sources(pid)} if pid else set()
    qv = search.query_vec(query) if embed.available() and cp.usable_vectors() else None
    if qv is None:
        out.append("(meaning-based ranking is off: the embedding model is missing or is not the one the terrain was built with; "
                   "keyword recall only)")
    near_papers: list[int] = []
    cov = cp.coverage()
    for ax, title in (("topic", "by what they study"), ("methods", "by how they did it")):
        if qv is None or (axis and axis != ax):
            continue
        hits = cp.neighbours(qv, ax, limit if axis else max(3, limit // 2))
        papers = cp.papers([i for i, _ in hits])
        out.append(f"\nTERRAIN · {ax} axis ({title}; {cov.get(ax, 0):,} of {cov.get('papers', 0):,} papers have this vector)")
        for i, cos in hits:
            out.append(_paper_line(store, pid, mine, papers[i], f" · cos {cos:.3f}"))
        near_papers += [i for i, _ in hits]
    # evidence items: keyword recall and nearest statements, fused by rank
    score: dict[int, float] = {}
    for r, aid in enumerate(cp.atoms_by_words(query, 40)):
        score[aid] = score.get(aid, 0) + 1 / (60 + r)
    if qv is not None:
        for r, (aid, _cos) in enumerate(cp.atoms_by_vector(qv, 40)):
            score[aid] = score.get(aid, 0) + 1.3 / (60 + r)
    top = sorted(score, key=lambda a: -score[a])
    rows = cp.atom_rows(top[:limit * 3])
    shown, seen = [], set()
    for aid in top:
        a = rows.get(aid)
        if a is None or (a["paper_id"], a["statement"]) in seen:
            continue
        seen.add((a["paper_id"], a["statement"]))
        shown.append(a)
        if len(shown) >= max(3, limit // 2):
            break
    if shown:
        out.append("\nEVIDENCE ITEMS (one checkable statement each · ✓ sentence found verbatim in the paper · "
                   "~ legacy: sentence not checked against the text)")
        for a in shown:
            where = a["p_pmcid"] or (f"pmid:{a['p_pmid']}" if a["p_pmid"] else f"doi:{a['p_doi']}")
            mark = "✓" if a["status"] == "verified" else "~"
            out.append(f"{mark} {where} ({a['p_year'] or 'n.d.'}) [{a['kind']}] {a['statement']}  · item:{a['atom_id']}")
            if a["quote"]:
                out.append(f"    \"{a['quote'][:320]}\"")
            for sg in (a.get("signals") or [])[:2]:
                out.append(f"    ⚡ {sg['kind']}" + (f" with evidence item {sg['other_atom_id']}" if sg.get("other_atom_id") else ""))
        near_papers += [a["paper_id"] for a in shown]
    # passages: full-text recall plus the top papers' own passages, re-ranked by meaning in a small batch
    cand = list(dict.fromkeys(cp.chunks_by_words(query, 24) + cp.chunks_of(list(dict.fromkeys(near_papers))[:6], per_paper=1)))
    if cand:
        ranked = cp.rerank(query, qv, cand, keep=max(2, limit // 3)) if qv is not None else [(c, 0.0) for c in cand[:max(2, limit // 3)]]
        crow = cp.chunk_rows([c for c, _ in ranked])
        out.append("\nPASSAGES (keyword recall" + (", re-ranked by meaning" if qv is not None else "") + ")")
        for cid, cos in ranked:
            k = crow.get(cid)
            if k is None:
                continue
            where = k["pmcid"] or (f"pmid:{k['pmid']}" if k["pmid"] else f"doi:{k['doi']}")
            text = k["text"] if len(k["text"]) <= 420 else k["text"][:417] + "…"
            out.append(f"{where} ({k['year'] or 'n.d.'}) [{k['heading'] or k['kind']}]" + (f" cos {cos:.3f}" if qv is not None else "")
                       + f"\n    \"{text}\"")
    return out


def _states(value: str, sentence: str) -> bool:
    """Does the sentence spell this value out as a word or number of its own?  ("10" is not in "10X Genomics".)"""
    v, q = corpus.normalize_for_match(value).lower(), corpus.normalize_for_match(sentence).lower()
    return bool(v) and re.search(r"(?<![\w.])" + re.escape(v) + r"(?![\w×]|\s?[x×]\s?genomics|\.\d)", q) is not None


def _module(store: Store, pid: str, module: str, query: str, limit: int) -> str:
    cp = corpus.get()
    if not cp.available():
        return "no terrain on this machine yet — build_corpus.py makes it"
    adv = cp.advise(module, examples=40)     # enough to find, for a common value, a sentence that states it
    if adv.get("status") == "no_evidence":
        near = [r[0] for r in cp.db.execute(
            "SELECT DISTINCT substr(hook_key, instr(hook_key, ':') + 1) FROM hooks WHERE (hook_key LIKE 'module:%' OR "
            "hook_key LIKE 'tool:%' OR hook_key LIKE 'method:%') AND hook_key LIKE ? LIMIT 12", (f"%{corpus.slug(module)[:8]}%",))]
        return (f"no published parameter evidence for '{module}' in the terrain"
                + (f". names that are there: {', '.join(near)}" if near else "") + f"\n{cp.coverage_line()}")
    out = [f"module {module} (matched as a {'module' if adv['via'] == 'module' else 'tool / method'} name): "
           f"{adv['n_papers']:,} papers · {adv['n_atoms']:,} evidence items "
           f"({adv['atoms_verified']:,} verified, {adv['atoms_legacy']:,} legacy)", cp.coverage_line()]
    want = textio.content_tokens(query) if query else set()
    params = list(adv["parameters"].items())
    if want:
        params = [(n, d) for n, d in params
                  if want & textio.content_tokens(f"{n} " + " ".join(v["value"] for v in d["values"]))] or params
    params.sort(key=lambda kv: -kv[1]["n_papers"])
    out.append(f"\nPARAMETERS as published ({len(adv['parameters'])} named; counts are papers; ✓ verbatim sentence · ~ legacy)")
    for name, d in params[:limit]:
        out.append(f"  {name}  ({d['n_papers']} paper{'s' if d['n_papers'] != 1 else ''})")
        for v in d["values"][:3]:
            # show the example whose sentence actually states the value; say so when none of them does
            says = [e for e in v["examples"] if e["quote"] and v["value"] != "(not stated)" and _states(v["value"], e["quote"])]
            ex = says[0] if says else (v["examples"][0] if v["examples"] else None)
            line = f"     {v['value']} · {v['n_papers']}"
            if ex:
                where = ex["pmcid"] or ex["paper_key"]
                mark = "✓" if ex["status"] == "verified" else "~"
                line += f"   {mark} {where} ({ex['year'] or 'n.d.'})" + (f" \"{ex['quote'][:200]}\"" if ex["quote"] else "")
                if ex["quote"] and not says and v["value"] != "(not stated)" and len(v["value"]) <= 24:
                    line += "  (this sentence does not spell the value out)"   # said of a literal setting, not of a paraphrase
            out.append(line)
        if len(d["values"]) > 3:
            out.append(f"     … {len(d['values']) - 3} more values")
    if len(params) > limit:
        out.append(f"  … {len(params) - limit} more parameters (raise limit, or add query='words' to narrow)")
    if adv["tools_for_same_stage"]:
        out.append("\nTOOLS PAPERS USE AT THE SAME STAGE: " + " · ".join(f"{t['tool']} ({t['n_papers']})" for t in adv["tools_for_same_stage"]))
    if adv["canonical"]:
        out.append("\nCANONICAL PIPELINES containing it: " + " · ".join(
            f"{c['canon_id']} ({c['paper_count']} papers)" for c in adv["canonical"][:6]))
    if adv["signals"]:
        kinds: dict[str, int] = {}
        for sg in adv["signals"]:
            kinds[sg["kind"]] = kinds.get(sg["kind"], 0) + 1
        out.append("\nSIGNALS among its evidence items: " + " · ".join(f"{n} {k}" for k, n in kinds.items()))
    out.append("\n" + " ".join(adv["caveats"]))
    return "\n".join(out)


def find(store: Store, pid: str, query: str = "", near: str = "", year: str = "", limit: int = 10,
         where: str = "all", axis: str = "", module: str = "") -> str:
    limit = max(1, min(int(limit or 10), 40))
    axis = (axis or "").strip().lower()
    if axis not in ("", "topic", "methods"):
        return "axis is 'topic' (what a paper studies) or 'methods' (how it was done)"
    if module.strip():
        return _module(store, pid, module.strip(), query, limit)
    if near:
        seed, err = resolve(store, near)
        if seed is None:
            return err
        groups, notes = lit.snowball(seed, n=max(60, limit * 6))
        if not groups:
            return f"nothing to follow from {tag(seed)}" + (f" ({'; '.join(notes)})" if notes else "")
        focus = query or f"{seed.get('title') or ''}. {(seed.get('abstract') or '')[:500]}"
        out = [f"around {tag(seed)} {seed.get('title') or ''} ({lit.cite_short(seed)})"]
        titles = {"refs": "it cites", "cited_by": "cited by", "similar": "similar"}
        for key in ("cited_by", "refs", "similar"):
            recs = groups.get(key) or []
            lo, hi = lit.year_range(year)
            recs = [r for r in recs if (not lo or (r.get("year") or 0) >= lo) and (not hi or (r.get("year") or 9999) <= hi)]
            if not recs:
                continue
            merged, ranks = lit.dedupe([recs])
            order = _rank(merged, [] if query or key != "similar" else ranks, focus)
            per = max(3, limit // max(1, len(groups)))
            out.append(f"\n{titles[key]} ({len(merged)}; top {min(per, len(merged))} by closeness to "
                       f"{'your query' if query else 'the seed'}):")
            out += _format_hits(store, pid, merged, order, per, focus)
        if notes:
            out.append("(" + "; ".join(notes) + ")")
        return "\n".join(out)
    if not query.strip():
        return ("give query='words to search', module='a tool or method' for published parameter settings, "
                "or near='<source id / DOI / PMID>' to follow citations")
    parts = [w for w in re.split(r"[,\s+]+", (where or "all").lower()) if w]
    want_terrain = "all" in parts or "terrain" in parts
    world = "all" if "all" in parts else ",".join(w for w in parts if w != "terrain")
    out: list[str] = []
    if not_english(query):
        out.append(NOT_ENGLISH)
    if want_terrain:
        out += _terrain(store, pid, query, limit, axis)
    if pid:
        sids = [s["id"] for s in store.project_sources(pid)]
        hits, _ = search.passages(store, sids, query, 3, pid) if sids else ([], "")
        if hits:
            out.append("\nPROJECT (passages of sources already in this project)")
            out += [quote_block(f"S{h['source_id']}", h) for h in hits]
    if world:
        try:
            lists, notes = lit.search_all(query, n=max(20, limit * 2), year=year, where=world)
        except ValueError as exc:
            return str(exc) + " (or 'terrain')"
        names = list(lists)
        merged, ranks = lit.dedupe([lists[b] for b in names])
        counts = " · ".join(f"{b} {len(lists[b])}" for b in names)
        out.append(f"\nWORLD (live indexes: {counts or 'none answered'}) — each hit says whether the terrain already holds it")
        if merged:
            order = _rank(merged, ranks, query)
            out += _format_hits(store, pid, merged, order, limit, query)
        else:
            out.append("no results — queries work best in English keywords")
        if notes:
            out.append("(" + "; ".join(notes) + " — unavailable is not the same as nothing found)")
    out.append("\nread(source='S…' or a PMCID) opens one and adds it to the project; find(near='S…') follows its citations; "
               "find(module='…') shows published parameter settings")
    return "\n".join(out).strip()
