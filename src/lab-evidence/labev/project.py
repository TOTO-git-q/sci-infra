"""ask / note / brief / refs: looking into a project and keeping its thread."""
from __future__ import annotations

import fnmatch
import hashlib
from pathlib import Path

from . import cite, library, lit, refcheck, search, textio, values
from .store import Store, ago

KINDS = {"decision": "decision", "decided": "decision", "dead_end": "dead_end", "dead-end": "dead_end",
         "deadend": "dead_end", "negative": "dead_end", "failed": "dead_end", "todo": "todo", "task": "todo",
         "next": "todo", "question": "question", "open": "question", "idea": "idea", "hypothesis": "idea",
         "finding": "finding", "result": "finding", "observation": "finding", "note": "note", "": "note"}


# ---------------------------------------------------------------- ask
def _value_detail(store: Store, pid: str, v: dict, history: bool) -> list[str]:
    out = [values.line(v)]
    if v.get("kind") == "table":
        out.append(values.table_markdown(v))
    if v.get("kind") == "text":
        out.append(str(v.get("body") or ""))
    o = v.get("origin") or {}
    more = []
    for k in ("script", "file", "host", "git", "python", "how", "engine"):
        if o.get(k):
            sha = o.get("script_sha" if k == "script" else "sha" if k == "file" else "")
            more.append(f"{k}: {o[k]}" + (f" @{sha}" if sha else ""))
    for inp in (o.get("inputs") or [])[:6]:
        more.append(f"input: {inp.get('path')} @{str(inp.get('sha', ''))[:12]}")
    if more:
        out.append("  origin — " + " · ".join(more))
    hist = store.history(pid, v["name"])
    if history and len(hist) > 1:
        out.append("  history:")
        for h in hist:
            out.append(f"    v{h['ver']}  {values.fmt_value(h)}  · {h['created'][:16].replace('T', ' ')} · "
                       f"{values.origin_str(h.get('origin') or {})}")
    elif len(hist) > 1:
        out.append(f"  {len(hist)} versions (history=true shows them)")
    used = store.bindings(pid, [v["name"]])
    if used:
        by = {}
        for b in used:
            by.setdefault(Path(b["path"]).name, []).append(b["loc"])
        out.append("  shown in — " + " · ".join(f"{k}: {', '.join(dict.fromkeys(locs))}" for k, locs in by.items()))
    return out


def _sweep_view(vals: list[dict], base: str = "", sweep: str = "") -> list[str]:
    """One quantity under several settings: its range across the sweep, and whether the conclusion survives."""
    groups: dict[str, list[dict]] = {}
    for v in vals:
        if "@" not in v["name"] or v.get("kind") != "num" or v.get("num") is None:
            continue
        stem = v["name"].split("@", 1)[0]
        if (base and stem.lower() == base.lower()) or (sweep and (v.get("sweep") or "").lower() == sweep.lower()):
            groups.setdefault(stem, []).append(v)
    out: list[str] = []
    for stem, members in groups.items():
        nums = [m["num"] for m in members]
        name = members[0].get("sweep") or "sweep"
        line = (f"{stem} across {len(members)} settings of {name}: "
                f"{values.fmt_num(min(nums))} to {values.fmt_num(max(nums))}")
        flags = []
        if min(nums) < 0 < max(nums):
            flags.append("the sign changes")
        ps = [m["p"] for m in members if m.get("p") is not None]
        if ps and min(ps) < 0.05 <= max(ps):
            flags.append(f"P crosses 0.05 ({min(ps):.3g} to {max(ps):.3g})")
        if any(m.get("lo") is not None for m in members):
            los = [m["lo"] for m in members if m.get("lo") is not None]
            his = [m["hi"] for m in members if m.get("hi") is not None]
            line += f"; interval limits from {values.fmt_num(min(los))} to {values.fmt_num(max(his))}"
        out.append(line + (" — " + "; ".join(flags) if flags else " — stable in sign and significance"))
        out += ["  " + values.line(m, raw=False) for m in members]
    return out


def ask(store: Store, pid: str, query: str = "", kind: str = "all", k: int = 8, history: bool = False,
        panel: str = "") -> str:
    vals = store.values(pid)
    q = (query or "").strip()
    if panel.strip():
        mine = [v for v in vals if (v.get("panel") or "").lower() == panel.strip().lower()]
        if q:
            pat = (q + "*" if q.endswith(".") else q).lower()
            mine = [v for v in mine if fnmatch.fnmatchcase(v["name"].lower(), pat) or pat in v["name"].lower()]
        if not mine:
            known = sorted({v["panel"] for v in vals if v.get("panel")})
            return f"nothing recorded for panel '{panel}'" + (f". panels: {', '.join(known)}" if known else "")
        out = [f"panel {panel}: {len(mine)} value{'s' if len(mine) != 1 else ''}"]
        out += [values.line(v) for v in mine[:80]]
        used = store.bindings(pid, [v["name"] for v in mine])
        if used:
            by: dict[str, set] = {}
            for b in used:
                by.setdefault(Path(b["path"]).name, set()).add(b["loc"])
            out.append("shown in — " + " · ".join(f"{name}: {', '.join(sorted(locs)[:8])}" for name, locs in by.items()))
        return "\n".join(out)
    if not q:
        notes = store.notes(pid)
        srcs = store.project_sources(pid)
        out = [f"{len(vals)} values · {len(notes)} notes · {len(srcs)} sources"]
        out += [values.line(v, raw=False) for v in vals[:60]]
        if len(vals) > 60:
            out.append(f"… {len(vals) - 60} more values (narrow with a glob such as 'm2.*')")
        return "\n".join(out)
    names = {v["name"].lower(): v for v in vals}
    exact = names.get(q.lower())
    if exact is not None:
        return "\n".join(_value_detail(store, pid, exact, history))
    swept = _sweep_view(vals, base=q, sweep=q)
    if swept:
        return "\n".join(swept)
    if any(c in q for c in "*?") or q.endswith("."):
        pat = (q + "*" if q.endswith(".") else q).lower()
        hits = [v for n, v in names.items() if fnmatch.fnmatchcase(n, pat)]
        if hits:
            out = [values.line(v) for v in hits[:80]]
            if len(hits) > 80:
                out.append(f"… {len(hits) - 80} more")
            return "\n".join(out)
        return f"no value matches '{q}'"
    k = max(1, min(int(k or 8), 30))
    out: list[str] = []
    if kind in ("all", "values") and vals:
        items = [(v["id"], f"{v['name'].replace('_', ' ').replace('.', ' ')} {v.get('label') or ''} {v.get('unit') or ''} "
                           f"{v.get('body') if v.get('kind') == 'text' else ''}") for v in vals]
        ranked = [(i, s) for i, s in search.rank_texts(store, "v", items, q) if s >= 0.2][:k]
        by_id = {v["id"]: v for v in vals}
        if ranked:
            out.append("VALUES")
            out += [values.line(by_id[i]) for i, _ in ranked]
    if kind in ("all", "notes"):
        notes = store.notes(pid)
        ranked = [(i, s) for i, s in search.rank_texts(store, "n", [(n["id"], n["text"]) for n in notes], q)
                  if s >= 0.25][:max(3, k // 2)]
        by_id = {n["id"]: n for n in notes}
        if ranked:
            out.append("NOTES")
            for i, _ in ranked:
                n = by_id[i]
                st = "" if n["status"] == "open" else f" [{n['status']}]"
                out.append(f"#{n['id']} {n['kind']}{st} ({ago(n['created'])}): {n['text']}")
    if kind in ("all", "sources", "passages"):
        sids = [s["id"] for s in store.project_sources(pid)]
        hits, note = search.passages(store, sids, q, max(3, k // 2) if kind == "all" else k, pid)
        if hits:
            out.append("PASSAGES")
            out += [library.quote_block(f"S{h['source_id']}", h) for h in hits]
            srcs = {s["id"]: s for s in store.project_sources(pid)}
            out.append("— " + " | ".join(f"S{i} {lit.cite_short(srcs[i])}" for i in sorted({h['source_id'] for h in hits})))
        if note:
            out.append(f"({note})")
    return "\n".join(out) if out else f"nothing in this project matches '{q}'"


# ---------------------------------------------------------------- note
def note(store: Store, pid: str, text: str = "", kind: str = "", done=None, session: str = "") -> str:
    if done not in (None, "", 0):
        try:
            nid = int(str(done).lstrip("#"))
        except ValueError:
            return "done= takes a note id, e.g. done=12"
        status = "dropped" if kind.lower() in ("drop", "dropped", "cancel") else "done"
        n = store.close_note(pid, nid, status)
        if n is None:
            return f"no note #{nid} in this project"
        store.event(pid, "note", f"#{nid} {status}: {n['text'][:80]}")
        out = f"#{nid} marked {status}"
        if text.strip():
            out += "\n" + note(store, pid, text, "finding" if not kind or status == "dropped" else kind, session=session)
        return out
    if not text.strip():
        return "give text='…' (and optionally kind = decision | dead_end | todo | question | idea | finding)"
    k = KINDS.get(kind.strip().lower().replace(" ", "_"), None)
    if k is None:
        return f"kind must be one of: decision, dead_end, todo, question, idea, finding (got '{kind}')"
    nid = store.add_note(pid, k, text.strip(), session)
    store.event(pid, "note", f"#{nid} {k}: {text.strip()[:100]}")
    search.embed_later(store, "n", [nid])
    return f"noted #{nid} ({k})"


# ---------------------------------------------------------------- brief
def list_projects(store: Store, only=None) -> str:
    """only: a filter on the project rows (a client that may not see restricted projects is not told they exist)."""
    ps = [p for p in store.projects() if only is None or only(p)]
    if not ps:
        return ("no projects yet. brief(project='short-name', question='what we want to know', root='E:\\\\path') "
                "starts one; any other tool called with project='short-name' also creates it.")
    out = [f"{len(ps)} project{'s' if len(ps) != 1 else ''} — pass project='name' to any tool"]
    for p in ps:
        nv = store.q1("SELECT count(*) c FROM value WHERE project=? AND current=1", (p["id"],))["c"]
        ns = store.q1("SELECT count(*) c FROM project_source WHERE project=?", (p["id"],))["c"]
        no = store.q1("SELECT count(*) c FROM note WHERE project=? AND status='open' AND kind IN ('todo','question')",
                      (p["id"],))["c"]
        out.append(f"{p['id']:<18} {nv} values · {ns} sources · {no} open · {ago(p['updated'])}"
                   + (f"\n{'':<18} {p['question'][:110]}" if p["question"] else ""))
    return "\n".join(out)


def brief(store: Store, pid: str, since: str = "") -> str:
    p = store.project(pid)
    out = [f"project {p['id']}" + (f" — {p['question']}" if p["question"] else "")]
    meta = [f"last activity {ago(p['updated'])}"]
    if p["root"]:
        meta.insert(0, f"root {p['root']}")
    out.append(" · ".join(meta))
    out.append("DUA-restricted: external review (critique.py) is blocked and result tables with cells under 10 are "
               "refused. brief(dua=false) clears this for a project with no restricted data."
               if p.get("dua", 1) else "not DUA-restricted")

    vals = store.values(pid)
    if vals:
        used: dict[str, int] = {}
        for b in store.bindings(pid):
            used[b["name"].lower()] = used.get(b["name"].lower(), 0) + 1
        nums = [v for v in vals if v.get("kind") == "num"]
        key = sorted(nums, key=lambda v: (-(used.get(v["name"].lower(), 0)), -(v.get("lo") is not None), -v["ver"],
                                          v["name"].count(".")))[:10]
        fam: dict[str, int] = {}
        for v in vals:
            if "." in v["name"]:
                fam[v["name"].split(".")[0]] = fam.get(v["name"].split(".")[0], 0) + 1
        changed = sum(1 for v in vals if v["ver"] > 1)
        out.append(f"\nVALUES {len(vals)}" + (f" ({changed} revised since first recorded)" if changed else ""))
        out += ["  " + values.line(v, raw=False) for v in key]
        rest = len(vals) - len(key)
        if rest > 0:
            fams = " · ".join(f"{k}.* ({n})" for k, n in sorted(fam.items(), key=lambda x: -x[1])[:8])
            out.append(f"  + {rest} more" + (f": {fams}" if fams else "") + "  (ask('name or glob'))")
    drafts = store.drafts(pid)
    if drafts:
        stale = values.all_stale(store, pid)
        out.append("\nDRAFTS")
        for d in drafts[:8]:
            s = d["summary"]
            line = (f"  {Path(d['path']).name} — checked {ago(d['checked'])}: "
                    f"backed {s.get('ok', 0) + s.get('doc', 0) + s.get('derived', 0)}, stale {s.get('stale', 0)}, "
                    f"unbacked {s.get('unbacked', 0)}, issues {s.get('issues', 0)}")
            try:
                if Path(d["path"]).is_file() and hashlib.sha256(Path(d["path"]).read_bytes()).hexdigest() != d["sha"]:
                    line += " · edited since"
            except OSError:
                pass
            hits = stale.get(d["path"]) or []
            later = [h for h in hits if h.get("since") != "check"]
            known = [h for h in hits if h.get("since") == "check"]
            if later:
                line += f"\n    ! {len(later)} number(s) went stale after that check: " + \
                        ", ".join(f"{h['loc']} shows {h['shown']} ({h['name']})" for h in later[:5])
            if known:
                line += f"\n    ! {len(known)} number(s) were out of date at that check and still are: " + \
                        ", ".join(f"{h['loc']} shows {h['shown']} ({h['name']} v{h['ver']})" for h in known[:5])
            out.append(line)
    srcs = store.project_sources(pid)
    if srcs:
        full = sum(1 for s in srcs if store.text_status(s["id"], pid)[0] == "full")
        out.append(f"\nSOURCES {len(srcs)} ({full} with full text)")
        for s in srcs[-6:]:
            out.append(f"  S{s['id']} {lit.cite_short(s)} — {(s.get('title') or '')[:90]}")
        if len(srcs) > 6:
            out.append(f"  + {len(srcs) - 6} earlier (read() lists all)")
    notes = store.notes(pid)
    groups = [("OPEN", [n for n in notes if n["status"] == "open" and n["kind"] in ("todo", "question")], 12),
              ("DECISIONS", [n for n in notes if n["kind"] == "decision" and n["status"] != "dropped"][-8:], 8),
              ("DEAD ENDS", [n for n in notes if n["kind"] == "dead_end"][-8:], 8),
              ("IDEAS & FINDINGS", [n for n in notes if n["kind"] in ("idea", "finding", "note") and n["status"] == "open"][-6:], 6)]
    for title, items, cap in groups:
        if items:
            out.append(f"\n{title}")
            for n in items[:cap]:
                tagk = f"{n['kind']}: " if title in ("OPEN", "IDEAS & FINDINGS") else ""
                out.append(f"  #{n['id']} {tagk}{n['text'][:260]}  ({ago(n['created'])})")
    ev = store.events(pid, 10, since)
    if ev:
        out.append("\nRECENT" + (f" since {since}" if since else ""))
        out += [f"  {ago(e['ts']):<9} {e['kind']}: {e['text'][:140]}" for e in ev]
    if not (vals or srcs or notes):
        out.append("\nempty so far. record(…) stores results, read(source=…) brings in papers, note(…) keeps the thread.")
    return "\n".join(out)


# ---------------------------------------------------------------- refs
def refs(store: Store, pid: str, sources="", style: str = "vancouver", out: str = "") -> str:
    notes: list[str] = []
    srcs: list[dict] = []
    ptrs = library._pointers(sources)
    draft = None
    if len(ptrs) == 1:
        try:
            cand = Path(ptrs[0].strip('"'))
            if cand.is_file() and cand.suffix.lower() in textio.ALL_EXT and cand.suffix.lower() != ".pdf":
                draft = cand
        except OSError:
            draft = None
    if draft is not None:
        segs, _ = textio.load_segments(str(draft))
        span = refcheck.reference_span(segs)
        if not span:
            return f"no reference list found in {draft.name}"
        entries = refcheck.parse_entries(segs, span)
        refcheck.resolve_entries(store, pid, entries, 40.0)
        lines = []
        for i, e in enumerate(entries, 1):
            if e.sid and e.verdict != "wrong":
                srcs.append(store.source(e.sid))
                lines.append(None)
            else:
                lines.append(f"{e.text}  ⟵ UNVERIFIED ({'; '.join(e.problems) or e.verdict})")
                notes.append(f"entry {e.n or i} kept as written: {'; '.join(e.problems) or e.verdict}")
        if style.lower() in cite.STYLES and style.lower() != "apa":
            fmt = cite.STYLES[style.lower()]
            it = iter(srcs)
            body = "\n".join(f"{i}. {fmt(next(it)) if ln is None else ln}" for i, ln in enumerate(lines, 1))
        else:
            body = cite.render(srcs, style)
    else:
        if ptrs:
            for ptr in ptrs:
                src, err = library.resolve(store, ptr)
                if src is None:
                    notes.append(err)
                else:
                    store.link_source(pid, src["id"])
                    srcs.append(src)
        else:
            srcs = store.project_sources(pid)
        if not srcs:
            return "no sources to list" + (": " + "; ".join(notes) if notes else "")
        try:
            body = cite.render(srcs, style)
        except ValueError as exc:
            return str(exc)
    thin = [f"S{s['id']}" for s in srcs if not (s.get("authors") and s.get("year"))]
    if thin:
        notes.append(f"incomplete metadata for {', '.join(thin[:10])} — check those by hand")
    if out:
        p = Path(out.strip().strip('"'))
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(body + "\n", encoding="utf-8", newline="\n")
        return f"wrote {len(srcs)} reference(s) to {p}" + ("".join(f"\n({n})" for n in notes))
    return body + ("".join(f"\n({n})" for n in notes))
