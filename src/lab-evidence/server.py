"""lab-evidence MCP server (stdio). Nine tools over one evidence store; all logic lives in labev/.

The protocol layer is written out by hand (newline-delimited JSON-RPC: initialize, tools/list, tools/call, ping).
Importing the MCP SDK alone costs 3-4 s on every session start, and this server needs none of the rest.
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import contextvars
import json
import os
import re
import sys
import threading
import time
import traceback
import uuid
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlparse

sys.path.insert(0, str(Path(__file__).resolve().parent))

# Native libraries are loaded here, on the main thread, before the server starts listening: on Windows a DLL that
# initialises while another thread is blocked reading stdin can wait on that read forever.
for _mod in ("numpy", "lxml.etree", "fitz", "PIL.Image", "onnxruntime", "tokenizers"):
    try:
        __import__(_mod)
    except Exception:  # each powers one optional path; its absence is reported when that path is used
        pass

from labev import calc as calc_mod  # noqa: E402
from labev import check as check_mod  # noqa: E402
from labev import identity  # noqa: E402
from labev import library  # noqa: E402
from labev import project as P  # noqa: E402
from labev import search  # noqa: E402
from labev import system  # noqa: E402
from labev import values as V  # noqa: E402
from labev.store import HOME, Store  # noqa: E402

VERSION = "4.0.0"
INSTRUCTIONS = """\
lab-evidence keeps a research project's evidence in one place and checks work against it. A project holds
values (results with their numbers, versioned), sources (papers and documents cut into quotable passages) and
notes (decisions, dead ends, todos).

- starting or resuming: brief
- literature: find searches the local terrain ({terrain}),
  your project's sources and the live indexes in one call, and says which hit is where (ask in
  English: the papers are English and matching across languages is unreliable);
  find(module="seurat") shows how published papers set a tool's parameters; read(source, question) returns verbatim
  passages cited as S12¶41 (a locator keeps its words for ever)
- stocking the literature: stock (what the literature libraries hold; watch= follows a new direction; paper= with
  library= ingests one paper)
- results: record right after an analysis (panel="Fig2B" groups them by figure; sweep="…" keeps one quantity under
  several settings); record(file="omicstat:<run id>") or a medstat run id takes a finished engine run at full
  precision; afterwards take numbers from ask, not from memory
- arithmetic on results: calc
- before a draft, deck or message leaves your hands: check (against=[final.docx] makes that document the authority)
- reference list: refs
- inside an analysis script: put kit/ev.py (or ev.R) beside it and call ev.put("name", value, ci=(lo, hi), p=p);
  the script then writes evidence.json for record(file=...), so no number is ever retyped. Kit: {kit}

Name the project once per session (project="…"); later calls reuse it. Nothing is written to a project that was
not named in this session, unless the session runs inside that project's folder. A new project is DUA-restricted
until brief(dua=false) clears it.""".replace(
    "{kit}", str(Path(__file__).resolve().parent / "kit"))

# Who sees access-restricted (DUA) projects is decided by an allowlist, not by a switch somebody has to remember.
# A server cannot tell who is calling it, so each registration names its agent (?agent=claude over HTTP,
# LABEV_AGENT=claude for a stdio process) and only the agents listed here are cleared.  A client that says nothing,
# or names an agent that is not on the list, is outside: a registration written carelessly shows less, never more.
# (Work that runs unattended meets the careless case sooner or later, with nobody there to notice it.)
# outside=1 / LABEV_OUTSIDE=1 still forces the outside view for anyone.  For an outside client restricted projects
# do not exist: they are not listed, opened, written to or cleared.
CLEARED_AGENTS = identity.CLEARED_AGENTS
_OUTSIDE_NOTE = ("\n\nThis client is not cleared for access-restricted (DUA) data: it sees only projects without "
                 "restricted data, and a project it names is started as one of them.")
_BASE_INSTRUCTIONS = INSTRUCTIONS
OUTSIDE = os.environ.get("LABEV_OUTSIDE", "").strip().lower() not in ("", "0", "false", "no")
if OUTSIDE:
    INSTRUCTIONS = _BASE_INSTRUCTIONS + _OUTSIDE_NOTE

_HTTP_CTX: contextvars.ContextVar[dict | None] = contextvars.ContextVar("labev_http_ctx", default=None)


def _is_outside() -> bool:
    ctx = _HTTP_CTX.get()
    return OUTSIDE or bool(ctx and ctx.get("outside"))


def _terrain_words() -> str:
    """What the terrain holds, read from its manifest: a description typed into the code goes on saying it after
    the terrain has changed, and it called every statement 'checked' when only some were found in their paper."""
    try:
        cov = json.loads((HOME / "corpus.manifest.json").read_text(encoding="utf-8"))["coverage"]
        return (f"{cov['papers']:,} open papers with their methods and {cov['atoms']:,} evidence statements, "
                f"{cov['atoms_verified']:,} of them found verbatim in their paper")
    except (OSError, ValueError, KeyError):
        return "open papers with their methods and evidence statements"


def _instructions() -> str:
    text = _BASE_INSTRUCTIONS.replace("{terrain}", _terrain_words())
    return text + _OUTSIDE_NOTE if _is_outside() else text


def _cur_session_id() -> str:
    ctx = _HTTP_CTX.get()
    return ctx["id"] if ctx else _session["id"]


def _cur_named() -> tuple[dict, threading.Lock]:
    ctx = _HTTP_CTX.get()
    if ctx is not None:
        return ctx["named"], ctx["lock"]
    return _named, _named_lock


def _open_to_client(p: dict) -> bool:
    return not (_is_outside() and p.get("dua", 1))


_store: Store | None = None
_store_lock = threading.Lock()
_session = {"id": uuid.uuid4().hex[:8]}
_named = {"project": None}       # the project last named explicitly in this session
_named_lock = threading.Lock()


def store() -> Store:
    global _store
    with _store_lock:
        if _store is None:
            _store = Store()
    return _store


class Say(Exception):
    """A message for the caller instead of a result."""


def _project(name: str = "", write: bool = False, create: bool = True) -> str:
    """The project of ONE request, decided once at its start.

    Named in this call > named earlier in this session > the project whose folder the session runs in.
    Reading may also fall back to the only project there is.  Writing never does: a result recorded from some other
    folder must not land in whatever project happens to exist."""
    st = store()
    name = (name or "").strip()
    if name:
        p = st.project(name)
        if p is None:
            if not create:
                raise Say(f"no project '{name}'.\n" + P.list_projects(st, _open_to_client))
            if not re.fullmatch(r"[\w.\-㐀-鿿]{1,60}", name):
                raise Say("a project name is a short word like 'sleep-exam' (letters, digits, - _ .)")
            # a client that is not cleared for restricted data can only hold unrestricted projects, so the project it
            # names is started as one: asking it to say dua=false first would only cost it a refused call
            p = st.ensure_project(name, dua=False if _is_outside() else None)
        if not _open_to_client(p):
            raise Say(f"project '{name}' is access-restricted (DUA) and this client is not cleared for it.")
        named_box, named_lk = _cur_named()
        with named_lk:
            named_box["project"] = p["id"]
        return p["id"]
    named_box, named_lk = _cur_named()
    with named_lk:
        named = named_box["project"]
    if named:
        return named
    ps = [p for p in st.projects() if _open_to_client(p)]
    try:
        cwd = Path(os.getcwd()).resolve()
        rooted = [p for p in ps if p["root"] and (cwd == Path(p["root"]).resolve() or Path(p["root"]).resolve() in cwd.parents)]
    except OSError:
        rooted = []
    if len(rooted) == 1:
        return rooted[0]["id"]
    if not write and len(ps) == 1:
        return ps[0]["id"]
    if write and ps:
        raise Say("this call writes to a project and none was named in this session: pass project='name'.\n"
                  + P.list_projects(st, _open_to_client))
    raise Say(("which project? pass project='name'.\n" if ps else "") + P.list_projects(st, _open_to_client))


def _json_arg(x):
    if isinstance(x, str) and x.strip()[:1] in "[{":
        try:
            return json.loads(x)
        except ValueError:
            return x
    return x


# ---------------------------------------------------------------- the nine tools
def brief(project: str = "", question: str = "", root: str = "", since: str = "", dua=None) -> str:
    st = store()
    changes = bool(question or root or dua is not None)
    # what the keeper found wrong with the machine is told here, where a session starts; a client that is outside is
    # told only about its own projects
    state = "" if _is_outside() else system.report()
    try:
        pid = _project(project, write=changes)
    except Say:
        if changes or (_is_outside() and project.strip()):     # a refusal is said, not replaced by a list
            raise
        return P.list_projects(st, _open_to_client) + state
    if changes:
        st.ensure_project(pid, question, root, dua)
    return P.brief(st, pid, since) + state


def find(query: str = "", near: str = "", year: str = "", limit: int = 10, where: str = "all", axis: str = "",
         module: str = "", project: str = "") -> str:
    try:
        pid = _project(project)
    except Say:
        if _is_outside() and project.strip():
            raise
        pid = ""
    return library.find(store(), pid, query, near, year, limit, where, axis, module)


def read(source="", question: str = "", quote: str = "", section: str = "", k: int = 6, file: str = "",
         project: str = "") -> str:
    src = _json_arg(source)
    if isinstance(src, str) and library._RECORD.match(src.strip()):
        return library.terrain_record(src)            # a terrain record: read-only, no project involved
    return library.read(store(), _project(project, write=bool(src or file)), src, question, quote, section, k, file)


def record(values=None, file: str = "", prefix: str = "", origin="", note: str = "", panel: str = "",
           sweep: str = "", project: str = "") -> str:
    pid = _project(project, write=True)
    st = store()
    items: list = []
    org = _json_arg(origin)
    notes: list[str] = []
    vals = _json_arg(values)
    if isinstance(vals, dict):
        if "name" in vals:
            vals = [vals]
        else:
            vals = [{"name": k, **v} if isinstance(v, dict) else {"name": k, "value": v} for k, v in vals.items()]
    if isinstance(vals, list):
        items += [dict(v) if isinstance(v, dict) else v for v in vals]
    elif vals not in (None, ""):
        raise ValueError("values must be a list of {name, value, …} objects")
    if file:
        from labev import medstat, omicstat

        # a verified engine run: its full-precision result tables, never the response preview.  omicstat is asked
        # first because a local omicstat run folder has the same manifest path medstat looks for
        if omicstat.is_run(file):
            got, forg, notes = omicstat.load_run(file, prefix, dua=st.is_dua(pid))
        elif medstat.is_run(file):
            got, forg, notes = medstat.load_run(file, prefix, dua=st.is_dua(pid))
        else:
            got, forg, notes = V.load_file(file, prefix, "")
        items += got
        org = {**forg, **(V.make_origin(org) if org else {})}
    elif prefix:
        for it in items:
            if isinstance(it, dict) and "name" in it:
                it["name"] = prefix + str(it["name"])
    if not items:
        raise ValueError("nothing to record: give values=[{name, value, …}] or file='results.json'")
    out = V.record(st, pid, items, org, _cur_session_id(), note, panel, sweep)
    search.embed_later(st, "v", [v["id"] for v in st.values(pid)])
    return out + "".join(f"\n({n})" for n in notes)


def stock(paper: str = "", watch: str = "", library: str = "", daily_cap: int = 5, project: str = "") -> str:
    """The literature libraries that feed the terrain. Nothing is written to a project: the project and the agent only
    go into the job log, so an ingest can be traced to who started it."""
    from labev import stock as stock_mod

    named_box, named_lk = _cur_named()
    with named_lk:
        named = named_box["project"]
    ctx = _HTTP_CTX.get()
    agent = (ctx.get("agent") if ctx else os.environ.get("LABEV_AGENT", "")) or ""
    return stock_mod.stock(paper=paper, watch=watch, library=library, daily_cap=daily_cap,
                           project=(project or "").strip() or named or "", agent=agent)


def ask(query: str = "", kind: str = "all", k: int = 8, history: bool = False, panel: str = "", project: str = "") -> str:
    return P.ask(store(), _project(project), query, kind, k, history, panel)


def note(text: str = "", kind: str = "", done=None, project: str = "") -> str:
    return P.note(store(), _project(project, write=True), text, kind, done, _cur_session_id())


def check(target: str = "", against=None, refs: bool = True, report: bool = False, strict: bool = False,
          strict_bio: bool = False, project: str = "") -> str:
    if not str(target).strip():
        raise ValueError("give target = a file path or the text to check")
    t = str(target).strip().strip('"')
    if "\n" not in t and len(t) < 400 and re.match(r"^(?:[A-Za-z]:[\\/]|[\\/~.])\S", t) \
            and Path(t).suffix.lower() in check_mod.textio.ALL_EXT and not Path(t).expanduser().is_file():
        raise ValueError(f"file not found: {t}")
    pid = _project(project, write=True)
    ag = _json_arg(against)
    ag = [ag] if isinstance(ag, str) and ag.strip() else list(ag or [])
    for a in ag:
        if not Path(str(a)).is_file():
            raise ValueError(f"against: file not found: {a}")
    res = check_mod.run(store(), pid, target, [str(a) for a in ag], refs, strict_bio=strict_bio)
    out = check_mod.render(res, strict)
    if report:
        from labev import receipts

        out += f"\n\nannotated page for a human reader: {receipts.write(store(), pid, res)}"
    return out


def calc(expr: str = "", save_as: str = "", label: str = "", unit: str = "", project: str = "") -> str:
    if expr.strip().lower() in ("help", "?", "functions", ""):
        return calc_mod.help_text()
    st = store()
    if save_as:
        pid = _project(project, write=True)
        return V.record(st, pid, [{"name": save_as, "formula": expr, "label": label, "unit": unit}], None, _cur_session_id())
    try:
        pid = _project(project)
    except Say:
        if _is_outside() and project.strip():
            raise
        pid = ""
    ev = calc_mod.Evaluator(V.lookup(st, pid) if pid else None,
                            (lambda: [v["name"] for v in st.values(pid)]) if pid else None)
    res = ev.run(expr)
    if isinstance(res, calc_mod.Est):
        v = {"kind": "num", "num": res.est, "lo": res.lo, "hi": res.hi, "p": res.p, "n": res.n, "extra": {}}
        s = V.fmt_value(v, raw=True)
        if res.extra:
            s += "  {" + ", ".join(f"{k}={x:.4g}" if isinstance(x, float) else f"{k}={x}" for k, x in res.extra.items()) + "}"
    elif isinstance(res, list):
        s = "[" + ", ".join(f"{x:.6g}" if isinstance(x, float) else str(x) for x in res) + "]"
    elif isinstance(res, float):
        s = f"{res:.10g}"
    else:
        s = str(res)
    used = f"   (using {', '.join(ev.deps)})" if ev.deps else ""
    return f"{expr.strip()} = {s}{used}"


def refs(sources="", style: str = "vancouver", out: str = "", project: str = "") -> str:
    src = _json_arg(sources)
    return P.refs(store(), _project(project, write=bool(src)), src, style, out)


_PROJECT = {"type": "string", "description": "Project name. Needed once per session (a new name starts a project); "
                                             "later calls reuse it."}


def _tool(fn, description: str, props: dict, required: list[str] | None = None) -> dict:
    return {"fn": fn, "spec": {"name": fn.__name__, "description": " ".join(description.split()),
                               "inputSchema": {"type": "object", "properties": {**props, "project": _PROJECT},
                                               "required": required or []}}}


TOOLS = {t["spec"]["name"]: t for t in [
    _tool(brief, """Where a research project stands: its question, key recorded values, drafts and what went stale in
          them, sources, open todos and questions, decisions, dead ends, recent activity. Call it first when starting
          or resuming work. With no project selected it lists the projects.""",
          {"question": {"type": "string", "description": "Set or update the project's research question (also when starting a new project)."},
           "root": {"type": "string", "description": "The project's folder on disk; sessions started inside it select this project automatically."},
           "since": {"type": "string", "description": "YYYY-MM-DD: show only activity from that date on."},
           "dua": {"type": "boolean", "description": "false = this project holds no access-restricted data (unlocks external review "
                                                     "and small result cells); true restores the default restriction."}}),
    _tool(find, """Search the literature in one call: the local terrain (open papers already held in full, with the
          methods they used and statements checked against their text), the project's own sources, and the live
          indexes (PubMed, Europe PMC, OpenAlex, Crossref, arXiv). Every hit says where it is: [in terrain],
          [in project] or [world only]. module= answers "how do published papers set this tool's parameters" with
          paper counts and the sentences themselves; near= follows the citations of one paper. Hits come back with
          ids that read() opens.""",
          {"query": {"type": "string", "description": "English keywords or a phrase. Together with `near` it re-ranks the citation neighbours."},
           "near": {"type": "string", "description": "S-id, DOI or PMID of a paper: returns what it cites, who cites it and similar papers, instead of a keyword search."},
           "year": {"type": "string", "description": "Publication years, e.g. '2018-' or '2015-2020'."},
           "limit": {"type": "integer", "description": "How many hits (default 10, max 40)."},
           "where": {"type": "string", "description": "all (default), or a comma list of: terrain, pubmed, europepmc, openalex, crossref, arxiv."},
           "axis": {"type": "string", "enum": ["topic", "methods"], "description": "Rank terrain papers by what they study (topic) or by how they did it (methods). Default: both, listed separately."},
           "module": {"type": "string", "description": "A tool, method or analysis module (e.g. 'seurat', 'rcs-analysis'): returns the published parameter values, how many papers used each, and the source sentences."}}),
    _tool(read, """Open sources and get their exact words. Reading adds the source to the project and fetches its full
          text when openly available (PMC, arXiv, open-access PDF) or from a local file. With only `source` it returns
          the citation and an outline. Passages are returned verbatim with locators such as S12¶41 to cite.""",
          {"source": {"description": "S-id, DOI, PMID, PMCID, arXiv id, URL or local file path (pdf, docx, pptx, md, html). "
                                     "A list reads several. Empty = every source in the project. A source already in the project "
                                     "can also be named by an author's family name or words of its title ('Outhwaite', "
                                     "'Haberstroh 2022'). A terrain record by its own "
                                     "id also works: item:123, chunk:456, pipeline:<id>, canonical:<id>.",
                      "anyOf": [{"type": "string"}, {"type": "array", "items": {"type": "string"}}]},
           "question": {"type": "string", "description": "What you want to know: returns the best-matching passages verbatim. Ask in the language of the source (matching across languages is loose)."},
           "quote": {"type": "string", "description": "Wording to verify: is it really in the source (verbatim / near / absent), and where. "
                                                    "Under 4 words it is no quotation to verify; the passages it stands in are returned."},
           "section": {"type": "string", "description": "A section name such as 'methods', or a passage range such as '40-48', to read in full."},
           "k": {"type": "integer", "description": "How many passages to return for a question (default 6)."},
           "file": {"type": "string", "description": "A local PDF or document to attach as the full text of `source` (for papers that are not open access)."}}),
    _tool(stock, """Stock the three literature libraries the terrain is built from: omics (methods of omics
          analyses), vaccine (vaccine immunology), clinical (clinical articles). With no arguments: what each library
          holds, its last crawl, embed and ingest, the local terrain's version and refresh, recent stock jobs.
          watch= with library= subscribes a search to the nightly crawl; new open-access papers then reach find
          after the next terrain refresh. paper= with library= ingests that paper: the service fetches its open-access full
          text, stores it and extracts its evidence statements with one model call (about 2 minutes; ask the user
          before spending it). Needs LABEV_LIT_URL. A paper already
          in that library is not ingested again. The terrain refreshes by itself after an ingest.""",
          {"paper": {"type": "string", "description": "DOI, PMID or PMCID (or its doi.org / PubMed / PMC link) of one paper."},
           "watch": {"type": "string", "description": "A search query to follow in the nightly crawl (English keywords)."},
           "library": {"type": "string", "enum": ["omics", "vaccine", "clinical"], "description": "Which library the paper or watch belongs to."},
           "daily_cap": {"type": "integer", "description": "With watch: at most this many new papers a night (1-20, default 5)."}}),
    _tool(record,"""Store results — numbers with intervals, tables, figure files, short texts — under names, so later
          text is written from the store instead of from memory. Recording a different number under an existing name
          makes a new version and reports the ripple: formulas recomputed and drafts that still show the old number.""",
          {"values": {"description": "List of {name, value, ci:[lo,hi], p, n, unit, label, digits}. Instead of `value` an item may "
                                     "carry text:'…', table:{columns, rows}, file:'fig2.png' (hashed, for figures) or "
                                     "formula:'pct(n_cases, n_total)' (kept in sync with its inputs). A {name: number} object also works.",
                      "anyOf": [{"type": "array", "items": {"type": "object"}}, {"type": "object"}]},
           "file": {"type": "string", "description": "A results file to ingest: .json (nested keys become dotted names), .csv/.tsv/.xlsx "
                                                     "(a tidy coefficient table becomes one value per row, other tables are kept whole), or the "
                                                     "evidence.json written by kit/ev.py. 'host:path' reads the file over ssh. "
                                                     "A finished medstat or omicstat run ('omicstat:<run id>', a medstat run id, or the "
                                                     "run folder, local or host:/path) is read from its digest-checked result tables "
                                                     "at full precision, with the run and engine version as origin."},
           "prefix": {"type": "string", "description": "Namespace put in front of every name, e.g. 'm2.'."},
           "origin": {"description": "How these were produced: a script path, data path(s) or a sentence. Local files are hashed.",
                      "anyOf": [{"type": "string"}, {"type": "array", "items": {"type": "string"}}, {"type": "object"}]},
           "note": {"type": "string", "description": "One line on why, for the project log."},
           "panel": {"type": "string", "description": "Figure panel these results belong to, e.g. 'Fig2B'; ask(panel='Fig2B') lists them."},
           "sweep": {"type": "string", "description": "Name of a robustness sweep. Items of one quantity under different settings carry "
                                                      "setting:'…' and are stored as name@setting; ask('name') then shows the range across settings."}}),
    _tool(ask, """Look up what the project holds. A value name or glob ('or_main', 'm2.*') returns the exact current
          numbers, formatted for writing, with raw precision, version and origin. Any other text searches values,
          notes and source passages by meaning, in any language. An empty query lists the recorded values.""",
          {"query": {"type": "string", "description": "A value name, a glob, or a question in plain words."},
           "kind": {"type": "string", "enum": ["all", "values", "notes", "sources"], "description": "Restrict a search to one kind (default all)."},
           "k": {"type": "integer", "description": "How many results (default 8)."},
           "history": {"type": "boolean", "description": "For a single value: list every version it has had."},
           "panel": {"type": "string", "description": "List everything recorded for one figure panel, e.g. 'Fig2B'."}}),
    _tool(note, """Keep the thread of the project in one line: a decision, dead end, todo, question, idea or finding.
          Notes show up in brief() for whoever continues the work.""",
          {"text": {"type": "string", "description": "The note itself."},
           "kind": {"type": "string", "enum": ["decision", "dead_end", "todo", "question", "idea", "finding"]},
           "done": {"type": "integer", "description": "Id of a todo or question to close; `text` then records what came of it."}}),
    _tool(check, """Audit a draft, deck or message before it leaves your hands. Checks every number against the
          recorded values at the precision shown (backed, derived, stale, conflicting, or unbacked with the nearest
          candidate); statistics against each other (k/N vs %, estimate inside its interval, CI vs P, test statistic
          vs P); the reference list against Crossref, PubMed and arXiv (entries that do not exist, wrong year or
          author, a DOI that belongs to another paper, citations without an entry); quotations against the cited
          source's text; and pictures in docx/pptx against recorded figure files.""",
          {"target": {"type": "string", "description": "File path (md, tex, docx, pptx, pdf, html) or the text itself."},
           "against": {"description": "Other documents to treat as the truth, e.g. the final manuscript when checking a deck.",
                       "anyOf": [{"type": "string"}, {"type": "array", "items": {"type": "string"}}]},
           "refs": {"type": "boolean", "description": "Look the reference list up online (default true; false for a quick offline pass)."},
           "strict": {"type": "boolean", "description": "Also list minor notes."},
           "strict_bio": {"type": "boolean", "description": "Wet-lab strictness: small counts ('3 mice') and whole-number fold changes must be backed too."},
           "report": {"type": "boolean", "description": "Also write an annotated HTML page next to the file, for a human reader."}},
          ["target"]),
    _tool(calc, """Exact arithmetic and summary statistics, with recorded values usable by name:
          'n_cases / n_total * 100', 'or_main.hi', 'or_2x2(30,70,15,85)', 'p_from_ci(1.29,1.15,1.45)',
          'pool([[1.2,1.0,1.44],[1.5,1.1,2.05]])', 'n_two_prop(0.3,0.2)'. expr='help' lists the functions: intervals,
          2x2 tables, effect-size conversion, meta-analysis pooling, sample size and power, P adjustment, E-values.""",
          {"expr": {"type": "string", "description": "The expression, or 'help'."},
           "save_as": {"type": "string", "description": "Store the result under this name as a formula value, recomputed when its inputs change."},
           "label": {"type": "string", "description": "What the saved value means (with save_as)."},
           "unit": {"type": "string", "description": "Unit of the saved value, e.g. '%'."}},
          ["expr"]),
    _tool(refs, """Write a reference list from looked-up metadata rather than from memory.""",
          {"sources": {"description": "S-ids, DOIs or PMIDs; or the path of a draft, whose reference list is rewritten entry by entry "
                                      "from the verified records; empty = every source in the project.",
                       "anyOf": [{"type": "string"}, {"type": "array", "items": {"type": "string"}}]},
           "style": {"type": "string", "enum": ["vancouver", "apa", "nature", "jama", "bibtex", "ris", "csl-json"]},
           "out": {"type": "string", "description": "File to write, e.g. refs.bib."}}),
]}


def call_tool(name: str, args: dict) -> tuple[str, bool]:
    """Run one tool -> (text, is_error). Arguments are coerced gently; unknown ones are reported, not fatal."""
    tool = TOOLS.get(name)
    if tool is None:
        return f"✗ unknown tool '{name}'. tools: {', '.join(TOOLS)}", True
    props = tool["spec"]["inputSchema"]["properties"]
    clean, unknown = {}, []
    for k, v in (args or {}).items():
        if k not in props:
            unknown.append(k)
            continue
        typ = props[k].get("type")
        if typ == "boolean" and isinstance(v, str):
            v = v.strip().lower() in ("true", "1", "yes", "y")
        elif typ == "integer" and isinstance(v, str) and v.strip().lstrip("#-").isdigit():
            v = int(v.strip().lstrip("#"))
        elif typ == "integer" and isinstance(v, float) and v.is_integer():
            v = int(v)
        elif typ == "string" and v is None:
            continue
        elif typ == "string" and not isinstance(v, str):
            v = json.dumps(v, ensure_ascii=False) if isinstance(v, (dict, list)) else str(v)
        clean[k] = v
    tail = (f"\n(ignored unknown argument{'s' if len(unknown) > 1 else ''} {', '.join(unknown)}; "
            f"{name} takes: {', '.join(props)})") if unknown else ""
    try:
        return tool["fn"](**clean) + tail, False
    except Say as msg:
        return str(msg) + tail, False
    except (ValueError, calc_mod.CalcError, FileNotFoundError, ConnectionError) as exc:
        return f"✗ {exc}{tail}", True
    except Exception as exc:  # unexpected: say what broke instead of dying silently
        return f"✗ internal error in lab-evidence: {type(exc).__name__}: {exc}\n{''.join(traceback.format_exception(exc))[-900:]}", True


# ---------------------------------------------------------------- stdio JSON-RPC
def serve() -> None:
    out = sys.stdout.buffer
    sys.stdout = sys.stderr  # stray prints from libraries must never reach the protocol stream
    wlock = threading.Lock()
    pool = cf.ThreadPoolExecutor(max_workers=4, thread_name_prefix="labev-tool")

    def send(msg: dict) -> None:
        data = json.dumps(msg, ensure_ascii=False).encode("utf-8") + b"\n"
        with wlock:
            out.write(data)
            out.flush()

    def reply(mid, result=None, error=None) -> None:
        if mid is None:
            return
        send({"jsonrpc": "2.0", "id": mid, **({"error": error} if error else {"result": result})})

    def run_call(mid, params: dict) -> None:
        text, is_err = call_tool(str(params.get("name", "")), params.get("arguments") or {})
        reply(mid, {"content": [{"type": "text", "text": text}], "isError": is_err})

    def handle(msg) -> None:
        if not isinstance(msg, dict) or "method" not in msg:
            return
        mid, method, params = msg.get("id"), msg["method"], msg.get("params") or {}
        if method == "initialize":
            asked = str(params.get("protocolVersion") or "")
            reply(mid, {"protocolVersion": asked if re.fullmatch(r"\d{4}-\d{2}-\d{2}", asked) else "2025-06-18",
                        "capabilities": {"tools": {"listChanged": False}},
                        "serverInfo": {"name": "lab-evidence", "version": VERSION}, "instructions": _instructions()})
        elif method == "tools/list":
            reply(mid, {"tools": [t["spec"] for t in TOOLS.values()]})
        elif method == "tools/call":
            pool.submit(run_call, mid, params)
        elif method == "ping":
            reply(mid, {})
        elif method == "resources/list":
            reply(mid, {"resources": []})
        elif method == "resources/templates/list":
            reply(mid, {"resourceTemplates": []})
        elif method == "prompts/list":
            reply(mid, {"prompts": []})
        elif mid is not None:
            reply(mid, error={"code": -32601, "message": f"method not found: {method}"})

    for raw in sys.stdin.buffer:
        line = raw.strip()
        if not line:
            continue
        try:
            msg = json.loads(line)
        except ValueError:
            send({"jsonrpc": "2.0", "id": None, "error": {"code": -32700, "message": "parse error"}})
            continue
        for one in (msg if isinstance(msg, list) else [msg]):
            try:
                handle(one)
            except Exception as exc:
                reply(one.get("id") if isinstance(one, dict) else None,
                      error={"code": -32603, "message": f"{type(exc).__name__}: {exc}"})
    pool.shutdown(wait=False, cancel_futures=True)


# ---------------------------------------------------------------- Streamable HTTP JSON-RPC
_ALLOWED_LOCAL_HOSTS = frozenset({"127.0.0.1", "localhost", "::1", "[::1]"})


def _host_without_port(raw_host: str) -> str:
    h = (raw_host or "").strip().lower()
    if h.startswith("["):
        end = h.find("]")
        return h[: end + 1] if end != -1 else h
    return h.split(":", 1)[0]


def _dispatch_rpc(msg: dict, ctx: dict) -> dict | None:
    if not isinstance(msg, dict) or "method" not in msg:
        return None
    mid, method, params = msg.get("id"), msg["method"], msg.get("params") or {}
    if mid is None:  # JSON-RPC notification (e.g. notifications/initialized)
        return None
    tok = _HTTP_CTX.set(ctx)
    try:
        if method == "initialize":
            asked = str(params.get("protocolVersion") or "")
            res = {"protocolVersion": asked if re.fullmatch(r"\d{4}-\d{2}-\d{2}", asked) else "2025-06-18",
                   "capabilities": {"tools": {"listChanged": False}},
                   "serverInfo": {"name": "lab-evidence", "version": VERSION}, "instructions": _instructions()}
            return {"jsonrpc": "2.0", "id": mid, "result": res}
        if method == "tools/list":
            return {"jsonrpc": "2.0", "id": mid, "result": {"tools": [t["spec"] for t in TOOLS.values()]}}
        if method == "tools/call":
            text, is_err = call_tool(str(params.get("name", "")), params.get("arguments") or {})
            return {"jsonrpc": "2.0", "id": mid, "result": {"content": [{"type": "text", "text": text}], "isError": is_err}}
        if method == "ping":
            return {"jsonrpc": "2.0", "id": mid, "result": {}}
        if method == "resources/list":
            return {"jsonrpc": "2.0", "id": mid, "result": {"resources": []}}
        if method == "resources/templates/list":
            return {"jsonrpc": "2.0", "id": mid, "result": {"resourceTemplates": []}}
        if method == "prompts/list":
            return {"jsonrpc": "2.0", "id": mid, "result": {"prompts": []}}
        return {"jsonrpc": "2.0", "id": mid, "error": {"code": -32601, "message": f"method not found: {method}"}}
    except Exception as exc:
        return {"jsonrpc": "2.0", "id": mid, "error": {"code": -32603, "message": f"{type(exc).__name__}: {exc}"}}
    finally:
        _HTTP_CTX.reset(tok)


def serve_http(host: str = "127.0.0.1", port: int = 18933, prewarm: bool = False) -> None:
    if _host_without_port(host) not in _ALLOWED_LOCAL_HOSTS:
        raise ValueError(f"lab-evidence HTTP server refuses non-loopback bind host: {host}")
    if sys.stderr is None:
        sys.stderr = open(os.devnull, "w", encoding="utf-8")
    sys.stdout = sys.stderr
    sessions: dict[str, dict] = {}
    sess_lock = threading.Lock()
    pool = cf.ThreadPoolExecutor(max_workers=8, thread_name_prefix="labev-http")
    started_at = time.time()
    code = identity.code_id()

    if prewarm:
        pool.submit(store)

    def get_or_make_session(sid: str | None, req_outside: bool, agent: str, force_new: bool = False) -> tuple[str, dict]:
        now_t = time.time()
        with sess_lock:
            if len(sessions) > 512:
                cutoff = now_t - 86400
                stale = [k for k, v in sessions.items() if v["ts"] < cutoff]
                for k in stale:
                    sessions.pop(k, None)
            if not force_new and sid and sid in sessions:
                ctx = sessions[sid]
                ctx["ts"] = now_t
                if req_outside and not ctx["outside"]:
                    # Never allow an outside=1 request to downgrade or piggyback on a cleared session
                    sid = uuid.uuid4().hex
                else:
                    return sid, ctx
            new_sid = sid if (sid and not force_new and sid not in sessions) else uuid.uuid4().hex
            ctx = {
                "full_id": new_sid,
                "id": new_sid[:8],
                "named": {"project": None},
                "lock": threading.Lock(),
                "outside": bool(OUTSIDE or req_outside),
                "agent": agent,
                "ts": now_t,
            }
            sessions[new_sid] = ctx
            return new_sid, ctx

    class Handler(BaseHTTPRequestHandler):
        protocol_version = "HTTP/1.1"

        def log_message(self, fmt, *args):
            return

        def _send_json(self, code: int, payload, extra_headers: dict[str, str] | None = None) -> None:
            raw = json.dumps(payload, ensure_ascii=False).encode("utf-8") if payload is not None else b""
            self.send_response(code)
            if payload is not None:
                self.send_header("Content-Type", "application/json; charset=utf-8")
            self.send_header("Content-Length", str(len(raw)))
            if extra_headers:
                for hk, hv in extra_headers.items():
                    self.send_header(hk, hv)
            self.end_headers()
            if raw:
                self.wfile.write(raw)

        def _check_loopback(self) -> bool:
            h = self.headers.get("Host", "")
            if h and _host_without_port(h) not in _ALLOWED_LOCAL_HOSTS:
                self._send_json(403, {"error": "Forbidden host"})
                return False
            origin = self.headers.get("Origin", "")
            if origin:
                oh = (urlparse(origin).hostname or "").lower()
                if oh not in ("127.0.0.1", "localhost", "::1"):
                    self._send_json(403, {"error": "Forbidden origin"})
                    return False
            return True

        def do_GET(self) -> None:
            if not self._check_loopback():
                return
            parsed = urlparse(self.path)
            if parsed.path == "/health":
                with sess_lock:
                    n_sess = len(sessions)
                    n_cleared = sum(1 for s in sessions.values() if not s["outside"])
                # "code" is the id of the program text this process loaded when it started (labev/identity.py);
                # whoever asks can compare it with the files on disk and see a daemon that outlived its code.
                self._send_json(200, {"ok": True, "name": "lab-evidence", "version": VERSION, "code": code,
                                      "sessions": n_sess, "cleared_sessions": n_cleared,
                                      "outside_sessions": n_sess - n_cleared,
                                      "uptime_sec": round(time.time() - started_at, 1)})
                return
            if parsed.path.rstrip("/") == "/mcp":
                # MCP Streamable HTTP: 405 signals no unsolicited server-push SSE stream needed
                self._send_json(405, {"error": "SSE stream not offered"}, {"Allow": "POST, DELETE"})
                return
            self._send_json(404, {"error": "not found"})

        def do_DELETE(self) -> None:
            if not self._check_loopback():
                return
            parsed = urlparse(self.path)
            if parsed.path.rstrip("/") != "/mcp":
                self._send_json(404, {"error": "not found"})
                return
            sid = (self.headers.get("Mcp-Session-Id") or "").strip()
            if sid:
                with sess_lock:
                    sessions.pop(sid, None)
            self._send_json(200, {"ok": True})

        def do_POST(self) -> None:
            if not self._check_loopback():
                return
            parsed = urlparse(self.path)
            if parsed.path.rstrip("/") != "/mcp":
                self._send_json(404, {"error": "not found"})
                return
            try:
                length = int(self.headers.get("Content-Length") or "0")
            except ValueError:
                length = 0
            body = self.rfile.read(length) if length > 0 else b""
            try:
                msg = json.loads(body.decode("utf-8"))
            except Exception:
                self._send_json(400, {"jsonrpc": "2.0", "id": None, "error": {"code": -32700, "message": "parse error"}})
                return

            qs = parse_qs(parsed.query)
            agent = (qs.get("agent", [""])[0] or self.headers.get("X-Labev-Agent", "")).strip().lower()
            raw_out = (qs.get("outside", [""])[0] or self.headers.get("X-Labev-Outside", "")).strip().lower()
            req_outside = (raw_out not in ("", "0", "false", "no")) or (agent not in CLEARED_AGENTS)

            in_sid = (self.headers.get("Mcp-Session-Id") or "").strip() or None
            is_init = isinstance(msg, dict) and msg.get("method") == "initialize"
            sid, ctx = get_or_make_session(in_sid, req_outside, agent, force_new=is_init)
            hdrs = {"Mcp-Session-Id": sid}

            if isinstance(msg, list):
                futs = [pool.submit(_dispatch_rpc, one, ctx) for one in msg]
                replies = [r for f in futs if (r := f.result()) is not None]
                if not replies:
                    self._send_json(202, None, hdrs)
                else:
                    self._send_json(200, replies, hdrs)
            else:
                rep = pool.submit(_dispatch_rpc, msg, ctx).result()
                if rep is None:
                    self._send_json(202, None, hdrs)
                else:
                    self._send_json(200, rep, hdrs)

    pid_file = HOME / "daemon.pid"
    try:
        HOME.mkdir(parents=True, exist_ok=True)
        pid_file.write_text(str(os.getpid()), encoding="utf-8")
    except OSError:
        pass

    httpd = ThreadingHTTPServer((host, port), Handler)
    try:
        httpd.serve_forever()
    finally:
        httpd.server_close()
        pool.shutdown(wait=False, cancel_futures=True)


def main() -> None:
    ap = argparse.ArgumentParser(description="lab-evidence v4 MCP server (stdio or Streamable HTTP)")
    ap.add_argument("--transport", choices=("stdio", "http"), default="stdio")
    ap.add_argument("--host", default="127.0.0.1")
    ap.add_argument("--port", type=int, default=18933)
    ap.add_argument("--prewarm", action="store_true")
    ns = ap.parse_args()
    if ns.transport == "http":
        serve_http(ns.host, ns.port, ns.prewarm)
    else:
        # A stdio process serves exactly one client, and its registration names that client the same way a URL does.
        global OUTSIDE
        OUTSIDE = OUTSIDE or os.environ.get("LABEV_AGENT", "").strip().lower() not in CLEARED_AGENTS
        serve()


if __name__ == "__main__":
    main()
