"""Serve the local literature libraries over MCP stdio."""

import argparse
import json
from functools import wraps
from pathlib import Path
from typing import Any

from mcp.server.fastmcp import FastMCP
from mcp.types import ToolAnnotations

from . import db, ingest
from .advise import advise
from .search import Libraries, get_record, literature_root, search, signals, status


def _tool_errors(function):
    @wraps(function)
    def tool(*args, **kwargs):
        try:
            return function(*args, **kwargs)
        except Exception as exc:
            return {"error": f"{type(exc).__name__}: {exc}"}

    return tool


def _clamp(limit):
    return max(1, min(50, limit))


def create_server(libs_dir=None, library="all", *, allow_ingest=False, root=None):
    path = Path(__file__).with_name("mcp_instructions.txt")
    try:
        instructions = path.read_text(encoding="utf-8")
    except FileNotFoundError:
        instructions = ""
    libs = Libraries(literature_root() / "libs" if libs_dir is None else libs_dir)
    server = FastMCP("literature", instructions=instructions)
    readonly = ToolAnnotations(readOnlyHint=True)

    def selected(requested):
        return library if requested is None else requested

    @server.tool(annotations=readonly)
    @_tool_errors
    def reference_status() -> dict[str, Any]:
        """Coverage and freshness of the literature libraries (omics methods, vaccine, clinical articles):
        papers, papers with stored text, evidence items and how many are verified, text chunks, vector
        coverage, and when each library was last updated.  Use it to say how deep the evidence is."""
        out = status(libs)
        try:
            out["extraction_model"] = json.loads(((Path(root) if root else literature_root()) / "config" / "extract.json")
                                                 .read_text(encoding="utf-8")).get("model")
        except (OSError, ValueError):
            pass
        return out

    @server.tool(annotations=readonly)
    @_tool_errors
    def reference_search(query: str = "", module: str | None = None, limit: int = 10, offset: int = 0,
                         include_discovery: bool = True, library: str | None = None, kind: str = "any",
                         section: str | None = None) -> dict[str, Any]:
        """Find published precedent or wording.  Hybrid full-text + semantic search over evidence items
        (kind "atom": one checkable statement with its verbatim source sentence) and text passages
        (kind "chunk": part of a paper section).
        query: words or a question, English or Chinese.  module: only evidence linked to this omicstat
        or medstat module.  kind: "atom", "chunk" or "any".  section: only chunks from "methods", "results",
        "discussion", "abstract", "introduction", "limitations" or "captions".  library: "omics",
        "vaccine", "clinical" or "all".  limit (1-50) and offset page through the hits (next_offset).
        Every hit carries its paper (PMCID/PMID/DOI, title, year) and text: cite the PMCID and the
        sentence.  include_discovery is accepted for compatibility and ignored."""
        return search(libs, query, module=module, limit=_clamp(limit), offset=offset,
                      library=selected(library), kind=kind, section=section)

    @server.tool(annotations=readonly)
    @_tool_errors
    def reference_get_record(record_type: str, record_id: str, pointer: str = "", offset: int = 0,
                             limit: int = 10, library: str | None = None) -> dict[str, Any]:
        """Open one record.  record_type "paper": record_id is a PMCID, PMID, DOI or paper_key; returns its
        identifiers, section list and evidence items (paged with offset/limit).  "atom" or "chunk":
        record_id is the id of a search hit and library is required.  "pipeline" / "canonical" (omics):
        an extracted pipeline id or a canonical pipeline id.  pointer is accepted and ignored."""
        return get_record(libs, record_type, record_id, offset=offset, limit=_clamp(limit), library=selected(library))

    @server.tool(annotations=readonly)
    @_tool_errors
    def reference_advise(module: str, study_contract: dict = {}, library: str | None = None) -> dict[str, Any]:
        """How do published papers set this step?  For an omicstat or medstat module (or a tool or method
        name): every parameter's published values with the number of distinct papers using each, up to
        three cited examples per value (verified quotes first), the tools other papers used at the same
        stage, and the canonical-pipeline consensus.  medstat modules are answered from the clinical
        library; with library unset, evidence from all libraries is pooled.
        study_contract may carry modality, organism, species, design, study_design, tissue or platform to
        narrow the evidence; with fewer than 3 matching papers the unfiltered distribution is returned and
        context_filter says "too_few_matches".
        It never recommends a value: counts show conventions, not validated optima."""
        return advise(libs, module, study_contract, library=selected(library))

    @server.tool(annotations=readonly)
    @_tool_errors
    def literature_signals(topic: str = "", library: str | None = None, kind: str | None = None,
                           limit: int = 20) -> list[dict[str, Any]] | dict[str, Any]:
        """Conflicts, outliers and answered gaps the libraries noticed between papers (empty until the
        nightly comparison has run).  topic filters by words; kind is "conflict", "outlier",
        "first_seen" or "gap_answered"."""
        return signals(libs, topic=topic, library=selected(library), kind=kind, limit=_clamp(limit))

    if allow_ingest:
        root = literature_root() if root is None else root
        writable = ToolAnnotations(readOnlyHint=False, destructiveHint=False, idempotentHint=True, openWorldHint=True)

        @server.tool(annotations=writable)
        @_tool_errors
        def literature_ingest(identifier: str, library: str) -> dict[str, Any]:
            """Add one paper to a library and report what it changed.  identifier: a DOI, PMID, PMCID, or a doi.org /
PubMed / PMC link.  library: "omics", "vaccine" or "clinical".  Only papers with open-access full text in
Europe PMC can be added.  The paper is stored, its evidence items are extracted (one model call, up to a
few minutes) and compared with the rest of the library.  The reply is a change receipt, not a summary:
how many items were added, items that contradict existing ones (both quotes side by side, with the
conditions that differ), values outside the range the library has seen, tools or methods seen for the
first time, and gaps earlier papers stated that this one addresses."""
            return ingest.ingest(root, library, identifier)

        @server.tool(annotations=writable)
        @_tool_errors
        def literature_watch(query: str, library: str, daily_cap: int = 5) -> dict[str, Any]:
            """Keep a library growing on a topic from now on.  query: a Europe PMC query, for example
METHODS:"harmony" AND "batch effect".  library: "omics", "vaccine" or "clinical".  From the next nightly
crawl on, newly indexed open-access papers matching it are fetched (at most daily_cap a night, 1-20),
screened for fit with the library and extracted like any other paper.  Returns the watch id."""
            return ingest.add_watch(root, library, query, daily_cap=daily_cap)

    return server


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--libs-dir", type=Path)
    parser.add_argument("--library", choices=(*db.LIBRARIES, "all"), default="all")
    parser.add_argument("--root", type=Path)
    parser.add_argument("--allow-ingest", action="store_true")
    args = parser.parse_args()
    create_server(args.libs_dir, args.library, allow_ingest=args.allow_ingest, root=args.root).run(transport="stdio")


if __name__ == "__main__":
    main()
