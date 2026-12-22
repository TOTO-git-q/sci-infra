#!/usr/bin/env python3
"""End-to-end acceptance test for the medstat MCP thin shell.

Starts server.py over real MCP stdio (mcp.client.stdio) and exercises every
tool and both engines.  Run it directly:

    python "src\\medstat\\mcp\\test_client.py"

Working files land under the session scratchpad (see SCRATCH below).
Exits 0 only when every assertion passed.  ASCII only.
"""

import asyncio
import json
import os
import subprocess
import sys
import tempfile
import time
import uuid

from mcp import ClientSession, StdioServerParameters
from mcp.client.stdio import stdio_client

HERE = os.path.dirname(os.path.abspath(__file__))
SERVER = os.path.join(HERE, "server.py")
SCRATCH = os.path.abspath(os.environ.get(
    "MEDSTAT_MCP_SCRATCH", os.path.join(tempfile.gettempdir(), "medstat-mcp-proto")
))
RUNS_ROOT = os.path.abspath(os.environ.get(
    "MEDSTAT_RUNS_ROOT", os.path.join(tempfile.gettempdir(), "medstat-runs")
))
DATA = os.path.join(SCRATCH, "cohort800.csv")
MAKE_DATA = os.path.join(HERE, "testdata", "make_cohort800.R")
NATIVE_RSCRIPT = r"C:\Program Files\R\R-4.6.0\bin\Rscript.exe"

RESULTS = []


def valid_contract():
    return {
        "study_design": "parallel randomized trial",
        "analysis_population": {"description": "All randomized participants"},
        "estimand": {"summary_measure": "risk difference", "timepoint": "30 days"},
        "exposure_or_intervention": {"name": "Treatment"},
        "comparator": {"name": "Control"},
        "outcomes": [{"name": "Primary outcome", "timepoint": "30 days"}],
        "covariates": [],
        "missing_data": {"strategy": "complete outcome ascertainment"},
        "multiplicity": {"strategy": "single primary outcome"},
        "analysis_sets": [{"name": "intention-to-treat"}],
    }


def check(name, ok, detail=""):
    RESULTS.append((name, bool(ok), detail))
    print("%-6s %s%s" % ("PASS" if ok else "FAIL", name,
                         ("  -- " + str(detail)[:300]) if detail else ""),
          flush=True)
    return bool(ok)


def text_of(result):
    parts = []
    for block in result.content:
        parts.append(getattr(block, "text", ""))
    return "".join(parts)


def ensure_data():
    if os.path.exists(DATA):
        return
    os.makedirs(SCRATCH, exist_ok=True)
    subprocess.run([NATIVE_RSCRIPT, MAKE_DATA, DATA], check=True, timeout=600)


async def call_ok(session, tool, args):
    """Call a tool that is expected to succeed."""
    res = await session.call_tool(tool, args)
    return res, text_of(res)


async def call_expect_error(session, tool, args):
    """Call a tool expected to be refused; returns (is_error, message)."""
    try:
        res = await session.call_tool(tool, args)
    except Exception as exc:                                   # noqa: BLE001
        return True, str(exc)
    return bool(res.isError), text_of(res)


def assert_manifest(label, raw, expect_effect_rows=False):
    ok = True
    ok &= check("%s: manifest is JSON" % label, raw.lstrip().startswith("{"),
                raw[:120])
    try:
        man = json.loads(raw)
    except Exception as exc:                                   # noqa: BLE001
        check("%s: manifest parses" % label, False, exc)
        return None
    ok &= check("%s: exit_code == 0" % label, man.get("exit_code") == 0,
                "exit=%s stderr=%s" % (man.get("exit_code"),
                                       man.get("stderr_tail", "")[-300:]))
    ok &= check("%s: artifacts non-empty" % label,
                bool(man.get("artifacts")) and man.get("artifact_count", 0) > 0,
                man.get("artifact_count"))
    ok &= check("%s: manifest under 8k chars" % label, len(raw) < 8000, len(raw))
    ok &= check("%s: qc_triggered field present" % label, "qc_triggered" in man)
    ok &= check("%s: engine_warnings field present (list)" % label,
                isinstance(man.get("engine_warnings"), list),
                man.get("engine_warnings"))
    ok &= check("%s: degenerate_estimates field present" % label,
                isinstance(man.get("degenerate_estimates"), list))
    if expect_effect_rows:
        rows = man.get("effect_table") or []
        ok &= check("%s: effect_table summary non-empty" % label, bool(rows),
                    "schema=%s sources=%s" % (man.get("effect_table_schema"),
                                              man.get("effect_table_sources")))
        ok &= check("%s: effect rows carry an estimate" % label,
                    all("estimate" in r for r in rows), rows[:1])
        # rows must be identifiable, not five anonymous numbers
        ok &= check("%s: effect rows carry an identity column" % label,
                    all(any(not isinstance(v, (int, float))
                            and k not in ("estimate", "lower", "upper", "ci_low",
                                          "ci_high", "p_value", "_src")
                            for k, v in r.items()) for r in rows), rows[:1])
    return man


def offline_detector_checks():
    """The engine_warnings and degenerate_estimates detectors cannot be
    exercised by a healthy run, so drive them directly on planted input."""
    sys.path.insert(0, HERE)
    import server                                              # noqa: PLC0415

    plant = os.path.join(SCRATCH, "planted_outdir", "tables")
    os.makedirs(plant, exist_ok=True)
    with open(os.path.join(plant, "et.csv"), "w", encoding="utf-8", newline="") as fh:
        fh.write("term,analysis_id,effect_type,estimate,ci_low,ci_high,p_value\n")
        fh.write("good,model1,HR,1.42,1.10,1.83,0.007\n")
        fh.write("frailty_nonconverged,joint,HR,3.10,3.10,3.10,0.9\n")   # zero-width CI
        fh.write("impossible,model2,OR,9.90,1.10,1.83,0.02\n")           # estimate outside CI
    rows, sources, kind = server._scan_effect_tables(
        os.path.join(SCRATCH, "planted_outdir"))
    check("planted 7-column table is only a module-local summary",
          kind == "module-local" and sources == ["tables/et.csv"], (kind, sources))
    check("planted table yields 3 effect rows", len(rows) == 3, len(rows))
    flagged = server._degenerate_estimates(rows)
    issues = " ".join(f["issue"] for f in flagged)
    check("degenerate scan catches the zero-width CI",
          any("zero-width" in f["issue"] for f in flagged), issues)
    check("degenerate scan catches an estimate outside its CI",
          any("outside its CI" in f["issue"] for f in flagged), issues)
    check("degenerate scan leaves the healthy row alone", len(flagged) == 2, flagged)

    warned = server._engine_warnings(
        "[3/9] fitting\nMS_ENGINE_OUTPUT: joint frailty convergence code 4\n",
        "Warning message:\nIn coxph(): Ran out of iterations and did not converge\n")
    check("engine_warnings captures an MS_ typed code",
          any("MS_ENGINE_OUTPUT" in w for w in warned), warned)
    check("engine_warnings unwraps a bare 'Warning message:' header",
          any("did not converge" in w for w in warned)
          and not any(w.strip() == "Warning message:" for w in warned), warned)
    check("engine_warnings ignores ordinary progress lines",
          not any("[3/9] fitting" in w for w in warned), warned)


async def main():
    ensure_data()
    os.makedirs(SCRATCH, exist_ok=True)
    offline_detector_checks()
    # Explicitly preserve the isolated runtime roots for the server child.
    # Some MCP client versions do not inherit a caller's complete environment
    # by default on Windows.
    params = StdioServerParameters(command=sys.executable, args=[SERVER], env=dict(os.environ))
    sample = {}

    async with stdio_client(params) as (read, write):
        async with ClientSession(read, write) as session:
            await session.initialize()

            # ---------------- surface ----------------
            tools = await session.list_tools()
            names = sorted(t.name for t in tools.tools)
            check("list_tools returns exactly 7 tools", len(names) == 7, names)
            check("the 7 tools are the designed ones",
                  names == ["medstat_describe", "medstat_list_modules",
                            "medstat_read", "medstat_review", "medstat_run",
                            "medstat_run_scheme", "medstat_validate_publication"], names)
            run_tool = next(t for t in tools.tools if t.name == "medstat_run")
            check("medstat_run exposes optional study_contract",
                  "study_contract" in run_tool.inputSchema.get("properties", {})
                  and "study_contract" not in run_tool.inputSchema.get("required", []),
                  run_tool.inputSchema)

            res_list = await session.list_resources()
            tmpl = await session.list_resource_templates()
            uris = [str(r.uri) for r in res_list.resources]
            tpls = [t.uriTemplate for t in tmpl.resourceTemplates]
            check("medstat://router resource is listed",
                  "medstat://router" in uris, uris)
            check("skill/help resource templates are listed",
                  any("medstat://skill/" in t for t in tpls)
                  and any("medstat://help/" in t for t in tpls), tpls)

            router = await session.read_resource("medstat://router")
            check("medstat://router reads back the routing map",
                  "Routing table" in router.contents[0].text,
                  len(router.contents[0].text))

            # ---------------- list / describe ----------------
            _res, raw = await call_ok(session, "medstat_list_modules", {})
            listing = json.loads(raw)
            check("medstat_list_modules returns the 34 modules of the router table (33 + descriptive-distribution)",
                  listing.get("count") == 34 and len(listing["modules"]) == 34,
                  listing.get("count"))
            check("each module row has name, summary and entry script",
                  all(m.get("module") and m.get("summary") and m.get("entry")
                      for m in listing["modules"]),
                  [m["module"] for m in listing["modules"]
                   if not (m.get("summary") and m.get("entry"))])

            _res, desc = await call_ok(session, "medstat_describe",
                                       {"module": "recurrent-events"})
            check("describe(recurrent-events) contains --terminal-event",
                  "--terminal-event" in desc, len(desc))
            check("describe includes both SKILL.md and --help sections",
                  "## SKILL.md" in desc and "## --help" in desc)

            # ---------------- refusals ----------------
            is_err, msg = await call_expect_error(
                session, "medstat_run",
                {"module": "sample-size",
                 "args": {"design": "prop_2sample", "p1": 0.3, "p2": 0.2,
                          "totally-made-up-flag": "x"}})
            check("unknown flag is refused", is_err, msg[:200])
            check("refusal echoes the closest known flags",
                  "Closest known flags" in msg and "--" in msg, msg[:200])

            is_err, msg = await call_expect_error(
                session, "medstat_run",
                {"module": "rcs-analysis",
                 "args": {"data": r"C:\Windows\System32\drivers\etc\hosts",
                          "exposure": "bmi", "outcome": "event",
                          "model": "logistic"}})
            check("out-of-root --data path is refused", is_err, msg[:200])
            check("path refusal names the allowed roots",
                  "allowed roots" in msg, msg[:200])

            # outdir travels inside args like every other flag
            is_err, msg = await call_expect_error(
                session, "medstat_run",
                {"module": "sample-size",
                 "args": {"design": "prop_2sample", "p1": 0.3, "p2": 0.2,
                          "outdir": r"C:\Windows\Temp\medstat-escape"}})
            check("out-of-root --outdir is refused", is_err, msg[:200])
            check("outdir refusal names the allowed roots",
                  "allowed roots" in msg, msg[:200])

            read_bad = await session.call_tool(
                "medstat_read", {"path": r"C:\Windows\win.ini"})
            check("medstat_read refuses a path outside the allowed roots",
                  "path refused" in text_of(read_bad), text_of(read_bad)[:160])

            # ---------------- real runs: sample-size ----------------
            native_run = None
            for engine in ("native", "container"):
                requested_parent = os.path.join(SCRATCH, "run_ss_" + engine)
                call_args = {
                    "module": "sample-size",
                    "engine": engine,
                    "args": {"design": "prop_2sample", "p1": 0.30, "p2": 0.20,
                             "alpha": 0.05, "power": 0.8,
                             "outdir": requested_parent},
                }
                if engine == "native":
                    call_args["study_contract"] = valid_contract()
                t0 = time.time()
                _res, raw = await call_ok(session, "medstat_run", call_args)
                print("       (sample-size/%s took %.1fs)" % (engine, time.time() - t0))
                man = assert_manifest("sample-size/" + engine, raw)
                if man:
                    try:
                        uuid.UUID(man.get("run_id", ""))
                        uuid_ok = True
                    except (ValueError, AttributeError):
                        uuid_ok = False
                    check("sample-size/%s: UUID leaf directory" % engine,
                          uuid_ok and os.path.basename(man["outdir"]) == man["run_id"],
                          man.get("outdir"))
                    check("sample-size/%s: requested_outdir is parent" % engine,
                          os.path.normcase(man.get("requested_outdir", ""))
                          == os.path.normcase(requested_parent),
                          man.get("requested_outdir"))
                    standard = [
                        os.path.join(man["outdir"], "provenance", "publication_manifest.json"),
                        os.path.join(man["outdir"], "publication", "review.json"),
                        os.path.join(man["outdir"], "publication", "artifact_index.json"),
                        os.path.join(man["outdir"], "publication", "results_outline.md"),
                        os.path.join(man["outdir"], "publication", "value_map.json"),
                    ]
                    check("sample-size/%s: five publication artifacts" % engine,
                          all(os.path.isfile(path) for path in standard), standard)
                    check("sample-size/%s: engine/all artifact views are consistent" % engine,
                          man.get("artifact_count") == sum(len(v) for v in man.get("artifacts", {}).values())
                          and man.get("all_artifact_count") == sum(len(v) for v in man.get("all_artifacts", {}).values()),
                          (man.get("artifact_count"), man.get("all_artifact_count")))
                    with open(standard[0], encoding="utf-8") as fh:
                        full_manifest = json.load(fh)
                    versions = full_manifest.get("software_versions") or {}
                    check("sample-size/%s: structured Python/R/repository/module provenance" % engine,
                          bool(versions.get("python_packages"))
                          and bool(versions.get("r_packages"))
                          and bool(versions.get("r_session_info"))
                          and bool((versions.get("repository") or {}).get("commit"))
                          and isinstance((versions.get("repository") or {}).get("dirty"), bool)
                          and len((versions.get("module_entry_script") or {}).get("sha256", "")) == 64,
                          versions)
                    repo_identity = (versions.get("repository") or {}).get("worktree_identity")
                    identity_paths = {item.get("path") for item in (repo_identity or {}).get("code_inventory", [])
                                      if isinstance(item, dict)}
                    check("sample-size/%s: dirty worktree has replayable code identity" % engine,
                          (not (versions.get("repository") or {}).get("dirty")) or (
                              isinstance(repo_identity, dict)
                              and all(len(str(repo_identity.get(field, ""))) == 64 for field in (
                                  "status_sha256", "diff_sha256", "untracked_sha256",
                                  "code_inventory_sha256", "worktree_sha256"))
                              and {
                                  "mcp/server.py", "mcp/publication.py",
                                  "skills/_shared/scripts/validate_effect_table_cli.R",
                                  "skills/_shared/scripts/effect_table.R",
                              }.issubset(identity_paths)),
                          repo_identity)
                    check("sample-size/%s: no-candidate validator is not_applicable" % engine,
                          (full_manifest.get("validator") or {}).get("status") == "not_applicable",
                          full_manifest.get("validator"))
                    check("sample-size/%s: n_total is 584" % engine,
                          (man.get("results_summary") or {}).get("n_total") == 584,
                          (man.get("results_summary") or {}).get("n_total"))
                    if engine == "native":
                        native_run = man
                        check("study_contract receives its v1 discriminator",
                              (full_manifest.get("request") or {}).get("study_contract", {}).get(
                                  "schema_version") == "medstat.study-contract.v1")
                    else:
                        image_id = (full_manifest.get("runtime") or {}).get("container_image_id") or ""
                        check("container manifest records an immutable image ID",
                              image_id.startswith("sha256:") and len(image_id) == 71, image_id)
                        check("legacy call without study_contract still runs",
                              man.get("status") == "needs_input", man.get("status"))

            # v0 compatibility is an independently exercised native call.  It
            # must reach the legacy review state rather than be rejected as a
            # malformed v1 StudyContract merely because the optional argument
            # was omitted.
            legacy_parent = os.path.join(SCRATCH, "run_ss_native_legacy")
            _res, legacy_raw = await call_ok(session, "medstat_run", {
                "module": "sample-size", "engine": "native",
                "args": {"design": "prop_2sample", "p1": 0.30, "p2": 0.20,
                         "alpha": 0.05, "power": 0.8, "outdir": legacy_parent},
            })
            legacy_manifest = assert_manifest("sample-size/native-legacy", legacy_raw)
            check("legacy native call without study_contract reaches needs_input",
                  bool(legacy_manifest) and legacy_manifest.get("status") == "needs_input",
                  (legacy_manifest or {}).get("status"))

            if native_run:
                _res, reviewed_raw = await call_ok(
                    session, "medstat_validate_publication",
                    {"run_id": native_run["run_id"]},
                )
                reviewed = json.loads(reviewed_raw)
                check("validate_publication resolves run_id registry",
                      reviewed.get("run_id") == native_run["run_id"]
                      and reviewed.get("outdir") == native_run["outdir"], reviewed)

            # ---------------- real runs: rcs-analysis ----------------
            for engine in ("native", "container"):
                outdir = os.path.join(SCRATCH, "run_rcs_" + engine)
                t0 = time.time()
                _res, raw = await call_ok(session, "medstat_run", {
                    "module": "rcs-analysis",
                    "engine": engine,
                    "args": {
                        "data": DATA, "exposure": "bmi", "outcome": "event",
                        "model": "logistic",
                        "covars": ["age", "male", "smoke"],
                        "exposure-label": "Body mass index",
                        "outcome-label": "Incident event",
                        "covar-labels": ["Age", "Male sex", "Current smoking"],
                        "outdir": outdir,
                    },
                })
                print("       (rcs-analysis/%s took %.1fs)" % (engine, time.time() - t0))
                man = assert_manifest("rcs/" + engine, raw, expect_effect_rows=True)
                if man and engine == "container":
                    sample["manifest"] = raw
                if man:
                    check("rcs/%s: canonical effect table is validated before publication" % engine,
                          man.get("effect_table_schema") == "shared-schema"
                          and (man.get("effect_table_validation") or {}).get("canonical")
                          and (man.get("effect_table_validation") or {}).get("ok")
                          and man.get("status") == "needs_input", man.get("status"))
                    outline_path = os.path.join(man["outdir"], "publication", "results_outline.md")
                    with open(outline_path, encoding="utf-8") as fh:
                        outline = fh.read()
                    check("rcs/%s: outline has no None or pipe-delimited labels" % engine,
                          "None" not in outline and "|||" not in outline, outline[:500])
                    check("rcs/%s: a figure was produced" % engine,
                          any(a["name"].endswith(".png")
                              for a in man["artifacts"].get("figures", [])),
                          list(man["artifacts"]))
                    # the draft md, read back through medstat_read
                    draft = [a["name"] for a in man["artifacts"].get("draft", [])
                             if a["name"].endswith(".md")]
                    if check("rcs/%s: a draft .md is listed" % engine, bool(draft),
                             list(man["artifacts"])):
                        _r, body = await call_ok(session, "medstat_read", {
                            "path": os.path.join(man["outdir"], *draft[0].split("/"))})
                        check("rcs/%s: medstat_read returns a non-empty draft" % engine,
                              len(body.strip()) > 500, len(body))
                        check("rcs/%s: draft mentions the exposure label" % engine,
                              "Body mass index" in body, body[:120])
                    fig = [a["name"] for a in man["artifacts"].get("figures", [])]
                    if fig:
                        _r, body = await call_ok(session, "medstat_read", {
                            "path": os.path.join(man["outdir"], *fig[0].split("/"))})
                        check("rcs/%s: medstat_read returns no bytes for a figure"
                              % engine,
                              '"kind": "binary"' in body, body[:160])

            # ---------------- default outdir allocation ----------------
            _res, raw = await call_ok(session, "medstat_run", {
                "module": "sample-size",
                "engine": "native",
                "args": {"design": "prop_2sample", "p1": 0.30, "p2": 0.20},
            })
            man = json.loads(raw)
            check("outdir is allocated under medstat-runs when omitted",
                  os.path.normcase(man.get("outdir", "")).startswith(
                      os.path.normcase(os.path.join(RUNS_ROOT, "sample-size"))),
                  man.get("outdir"))

    print("\n" + "=" * 72)
    failed = [n for n, ok, _d in RESULTS if not ok]
    print("%d assertions, %d passed, %d failed"
          % (len(RESULTS), len(RESULTS) - len(failed), len(failed)))
    for name in failed:
        print("  FAILED:", name)
    if sample.get("manifest"):
        path = os.path.join(SCRATCH, "sample_manifest.json")
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(sample["manifest"])
        print("sample manifest written to", path,
              "(%d chars)" % len(sample["manifest"]))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(asyncio.run(main()))
