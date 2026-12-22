#!/usr/bin/env python3
"""omicstat MCP shell -- 6 generic tools over the omicstat R engines.

Architecture forked from the medstat MCP (5 synchronous tools, stdio, no
background jobs, 25-minute hard kill), but omicstat runs on its OWN R
environment (env/omicstat-env.json) and never on any medstat installation:

  engine "container" (default, the reference environment for golden
  baselines): the omicstat-r image pinned in env/omicstat-env.json, started
  through bin/omicstat-r-route.sh (Linux/macOS) or bin/omicstat-r-route.ps1
  (Windows -> WSL -> docker);
  engine "native": the isolated library created by env/native/setup_native.R
  (.omicstat-r/native-env.json), started through the same routers with
  OMICSTAT_R_NATIVE=1 so that only that library is on the search path.
  OMICSTAT_NATIVE_ENV may name a different native-env.json (keys rscript,
  library, rprofile) -- for development machines and tests; the routers
  honour the same variable, so the shell and the engine always agree.

Python lane (ENGINEERING_PLAN part 10): a module whose router entry is
scripts/run_*.py runs with `python` in the omicstat-py image (python_lane of
env/omicstat-env.json) or, natively, with the "python" interpreter of the
native-env.json; its figures are then drawn by the R render step
(skills/_shared/scripts/render_figure_request.R) in omicstat-r / the native
R. The six-tool surface is defined by mcp/tools_manifest.json.

The shell never interprets statistics.  It translates {flag: value} into argv,
refuses flags the module's own `--help` does not list, refuses paths outside
the allow-listed roots, runs the engine, and describes what landed on disk.

The manifest envelope additionally carries the three fields the blind-user
simulation (research/audit-0902/blind-user-simulation.md, "What the tool should
return") showed were load-bearing: `engine_warnings` (console-only OS_* /
convergence traces that no QC rule and no file records), `effect_table` (the
one payload with a real cross-module schema -- results.json has none, so it is
demoted to optional), and `degenerate_estimates` (a mechanical zero-width-CI /
estimate-outside-CI scan over those same rows).  All three are computed by the
shell from what the engine already wrote; no engine was modified.

ASCII only (house rule for Windows scripts).
NOTHING may be written to stdout: stdout is the MCP stdio protocol channel.
All logging goes to stderr.
"""

import csv
import copy
import datetime as _dt
import difflib
import hashlib
import importlib.metadata
import io
import json
import logging
import os
import platform
import re
import shutil
import subprocess
import sys
import tempfile
import threading
import uuid
from pathlib import Path
from typing import Any, Dict, List, Optional

import yaml
from mcp.server.fastmcp import FastMCP, Context
import asyncio
import time

import publication
import package_identity
import study_contract as study_contract_builder

# --- omicstat_core re-exports (publication put the suite root on sys.path)
from omicstat_core import access, lifecycle, runner, spec  # noqa: E402
from omicstat_core.envelope import MANIFEST_BUDGET, ARTIFACT_GROUPS, _classify, _scan_artifacts, _TRUE, _QC_RANK, _scan_qc, _ET_REQUIRED, _ET_PREFERRED, _ET_NUMERIC, _ET_LABELLIKE, _ET_FALLBACK_CI, _ET_MAX_ROWS, _ET_FALLBACK_MAX_ROWS, _FT_COLUMNS, _FT_REQUIRED, _FT_PREFERRED, _FT_TEXT, _FT_SIG_ALPHA, _short_num, _read_csv_rows, _scan_effect_tables, _as_list, _degenerate_estimates, _float_or_none, _is_nonfinite, _degenerate_features, _upstream_runs, _OS_CODE, _WARN_HINT, _BARE_WARN_HEADER, _engine_warnings, _structured_warnings, _scan_results, _tail, _dumps, _fit_budget  # noqa: E402,F401

# --------------------------------------------------------------------------
# Configuration
# --------------------------------------------------------------------------

# Resolve the distributed suite first.  The former hard-coded developer
# checkout made an installed archive execute a different source tree.  An
# explicit override remains available for controlled deployments, but it must
# name a complete suite rather than a sibling workspace.
SUITE = os.path.abspath(os.environ.get("OMICSTAT_SUITE_ROOT") or str(Path(__file__).resolve().parents[1]))
WORKSPACE = os.path.abspath(os.environ.get("OMICSTAT_WORKSPACE") or SUITE)
SKILLS_DIR = os.path.join(SUITE, "skills")
ROUTER_SKILL = os.path.join(SKILLS_DIR, "omicstat", "SKILL.md")
# The machine registry generated from skills/*/module.json by tools/sync_registry.py.
REGISTRY_JSON = os.path.join(SKILLS_DIR, "omicstat", "registry.json")
ROUTE_PS1 = os.path.join(SUITE, "bin", "omicstat-r-route.ps1")
ROUTE_SH = os.path.join(SUITE, "bin", "omicstat-r-route.sh")
ENV_CONFIG = os.path.join(SUITE, "env", "r-env.json")
PY_ENV_CONFIG = os.path.join(SUITE, "env", "py", "py-env.json")
# The native engine's description file (written by env/native/setup_native.R).
# OMICSTAT_NATIVE_ENV overrides the location; bin/omicstat-r-route.sh/.ps1 read
# the same variable, so availability here and execution there never diverge.
NATIVE_ENV = os.path.abspath(os.environ.get("OMICSTAT_NATIVE_ENV")
                             or os.path.join(SUITE, ".omicstat-r", "native-env.json"))
IS_WINDOWS = os.name == "nt"
RUNS_ROOT = os.path.abspath(os.environ.get(
    "OMICSTAT_RUNS_ROOT", os.path.join(tempfile.gettempdir(), "omicstat-runs")
))
RUN_REGISTRY = os.path.join(RUNS_ROOT, "_registry")
EFFECT_VALIDATOR = os.path.join(
    SKILLS_DIR, "_shared", "scripts", "validate_effect_table_cli.R"
)
# Python lane (ENGINEERING_PLAN 10.5): the R step that draws a Python run's figures.
RENDER_SCRIPT = os.path.join(SKILLS_DIR, "_shared", "scripts", "render_figure_request.R")
FIGURE_REQUEST_REL = "figure_data/figure_request.json"

# Every path-looking argument value must resolve under one of these trees.
ALLOWED_ROOTS = [
    SUITE,
    WORKSPACE,
    RUNS_ROOT,
    tempfile.gettempdir(),
]

def run_timeout_s(value=None):
    """Standalone default unchanged; web may raise the bound to at most six hours."""
    if value is None:
        value = os.environ.get("OMICSTAT_RUN_TIMEOUT_S", "1500")
    try:
        seconds = int(value)
    except (TypeError, ValueError):
        raise ValueError("OMICSTAT_RUN_TIMEOUT_S must be an integer between 1 and 21600")
    if not 1 <= seconds <= 21600:
        raise ValueError("OMICSTAT_RUN_TIMEOUT_S must be between 1 and 21600")
    return seconds


RUN_TIMEOUT_S = run_timeout_s()
PROGRESS_INTERVAL_S = 30
HELP_TIMEOUT_S = 300
# Post-run validation and provenance probes share this budget after the engine
# (and render step) used at most RUN_TIMEOUT_S: a run never exceeds the sum.
POST_RUN_BUDGET_S = 300
READ_LIMIT = 60000               # characters
SKILL_LIMIT = 20000              # characters
JSON_SUMMARY_MAX_BYTES = 64 * 1024 * 1024   # larger JSON is not parsed to summarize

FIGURE_EXT = {".png", ".pdf", ".jpg", ".jpeg", ".svg", ".tif", ".tiff", ".eps"}
TEXT_EXT = {".md", ".csv", ".txt", ".json", ".yml", ".yaml", ".tsv"}

logging.basicConfig(
    level=logging.INFO,
    stream=sys.stderr,
    format="%(asctime)s omicstat-mcp %(levelname)s %(message)s",
)
log = logging.getLogger("omicstat-mcp")

_LOCK = threading.Lock()
_MODULES: "Optional[Dict[str, str]]" = None   # module -> entry script (relative)
_HELP_CACHE: Dict[str, str] = {}
_SUMMARY_CACHE: Dict[str, str] = {}


class AccessFastMCP(FastMCP):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        create_options = self._mcp_server.create_initialization_options

        def request_options(*args, **kwargs):
            options = create_options(*args, **kwargs)
            options.instructions = access.instructions(options.instructions)
            return options

        self._mcp_server.create_initialization_options = request_options

    def streamable_http_app(self):
        return access.http_identity(super().streamable_http_app())


mcp = AccessFastMCP("omicstat")
# Exit paths: stdin EOF (main), SIGHUP/SIGTERM, parent death, idle watchdog.
_LIFE = lifecycle.Lifecycle(runner.terminate_all, runner.active_count, lifecycle.idle_timeout_s())


# --------------------------------------------------------------------------
# Module registry -- skills/omicstat/registry.json, compiled from every
# skills/*/module.json by tools/sync_registry.py, is the ONE contract for "which
# script is this module's entry".  The router SKILL.md table is its prose view.
# --------------------------------------------------------------------------


def _modules() -> Dict[str, str]:
    """name -> entry script (relative to the module directory), in routing order."""
    global _MODULES
    with _LOCK:
        if _MODULES is None:
            _MODULES = spec.module_entries(spec.load_registry(Path(REGISTRY_JSON)))
            log.info("registry: %d modules loaded from %s", len(_MODULES), REGISTRY_JSON)
        return _MODULES


def _entry_path(module: str) -> str:
    mods = _modules()
    if module not in mods:
        near = difflib.get_close_matches(module, list(mods), n=3, cutoff=0.0)
        raise ValueError(
            "unknown module '%s'. Closest: %s. Call omicstat_list_modules for all %d."
            % (module, ", ".join(near) or "(none installed)", len(mods))
        )
    path = os.path.join(SKILLS_DIR, module, *mods[module].split("/"))
    if not os.path.exists(path):
        raise RuntimeError("entry script missing on disk: " + path)
    return path


def _skill_path(module: str) -> str:
    _entry_path(module)   # validates the module name
    return os.path.join(SKILLS_DIR, module, "SKILL.md")


def _summary(module: str) -> str:
    """First sentence of the SKILL.md front-matter description."""
    with _LOCK:
        if module in _SUMMARY_CACHE:
            return _SUMMARY_CACHE[module]
    path = os.path.join(SKILLS_DIR, module, "SKILL.md")
    text = ""
    try:
        with io.open(path, encoding="utf-8") as fh:
            raw = fh.read()
        if raw.startswith("---"):
            end = raw.find("\n---", 3)
            if end > 0:
                front = raw[3:end]
                try:
                    meta = yaml.safe_load(front)
                    if isinstance(meta, dict):
                        text = str(meta.get("description", "") or "")
                except yaml.YAMLError as exc:
                    # Legacy docs have a plain one-line description containing
                    # an unquoted colon. Recover display text only, not metadata.
                    match = re.search(r"(?m)^description:[ \t]+([^\r\n]+)$", front)
                    if not match or match.group(1)[0] in "\"'>|[{":
                        raise
                    text = match.group(1)
                    log.warning("invalid front matter for %s; using plain description line: %s", module, exc)
    except Exception as exc:                                  # noqa: BLE001
        log.warning("summary parse failed for %s: %s", module, exc)
    text = re.sub(r"\s+", " ", text).strip()
    out, cursor = "", 0
    while cursor < len(text):
        hit = text.find(". ", cursor)
        if hit < 0:
            out = text
            break
        out = text[: hit + 1]
        if len(out) >= 40:
            break
        cursor = hit + 2
    out = (out or text)[:300].strip()
    with _LOCK:
        _SUMMARY_CACHE[module] = out
    return out


# --------------------------------------------------------------------------
# Engine invocation
# --------------------------------------------------------------------------

def _powershell() -> str:
    found = shutil.which("powershell")
    return found or r"C:\Windows\System32\WindowsPowerShell\v1.0\powershell.exe"


_LANE_IMAGE_RE = re.compile(r"^omicstat-[a-z0-9._-]+:[A-Za-z0-9._-]+$")


def _lane_image(module: Optional[str]) -> Optional[str]:
    """The optional `lane_image` of a module (module.json), else None.

    A plug-in module whose package lives in its own lane image names that image
    here; every other module uses the current lane image (env/r-env.json or
    env/py/py-env.json). Operator overrides (OMICSTAT_IMAGE / OMICSTAT_PY_IMAGE)
    still win. The value must look like an omicstat image tag.
    """
    if not module or not re.fullmatch(r"[a-z0-9]+(?:-[a-z0-9]+)+", module):
        return None
    try:
        with io.open(os.path.join(SKILLS_DIR, module, "module.json"), encoding="utf-8") as fh:
            value = json.load(fh).get("lane_image")
    except (OSError, ValueError, AttributeError):
        return None
    return value if isinstance(value, str) and _LANE_IMAGE_RE.fullmatch(value) else None


def _image_name(module: Optional[str] = None) -> str:
    """The pinned omicstat-r image (OMICSTAT_IMAGE overrides for testing)."""
    if os.environ.get("OMICSTAT_IMAGE"):
        return os.environ["OMICSTAT_IMAGE"]
    lane = _lane_image(module)
    if lane and not lane.startswith("omicstat-py"):
        return lane
    with io.open(ENV_CONFIG, encoding="utf-8") as fh:
        cfg = json.load(fh)
    return "%s:%s" % (cfg["image"], cfg["image_tag"])


def _py_image_name(module: Optional[str] = None) -> str:
    """The pinned omicstat-py image (OMICSTAT_PY_IMAGE overrides for testing)."""
    if os.environ.get("OMICSTAT_PY_IMAGE"):
        return os.environ["OMICSTAT_PY_IMAGE"]
    lane = _lane_image(module)
    if lane and lane.startswith("omicstat-py"):
        return lane
    with io.open(PY_ENV_CONFIG, encoding="utf-8") as fh:
        cfg = json.load(fh)
    return "%s:%s" % (cfg["image"], cfg["image_tag"])


def _is_python_entry(script: str) -> bool:
    return script.lower().endswith(".py")


def _tool_for(script: str) -> str:
    """Engine command by entry extension: .py -> python (omicstat-py), else Rscript (omicstat-r)."""
    return "python" if _is_python_entry(script) else "Rscript"


def _native_available() -> bool:
    return os.path.isfile(NATIVE_ENV)


def _native_python() -> Optional[str]:
    """The "python" interpreter of native-env.json (env/py/setup_native.sh), if any."""
    try:
        with io.open(NATIVE_ENV, encoding="utf-8") as fh:
            value = json.load(fh).get("python")
    except (OSError, ValueError, AttributeError):
        return None
    return value if isinstance(value, str) and os.path.isfile(value) else None


def _router_cmd() -> List[str]:
    if IS_WINDOWS:
        if not os.path.exists(ROUTE_PS1):
            raise RuntimeError("router not found: " + ROUTE_PS1)
        return [_powershell(), "-NoProfile", "-ExecutionPolicy", "Bypass", "-File", ROUTE_PS1]
    if not os.path.exists(ROUTE_SH):
        raise RuntimeError("router not found: " + ROUTE_SH)
    return ["bash", ROUTE_SH]


def _build_cmd(script: str, argv: List[str], engine: str) -> List[str]:
    if engine not in ("container", "native"):
        raise ValueError("engine must be 'container' or 'native', got " + repr(engine))
    if engine == "native" and not _native_available():
        raise RuntimeError("native omicstat environment not set up: %s is missing "
                           "(run: Rscript env/native/setup_native.R)" % NATIVE_ENV)
    tool = _tool_for(script)
    if engine == "native" and tool == "python" and _native_python() is None:
        raise RuntimeError("native omicstat Python environment not set up: %s has no usable "
                           "\"python\" key (run: bash env/py/setup_native.sh)" % NATIVE_ENV)
    return _router_cmd() + [tool, script] + argv


def _engine_env(engine: Optional[str]) -> Dict[str, str]:
    """Engine environment: host-only control variables removed, lane selected.

    A container run additionally names the read-only roots (workspace, runs
    root) the router mounts, so --from-run upstream directories are visible.
    """
    env = runner.engine_env()
    env.pop("OMICSTAT_R_NATIVE", None)
    if engine == "native":
        env["OMICSTAT_R_NATIVE"] = "1"
        # Hand the router the exact file _native_available() checked.
        env["OMICSTAT_NATIVE_ENV"] = NATIVE_ENV
    elif engine == "container":
        roots = []
        for root in (WORKSPACE, RUNS_ROOT):
            if os.path.isdir(root) and root != SUITE and root not in roots:
                roots.append(root)
        env["OMICSTAT_RO_MOUNTS"] = ":".join(roots)
    return env




def _exec(cmd: List[str], cwd: str, timeout: int, engine: Optional[str] = None,
          extra_env: Optional[Dict[str, str]] = None):
    """Run to completion; on timeout or cancellation stop the container BY ID and
    the process group BY PID (never by name).  Returns (rc, out, err, dur, timed_out)."""
    env = _engine_env(engine)
    env.update(extra_env or {})
    return runner.run_process(cmd, cwd, timeout, env)


def _help_text(module: str) -> str:
    """`--help` for a module, cached.  Native is preferred (it is ~10x faster
    to start) and the container is the fallback; the two were measured to emit
    byte-identical help text."""
    with _LOCK:
        if module in _HELP_CACHE:
            return _HELP_CACHE[module]
    script = _entry_path(module)
    text, problems = "", []
    for engine in ("native", "container"):
        try:
            cmd = _build_cmd(script, ["--help"], engine)
        except RuntimeError as exc:
            problems.append("%s: %s" % (engine, exc))
            continue
        rc, out, err, _dur, _to = _exec(cmd, cwd=SUITE, timeout=HELP_TIMEOUT_S, engine=engine)
        if out.strip():
            text = out
            break
        problems.append("%s: rc=%s stderr=%s" % (engine, rc, err.strip()[-300:]))
    if not text:
        raise RuntimeError(
            "could not obtain --help for %s (%s)" % (module, " | ".join(problems))
        )
    with _LOCK:
        _HELP_CACHE[module] = text
    return text


# NOTE: the design sketched the flag regex as `--[a-z0-9-]+`.  That is one
# character class too narrow for this suite: cpm-pipeline really has
# `--boot-B` and its-analysis really has `--boot-R`, and the lowercase-only
# pattern would clip them to `--boot-` and then reject the real flag as
# unknown.  Uppercase is allowed here for that reason and no other.
_FLAG_RE = re.compile(r"--([A-Za-z0-9][A-Za-z0-9-]*)")


def _flags(module: str) -> List[str]:
    return sorted(set(_FLAG_RE.findall(_help_text(module))))


# --------------------------------------------------------------------------
# Path safety
# --------------------------------------------------------------------------



def _looks_like_path(value: str) -> bool:
    return runner.looks_like_path(value)


def _under_allowed_root(path: str) -> bool:
    return runner.under_allowed_root(path, ALLOWED_ROOTS)


def _has_link_or_reparse(path: str) -> bool:
    return runner.has_link_or_reparse(path)


def _guard_path(value: str, what: str, cwd: Optional[str] = None) -> str:
    """Refuse unsafe paths; return the checked absolute path (with ~ expanded)."""
    return runner.guard_path(value, what, cwd or os.getcwd(), ALLOWED_ROOTS)


def _allocate_run_directory(module: str, requested_outdir: Optional[str]):
    """Allocate a UUID leaf; an explicit outdir is a parent, never a run leaf."""
    run_id = str(uuid.uuid4())
    if requested_outdir is None:
        parent = os.path.join(RUNS_ROOT, module)
        requested = None
    else:
        parent = os.path.abspath(str(requested_outdir))
        requested = parent
    _guard_path(parent, "--outdir", WORKSPACE)
    os.makedirs(parent, exist_ok=True)
    outdir = os.path.join(parent, run_id)
    os.makedirs(outdir, exist_ok=False)
    if _has_link_or_reparse(outdir):
        raise ValueError("unsafe allocated run directory")
    return run_id, os.path.realpath(outdir), requested


# --------------------------------------------------------------------------
# argv assembly
# --------------------------------------------------------------------------



def _to_argv(module: str, args: Dict[str, Any], cwd: str) -> List[str]:
    """{flag: value} -> argv.  Flags come from the module --help; every value of a
    <path>-typed flag is guarded and rendered as the checked absolute path."""
    known = _flags(module)

    def unknown(flag: str) -> ValueError:
        near = difflib.get_close_matches(flag, known, n=3, cutoff=0.0)
        return ValueError(
            "unknown flag '--%s' for module '%s'. Closest known flags: %s. "
            "The whitelist is parsed from this module's own --help; call "
            "omicstat_describe('%s') to see all %d."
            % (flag, module, ", ".join("--" + f for f in near), module, len(known)))

    return runner.build_argv(args, known, runner.path_flags(_help_text(module)), cwd, ALLOWED_ROOTS, unknown)


# --------------------------------------------------------------------------
# Manifest
# --------------------------------------------------------------------------


def _validate_effect_tables(outdir: str, engine: str, budget: Optional[runner.Budget] = None) -> Dict[str, Any]:
    """Call the canonical R validator for every full-schema persisted table."""
    candidates = publication.find_effect_table_candidates(outdir)
    payload: Dict[str, Any] = {
        "schema_version": "omicstat.effect-table-validation.v1",
        "ok": not candidates["invalid_named"],
        "canonical": candidates["canonical"],
        "invalid_named": candidates["invalid_named"],
        "local": candidates["local"],
        "files": [],
        "errors": [],
    }
    if not candidates["canonical"]:
        return payload
    if not os.path.isfile(EFFECT_VALIDATOR):
        payload["ok"] = False
        payload["errors"] = ["canonical effect-table validator is missing"]
        return payload
    paths = [os.path.join(outdir, *rel.split("/")) for rel in candidates["canonical"]]
    try:
        if budget is not None and budget.exhausted():
            raise RuntimeError("post-run time budget exhausted before validation")
        cmd = _build_cmd(EFFECT_VALIDATOR, paths, engine)
        rc, stdout, stderr, _dur, timed_out = _exec(
            cmd, cwd=outdir, timeout=budget.cap(HELP_TIMEOUT_S) if budget else HELP_TIMEOUT_S, engine=engine
        )
        if rc != 0 or timed_out:
            raise RuntimeError(
                "validator rc=%s timed_out=%s stderr=%s"
                % (rc, timed_out, _tail(stderr, 8))
            )
        decoded = json.loads(stdout)
        files = decoded.get("files", [])
        if isinstance(files, dict):
            files = [files]
        if len(files) != len(candidates["canonical"]):
            raise RuntimeError("validator returned %d records for %d candidates" % (len(files), len(candidates["canonical"])))
        # Container validators may return /ws paths.  Bind response records by
        # requested candidate index, never by a path supplied in stdout.
        for index, item in enumerate(files):
            item["errors"] = _as_list(item.get("errors"))
            item["warnings"] = _as_list(item.get("warnings"))
            item["validator_path"] = str(item.get("path", ""))
            item["path"] = candidates["canonical"][index]
        payload["files"] = files
        payload["errors"] = _as_list(decoded.get("errors"))
        payload["ok"] = (
            not candidates["invalid_named"]
            and bool(decoded.get("ok"))
            and not payload["errors"]
        )
    except Exception as exc:                                   # noqa: BLE001
        payload["ok"] = False
        payload["errors"] = ["OS_SCHEMA_VALIDATION_FAILED: %s" % exc]
    return payload


def _package_version(name: str) -> str:
    try:
        return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        return "unavailable"





def _dirty_worktree_identity(module: Optional[str]) -> Optional[Dict[str, Any]]:
    """Replayable identity of a dirty code tree.

    The same recomputation the publication commit boundary performs
    (publication._recompute_dirty_identity), so the identity recorded at run
    time and the one re-observed at commit time cannot diverge.
    """
    try:
        if not module:
            return None
        entry = os.path.relpath(_entry_path(module), SUITE).replace(os.sep, "/")
        return publication._recompute_dirty_identity(entry)
    except Exception:                                           # noqa: BLE001
        return None


_PY_PROBE = (
    "import importlib.metadata as md, json, os, platform, re, sys\n"
    "pk = {re.sub(r'[-_.]+', '-', d.metadata['Name']).lower(): d.version for d in md.distributions()}\n"
    "print('__OMICSTAT_PY__' + json.dumps({'python': platform.python_version(),"
    " 'implementation': platform.python_implementation(), 'executable': sys.executable,"
    " 'platform': sys.platform + '-' + platform.machine(), 'packages': dict(sorted(pk.items())),"
    " 'threads': {v: os.environ.get(v) for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS',"
    " 'MKL_NUM_THREADS', 'NUMBA_NUM_THREADS')}, 'pythonhashseed': os.environ.get('PYTHONHASHSEED')}))\n"
)


def _docker_image_id(docker: List[str], image: str) -> Optional[str]:
    try:
        result = subprocess.run(docker + ["image", "inspect", image, "--format", "{{.Id}}"],
                                stdin=subprocess.DEVNULL, capture_output=True, text=True,
                                timeout=10, check=False)
        candidate = result.stdout.strip()
        if result.returncode == 0 and re.fullmatch(r"sha256:[a-fA-F0-9]{64}", candidate):
            return candidate
    except Exception:                                           # noqa: BLE001
        pass
    return None


def _python_env_probe(engine: str, module: Optional[str] = None,
                      budget: Optional[runner.Budget] = None) -> Dict[str, Any]:
    """Provenance probe of the Python lane (ENGINEERING_PLAN 10.6 item 4):
    interpreter version, importlib.metadata package versions, image ID."""
    docker = ["wsl", "-e", "docker"] if IS_WINDOWS else ["docker"]
    try:
        image = _py_image_name(module)
    except (OSError, ValueError, KeyError):
        image = "omicstat-py:unknown"
    try:
        with io.open(PY_ENV_CONFIG, encoding="utf-8") as fh:
            lane = json.load(fh)
    except (OSError, ValueError):
        lane = {}
    user_flags = [] if IS_WINDOWS else ["--user", "%s:%s" % (os.getuid(), os.getgid())]
    cmd = (_router_cmd() + ["python", "-c", _PY_PROBE] if engine == "native" else
           docker + ["run", "--rm", "--network", "none"] + user_flags + [image, "python", "-c", _PY_PROBE])
    found: Dict[str, Any] = {}
    try:
        if budget is not None and budget.exhausted():
            raise RuntimeError("post-run time budget exhausted")
        _rc, probe_out = runner.probe(cmd, budget.cap(120) if budget else 120, _engine_env(engine))
        for line in probe_out.splitlines():
            if line.startswith("__OMICSTAT_PY__"):
                found = json.loads(line[len("__OMICSTAT_PY__"):])
    except Exception:                                           # noqa: BLE001
        pass
    return {
        "engine": engine,
        "python": found.get("python", "unknown"),
        "implementation": found.get("implementation"),
        "executable": found.get("executable"),
        "platform": found.get("platform"),
        "packages": found.get("packages") or {},
        "threads": found.get("threads") or {},
        "pythonhashseed": found.get("pythonhashseed"),
        "py_env_version": lane.get("py_env_version"),
        "pins": lane.get("pins") or {},
        "image": image if engine == "container" else None,
        "image_id": _docker_image_id(docker, image) if engine == "container" else None,
    }


def _software_versions(engine: str, module: Optional[str] = None,
                       budget: Optional[runner.Budget] = None) -> Dict[str, Any]:
    r_probe = (
        "cat('__OMICSTAT_R_VERSION__\\t', R.version.string, '\\n', sep=''); "
        "cat('__OMICSTAT_SESSION_BEGIN__\\n'); "
        "cat(capture.output(sessionInfo()), sep='\\n'); "
        "cat('\\n__OMICSTAT_SESSION_END__\\n'); "
        "ip <- installed.packages()[, c('Package', 'Version'), drop=FALSE]; "
        "for (i in seq_len(nrow(ip))) cat('__OMICSTAT_PACKAGE__\\t', ip[i,1], '\\t', ip[i,2], '\\n', sep='')"
    )
    docker = ["wsl", "-e", "docker"] if IS_WINDOWS else ["docker"]
    try:
        image = _image_name(module)
    except (OSError, ValueError, KeyError):
        image = "omicstat-r:unknown"
    user_flags = [] if IS_WINDOWS else ["--user", "%s:%s" % (os.getuid(), os.getgid())]
    probe_cmd = (_router_cmd() + ["Rscript", "-e", r_probe] if engine == "native" else
                 docker + ["run", "--rm", "--network", "none"] + user_flags + [image, "Rscript", "-e", r_probe])
    r_version = "unknown"
    r_session_lines: List[str] = []
    r_packages: Dict[str, str] = {}
    try:
        if budget is not None and budget.exhausted():
            raise RuntimeError("post-run time budget exhausted")
        probe_rc, probe_out = runner.probe(probe_cmd, budget.cap(60) if budget else 60, _engine_env(engine))
        in_session = False
        if probe_rc == 0:
            for line in probe_out.splitlines():
                if line.startswith("__OMICSTAT_R_VERSION__\t"):
                    r_version = line.split("\t", 1)[1].strip() or "unknown"
                elif line == "__OMICSTAT_SESSION_BEGIN__":
                    in_session = True
                elif line == "__OMICSTAT_SESSION_END__":
                    in_session = False
                elif line.startswith("__OMICSTAT_PACKAGE__\t"):
                    parts = line.split("\t", 2)
                    if len(parts) == 3 and parts[1] and parts[2]:
                        r_packages[parts[1]] = parts[2]
                elif in_session:
                    r_session_lines.append(line)
    except Exception:                                           # noqa: BLE001
        pass
    image_id = _docker_image_id(docker, image) if engine == "container" else None
    # Python-lane module: the engine is the omicstat-py interpreter; the R
    # session probed above is the one that renders its figures.
    python_engine = None
    try:
        if module and _is_python_entry(_entry_path(module)):
            python_engine = _python_env_probe(engine, module, budget)
            python_engine["render_image"] = image if engine == "container" else None
            python_engine["render_image_id"] = image_id
    except (OSError, RuntimeError, ValueError):
        python_engine = None
    repository = {"commit": None, "dirty": None, "worktree_identity": None}
    try:
        commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=SUITE,
                                stdin=subprocess.DEVNULL, capture_output=True, text=True,
                                timeout=10, check=False)
        status = subprocess.run(["git", "status", "--porcelain", "--untracked-files=normal"], cwd=SUITE,
                                stdin=subprocess.DEVNULL, capture_output=True, text=True,
                                timeout=20, check=False)
        if commit.returncode == 0 and re.fullmatch(r"[a-fA-F0-9]{40}", commit.stdout.strip()):
            repository["commit"] = commit.stdout.strip()
        if status.returncode == 0:
            repository["dirty"] = bool(status.stdout.strip())
    except Exception:                                           # noqa: BLE001
        pass
    # Release archives intentionally omit .git.  They may use only a
    # build-generated, byte-verified identity; a Git worktree never falls back
    # here, including when Git itself is broken or unavailable.
    if repository["commit"] is None and not os.path.exists(os.path.join(SUITE, ".git")):
        identity = package_identity.load_and_verify(Path(SUITE))
        if identity is not None:
            repository = {
                "commit": identity["source_commit"],
                "dirty": False,
                "worktree_identity": None,
                "package_identity": {
                    "source_tree": identity["source_tree"],
                    "inventory_sha256": identity["inventory_sha256"],
                },
            }
    if repository["dirty"] is True:
        repository["worktree_identity"] = _dirty_worktree_identity(module)
    entry_record = {"path": None, "sha256": None}
    if module:
        try:
            entry = _entry_path(module)
            entry_record = {
                "path": os.path.relpath(entry, SUITE).replace("\\", "/"),
                "sha256": publication.sha256_file(entry),
            }
        except (OSError, RuntimeError, ValueError):
            pass
    def required_hash(path: str) -> str:
        return publication.sha256_file(path)
    if python_engine is not None and engine == "container":
        image_id = python_engine.get("image_id")
    versions = {
        "python": platform.python_version(),
        "mcp": _package_version("mcp"),
        "r": r_version,
        "execution_engine": engine,
        "python_packages": {
            "mcp": _package_version("mcp"),
            "PyYAML": _package_version("PyYAML"),
            "jsonschema": _package_version("jsonschema"),
        },
        "r_session_info": "\n".join(r_session_lines).strip() or None,
        "r_packages": r_packages,
        "repository": repository,
        "module_entry_script": entry_record,
        "container_image_id": image_id,
        "container_image_warning": "image ID unavailable" if engine == "container" and image_id is None else None,
        "effect_validator_sha256": required_hash(EFFECT_VALIDATOR),
        "publication_module_rules_sha256": required_hash(os.path.join(SKILLS_DIR, "_shared", "publication", "module_rules_v1.json")),
        "publication_universal_rules_sha256": required_hash(os.path.join(SKILLS_DIR, "_shared", "publication", "universal_rules_v1.json")),
        "publication_finalizer_sha256": required_hash(os.path.join(os.path.dirname(os.path.abspath(__file__)), "publication.py")),
    }
    if python_engine is not None:
        versions["python_engine"] = python_engine
    return versions


def _persist_final_manifest(manifest: Dict[str, Any]) -> None:
    path = publication.safe_join_under(manifest["outdir"], publication.MANIFEST_REL)
    publication.write_json(path, manifest)


def _refresh_legacy_artifacts(manifest: Dict[str, Any]) -> None:
    grouped, total = _scan_artifacts(manifest["outdir"])
    # A manifest cannot truthfully index its own bytes: it is rewritten after
    # inventory refresh. Keep it explicitly out of the all_* compatibility view.
    for group in list(grouped):
        grouped[group] = [row for row in grouped[group]
                          if row.get("name") != publication.MANIFEST_REL]
        if not grouped[group]:
            del grouped[group]
    total = sum(len(rows) for rows in grouped.values())
    engine_paths = {str(item.get("path", "")) for item in manifest.get("engine_outputs", [])}
    engine_grouped: Dict[str, List[Dict[str, Any]]] = {group: [] for group in ARTIFACT_GROUPS}
    for group, rows in grouped.items():
        engine_grouped[group] = [row for row in rows if row.get("name") in engine_paths]
    engine_grouped = {group: rows for group, rows in engine_grouped.items() if rows}
    engine_count = sum(len(rows) for rows in engine_grouped.values())
    # Legacy fields are intentionally engine-only.  The v2 all_* view is the
    # complete disk inventory, including five dynamic publication artifacts.
    manifest["artifacts"] = engine_grouped
    manifest["artifact_count"] = engine_count
    manifest["engine_artifact_count"] = engine_count
    manifest["all_artifacts"] = grouped
    manifest["all_artifact_count"] = total
    manifest["total_artifact_count"] = total
    manifest["publication_artifact_count"] = max(0, total - engine_count)


def _infer_module_from_outdir(outdir: str) -> str:
    names = [os.path.basename(outdir), os.path.basename(os.path.dirname(outdir))]
    for name in names:
        for module in _modules():
            if name == module or name.startswith(module + "-"):
                return module
    return "unknown"


def _import_output_tree(source: str) -> tuple[str, str]:
    """Copy a naked output directory into a new safe UUID leaf before writes."""
    source = os.path.abspath(source)
    _guard_path(source, "outdir", WORKSPACE)
    if not os.path.isdir(source):
        raise ValueError("not an output directory: " + source)
    source_files, safety_errors = publication.safe_walk_under(source)
    if safety_errors:
        raise ValueError("outdir import refused: " + "; ".join(safety_errors[:5]))
    run_id, target, _requested = _allocate_run_directory("import", None)
    try:
        for rel, src in source_files:
            destination = publication.safe_join_under(target, rel)
            os.makedirs(os.path.dirname(destination), exist_ok=True)
            shutil.copy2(src, destination)
        return run_id, target
    except Exception:
        # target is the UUID leaf allocated immediately above, never a caller
        # directory; remove only that newly-created leaf on failed import.
        if os.path.basename(os.path.normpath(target)) == run_id:
            shutil.rmtree(target, ignore_errors=True)
        raise


def _python_render_step(entry: str, outdir: str, engine: str, rc: int, timed_out: bool,
                        elapsed: float, extra_env: Optional[Dict[str, str]] = None) -> Optional[Dict[str, Any]]:
    """Python lane (ENGINEERING_PLAN 10.5 / 10.6 item 2): draw a Python run's
    figures with the R figure layer, in omicstat-r (container) or the native R.

    None for an R module. For a Python module the record says whether the step
    ran ("rendered" / "failed" / "timed_out"), or why it did not ("skipped:
    engine failed", "skipped: no figure request"); its own provenance record is
    provenance/figure_render.json written by the step.
    """
    if not _is_python_entry(entry):
        return None
    record: Dict[str, Any] = {
        "script": os.path.relpath(RENDER_SCRIPT, SUITE).replace("\\", "/"),
        "request": FIGURE_REQUEST_REL, "engine": engine, "runs_in": "omicstat-r" if engine == "container" else "native R",
        "status": None, "exit_code": None, "duration_s": 0.0, "timed_out": False,
        "command_argv": None, "_stdout": "", "_stderr": "",
    }
    if rc != 0 or timed_out:
        record["status"] = "skipped: engine failed"
        return record
    if not os.path.isfile(os.path.join(outdir, *FIGURE_REQUEST_REL.split("/"))):
        record["status"] = "skipped: no figure request"
        return record
    argv = ["--run-dir", outdir, "--request", FIGURE_REQUEST_REL]
    cmd = _router_cmd() + ["Rscript", RENDER_SCRIPT] + argv
    remaining = max(1, int(RUN_TIMEOUT_S - elapsed))
    r_rc, r_out, r_err, r_dur, r_to = _exec(cmd, cwd=outdir, timeout=remaining, engine=engine, extra_env=extra_env)
    record.update({"status": "timed_out" if r_to else ("rendered" if r_rc == 0 else "failed"),
                   "exit_code": r_rc, "duration_s": r_dur, "timed_out": r_to,
                   "command_argv": ["Rscript", os.path.basename(RENDER_SCRIPT)] + argv,
                   "_stdout": r_out, "_stderr": r_err})
    return record


# --------------------------------------------------------------------------
# Tools
# --------------------------------------------------------------------------

@mcp.tool()
def omicstat_create_study_contract(design: str, biological_unit: str, population: str,
                                  comparison: Dict[str, str], outcomes: List[Dict[str, str]],
                                  covariates: List[Any], missing_data: str, multiplicity: str,
                                  analysis_sets: List[Any]) -> str:
    """Write only explicit user declarations, validate schema/semantics, return path and SHA256.

    No design choice, biological unit, comparison or missing-data policy is inferred.
    """
    _LIFE.touch()
    contract = study_contract_builder.build_contract(
        design=design, biological_unit=biological_unit, population=population,
        comparison=comparison, outcomes=outcomes, covariates=covariates,
        missing_data=missing_data, multiplicity=multiplicity, analysis_sets=analysis_sets,
        schema_path=os.path.join(SKILLS_DIR, "_shared/schemas/study_contract.v1.schema.json"))
    contract, errors = publication.normalize_study_contract(contract)
    if errors: raise ValueError("OS_CONTRACT_INVALID: " + "; ".join(errors))
    raw = study_contract_builder.contract_bytes(contract)
    _guard_path(RUNS_ROOT, "study contract output", WORKSPACE)
    if _has_link_or_reparse(RUNS_ROOT): raise ValueError("symlink StudyContract run root is forbidden")
    _run, outdir, _parent = _allocate_run_directory("study-contract", None)
    path = os.path.join(outdir, "study_contract.json")
    with open(path, "xb") as f: f.write(raw)
    return _dumps({"path": path, "sha256": hashlib.sha256(raw).hexdigest(),
                   "study_contract": contract, "validated": True})


@mcp.tool()
def omicstat_list_modules() -> str:
    """List every omicstat analysis module (name, one-line summary, entry script).

    Start here when you do not yet know which module covers a question. The
    routing knowledge itself lives in the omicstat://router resource; this tool
    only enumerates what is installed.
    """
    _LIFE.touch()
    rows = []
    for module, script in _modules().items():
        rows.append({
            "module": module,
            "summary": _summary(module),
            "entry": script,
        })
    return _dumps({"count": len(rows), "modules": rows})


@mcp.tool()
def omicstat_describe(module: str) -> str:
    """Full documentation for one module: its SKILL.md, its `--help` (the
    authoritative flag contract for omicstat_run), and its references/ files.

    Read this before calling omicstat_run with flags you have not used before --
    omicstat_run rejects any flag that does not appear in this `--help` text.
    """
    _LIFE.touch()
    skill_path = _skill_path(module)
    try:
        with io.open(skill_path, encoding="utf-8") as fh:
            skill = fh.read()
    except OSError as exc:
        skill = "(SKILL.md unreadable: %s)" % exc
    skill_note = ""
    if len(skill) > SKILL_LIMIT:
        skill = skill[:SKILL_LIMIT]
        skill_note = ("\n\n[TRUNCATED: SKILL.md is longer than %d characters; read the "
                      "rest from %s or the omicstat://skill/%s resource]"
                      % (SKILL_LIMIT, skill_path, module))

    refs_dir = os.path.join(SKILLS_DIR, module, "references")
    refs: List[str] = []
    if os.path.isdir(refs_dir):
        for root, _dirs, files in os.walk(refs_dir):
            for fname in sorted(files):
                refs.append(
                    os.path.relpath(os.path.join(root, fname), refs_dir).replace("\\", "/")
                )

    help_text = _help_text(module)
    return (
        "# omicstat module: %s\n"
        "entry script: %s\n"
        "full path: %s\n\n"
        "## SKILL.md\n\n%s%s\n\n"
        "## --help (authoritative flag contract; %d flags)\n\n```\n%s\n```\n\n"
        "## references/ (%d files)\n%s\n"
        % (
            module, _modules()[module], _entry_path(module), skill, skill_note,
            len(_flags(module)), help_text.strip(),
            len(refs), "\n".join("- " + r for r in refs) if refs else "(none)",
        )
    )


def omicstat_run(module: str, args: Dict[str, Any], engine: str = "container",
                study_contract: Optional[Dict[str, Any]] = None) -> str:
    """Run one omicstat module and return a compact JSON manifest of what it produced.

    args: {flag-name-without-dashes: value}. A bool True becomes a bare flag,
    False is omitted, a list is joined with commas, numbers/strings pass
    through. Flags are validated against the module's own `--help`; unknown
    flags are refused with the closest matches. Path values must resolve under
    the allowed roots. If `outdir` is not given, a fresh UUID directory is
    allocated under OMICSTAT_RUNS_ROOT (default: <tmp>/omicstat-runs). If `outdir` is given,
    it is treated as a parent: the actual UUID leaf is returned in `outdir`
    and the requested parent is returned in `requested_outdir`.

    engine: "container" (default; the pinned omicstat-r image, the reference
    environment) or "native" (the isolated omicstat library made by
    env/native/setup_native.R). Neither uses any other R installation.

    Runs synchronously with OMICSTAT_RUN_TIMEOUT_S (default 1500 seconds). The manifest carries
    exit_code, duration_s, outdir, artifacts grouped as tables/figures/draft/
    qc/provenance/other, the triggered QC rules, `engine_warnings` (OS_* codes
    and convergence/NaN warnings that exist only on the console -- ALWAYS read
    these), `effect_table` (the shared-schema estimate rows, or the first
    feature-table rows when `effect_table_schema` is "feature-table" -- the
    primary payload), `degenerate_estimates` (zero-width CIs or estimates
    outside their own CI; for a feature table also padj all NA, every padj
    < 0.05, or a non-finite log2fc -- if this is non-empty the numbers are not
    fit to report), `upstream_runs` (the --from-run chain recorded in
    objects/handoff.json), an optional results-JSON summary, and stderr/stdout
    tails. Read individual files afterwards with omicstat_read.

    study_contract: optional StudyContract v1 object. Omitting it preserves
    legacy execution and yields publication status `needs_input`; supplying an
    invalid contract is refused before R starts.
    """
    entry = _entry_path(module)
    args = dict(args or {})

    normalized_contract, contract_errors = publication.normalize_study_contract(
        study_contract
    )
    if contract_errors:
        raise ValueError(
            "OS_CONTRACT_INVALID: StudyContract v1 failed validation: "
            + "; ".join(contract_errors[:10])
        )

    if normalized_contract is not None and any(str(k).lstrip("-") in ("study-contract", "study-contract-sha256") for k in args):
        raise ValueError("OS_CONFLICTING_PARAMETERS: provide the MCP contract object or CLI file, not both")
    if normalized_contract is not None and "study-contract" not in _flags(module):
        raise ValueError("OS_CONTRACT_INVALID: module cannot consume a StudyContract path")
    request_args = copy.deepcopy(args)
    requested_arg = args.pop("outdir", None)
    # Validate flags and path-like inputs before allocating a persistent UUID
    # directory, so rejected requests cannot leave empty run leaves behind.
    _to_argv(module, args, cwd=WORKSPACE)
    if args and access.is_outside():
        access.refuse_restricted(
            access.input_paths(args, runner.path_flags(_help_text(module)), WORKSPACE), "input"
        )
    # Validate engine selection and route availability before allocating the
    # UUID leaf; _build_cmd is deterministic for an empty argv.
    _build_cmd(entry, [], engine)
    if requested_arg is not None:
        _guard_path(str(requested_arg), "--outdir", WORKSPACE)
    run_id, outdir, requested_outdir = _allocate_run_directory(
        module, None if requested_arg is None else str(requested_arg)
    )

    # Host-only allocation receipt, outside the engine/container environment.
    state_path = os.environ.get("OMICSTAT_RUN_STATE_PATH")
    if state_path:
        # The run_id in the temporary name keeps concurrent runs from renaming
        # each other's half-written receipt.
        temporary = "%s.%s.tmp" % (state_path, run_id)
        with io.open(temporary, "w", encoding="utf-8") as receipt:
            json.dump({"run_id": run_id, "outdir": outdir}, receipt)
        os.replace(temporary, state_path)

    contract_binding = None
    if normalized_contract is not None:
        # Engine output directories stay empty until the engine starts.
        # Candidate modules deliberately refuse pre-populated output trees.
        contract_dir = os.path.join(RUNS_ROOT, "_study_contracts")
        _guard_path(contract_dir, "StudyContract snapshot", WORKSPACE)
        if _has_link_or_reparse(contract_dir): raise ValueError("symlink contract snapshot directory is forbidden")
        os.makedirs(contract_dir, exist_ok=True)
        contract_path = os.path.join(contract_dir, run_id + ".json")
        raw = study_contract_builder.contract_bytes(normalized_contract)
        with open(contract_path, "xb") as f: f.write(raw)
        args["study-contract"] = contract_path
        contract_binding = {"path": contract_path, "sha256": hashlib.sha256(raw).hexdigest()}
    # Relative paths resolve against the workspace, exactly as validated above.
    argv = _to_argv(module, args, cwd=WORKSPACE)
    argv.extend(["--outdir", outdir])

    cmd = _build_cmd(entry, argv, engine)
    log.info("run module=%s engine=%s outdir=%s", module, engine, outdir)
    # OMICSTAT_RUN_ID: the UUID leaf, also visible inside the container, where
    # the run directory is mounted as /ws (a module that names its run from
    # basename(outdir) would otherwise record "ws"; the Python lane reads this).
    run_env = {"OMICSTAT_RUN_ID": run_id}
    engine_env = dict(run_env)
    lane_image = _lane_image(module)
    if lane_image and engine == "container":
        # The router picks the image from these variables; an operator-set value wins.
        key = "OMICSTAT_PY_IMAGE" if _is_python_entry(entry) else "OMICSTAT_IMAGE"
        if not os.environ.get(key):
            engine_env[key] = lane_image
    budget = runner.Budget(RUN_TIMEOUT_S + POST_RUN_BUDGET_S)
    rc, out, err, dur, timed_out = _exec(cmd, cwd=outdir, timeout=RUN_TIMEOUT_S, engine=engine, extra_env=engine_env)
    render = _python_render_step(entry, outdir, engine, rc, timed_out, dur, run_env)
    if render is not None:
        # One manifest per run: the render step's console joins the engine's,
        # its exit code decides when the Python step itself succeeded, and the
        # 25-minute limit covers both steps together.
        out = out + render.pop("_stdout")
        err = err + render.pop("_stderr")
        dur = round(dur + render["duration_s"], 2)
        timed_out = timed_out or render["timed_out"]
        if rc == 0:
            rc = render["exit_code"]

    grouped, total = _scan_artifacts(outdir)
    et_rows, et_sources, et_kind = _scan_effect_tables(outdir)
    effect_validation = _validate_effect_tables(outdir, engine, budget)
    degenerate = _degenerate_estimates(et_rows)
    if et_kind == "feature-table":
        degenerate = (degenerate + _degenerate_features(outdir, et_sources))[:10]
    warnings = _engine_warnings(out, err)

    notes: List[str] = []
    notes.append("UUID run directory allocated by the shell")
    if requested_outdir:
        notes.append("args.outdir was treated as a parent directory")
    if timed_out:
        notes.append("KILLED after the %d s timeout" % RUN_TIMEOUT_S)
    if rc != 0:
        notes.append("non-zero exit: read stderr_tail, then omicstat_read the qc files")
    if render is not None and render.get("status") != "rendered":
        notes.append("Python-lane figures were not rendered (render_step.status=%s)" % render.get("status"))
    if degenerate:
        notes.append("DEGENERATE ESTIMATES FOUND -- treat these numbers as unfit to "
                     "report until the engine warnings explain them")

    manifest: Dict[str, Any] = {
        "run_id": run_id,
        "module": module,
        "engine": engine,
        "exit_code": rc,
        "duration_s": dur,
        "outdir": outdir,
        "requested_outdir": requested_outdir,
        "command": _tool_for(entry) + " " + os.path.basename(entry) + " " + " ".join(argv),
        "command_argv": [_tool_for(entry), os.path.basename(entry)] + argv,
        "artifact_count": total,
        "engine_artifact_count": total,
        "artifacts": grouped,
        "qc_triggered": _scan_qc(outdir),
        "engine_warnings": warnings,
        "structured_warnings": _structured_warnings(warnings),
        "effect_table": et_rows,
        "effect_table_sources": et_sources,
        "effect_table_schema": et_kind,
        "degenerate_estimates": degenerate,
        "upstream_runs": _upstream_runs(outdir),
        "results_summary": _scan_results(outdir),
        "stderr_tail": _tail(err, 40),
        "stdout_tail": _tail(out, 20),
        "timed_out": timed_out,
        "render_step": render,
        "study_contract_binding": contract_binding,
        "request": {
            "module": module,
            "engine": engine,
            "args": request_args,
            "study_contract": normalized_contract,
        },
    }
    if notes:
        manifest["notes"] = notes
    manifest = publication.finalize_run(
        manifest,
        study_contract=normalized_contract,
        effect_validation=effect_validation,
        software_versions=_software_versions(engine, module, budget),
        input_base=outdir,
        allowed_input_roots=ALLOWED_ROOTS,
        write_manifest=False,
    )
    _refresh_legacy_artifacts(manifest)
    publication.commit_manifest_and_registry(RUN_REGISTRY, manifest)
    return _fit_budget(manifest)


@mcp.tool()
def omicstat_validate_publication(run_id: Optional[str] = None,
                                 outdir: Optional[str] = None,
                                 reviewer_decisions: Optional[Dict[str, Any]] = None) -> str:
    """Run publication validation for an existing omicstat run.

    Provide exactly one of run_id or outdir. A run_id is resolved through the
    persistent UUID registry. An output directory without a prior publication
    manifest is still reviewable, but its module may be reported as `unknown`.
    The tool updates the five standard publication/provenance artifacts and
    returns the same compact JSON manifest envelope as omicstat_run.
    """
    _LIFE.touch()
    if bool(run_id) == bool(outdir):
        raise ValueError("provide exactly one of run_id or outdir")
    if run_id:
        try:
            normalized_run_id = str(uuid.UUID(str(run_id)))
        except ValueError as exc:
            raise ValueError("invalid run_id UUID: %s" % run_id) from exc
        record = publication.lookup_registry(RUN_REGISTRY, normalized_run_id)
        verified_registry_digest = str(record.get("manifest_digest", ""))
        target = str(record["outdir"])
        access.refuse_restricted([("", target)], "run")
        requested_source = None
    else:
        requested_source = str(outdir)
        access.refuse_restricted([("", os.path.abspath(requested_source))], "outdir")
        normalized_run_id, target = _import_output_tree(requested_source)
        verified_registry_digest = None
    _guard_path(target, "outdir", WORKSPACE)
    target = os.path.realpath(os.path.abspath(target))
    if not os.path.isdir(target):
        raise ValueError("not an output directory: " + target)

    existing = publication.read_publication_manifest(target)
    if existing:
        manifest = existing
        if run_id:
            normalized_run_id = str(existing.get("run_id") or normalized_run_id)
            if normalized_run_id != str(record.get("run_id")) or os.path.basename(os.path.normpath(target)) != normalized_run_id:
                raise ValueError("run_id mismatch among registry, UUID leaf, and manifest")
        module = str(existing.get("module") or _infer_module_from_outdir(target))
        engine = str(existing.get("engine") or "native")
        study_contract = (existing.get("request") or {}).get("study_contract")
    else:
        normalized_run_id = normalized_run_id or str(
            uuid.uuid5(uuid.NAMESPACE_URL, "omicstat:" + os.path.normcase(target))
        )
        module = _infer_module_from_outdir(target)
        engine = "native" if _native_available() else "container"
        study_contract = None
        grouped, total = _scan_artifacts(target)
        manifest = {
            "run_id": normalized_run_id,
            "module": module,
            "engine": engine,
            "exit_code": 0,
            "duration_s": 0,
            "outdir": target,
            "requested_outdir": None,
            "command": "publication validation only",
            "command_argv": [],
            "artifact_count": total,
            "engine_artifact_count": total,
            "artifacts": grouped,
            "qc_triggered": _scan_qc(target),
            "engine_warnings": [],
            "structured_warnings": [],
            "effect_table": [],
            "effect_table_sources": [],
            "effect_table_schema": "none",
            "degenerate_estimates": [],
            "upstream_runs": [],
            "results_summary": _scan_results(target),
            "stderr_tail": "",
            "stdout_tail": "",
            "timed_out": False,
            "request": {
                "module": module, "engine": engine, "args": {},
                "study_contract": None,
            },
            "notes": ["publication validation was run on an existing output directory"],
        }

    validation_engine = engine if engine in {"native", "container"} else "native"
    budget = runner.Budget(POST_RUN_BUDGET_S)
    effect_validation = _validate_effect_tables(target, validation_engine, budget)
    et_rows, et_sources, et_kind = _scan_effect_tables(target)
    manifest["effect_table"] = et_rows
    manifest["effect_table_sources"] = et_sources
    manifest["effect_table_schema"] = et_kind
    degenerate = _degenerate_estimates(et_rows)
    if et_kind == "feature-table":
        degenerate = (degenerate + _degenerate_features(target, et_sources))[:10]
    manifest["degenerate_estimates"] = degenerate
    manifest["upstream_runs"] = _upstream_runs(target)
    manifest["qc_triggered"] = _scan_qc(target)
    manifest["outdir"] = target
    manifest["run_id"] = normalized_run_id
    if reviewer_decisions is not None:
        if not isinstance(reviewer_decisions, dict):
            raise ValueError("reviewer_decisions must be an object keyed by rule_id")
        decisions = copy.deepcopy(reviewer_decisions)
        prior_review = publication._read_json(publication.safe_join_under(target, publication.REVIEW_REL, require_exists=True)) if existing else {}
        known_rules = {str(item.get("rule_id")) for item in prior_review.get("findings", [])}
        for rule_id, decision in decisions.items():
            if str(rule_id) not in known_rules:
                raise ValueError("reviewer decision references unknown rule: %s" % rule_id)
            if not isinstance(decision, dict) or decision.get("decision") not in {"accepted", "rejected", "pending"}:
                raise ValueError("invalid reviewer decision for %s" % rule_id)
            decision.setdefault("decided_at", _dt.datetime.now(_dt.timezone.utc).isoformat().replace("+00:00", "Z"))
        manifest["reviewer_decisions"] = decisions
    if requested_source:
        manifest["source_outdir"] = requested_source
        manifest["requested_outdir"] = requested_source
    manifest["module"] = module
    manifest = publication.finalize_run(
        manifest,
        study_contract=study_contract,
        effect_validation=effect_validation,
        software_versions=_software_versions(validation_engine, module, budget),
        input_base=target,
        allowed_input_roots=ALLOWED_ROOTS,
        write_manifest=False,
    )
    _refresh_legacy_artifacts(manifest)
    publication.commit_manifest_and_registry(
        RUN_REGISTRY, manifest, expected_previous_digest=verified_registry_digest
    )
    return _fit_budget(manifest)


@mcp.tool()
def omicstat_read(path: str) -> str:
    """Read one artifact produced by omicstat_run.

    Text artifacts (.md .csv .txt .json .yml .yaml .tsv) come back verbatim,
    capped at 60,000 characters. Oversized JSON returns a small valid JSON
    shape summary instead of a syntactically invalid raw slice. Figures and
    other binaries return only their path and size -- image bytes are never
    returned. The path must resolve under the allowed roots.
    """
    _LIFE.touch()
    if not _under_allowed_root(path) or _has_link_or_reparse(path):
        return _dumps({
            "error": "path refused",
            "path": path,
            "allowed_roots": ALLOWED_ROOTS,
        })
    full = os.path.abspath(path)
    try:
        access.refuse_restricted([("", full)], "file")
    except access.AccessRefused as exc:
        return _dumps({"error": str(exc), "path": path})
    if not os.path.isfile(full):
        return _dumps({"error": "not a file", "path": full})
    size = os.path.getsize(full)
    ext = os.path.splitext(full)[1].lower()
    if ext not in TEXT_EXT:
        return _dumps({
            "path": full, "bytes": size, "kind": "binary",
            "note": "content not returned; open the file directly to view it",
        })
    # Read at most READ_LIMIT + 1 characters: a multi-GB table is never loaded.
    with io.open(full, encoding="utf-8", errors="replace") as fh:
        text = fh.read(READ_LIMIT + 1)
    if len(text) <= READ_LIMIT:
        return text
    if ext == ".json":
        if size > JSON_SUMMARY_MAX_BYTES:
            return _dumps({"path": full, "bytes": size, "truncated": True,
                           "summary": {"type": "unknown"},
                           "note": "JSON larger than %d bytes is not parsed; read the file directly"
                                   % JSON_SUMMARY_MAX_BYTES})
        try:
            with io.open(full, encoding="utf-8", errors="replace") as fh:
                data = json.load(fh)
        except json.JSONDecodeError as exc:
            return _dumps({"path": full, "bytes": size, "truncated": True,
                           "error": "oversized artifact is not valid JSON: %s" % exc})
        if isinstance(data, dict):
            shape = {"type": "object", "count": len(data),
                     "keys": [str(key)[:160] for key in list(data)[:100]]}
        elif isinstance(data, list):
            shape = {"type": "array", "count": len(data)}
        else:
            shape = {"type": type(data).__name__}
        return _dumps({"path": full, "bytes": size, "truncated": True, "summary": shape,
                       "note": "oversized JSON was summarized; read the file directly for full content"})
    return (text[:READ_LIMIT]
            + "\n\n[TRUNCATED at %d characters of a %d-byte file]" % (READ_LIMIT, size))


@mcp.tool(name="omicstat_run", description=omicstat_run.__doc__)
async def _run_with_progress(module: str, args: Dict[str, Any], ctx: Context,
                             engine: str = "container",
                             study_contract: Optional[Dict[str, Any]] = None) -> str:
    # Keep the protocol loop responsive and emit progress during long blocking
    # engines.  The worker thread inherits the CANCEL event through the task
    # context; a cancelled request stops the engine (container BY ID, process
    # group BY PID) instead of leaving it to mutate the output directory.
    cancel = threading.Event()
    token = runner.CANCEL.set(cancel)
    try:
        task = asyncio.create_task(asyncio.to_thread(omicstat_run, module, args, engine, study_contract))
    finally:
        runner.CANCEL.reset(token)
    started = time.monotonic()
    with _LIFE.request():
        try:
            while not task.done():
                done, _ = await asyncio.wait({task}, timeout=PROGRESS_INTERVAL_S)
                if not done:
                    await ctx.report_progress(time.monotonic() - started, message="omicstat run is active")
            return await task
        finally:
            if not task.done():
                cancel.set()
                task.cancel()


# --------------------------------------------------------------------------
# Resources
# --------------------------------------------------------------------------

@mcp.resource("omicstat://router", name="omicstat router",
              description="The omicstat routing map: which omicstat module answers "
                          "which kind of bioinformatics analysis question.",
              mime_type="text/markdown")
def resource_router() -> str:
    _LIFE.touch()
    with io.open(ROUTER_SKILL, encoding="utf-8") as fh:
        return fh.read()


@mcp.resource("omicstat://skill/{module}", name="omicstat module SKILL.md",
              description="Full SKILL.md for one omicstat module.",
              mime_type="text/markdown")
def resource_skill(module: str) -> str:
    _LIFE.touch()
    with io.open(_skill_path(module), encoding="utf-8") as fh:
        return fh.read()


@mcp.resource("omicstat://help/{module}", name="omicstat module --help",
              description="Raw --help text for one omicstat module: the "
                          "authoritative flag contract for omicstat_run.",
              mime_type="text/plain")
def resource_help(module: str) -> str:
    _LIFE.touch()
    return _help_text(module)


if __name__ == "__main__":
    log.info("omicstat MCP shell starting (stdio); suite=%s idle_timeout=%ss",
             SUITE, _LIFE.idle_timeout or "off")
    _LIFE.start()
    try:
        mcp.run()
    finally:
        # stdin EOF (or any exit from the protocol loop): stop engines, exit now.
        _LIFE.shutdown("stdio protocol loop ended")
