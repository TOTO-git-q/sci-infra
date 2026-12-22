#!/usr/bin/env python3
"""medstat MCP shell -- 5 generic tools over the 27 R engines.

Original design: research/audit-0902/MCP-DESIGN.md section 3B (four tools) + section 4
(decisions) + section 5 (stdio idle timeout is 30 min -> everything is
SYNCHRONOUS, there is no background/job tool).

ENGINE ROUTE CHOSEN: **route 1 -- reuse bin/medstat-r-route.ps1**.
Reason: the design flagged a risk that the router's stdout could be truncated
when PowerShell is driven through a pipe.  Measured on 2026-09-02 from a Python
subprocess with captured pipes and it is NOT: `--help` came back byte-identical
to native Rscript after CRLF normalization (3943 chars, same sha256), and a
deliberately large 4000-line / 502,893-char stdout came through complete.  So
the fallback (Python-side path translation + a temp bash script via `wsl -e
bash`) is not needed, and the single source of truth for Windows->WSL path
translation stays in the router where the suite already maintains it.

The shell never interprets statistics.  It translates {flag: value} into argv,
refuses flags the module's own `--help` does not list, refuses paths outside
the allow-listed roots, runs the engine, and describes what landed on disk.

The manifest envelope additionally carries the three fields the blind-user
simulation (research/audit-0902/blind-user-simulation.md, "What the tool should
return") showed were load-bearing: `engine_warnings` (console-only MS_* /
convergence traces that no QC rule and no file records), `effect_table` (the
one payload with a real cross-module schema -- results.json has none, so it is
demoted to optional), and `degenerate_estimates` (a mechanical zero-width-CI /
estimate-outside-CI scan over those same rows).  All three are computed by the
shell from what the engine already wrote; no engine was modified.

ASCII only (house rule for Windows scripts).
NOTHING may be written to stdout: stdout is the MCP stdio protocol channel.
All logging goes to stderr.
"""

import math
import csv
import copy
import datetime as _dt
import difflib
import hashlib
import importlib.metadata
import inspect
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
from typing import Any, Dict, List, Optional, Tuple

import yaml

import file_lock
import linux_runner
import publication
import package_identity
import review_slot

# --------------------------------------------------------------------------
# Configuration
# --------------------------------------------------------------------------

# Resolve the distributed suite first.  The former hard-coded developer
# checkout made an installed archive execute a different source tree.  An
# explicit override remains available for controlled deployments, but it must
# name a complete suite rather than a sibling workspace.
SUITE = os.path.abspath(os.environ.get("MEDSTAT_SUITE_ROOT") or str(Path(__file__).resolve().parents[1]))
WORKSPACE = os.path.abspath(os.environ.get("MEDSTAT_WORKSPACE") or SUITE)
SKILLS_DIR = os.path.join(SUITE, "skills")
ROUTER_SKILL = os.path.join(SKILLS_DIR, "medstat", "SKILL.md")
ROUTE_PS1 = os.path.join(SUITE, "bin", "medstat-r-route.ps1")
import shutil
# no image is shipped with this edition, so the local R is the default engine
DEFAULT_ENGINE = os.environ.get("MEDSTAT_DEFAULT_ENGINE") or "native"
NATIVE_RSCRIPT = os.environ.get("MEDSTAT_RSCRIPT") or shutil.which("Rscript.exe") or r"C:\Program Files\R\R-4.6.0\bin\Rscript.exe"


def _default_runs_root() -> str:
    """One runs root for the server AND the Linux runner when MEDSTAT_RUNS_ROOT is unset."""
    if os.name != "nt":
        return str(linux_runner.runs_root())
    return os.path.join(tempfile.gettempdir(), "medstat-runs")


RUNS_ROOT = os.path.abspath(os.environ.get("MEDSTAT_RUNS_ROOT") or _default_runs_root())
RUN_REGISTRY = os.path.join(RUNS_ROOT, "_registry")
EFFECT_VALIDATOR = os.path.join(
    SKILLS_DIR, "_shared", "scripts", "validate_effect_table_cli.R"
)

def _build_allowed_roots() -> List[str]:
    roots = [
        SUITE,
        WORKSPACE,
        RUNS_ROOT,
        tempfile.gettempdir(),  # Public artifact imports; Linux execution has stricter runner scope.
    ]
    if os.name != "nt":
        # The container mounts these read-only, so inputs there are legitimate.
        roots.extend(str(root) for root in linux_runner.read_roots())
    roots.extend(os.path.abspath(item.strip())
                 for item in os.getenv("MEDSTAT_ALLOWED_ROOTS", "").split(os.pathsep)
                 if item.strip())
    unique = {}
    for root in roots:
        unique.setdefault(os.path.normcase(root), root)
    return list(unique.values())


# Every path-looking argument value must resolve under one of these trees.
ALLOWED_ROOTS = _build_allowed_roots()


def _linux_preflight(engine: str, parent: Optional[str] = None, argv: Optional[List[str]] = None) -> None:
    """Refuse BEFORE a run leaf is allocated when the POSIX container configuration is inconsistent.

    The server (allocation, argument guards) and linux_runner.py (mounts, path
    guards) must share one suite root and one runs root, an explicit output
    parent must lie under it, and absolute path arguments must lie under the
    suite, a read root or the runs root; otherwise the runner would refuse a run
    that was already allocated.
    """
    if os.name == "nt" or engine != "container":
        return
    errors = linux_runner.config_errors(RUNS_ROOT, SUITE, parent)
    if argv:
        try:
            linux_runner.check_argv_paths(argv)
        except ValueError as exc:
            errors.append(str(exc))
    if errors:
        raise ValueError("MS_LINUX_CONFIG: " + "; ".join(errors))

RUN_TIMEOUT_S = 25 * 60          # hard kill; stdio idle timeout is 30 min
HELP_TIMEOUT_S = 300
MANIFEST_BUDGET = 8000           # characters
READ_LIMIT = 60000               # characters
SKILL_LIMIT = 20000              # characters

ARTIFACT_GROUPS = (
    "tables", "figures", "draft", "qc", "provenance", "publication",
    "machine", "object", "other",
)
FIGURE_EXT = {".png", ".pdf", ".jpg", ".jpeg", ".svg", ".tif", ".tiff", ".eps"}
TEXT_EXT = {".md", ".csv", ".txt", ".json", ".yml", ".yaml", ".tsv"}

logging.basicConfig(
    level=logging.INFO,
    stream=sys.stderr,
    format="%(asctime)s medstat-mcp %(levelname)s %(message)s",
)
log = logging.getLogger("medstat-mcp")

_LOCK = threading.Lock()
_MODULES: "Optional[Dict[str, str]]" = None   # module -> entry script (relative)
_HELP_CACHE: Dict[str, str] = {}
_SUMMARY_CACHE: Dict[str, str] = {}

TOOLS = {}
RESOURCES = {}


def tool():
    def register(fn):
        TOOLS[fn.__name__] = fn
        return fn
    return register


def resource(uri, **options):
    def register(fn):
        RESOURCES[uri] = (fn, options)
        return fn
    return register


def tool_specs() -> list[dict]:
    types = {str: {"type": "string"}, bool: {"type": "boolean"},
             Dict[str, Any]: {"type": "object", "additionalProperties": True}}
    for kind in (str, Dict[str, Any]):
        types[Optional[kind]] = {"anyOf": [types[kind], {"type": "null"}]}
    specs = []
    for name, fn in TOOLS.items():
        props, required = {}, []
        schema = {"type": "object", "title": name + "Arguments", "properties": props}
        for key, param in inspect.signature(fn).parameters.items():
            props[key] = dict(types[param.annotation], title=key.replace("_", " ").title())
            if param.default is inspect.Parameter.empty:
                required.append(key)
            else:
                props[key]["default"] = param.default
        if required:
            schema["required"] = required
        specs.append({"name": name, "description": fn.__doc__, "inputSchema": schema})
    return specs


def resource_specs() -> Tuple[list, list]:
    fixed, templates = [], []
    for uri, (_, options) in RESOURCES.items():
        template = "{" in uri
        (templates if template else fixed).append({
            "uriTemplate" if template else "uri": uri,
            "name": options["name"], "description": options["description"],
            "mimeType": options["mime_type"],
        })
    return fixed, templates


# --------------------------------------------------------------------------
# Module registry -- parsed from the router SKILL.md section 1 table so that
# there is exactly ONE contract for "which script is this module's entry".
# (Two modules ship an alias runner next to the real one -- target-trial has
# run_targettrial.R -> run_tte.R and time-dependent-exposure has
# run_tdexp.R -> run_tde.R -- so globbing run_*.R would be ambiguous.)
# --------------------------------------------------------------------------

_ROUTER_ROW = re.compile(
    r"\|\s*`([a-z0-9-]+)`\s*\|\s*`(scripts/run_[A-Za-z0-9_]+\.R)`\s*\|"
)


def _modules() -> Dict[str, str]:
    global _MODULES
    with _LOCK:
        if _MODULES is None:
            with io.open(ROUTER_SKILL, encoding="utf-8") as fh:
                text = fh.read()
            rows = _ROUTER_ROW.findall(text)
            if not rows:
                raise RuntimeError(
                    "could not parse the module table out of " + ROUTER_SKILL
                )
            _MODULES = {}
            for mod, script in rows:
                _MODULES[mod] = script
            log.info("registry: %d modules parsed from router SKILL.md", len(_MODULES))
        return _MODULES


def _entry_path(module: str) -> str:
    mods = _modules()
    if module not in mods:
        near = difflib.get_close_matches(module, list(mods), n=3, cutoff=0.0)
        raise ValueError(
            "unknown module '%s'. Closest: %s. Call medstat_list_modules for all %d."
            % (module, ", ".join(near), len(mods))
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
                meta = yaml.safe_load(raw[3:end])
                if isinstance(meta, dict):
                    text = str(meta.get("description", "") or "")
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


def _build_cmd(script: str, argv: List[str], engine: str) -> List[str]:
    if os.name != "nt" and engine == "container":
        # POSIX host: the pinned-image adapter (network none, read-only mounts).
        return [sys.executable, os.path.join(SUITE, "mcp", "linux_runner.py"), script] + argv
    if engine == "native":
        if not os.path.exists(NATIVE_RSCRIPT):
            raise RuntimeError("native Rscript not found: " + NATIVE_RSCRIPT)
        return [NATIVE_RSCRIPT, script] + argv
    if engine == "container":
        if not os.path.exists(ROUTE_PS1):
            raise RuntimeError("router not found: " + ROUTE_PS1)
        return [
            _powershell(), "-NoProfile", "-ExecutionPolicy", "Bypass",
            "-File", ROUTE_PS1, "Rscript", script,
        ] + argv
    raise ValueError("engine must be 'container' or 'native', got " + repr(engine))


def _exec(cmd: List[str], cwd: str, timeout: int):
    """Run to completion; on timeout kill the whole tree BY PID (never by name)."""
    started = _dt.datetime.now()
    # stdin MUST be DEVNULL. In a stdio MCP server the process's own stdin is
    # the protocol channel from the client; a child that inherits it blocks
    # forever the moment R touches its stdin connection. Measured 2026-09-02:
    # `run_recur.R --help` returns in 1.3 s with stdin=DEVNULL and hangs at 0%
    # CPU indefinitely when it inherits the MCP pipe. It would also let the
    # engine eat protocol bytes. This one keyword is load-bearing.
    proc = subprocess.Popen(
        cmd, cwd=cwd, stdin=subprocess.DEVNULL,
        stdout=subprocess.PIPE, stderr=subprocess.PIPE,
    )
    timed_out = False
    try:
        raw_out, raw_err = proc.communicate(timeout=timeout)
    except subprocess.TimeoutExpired:
        timed_out = True
        if os.name == "nt":
            try:
                subprocess.run(
                    ["taskkill", "/F", "/T", "/PID", str(proc.pid)],
                    capture_output=True, timeout=60,
                )
            except Exception as exc:                          # noqa: BLE001
                log.error("taskkill failed for pid %s: %s", proc.pid, exc)
        else:
            # The Linux adapter removes its container on SIGTERM; give it time
            # to do so before the hard kill.
            proc.terminate()
            try:
                proc.communicate(timeout=25)
            except subprocess.TimeoutExpired:
                pass
        proc.kill()
        raw_out, raw_err = proc.communicate()
    dur = (_dt.datetime.now() - started).total_seconds()
    out = (raw_out or b"").decode("utf-8", "replace").replace("\r\n", "\n")
    err = (raw_err or b"").decode("utf-8", "replace").replace("\r\n", "\n")
    return proc.returncode, out, err, round(dur, 2), timed_out


def _help_text(module: str) -> str:
    """`--help` for a module, cached.  Native is preferred (it is ~10x faster
    to start) and the container is the fallback; the two were measured to emit
    byte-identical help text."""
    with _LOCK:
        if module in _HELP_CACHE:
            return _HELP_CACHE[module]
    script = _entry_path(module)
    cache = None
    try:
        root = Path(SKILLS_DIR)
        digest = hashlib.sha256()
        for folder in (root / module / "scripts", root / "_shared"):
            for path in sorted(folder.rglob("*.R")):
                digest.update(path.relative_to(root).as_posix().encode() + b"\0")
                digest.update(path.read_bytes().replace(b"\r\n", b"\n") + b"\0")
        cache = Path(RUNS_ROOT) / "_cache" / "help" / f"{module}-{digest.hexdigest()[:16]}.txt"
        text = cache.read_bytes().decode()
        if text.strip():
            with _LOCK:
                _HELP_CACHE[module] = text
            return text
    except (OSError, UnicodeError):
        pass
    text, problems = "", []
    for engine in ("native", "container"):
        try:
            cmd = _build_cmd(script, ["--help"], engine)
            rc, out, err, _dur, _to = _exec(cmd, cwd=SUITE, timeout=HELP_TIMEOUT_S)
        except (RuntimeError, OSError) as exc:
            # E15b: a missing interpreter (no powershell / Rscript on this
            # host) raises FileNotFoundError from Popen, which is an OSError,
            # not a RuntimeError. Record it and fall through to the next engine
            # so the final failure is the typed MS_HELP_UNAVAILABLE below.
            problems.append("%s: %s: %s" % (engine, type(exc).__name__, exc))
            continue
        if out.strip():
            text = out
            break
        problems.append("%s: rc=%s stderr=%s" % (engine, rc, err.strip()[-300:]))
    if not text:
        raise RuntimeError(
            "MS_HELP_UNAVAILABLE: could not obtain --help for %s (%s)"
            % (module, " | ".join(problems))
        )
    if cache:
        try:
            cache.parent.mkdir(parents=True, exist_ok=True)
            with tempfile.NamedTemporaryFile(dir=cache.parent, delete=False) as tmp:
                tmp.write(text.encode())
            os.replace(tmp.name, cache)
        except OSError:
            pass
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


# E8: a flag documented with an explicit boolean value (`--nest true|false`,
# `--forest TRUE|FALSE`, `--same-raters BOOL`, `--overwrite false|true`) must
# receive `--flag true` / `--flag false`; the old translation turned JSON true
# into a bare `--flag` (R: "option was given without a value") and silently
# dropped false (the engine default, often TRUE, stayed in force). Only flags
# documented with NO value (e.g. network-meta `--force`) are genuine switches.
_BOOL_VALUE_RE = re.compile(
    r"^[\[(<]?(?:true|false|bool|boolean)(?:\|(?:true|false))?[\])>]?[,.;:]?$",
    re.IGNORECASE,
)


def _parse_bool_flags(help_text: str) -> set:
    """Flags whose first help token after the name is a boolean placeholder."""
    found = set()
    for match in _FLAG_RE.finditer(help_text):
        rest = help_text[match.end():].split("\n", 1)[0]
        if not rest[:1].isspace():
            continue          # `--flag=...`, `--flag,` or end of line: not a value slot
        tokens = rest.split()
        if tokens and _BOOL_VALUE_RE.match(tokens[0]):
            found.add(match.group(1))
    return found


def _bool_flags(module: str) -> set:
    return _parse_bool_flags(_help_text(module))


# --------------------------------------------------------------------------
# Path safety
# --------------------------------------------------------------------------

_ABS_PATH = re.compile(r"^([A-Za-z]:[\\/]|\\\\|/)")
_REL_PATH = re.compile(r"^\.{0,2}[\\/]|[\\/][^\\/]+\.[A-Za-z0-9]{1,6}$")


def _looks_like_path(value: str) -> bool:
    if not value or len(value) > 4096:
        return False
    if _ABS_PATH.search(value):
        return True
    # A relative path only counts when it has a separator AND a file extension,
    # so that a label such as "mg/dL" is not mistaken for one.
    return bool(_REL_PATH.search(value))


_FOREIGN_WIN_PATH = re.compile(r"^(?:[A-Za-z]:|\\)")


def _under_allowed_root(path: str) -> bool:
    # E15a: on a POSIX host a Windows-style path (`C:\...`, `C:/...`, `\\unc`)
    # is just a relative string that abspath() would glue onto the CWD -- which
    # may itself be under an allowed root, turning a foreign path into a
    # "pass". Reject foreign-style paths explicitly there. (On Windows the
    # normal realpath/commonpath containment test applies unchanged.)
    if os.name != "nt" and _FOREIGN_WIN_PATH.match(str(path)):
        return False
    try:
        real = os.path.realpath(os.path.abspath(path))
    except Exception:                                          # noqa: BLE001
        return False
    for root in ALLOWED_ROOTS:
        root_abs = os.path.realpath(os.path.abspath(root))
        try:
            inside = os.path.commonpath(
                [os.path.normcase(real), os.path.normcase(root_abs)]
            ) == os.path.normcase(root_abs)
        except ValueError:
            inside = False
        if inside:
            return True
    return False


def _has_link_or_reparse(path: str) -> bool:
    """Reject every existing component that could redirect an allowed path."""
    path = os.path.abspath(path)
    drive, tail = os.path.splitdrive(path)
    current = drive + os.sep if drive else os.sep
    for part in tail.replace("/", "\\").split("\\"):
        if not part:
            continue
        current = os.path.join(current, part)
        if not os.path.lexists(current):
            continue
        try:
            st = os.lstat(current)
        except OSError:
            return True
        if os.path.islink(current) or bool(getattr(st, "st_file_attributes", 0) & 0x400):
            return True
    return False


def _guard_path(value: str, what: str, cwd: Optional[str] = None) -> None:
    if any(part == ".." for part in re.split(r"[\\/]", str(value))):
        raise ValueError("path refused: %s contains an explicit '..' component" % what)
    base = cwd or os.getcwd()
    resolved = value if os.path.isabs(value) else os.path.join(base, value)
    if not _under_allowed_root(resolved):
        raise ValueError(
            "path refused: %s = %r is outside the folders medstat may read (%s); move or copy it under one of them."
            % (what, value, "; ".join(ALLOWED_ROOTS))
        )
    if _has_link_or_reparse(resolved):
        raise ValueError("path refused: %s traverses a symlink/junction/reparse point" % what)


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

def _stringify(value: Any) -> str:
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, float):
        return repr(value) if value != int(value) else str(int(value))
    return str(value)


def _cli_flag(key: Any, known: List[str]) -> str:
    """The flag a caller meant: a JSON-style key (`exposure_type`) names the module's
    hyphenated flag (`--exposure-type`) when its own spelling is not a flag."""
    flag = str(key).lstrip("-")
    hyphenated = flag.replace("_", "-")
    return hyphenated if flag not in known and hyphenated in known else flag


def _to_argv(module: str, args: Dict[str, Any], cwd: str) -> List[str]:
    known = _flags(module)
    bool_valued = _bool_flags(module)
    argv: List[str] = []
    given: Dict[str, Any] = {}
    for key, value in args.items():
        flag = _cli_flag(key, known)
        if flag in given:
            raise ValueError("flag '--%s' is given twice (as %r and %r); keep one." % (flag, given[flag], key))
        given[flag] = key
        if flag not in known:
            near = difflib.get_close_matches(flag, known, n=3, cutoff=0.0)
            raise ValueError(
                "unknown flag '--%s' for module '%s'. Closest known flags: %s. "
                "The whitelist is parsed from this module's own --help; call "
                "medstat_describe('%s') to see all %d."
                % (flag, module, ", ".join("--" + f for f in near), module, len(known))
            )
        if value is None:
            continue
        if isinstance(value, bool):
            if flag in bool_valued:
                argv.extend(["--" + flag, "true" if value else "false"])   # E8
            elif value:
                argv.append("--" + flag)          # genuine switch
            continue
        if isinstance(value, (list, tuple)):
            rendered = ",".join(_stringify(v) for v in value)
        else:
            rendered = _stringify(value)
        for piece in ([rendered] + rendered.split(",") if "," in rendered else [rendered]):
            if _looks_like_path(piece):
                _guard_path(piece, "--" + flag, cwd)
        argv.extend(["--" + flag, rendered])
    return argv


# --------------------------------------------------------------------------
# Manifest
# --------------------------------------------------------------------------

def _classify(relpath: str) -> str:
    return publication.classify_artifact(relpath)


def _scan_artifacts(outdir: str, module: Optional[str] = None):
    grouped: Dict[str, List[Dict[str, Any]]] = {g: [] for g in ARTIFACT_GROUPS}
    total = 0
    files, errors = publication.safe_walk_under(outdir)
    for rel, full in files:
        try:
            size = os.path.getsize(full)
        except OSError:
            size = -1
        category = publication.classify_artifact(rel, module=module)
        grouped[category].append({"name": rel, "bytes": size,
                                  **publication.artifact_metadata(rel, module, figure_sidecars=files)})
        total += 1
    for error in errors:
        log.warning("artifact scan safety evidence: %s", error)
    for group in list(grouped):
        grouped[group].sort(key=lambda item: item["name"])
        if not grouped[group]:
            del grouped[group]
    return grouped, total


_TRUE = {"TRUE", "True", "true", "T", "1", "yes"}


def _scan_qc(outdir: str) -> List[Dict[str, Any]]:
    # Keep the historical list-shaped field while accepting the suite's known
    # id/code/qc_id and triggered/status QC dialects.
    return publication.scan_qc(outdir)["findings"]


# --- effect_table: the one payload that really is shared across modules ----
# The blind-user simulation (research/audit-0902/blind-user-simulation.md
# "What the tool should return", point 5) established that results.json has no
# cross-module schema but the effect table does, so the effect table is the
# manifest's PRIMARY payload and results_summary is demoted to optional.
# Detection is by COLUMN HEADER, not by filename: file naming is not
# predictable across modules (*_model_progression.csv, *_subgroup_detail.csv,
# ...), but _shared/docs/effect_table_schema.md fixes the columns.
_ET_REQUIRED = set(publication.CORE_EFFECT_COLUMNS)
_ET_PREFERRED = ["analysis_id", "term", "level", "stratum", "effect_type",
                 "estimate", "ci_low", "ci_high", "lower", "upper",
                 "p_value", "n_unweighted", "n_events"]
# Columns that are the numbers themselves, so they can never serve as a row's
# identity when falling back to a module-local table.
_ET_NUMERIC = {"estimate", "ci_low", "ci_high", "lower", "upper", "p_value",
               "p_adjusted", "se", "std_error", "statistic", "ci_level",
               "n_unweighted", "n_events", "value"}
_ET_LABELLIKE = 2      # leading identity columns carried on a module-local table
_ET_FALLBACK_CI = [("ci_low", "ci_high"), ("lower", "upper")]
_ET_MAX_ROWS = 20
_ET_FALLBACK_MAX_ROWS = 60


def _short_num(text: str) -> str:
    try:
        val = float(text)
    except (TypeError, ValueError):
        return (text or "")[:60]
    if not math.isfinite(val):
        return "Inf" if val > 0 else "-Inf" if val < 0 else "NA"
    if val == int(val) and abs(val) < 1e15:
        return str(int(val))
    return "%.4g" % val


def _read_csv_rows(path: str):
    with io.open(path, encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh)
        return list(reader.fieldnames or []), list(reader)


def _scan_effect_tables(outdir: str):
    """Return (rows, sources, schema_kind).

    Tier 1: files carrying the shared 20-column effect-table schema.
    Tier 2 (only if tier 1 finds nothing): a module-local estimate table --
    an estimate column plus a CI pair plus a p-value and few enough rows to be
    effect rows rather than plot data. rcs-analysis's point-contrast table is
    the reference case for tier 2.
    """
    chosen, kind = _select_effect_tables(outdir)
    if not chosen:
        return [], [], "none"
    out_rows, sources = _slim_effect_rows(chosen)
    return out_rows, sources, kind


def _all_effect_rows(outdir: str) -> List[Dict[str, Any]]:
    """E15d: EVERY row of the chosen effect table(s), raw and untruncated.
    The response carries only the first _ET_MAX_ROWS slimmed rows; the
    degenerate-estimate guard must not be blind to the rest."""
    chosen, _kind = _select_effect_tables(outdir)
    out: List[Dict[str, Any]] = []
    for rel, _header, rows in chosen:
        for row in rows:
            item = dict(row)
            item["_src"] = rel
            out.append(item)
    return out


def _select_effect_tables(outdir: str):
    tier1, tier2 = [], []
    files, errors = publication.safe_walk_under(outdir)
    for error in errors:
        log.warning("effect-table scan safety evidence: %s", error)
    for rel, full in files:
            fname = os.path.basename(full)
            if not fname.lower().endswith(".csv"):
                continue
            if _classify(rel) == "qc":
                continue
            try:
                header, rows = _read_csv_rows(full)
            except Exception as exc:                           # noqa: BLE001
                log.warning("csv parse failed for %s: %s", rel, exc)
                continue
            cols = set(header)
            if _ET_REQUIRED.issubset(cols):
                tier1.append((rel, header, rows))
                continue
            has_ci = any(lo in cols and hi in cols for lo, hi in _ET_FALLBACK_CI)
            if ("estimate" in cols and has_ci and "p_value" in cols
                    and 0 < len(rows) <= _ET_FALLBACK_MAX_ROWS):
                tier2.append((rel, header, rows))
    chosen, kind = (tier1, "shared-schema") if tier1 else (tier2, "module-local")
    chosen.sort(key=lambda item: (item[0].count("/"), item[0]))
    return chosen, kind


def _slim_effect_rows(chosen):
    out_rows, sources, budget = [], [], _ET_MAX_ROWS
    for rel, header, rows in chosen:
        if budget <= 0:
            break
        sources.append(rel)
        keep = [c for c in _ET_PREFERRED if c in header]
        # A module-local table has none of the schema's identity columns, so a
        # row would come back as five anonymous numbers. Carry its own leading
        # non-numeric columns instead (for rcs-analysis's point contrasts that
        # is `comparison` and `label`).
        labels = [c for c in header
                  if c not in keep and c.lower() not in _ET_NUMERIC][:_ET_LABELLIKE]
        keep = labels + keep
        text_cols = set(labels) | {"analysis_id", "term", "level", "stratum",
                                   "effect_type"}
        for row in rows[:budget]:
            slim = {}
            for col in keep:
                val = (row.get(col) or "").strip()
                if val in ("", "NA", "NaN"):
                    continue
                slim[col] = val[:70] if col in text_cols else _short_num(val)
            if slim:
                if len(chosen) > 1:
                    slim["_src"] = rel
                out_rows.append(slim)
        budget = _ET_MAX_ROWS - len(out_rows)
    return out_rows, sources


def _as_list(value: Any) -> List[Any]:
    if value is None:
        return []
    return value if isinstance(value, list) else [value]


def _validate_effect_tables(outdir: str, engine: str) -> Dict[str, Any]:
    """Call the canonical R validator for every full-schema persisted table."""
    candidates = publication.find_effect_table_candidates(outdir)
    payload: Dict[str, Any] = {
        "schema_version": "medstat.effect-table-validation.v1",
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
        cmd = _build_cmd(EFFECT_VALIDATOR, paths, engine)
        rc, stdout, stderr, _dur, timed_out = _exec(
            cmd, cwd=outdir, timeout=HELP_TIMEOUT_S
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
        payload["errors"] = ["MS_SCHEMA_VALIDATION_FAILED: %s" % exc]
    return payload


_NA_TOKENS = {"", "na", "nan", "null", "none", "inf", "-inf"}
_REF_ROW = re.compile(r"\bref(?:erence)?\b", re.IGNORECASE)
_DEGEN_LIST_MAX = 10


def _finite_float(value: Any):
    if value is None or str(value).strip().lower() in _NA_TOKENS:
        return None
    try:
        out = float(value)
    except (TypeError, ValueError):
        return None
    return out if out == out and abs(out) != float("inf") else None


_ABSENT_TOKENS = {"", "na", "nan", "null", "none"}
_TEST_NAME = re.compile(r"\btest\b", re.IGNORECASE)


def _bound_state(value: Any) -> str:
    """absent (blank/NA), finite, nonfinite (Inf) or malformed (not a number)."""
    if value is None:
        return "absent"
    text = str(value).strip().lower()
    if text in _ABSENT_TOKENS:
        return "absent"
    try:
        number = float(text)
    except ValueError:
        return "malformed"
    return "finite" if number == number and abs(number) != float("inf") else "nonfinite"


def _is_test_statistic_row(row: Dict[str, Any]) -> bool:
    """True for a hypothesis-test row: a named test, a P value and no interval at all.

    effect_type "other" alone is NOT enough: ordinary quantities such as a
    relative risk ratio, a delta AUC or a kappa also use it. A row is exempt
    from the "estimate with an NA CI" check only when ALL of these hold:
      * effect_type is "other";
      * test_name names a hypothesis test (the word "test", e.g. rcs-analysis's
        "Wald chi-square test" / "log-likelihood ratio test"; agreement rows
        carry an ENGINE name there, not a test name);
      * every interval bound is truly absent. A bound that is present but
        non-finite (Inf) or malformed is a defect, not an absence;
      * the P value is finite.
    """
    if str(row.get("effect_type", "")).strip().lower() != "other":
        return False
    if not _TEST_NAME.search(str(row.get("test_name") or "")):
        return False
    for key in ("ci_low", "ci_high", "lower", "upper"):
        if _bound_state(row.get(key)) != "absent":
            return False
    return _finite_float(row.get("p_value")) is not None


def _degenerate_estimates(rows: List[Dict[str, Any]],
                          results: Optional[Dict[str, Any]] = None
                          ) -> List[Dict[str, str]]:
    """Wrapper-level scan for estimates that cannot be real (blind-sim
    "Two wrapper-level guards worth adding"): a zero-width confidence interval,
    a point estimate sitting outside its own interval, or an estimate reported
    with an NA/non-finite CI. Catches the non-converged joint-frailty style
    result that no QC rule fires on.

    E15d: callers pass EVERY effect row (`_all_effect_rows`), not the
    20-row response slice; only the flagged list is capped (with a count line).
    `results` is the parsed results.json; a top-level (or one-level nested)
    `converged: false` is surfaced as its own entry."""
    flagged: List[Dict[str, str]] = []
    for row in rows:
        low = row.get("ci_low", row.get("lower"))
        high = row.get("ci_high", row.get("upper"))
        est = row.get("estimate")
        label = "%s / %s" % (row.get("analysis_id", "?"), row.get("term", "?"))
        est_f = _finite_float(est)
        low_f, high_f = _finite_float(low), _finite_float(high)
        if low_f is None or high_f is None:
            if _is_test_statistic_row(row):
                continue
            ident = " ".join(str(row.get(k, "")) for k in
                             ("term", "level", "stratum", "effect_type", "contrast", "notes"))
            if est_f is not None and not _REF_ROW.search(ident):
                flagged.append({"row": label,
                                "issue": "estimate %s reported with an NA CI" % est})
            continue
        if low_f == high_f:
            flagged.append({"row": label, "issue": "zero-width CI (%s)" % low})
            continue
        if est_f is None:
            continue
        if not (min(low_f, high_f) <= est_f <= max(low_f, high_f)):
            flagged.append({
                "row": label,
                "issue": "estimate %s lies outside its CI (%s to %s)" % (est, low, high),
            })
    if isinstance(results, dict):
        scopes = [("results.json", results)] + [
            ("results.json/" + str(k), v) for k, v in results.items() if isinstance(v, dict)
        ]
        for where, scope in scopes:
            conv = scope.get("converged")
            if conv is False or (isinstance(conv, str) and conv.strip().upper() in ("FALSE", "F", "NO")):
                flagged.append({"row": where, "issue": "converged: false"})
    if len(flagged) > _DEGEN_LIST_MAX:
        extra = len(flagged) - _DEGEN_LIST_MAX
        flagged = flagged[:_DEGEN_LIST_MAX]
        flagged.append({"row": "(more)", "issue": "%d further degenerate row(s) not listed" % extra})
    return flagged


# --- engine warnings ------------------------------------------------------
# The blind-user simulation's single highest-value recommendation: a
# non-converged engine's ONLY trace was a transient console line that no QC
# rule and no file recorded. Surface those lines next to the QC block.
_MS_CODE = re.compile(r"MS_[A-Z][A-Z0-9_]+")
_WARN_HINT = re.compile(
    r"converg|did not converge|NaN produced|Warning|numerically 0 or 1|"
    r"algorithm did not|singular|rank-deficient",
    re.IGNORECASE,
)
_BARE_WARN_HEADER = re.compile(r"^(In addition: )?Warning messages?:\s*$")


def _engine_warnings(stdout: str, stderr: str) -> List[str]:
    found: List[str] = []
    seen = set()

    def add(line: str) -> None:
        norm = re.sub(r"\s+", " ", line).strip()
        if not norm or norm in seen:
            return
        seen.add(norm)
        found.append(norm[:220])

    for stream in (stderr, stdout):
        lines = stream.split("\n")
        for idx, line in enumerate(lines):
            if not (_MS_CODE.search(line) or _WARN_HINT.search(line)):
                continue
            # "Warning message:" on its own says nothing; R puts the actual
            # warning on the following line(s).
            if _BARE_WARN_HEADER.match(line.strip()):
                taken = 0
                for nxt in lines[idx + 1:]:
                    if not nxt.strip():
                        break
                    add(nxt.strip())
                    taken += 1
                    if taken >= 3:
                        break
                continue
            add(line.strip())
    return found[:25]


def _engine_conditions(outdir: str) -> Optional[List[Dict[str, str]]]:
    """Read structured run conditions; None means no conditions file exists."""
    files, _errors = publication.safe_walk_under(outdir)
    paths = [(rel, full) for rel, full in files
             if rel.replace("\\", "/").lower().startswith("qc/")
             and rel.lower().endswith("_conditions.csv")]
    if not paths:
        return None
    required = {"seq", "time_utc", "module", "step_id", "analysis_id",
                "condition_class", "ms_code", "message", "call"}
    rows: List[Dict[str, str]] = []
    for _rel, full in sorted(paths):
        try:
            with open(publication._native_path(full), encoding="utf-8-sig", newline="") as fh:
                reader = csv.DictReader(fh)
                if not required.issubset(reader.fieldnames or []):
                    continue
                rows.extend(dict(row) for row in reader)
        except (OSError, csv.Error, UnicodeError):
            continue
    return rows


def _structured_warnings(warnings: List[str]) -> List[Dict[str, str]]:
    """Machine-readable companion to the legacy console-warning strings."""
    structured = []
    for message in warnings:
        match = re.search(r"\b(MS_[A-Z0-9_]+)\b", message)
        structured.append({
            "code": match.group(1) if match else "MS_ENGINE_WARNING",
            "message": str(message),
        })
    return structured


def _load_results(outdir: str) -> Dict[str, Any]:
    """Parsed (full, unsummarised) results.json, or {}."""
    candidates: List[str] = []
    files, errors = publication.safe_walk_under(outdir)
    for error in errors:
        log.warning("results scan safety evidence: %s", error)
    for rel, full in files:
            fname = os.path.basename(full)
            if not fname.lower().endswith(".json"):
                continue
            if rel.lower().endswith("_results.json") or rel.lower().startswith("results/"):
                candidates.append(full)
    if not candidates:
        return {}
    candidates.sort(key=lambda p: (p.count(os.sep), p))
    try:
        with io.open(candidates[0], encoding="utf-8") as fh:
            data = json.load(fh)
    except Exception as exc:                                   # noqa: BLE001
        log.warning("results parse failed: %s", exc)
        return {}
    return data if isinstance(data, dict) else {}


def _scan_results(outdir: str) -> Dict[str, Any]:
    data = _load_results(outdir)
    if not data:
        return {}
    out: Dict[str, Any] = {}
    for key, value in list(data.items())[:30]:
        if isinstance(value, str):
            out[key] = value[:160]
        elif isinstance(value, (int, float, bool)) or value is None:
            out[key] = value
        elif isinstance(value, list) and len(value) <= 6 and all(
            isinstance(v, (int, float, bool, str)) or v is None for v in value
        ):
            out[key] = value
        elif isinstance(value, list):
            out[key] = "<array[%d]>" % len(value)
        elif isinstance(value, dict):
            out[key] = "<object: %d keys>" % len(value)
    return out


def _tail(text: str, lines: int) -> str:
    parts = text.rstrip("\n").split("\n") if text.strip() else []
    return "\n".join(parts[-lines:])


def _dumps(obj: Any) -> str:
    return json.dumps(
        publication.json_safe(obj), ensure_ascii=True, indent=1, default=str,
        allow_nan=False,
    )


def _status_reason(manifest: Dict[str, Any]) -> str:
    """One line on why a run that exited 0 came back blocked or needs_input, and what to supply.

    The reasons live in the run's publication review on disk; the compact
    response would otherwise carry only the status word.
    """
    status = manifest.get("status")
    if manifest.get("exit_code", 0) != 0 or status not in ("blocked", "needs_input"):
        return ""
    try:
        with io.open(os.path.join(str(manifest.get("outdir") or ""), publication.REVIEW_REL),
                     encoding="utf-8") as fh:
            findings = json.load(fh).get("findings") or []
    except (OSError, ValueError, AttributeError):
        findings = []
    hits = [item for item in findings if isinstance(item, dict) and (
        item.get("blocking") if status == "blocked" else item.get("check_status") == "needs_input")]
    rules = list(dict.fromkeys(str(item.get("rule_id") or "?") for item in hits))
    if manifest.get("output_hash_errors"):
        rules.insert(0, "output files changed after the run wrote them")
    if not rules:
        return "%s: see %s in the run directory" % (status, publication.REVIEW_REL)
    fix = " ".join(dict.fromkeys(str(item.get("recommendation") or "").strip()
                                 for item in hits if item.get("recommendation")))
    said = "; ".join(dict.fromkeys("%s %s" % (item.get("rule_id") or "?", str(item.get("message") or "").strip())
                                   for item in hits))
    text = "%s by %s: %s %s" % (status, ", ".join(rules), fix, said)
    return re.sub(r"\s+", " ", text).strip()[:400]


def _fit_budget(manifest: Dict[str, Any]) -> str:
    """Shrink structurally and always return one complete JSON document."""
    serialization_warnings: List[Dict[str, str]] = []
    manifest = copy.deepcopy(publication.json_safe(manifest, serialization_warnings))
    if manifest.get("exit_code", 0) != 0:
        lines = [line.strip() for line in (manifest.get("stderr_tail") or "").splitlines()
                 if line.strip()]
        manifest["error"] = next((line for line in lines if re.search(r"MS_[A-Z][A-Z0-9_]+", line)),
                                 lines[-1] if lines else "")[:400]
    reason = _status_reason(manifest)
    if reason:
        manifest["status_reason"] = reason
    if serialization_warnings:
        existing = manifest.setdefault("serialization_warnings", [])
        existing.extend(serialization_warnings)
    text = _dumps(manifest)
    if len(text) <= MANIFEST_BUDGET:
        return text
    notes: List[str] = manifest.setdefault("notes", [])

    def shrink(label, fn):
        nonlocal text
        if len(text) <= MANIFEST_BUDGET:
            return
        fn()
        notes.append(label)
        text = _dumps(manifest)

    shrink("stderr_tail trimmed to 10 lines",
           lambda: manifest.__setitem__("stderr_tail",
                                        _tail(manifest.get("stderr_tail", ""), 10)))
    shrink("stdout_tail trimmed to 5 lines",
           lambda: manifest.__setitem__("stdout_tail",
                                        _tail(manifest.get("stdout_tail", ""), 5)))

    # New publication metadata must not evict legacy result/QC fields from the
    # compact response. The complete request, hashes and versions remain in
    # the on-disk PublicationManifest.
    def cut_heavy_publication_details():
        validation = manifest.get("effect_table_validation") or {}
        manifest["effect_table_validation"] = {
            "ok": validation.get("ok"),
            "canonical": validation.get("canonical", []),
            "invalid_named": validation.get("invalid_named", []),
            "errors": validation.get("errors", []),
        }
        manifest.pop("outputs", None)
        manifest.pop("inputs", None)
        manifest.pop("request", None)
        manifest.pop("software_versions", None)
        manifest.pop("qc", None)
        manifest.pop("engine_outputs", None)
        # These are v1 publication inventory/provenance additions. They are
        # deliberately removable before the legacy artifact/effect payload so
        # a large RCS run still has a useful MCP envelope under 8 KiB.
        # Keep the legacy shape internally consistent when the complete
        # inventory is omitted from a compact response.
        manifest["all_artifacts"] = {}
        manifest["all_artifact_count"] = 0
        manifest["total_artifact_count"] = 0
        manifest["publication_artifact_count"] = 0
        manifest["inventory_truncated"] = True
        for key in (
            "publication_review", "artifact_index",
            "results_outline", "value_map", "rules_version", "runtime",
            "validator", "finalizer", "rule_catalog_hashes",
            "literature_provenance", "structured_warnings", "serialization_warnings",
            "reviewer_decisions", "integrity_exclusions",
        ):
            manifest.pop(key, None)
    shrink("publication detail omitted from compact response; read publication_manifest",
           cut_heavy_publication_details)

    # After new publication-only detail is removed, the legacy shrink order is
    # unchanged; effect_table / engine_warnings / degenerate_estimates trim last.
    def cut_results():
        summary = manifest.get("results_summary") or {}
        manifest["results_summary"] = dict(list(summary.items())[:10])
    shrink("results_summary trimmed to 10 keys", cut_results)

    def drop_results():
        manifest["results_summary"] = {}
    shrink("results_summary dropped", drop_results)

    def cut_qc():
        qc = manifest.get("qc_triggered") or []
        manifest["qc_triggered"] = [
            {"id": h["id"], "severity": h["severity"], "message": h["message"][:80]}
            for h in qc[:8]
        ]
    shrink("qc_triggered trimmed to 8 rows / short messages", cut_qc)

    def cut_artifacts():
        arts = manifest.get("artifacts") or {}
        for group in list(arts):
            if len(arts[group]) > 8:
                extra = len(arts[group]) - 8
                arts[group] = arts[group][:8] + [
                    {"name": "... %d more" % extra, "bytes": 0}
                ]
    shrink("artifacts listing truncated per group", cut_artifacts)

    def cut_effect():
        rows = manifest.get("effect_table") or []
        manifest["effect_table"] = rows[:8]
    shrink("effect_table trimmed to 8 rows", cut_effect)

    def cut_warnings():
        manifest["engine_warnings"] = (manifest.get("engine_warnings") or [])[:6]
    shrink("engine_warnings trimmed to 6", cut_warnings)

    if len(text) <= MANIFEST_BUDGET:
        return text

    # The full manifest is already on disk. This bounded envelope uses only
    # fixed-size identifiers and short paths, so it cannot need raw slicing.
    compact = {
        "schema_version": manifest.get("schema_version", "medstat.publication-manifest.v1"),
        "run_id": str(manifest.get("run_id", ""))[:64],
        "status": manifest.get("status", "review_required"),
        "module": str(manifest.get("module", ""))[:160],
        "engine": manifest.get("engine"),
        "exit_code": manifest.get("exit_code"),
        "outdir": str(manifest.get("outdir", ""))[:2048],
        "publication_manifest": str(
            manifest.get("publication_manifest", publication.MANIFEST_REL)
        )[:512],
        "notes": ["compact response used; read the on-disk publication manifest"],
        "truncation": {"applied": True, "budget": MANIFEST_BUDGET},
    }
    for key in ("error", "status_reason"):
        if key in manifest:
            compact[key] = manifest[key]
    fields = ("analysis_id", "term", "level", "effect_type", "estimate", "ci_low",
              "ci_high", "p_value", "n_unweighted", "n_events")
    preview = [{key: row[key] for key in fields if key in row}
               for row in (manifest.get("effect_table") or [])[:8]]
    compact["effect_preview"] = preview
    compact["notes"].append("")
    while True:
        compact["notes"][-1] = (f"effect_preview: first {len(preview)} effect rows, "
                                "4 significant digits; full precision is in the run directory")
        text = _dumps(compact)
        if len(text) <= MANIFEST_BUDGET:
            return text
        if not preview:
            break
        preview.pop()
    emergency = {
        "run_id": str(manifest.get("run_id", ""))[:64],
        "status": manifest.get("status", "review_required"),
        "error": "response metadata exceeded the JSON budget; use run_id to read the manifest",
    }
    if "error" in manifest:
        emergency["error"] = manifest["error"]
    if "status_reason" in manifest:
        emergency["status_reason"] = manifest["status_reason"]
    return _dumps(emergency)


def _package_version(name: str) -> str:
    try:
        return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        return "unavailable"


def _sha256_bytes(value: bytes) -> str:
    return hashlib.sha256(value).hexdigest()


def _dirty_worktree_identity(module: Optional[str]) -> Optional[Dict[str, Any]]:
    """Create a replayable identity for a dirty code tree.

    The inventory is deliberately conservative: it covers the MCP entry and
    finalizer, the selected module's entire R script directory, and all shared
    R scripts (including ``effect_table.R`` behind the validator wrapper).
    Git's binary diff covers tracked changes while the untracked-content digest
    prevents a status-only identity from accepting a changed untracked script.
    """
    try:
        def git_bytes(args: List[str]) -> bytes:
            result = subprocess.run(
                ["git"] + args, cwd=SUITE, stdin=subprocess.DEVNULL,
                capture_output=True, timeout=30, check=False,
            )
            if result.returncode != 0:
                raise RuntimeError("git identity command failed")
            return result.stdout

        status = git_bytes(["status", "--porcelain=v1", "--untracked-files=normal", "-z"])
        diff = git_bytes(["diff", "--binary", "HEAD"])
        untracked_raw = git_bytes(["ls-files", "--others", "--exclude-standard", "-z"])
        untracked = []
        for raw in untracked_raw.split(b"\0"):
            if not raw:
                continue
            rel = raw.decode("utf-8", "surrogateescape").replace("\\", "/")
            path = os.path.join(SUITE, *rel.split("/"))
            if not os.path.isfile(path) or publication._is_link_or_reparse(path):
                raise RuntimeError("untracked identity path is not a regular file")
            untracked.append({"path": rel, "sha256": publication.sha256_file(path)})
        untracked.sort(key=lambda item: item["path"])

        paths = {
            os.path.join(SUITE, "mcp", "server.py"),
            os.path.join(SUITE, "mcp", "publication.py"),
            EFFECT_VALIDATOR,
            os.path.join(SKILLS_DIR, "_shared", "scripts", "effect_table.R"),
        }
        if module:
            entry = _entry_path(module)
            module_scripts = os.path.dirname(entry)
            for root, dirs, files in os.walk(module_scripts):
                dirs[:] = [name for name in dirs
                           if not publication._is_link_or_reparse(os.path.join(root, name))]
                for name in files:
                    if name.lower().endswith(".r"):
                        paths.add(os.path.join(root, name))
        shared_scripts = os.path.join(SKILLS_DIR, "_shared", "scripts")
        for root, dirs, files in os.walk(shared_scripts):
            dirs[:] = [name for name in dirs
                       if not publication._is_link_or_reparse(os.path.join(root, name))]
            for name in files:
                if name.lower().endswith(".r"):
                    paths.add(os.path.join(root, name))
        inventory = []
        for path in sorted(paths):
            if not os.path.isfile(path) or publication._is_link_or_reparse(path):
                raise RuntimeError("executed-code identity path is not a regular file")
            inventory.append({
                "path": os.path.relpath(path, SUITE).replace("\\", "/"),
                "sha256": publication.sha256_file(path),
            })
        inventory_json = json.dumps(inventory, sort_keys=True, separators=(",", ":")).encode("utf-8")
        untracked_json = json.dumps(untracked, sort_keys=True, separators=(",", ":")).encode("utf-8")
        digest_input = b"\0".join((status, diff, untracked_json, inventory_json))
        return {
            "status_sha256": _sha256_bytes(status),
            "diff_sha256": _sha256_bytes(diff),
            "untracked_sha256": _sha256_bytes(untracked_json),
            "code_inventory_sha256": _sha256_bytes(inventory_json),
            "worktree_sha256": _sha256_bytes(digest_input),
            "code_inventory": inventory,
        }
    except Exception:                                           # noqa: BLE001
        return None


def _software_versions(engine: str, module: Optional[str] = None) -> Dict[str, Any]:
    r_probe = (
        "cat('__MEDSTAT_R_VERSION__\\t', R.version.string, '\\n', sep=''); "
        "cat('__MEDSTAT_SESSION_BEGIN__\\n'); "
        "cat(capture.output(sessionInfo()), sep='\\n'); "
        "cat('\\n__MEDSTAT_SESSION_END__\\n'); "
        "ip <- installed.packages()[, c('Package', 'Version'), drop=FALSE]; "
        "for (i in seq_len(nrow(ip))) cat('__MEDSTAT_PACKAGE__\\t', ip[i,1], '\\t', ip[i,2], '\\n', sep='')"
    )
    probe_cmd = ([NATIVE_RSCRIPT, "-e", r_probe] if engine == "native" else
                 ["wsl", "-e", "docker", "run", "--rm", "medstat-r:latest", "Rscript", "-e", r_probe])
    if os.name != "nt" and engine == "container":
        probe_cmd = _build_cmd("-e", [r_probe], engine)
    r_version = "unknown"
    r_session_lines: List[str] = []
    r_packages: Dict[str, str] = {}
    try:
        result = subprocess.run(probe_cmd, stdin=subprocess.DEVNULL,
                                capture_output=True, text=True, encoding="utf-8", errors="replace",
                                timeout=60, check=False)
        in_session = False
        if result.returncode == 0:
            for line in result.stdout.splitlines():
                if line.startswith("__MEDSTAT_R_VERSION__\t"):
                    r_version = line.split("\t", 1)[1].strip() or "unknown"
                elif line == "__MEDSTAT_SESSION_BEGIN__":
                    in_session = True
                elif line == "__MEDSTAT_SESSION_END__":
                    in_session = False
                elif line.startswith("__MEDSTAT_PACKAGE__\t"):
                    parts = line.split("\t", 2)
                    if len(parts) == 3 and parts[1] and parts[2]:
                        r_packages[parts[1]] = parts[2]
                elif in_session:
                    r_session_lines.append(line)
    except Exception:                                           # noqa: BLE001
        pass
    image_id = None
    if engine == "container":
        try:
            if os.name == "nt":
                inspect_cmd = ["wsl", "-e", "docker", "image", "inspect", "medstat-r:latest", "--format", "{{.Id}}"]
            else:
                inspect_cmd = [os.environ.get("MEDSTAT_LINUX_DOCKER") or linux_runner.DEFAULT_DOCKER,
                               "image", "inspect", linux_runner.image(), "--format", "{{.Id}}"]
            result = subprocess.run(inspect_cmd,
                                    stdin=subprocess.DEVNULL, capture_output=True, text=True,
                                    timeout=10, check=False)
            candidate = result.stdout.strip()
            if result.returncode == 0 and re.fullmatch(r"sha256:[a-fA-F0-9]{64}", candidate):
                image_id = candidate
        except Exception:                                       # noqa: BLE001
            pass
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
    if not os.path.exists(os.path.join(SUITE, ".git")):      # nor to the commit of a repository around this folder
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
    return {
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


def _persist_final_manifest(manifest: Dict[str, Any]) -> None:
    path = publication.safe_join_under(manifest["outdir"], publication.MANIFEST_REL)
    publication.write_json(path, manifest)


def _refresh_legacy_artifacts(manifest: Dict[str, Any]) -> None:
    grouped, total = _scan_artifacts(manifest["outdir"], manifest.get("module"))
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


# --------------------------------------------------------------------------
# Tools
# --------------------------------------------------------------------------

@tool()
def medstat_list_modules() -> str:
    """List every medstat statistics module (name, one-line summary, entry script).

    Start here when you do not yet know which module covers a question. The
    routing knowledge itself lives in the medstat://router resource; this tool
    only enumerates what is installed.
    """
    rows = []
    for module, script in _modules().items():
        rows.append({
            "module": module,
            "summary": _summary(module),
            "entry": script,
        })
    return _dumps({"count": len(rows), "modules": rows})


@tool()
def medstat_describe(module: str) -> str:
    """Full documentation for one module: its SKILL.md, its `--help` (the
    authoritative flag contract for medstat_run), and its references/ files.

    Read this before calling medstat_run with flags you have not used before --
    medstat_run rejects any flag that does not appear in this `--help` text.
    """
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
                      "rest from %s or the medstat://skill/%s resource]"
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
        "# medstat module: %s\n"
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


@tool()
def medstat_run(module: str, args: Dict[str, Any], engine: str = DEFAULT_ENGINE,
                study_contract: Optional[Dict[str, Any]] = None) -> str:
    """Run one medstat module and return a compact JSON manifest of what it produced.

    args: {flag-name-without-dashes: value}. A bool True becomes a bare flag,
    False is omitted, a list is joined with commas, numbers/strings pass
    through. Flags are validated against the module's own `--help`; unknown
    flags are refused with the closest matches. Path values must resolve under
    the allowed roots. If `outdir` is not given, a fresh UUID directory is
    allocated under D:\\research\\medstat-runs. If `outdir` is given,
    it is treated as a parent: the actual UUID leaf is returned in `outdir`
    and the requested parent is returned in `requested_outdir`.

    engine: "native" (default here; the R installed on this computer) or
    "container" (a medstat-r Docker image you have built yourself).

    Runs synchronously, hard-killed at 25 minutes. The manifest carries
    exit_code, duration_s, outdir, artifacts grouped as tables/figures/draft/
    qc/provenance/other, the triggered QC rules, `engine_warnings` (MS_* codes
    and convergence/NaN warnings that exist only on the console -- ALWAYS read
    these), `effect_table` (the shared-schema estimate rows, the primary
    payload), `degenerate_estimates` (zero-width CIs or estimates outside their
    own CI -- if this is non-empty the numbers are not fit to report), an
    optional results-JSON summary, and stderr/stdout tails. Read individual
    files afterwards with medstat_read.

    study_contract: optional StudyContract v1 object. Omitting it preserves
    legacy execution and yields publication status `needs_input`; supplying an
    invalid contract is refused before R starts.
    """
    return _fit_budget(_execute_run(module, args, engine, study_contract))


def _execute_run(module: str, args: Optional[Dict[str, Any]], engine: str,
                 study_contract: Optional[Dict[str, Any]]) -> Dict[str, Any]:
    """The one run path: medstat_run and every analysis-scheme step use it.

    Returns the full (uncompacted) finalized manifest.
    """
    entry = _entry_path(module)
    args = dict(args or {})

    normalized_contract, contract_errors = publication.normalize_study_contract(
        study_contract
    )
    if contract_errors:
        raise ValueError(
            "MS_CONTRACT_INVALID: StudyContract v1 failed validation: "
            + "; ".join(contract_errors[:10])
        )

    request_args = copy.deepcopy(args)
    requested_arg = args.pop("outdir", None)
    # E15c: validate engine selection and route availability FIRST. Flag
    # validation spawns R for `--help`; with a bad `engine` that spawn either
    # wastes a run or dies with an unrelated OSError. _build_cmd is
    # deterministic for an empty argv.
    _build_cmd(entry, [], engine)
    # Validate flags and path-like inputs before allocating a persistent UUID
    # directory, so rejected requests cannot leave empty run leaves behind.
    pre_argv = _to_argv(module, args, cwd=WORKSPACE)
    if requested_arg is not None:
        _guard_path(str(requested_arg), "--outdir", WORKSPACE)
    _linux_preflight(engine, os.path.abspath(str(requested_arg)) if requested_arg is not None
                     else os.path.join(RUNS_ROOT, module), pre_argv)
    run_id, outdir, requested_outdir = _allocate_run_directory(
        module, None if requested_arg is None else str(requested_arg)
    )

    argv = _to_argv(module, args, cwd=outdir)
    argv.extend(["--outdir", outdir])

    cmd = _build_cmd(entry, argv, engine)
    log.info("run module=%s engine=%s outdir=%s", module, engine, outdir)
    rc, out, err, dur, timed_out = _exec(cmd, cwd=outdir, timeout=RUN_TIMEOUT_S + (30 if os.name != "nt" else 0))

    grouped, total = _scan_artifacts(outdir, module)
    et_rows, et_sources, et_kind = _scan_effect_tables(outdir)
    effect_validation = _validate_effect_tables(outdir, engine)
    degenerate = _degenerate_estimates(_all_effect_rows(outdir), _load_results(outdir))
    conditions = _engine_conditions(outdir)
    warnings = ([row.get("message", "") for row in conditions if row.get("message")]
                if conditions is not None else _engine_warnings(out, err))
    warnings_source = "file" if conditions is not None else "console_fallback"

    notes: List[str] = []
    notes.append("UUID run directory allocated by the shell")
    if requested_outdir:
        notes.append("args.outdir was treated as a parent directory")
    if timed_out:
        notes.append("KILLED after the %d s timeout" % RUN_TIMEOUT_S)
    if rc != 0:
        notes.append("non-zero exit: read stderr_tail, then medstat_read the qc files")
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
        "command": "Rscript " + os.path.basename(entry) + " " + " ".join(argv),
        "command_argv": ["Rscript", os.path.basename(entry)] + argv,
        "artifact_count": total,
        "engine_artifact_count": total,
        "artifacts": grouped,
        "qc_triggered": _scan_qc(outdir),
        "engine_warnings": warnings,
        "engine_warnings_source": warnings_source,
        "structured_warnings": conditions if conditions is not None else _structured_warnings(warnings),
        "effect_table": et_rows,
        "effect_table_sources": et_sources,
        "effect_table_schema": et_kind,
        "degenerate_estimates": degenerate,
        "results_summary": _scan_results(outdir),
        "stderr_tail": _tail(err, 40),
        "stdout_tail": _tail(out, 20),
        "timed_out": timed_out,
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
        software_versions=_software_versions(engine, module),
        input_base=outdir,
        allowed_input_roots=ALLOWED_ROOTS,
        write_manifest=False,
    )
    _refresh_legacy_artifacts(manifest)
    publication.commit_manifest_and_registry(RUN_REGISTRY, manifest)
    return manifest


@tool()
def medstat_validate_publication(run_id: Optional[str] = None,
                                 outdir: Optional[str] = None,
                                 reviewer_decisions: Optional[Dict[str, Any]] = None) -> str:
    """Run publication validation for an existing medstat run.

    Provide exactly one of run_id or outdir. A run_id is resolved through the
    persistent UUID registry. An output directory without a prior publication
    manifest is still reviewable, but its module may be reported as `unknown`.
    The tool updates the five standard publication/provenance artifacts and
    returns the same compact JSON manifest envelope as medstat_run.
    """
    return _fit_budget(_validate_publication(run_id, outdir, reviewer_decisions))


def _validate_publication(run_id: Optional[str], outdir: Optional[str],
                          reviewer_decisions: Optional[Dict[str, Any]],
                          manifest_extra: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
    """Finalize publication artifacts for an existing run; returns the full manifest.

    manifest_extra: extra top-level manifest members (the advisory LLM review
    reference). They are merged before finalization, which recomputes the
    status and every hash exactly as for any other validation; estimates and
    reviewer decisions are untouched.
    """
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
        requested_source = None
    else:
        requested_source = str(outdir)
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
            uuid.uuid5(uuid.NAMESPACE_URL, "medstat:" + os.path.normcase(target))
        )
        module = _infer_module_from_outdir(target)
        engine = "native" if os.path.isfile(NATIVE_RSCRIPT) else "container"
        study_contract = None
        grouped, total = _scan_artifacts(target, module)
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
            "engine_warnings_source": "file" if _engine_conditions(target) is not None else "console_fallback",
            "structured_warnings": [],
            "effect_table": [],
            "effect_table_sources": [],
            "effect_table_schema": "none",
            "degenerate_estimates": [],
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
    effect_validation = _validate_effect_tables(target, validation_engine)
    et_rows, et_sources, et_kind = _scan_effect_tables(target)
    manifest["effect_table"] = et_rows
    manifest["effect_table_sources"] = et_sources
    manifest["effect_table_schema"] = et_kind
    manifest["degenerate_estimates"] = _degenerate_estimates(
        _all_effect_rows(target), _load_results(target))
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
    if manifest_extra:
        manifest.update(copy.deepcopy(manifest_extra))
    manifest = publication.finalize_run(
        manifest,
        study_contract=study_contract,
        effect_validation=effect_validation,
        software_versions=_software_versions(validation_engine, module),
        input_base=target,
        allowed_input_roots=ALLOWED_ROOTS,
        write_manifest=False,
    )
    _refresh_legacy_artifacts(manifest)
    publication.commit_manifest_and_registry(
        RUN_REGISTRY, manifest, expected_previous_digest=verified_registry_digest
    )
    return manifest


# --------------------------------------------------------------------------
# Analysis schemes (WP-I1): a declarative, frozen list of module steps handed
# in by an upstream planner. A scheme owns no estimator: every step is run by
# the same _execute_run() path as medstat_run (same argument validation, path
# guards, manifest, publication review). No network access.
# --------------------------------------------------------------------------

SCHEME_VERSION = "medstat.analysis-scheme.v1"
SCHEME_MANIFEST_VERSION = "medstat.scheme-manifest.v1"
SCHEME_MANIFEST_NAME = "scheme_manifest.json"
_NON_ESTIMABLE_CODES = ("MS_NON_ESTIMABLE", "MS_NOT_ESTIMABLE")


class SchemeRefusal(ValueError):
    """Typed refusal raised before any step runs; message starts with `code`."""

    def __init__(self, code: str, message: str):
        super().__init__("%s: %s" % (code, message))
        self.code = code


def scheme_frozen_hash(scheme: Dict[str, Any]) -> str:
    """SHA-256 of the canonical JSON of `scheme` without its frozen_hash member."""
    body = {key: value for key, value in scheme.items() if key != "frozen_hash"}
    canonical = json.dumps(body, sort_keys=True, separators=(",", ":"),
                           ensure_ascii=False, allow_nan=False)
    return _sha256_bytes(canonical.encode("utf-8"))


def _scheme_engine_head() -> str:
    """Commit identity, or a deterministic code-tree identity for archives."""
    try:
        result = subprocess.run(["git", "rev-parse", "HEAD"], cwd=SUITE,
                                stdin=subprocess.DEVNULL, capture_output=True,
                                text=True, timeout=10, check=False)
        if (os.path.exists(os.path.join(SUITE, ".git")) and result.returncode == 0
                and re.fullmatch(r"[a-fA-F0-9]{40}", result.stdout.strip())):
            return result.stdout.strip().lower()
    except (OSError, subprocess.SubprocessError):
        pass
    if os.path.exists(os.path.join(SUITE, ".git")):
        raise SchemeRefusal("MS_SCHEME_IDENTITY_UNAVAILABLE", "cannot read engine commit")
    inventory = []
    for tree in ("skills", "mcp"):
        for path in sorted((Path(SUITE) / tree).rglob("*")):
            if path.is_file() and not any(p in {"__pycache__", ".pytest_cache"} for p in path.parts) and path.suffix != ".pyc":
                inventory.append([path.relative_to(SUITE).as_posix(), publication.sha256_file(str(path))])
    return "sha256:" + _sha256_bytes(json.dumps(inventory, separators=(",", ":")).encode("utf-8"))


def _scheme_execution_identity(frozen_hash: str) -> Dict[str, Any]:
    identity = {"frozen_hash": frozen_hash, "engine_head": _scheme_engine_head(),
                "image": linux_runner.image(), "publication_version": publication.MANIFEST_VERSION}
    identity["execution_hash"] = _sha256_bytes(json.dumps(identity, sort_keys=True, separators=(",", ":")).encode("utf-8"))
    return identity


def _scheme_dir(frozen_hash: str, identity: Optional[Dict[str, Any]] = None) -> str:
    # Spec-only directories from previous engines remain untouched.
    identity = identity or _scheme_execution_identity(frozen_hash)
    return os.path.join(RUNS_ROOT, "schemes", identity["execution_hash"][:16])


def _bind_scheme_identity(directory: str, frozen_hash: str,
                          execution_identity: Dict[str, Any]) -> None:
    """Called under the scheme lock, including force and idempotent returns."""
    identity = os.path.join(directory, "scheme_identity.json")
    known = []
    for name in ("scheme_identity.json", SCHEME_MANIFEST_NAME, "scheme.json"):
        path = os.path.join(directory, name)
        if os.path.isfile(path):
            try:
                with io.open(path, encoding="utf-8") as stream:
                    stored = json.load(stream)
                    value = stored.get("frozen_hash")
                    if name != "scheme.json" and any(stored.get(k) != v for k, v in execution_identity.items()):
                        raise SchemeRefusal("MS_SCHEME_HASH_COLLISION", "directory belongs to a different engine identity")
            except (ValueError, OSError, AttributeError) as exc:
                raise SchemeRefusal("MS_SCHEME_HASH_COLLISION", "unreadable scheme identity") from exc
            if value != frozen_hash:
                raise SchemeRefusal("MS_SCHEME_HASH_COLLISION", "directory belongs to a different complete scheme hash")
            known.append(value)
    if not known and any(name != SCHEME_LOCK_NAME for name in os.listdir(directory)):
        raise SchemeRefusal("MS_SCHEME_HASH_COLLISION", "existing directory has no verifiable complete scheme identity")
    if not os.path.isfile(identity):
        publication.write_json(identity, execution_identity)


def _scheme_stderr_tail(stderr: str) -> str:
    """Bounded diagnostic tail, never copy arbitrary console data into schemes.

    Engine output may echo participant values, paths or credentials. Retain
    stable MS_* reason codes and fixed R severity markers, suppress the rest.
    Detailed local run stderr remains available for authorized investigation.
    """
    # Only fixed public reason codes survive; an identifier merely shaped like
    # MS_* is still untrusted console data.
    allowed = {"MS_UNSUPPORTED_OPTION", "MS_INVALID_PARAMETER", "MS_INVALID_INPUT",
               "MS_INVALID_SPEC", "MS_INVALID_VAR_META", "MS_MISSING_COLUMNS",
               "MS_MISSING_DEPENDENCY", "MS_MISSING_FILE", "MS_MISSING_PACKAGE",
               "MS_FILE_NOT_FOUND", "MS_EMPTY_DATA", "MS_COMPUTE_FAILED",
               "MS_NON_ESTIMABLE", "MS_NOT_ESTIMABLE", "MS_SCHEMA_INVALID",
               "MS_SCHEMA_MISMATCH", "MS_CONTENT_GATE_UNAVAILABLE",
               "MS_QC_OVERRIDE_UNSUPPORTED", "MS_MI_INVALID", "MS_RENDER_INVALID_INPUT"}
    lines = []
    for line in str(stderr or "").splitlines()[-20:]:
        codes = [code for code in dict.fromkeys(re.findall(r"\bMS_[A-Z][A-Z0-9_]{1,79}\b", line)) if code in allowed]
        if codes:
            lines.append("; ".join(codes) + ": [diagnostic details redacted]")
        elif line.strip() in {"Execution halted", "Warning message:", "Warning messages:"}:
            lines.append(line.strip())
        elif line.strip():
            marker = "Error" if line.lstrip().startswith("Error") else "Console"
            lines.append(marker + ": [diagnostic details redacted]")
    return "\n".join(lines)[-2000:]


def _step_status(manifest: Dict[str, Any]) -> str:
    """completed / failed / non_estimable from a finished step manifest."""
    if manifest.get("timed_out") or manifest.get("exit_code") != 0:
        return "failed"
    text = " ".join(str(item) for item in (manifest.get("engine_warnings") or []))
    text += " " + " ".join(str(item.get("code", "")) + " " + str(item.get("message", ""))
                           for item in (manifest.get("structured_warnings") or [])
                           if isinstance(item, dict))
    summary = manifest.get("results_summary") or {}
    if any(code in text for code in _NON_ESTIMABLE_CODES) or summary.get("estimable") is False:
        return "non_estimable"
    return "completed"


def aggregate_scheme_status(steps: List[Dict[str, Any]]) -> str:
    """completed | completed_with_failures | failed | non_estimable.

    failed: a required step failed (later steps are skipped).
    non_estimable: no required step failed, but a required step reported a
        non-estimable result (passed through unchanged, never coerced).
    completed_with_failures: only non-required steps failed or were
        non-estimable.
    """
    if any(s["status"] == "failed" and s["required"] for s in steps):
        return "failed"
    if any(s["status"] == "non_estimable" and s["required"] for s in steps):
        return "non_estimable"
    if any(s["status"] in ("failed", "non_estimable") for s in steps):
        return "completed_with_failures"
    return "completed"


def _validate_scheme(scheme: Any) -> Dict[str, Any]:
    """Structure, hash and contract checks. Raises SchemeRefusal; returns the data record."""
    if not isinstance(scheme, dict):
        raise SchemeRefusal("MS_SCHEME_INVALID", "scheme must be an object")
    errors = publication.validate_instance(scheme, "analysis_scheme")
    if errors:
        raise SchemeRefusal("MS_SCHEME_INVALID", "; ".join(errors[:10]))
    if scheme.get("schema_version") != SCHEME_VERSION:
        raise SchemeRefusal("MS_SCHEME_INVALID", "schema_version must be " + SCHEME_VERSION)
    expected = scheme_frozen_hash(scheme)
    if str(scheme["frozen_hash"]).lower() != expected:
        raise SchemeRefusal(
            "MS_SCHEME_HASH_MISMATCH",
            "frozen_hash does not match the canonical SHA-256 of the scheme (computed %s)" % expected)
    seen = set()
    for step in scheme["steps"]:
        if step["step_id"] in seen:
            raise SchemeRefusal("MS_SCHEME_INVALID", "duplicate step_id " + step["step_id"])
        seen.add(step["step_id"])
        if step["module"] not in _modules():
            raise SchemeRefusal("MS_SCHEME_INVALID",
                                "step %s: unknown module %r" % (step["step_id"], step["module"]))
        if "outdir" in step["args"]:
            raise SchemeRefusal("MS_SCHEME_INVALID",
                                "step %s: args.outdir is owned by the scheme runner" % step["step_id"])
    _contract, contract_errors = publication.normalize_study_contract(scheme["study_contract"])
    if contract_errors:
        raise SchemeRefusal("MS_CONTRACT_INVALID",
                            "StudyContract v1 failed validation: " + "; ".join(contract_errors[:10]))
    return scheme["data"]


def _verify_scheme_data(data: Dict[str, Any]) -> str:
    path = os.path.abspath(str(data["path"]))
    try:
        _guard_path(path, "data.path", WORKSPACE)
    except ValueError as exc:
        raise SchemeRefusal("MS_SCHEME_DATA_REFUSED", str(exc)) from exc
    if not os.path.isfile(path):
        raise SchemeRefusal("MS_SCHEME_DATA_MISSING", "data file not found: " + path)
    actual = publication.sha256_file(path)
    if actual.lower() != str(data["sha256"]).lower():
        raise SchemeRefusal(
            "MS_SCHEME_DATA_MISMATCH",
            "sha256 of %s is %s, the scheme froze %s" % (path, actual, str(data["sha256"]).lower()))
    return path


SCHEME_LOCK_TIMEOUT_S = 3600.0      # a second caller waits for a running scheme, then returns its manifest
REVIEW_LOCK_TIMEOUT_S = 300.0
SCHEME_LOCK_NAME = ".scheme.lock"


def _scheme_lock_path(scheme_dir: str) -> str:
    return os.path.join(scheme_dir, SCHEME_LOCK_NAME)


def _snapshot_scheme_data(scheme_dir: str, source_path: str, frozen_sha: str) -> str:
    """Copy the frozen dataset into the scheme directory and verify the COPY.

    Every step reads the snapshot, so the bytes that were hashed are the bytes
    that are analysed (no check-then-use gap on the source file).
    """
    data_dir = os.path.join(scheme_dir, "data")
    os.makedirs(data_dir, exist_ok=True)
    target = os.path.join(data_dir, os.path.basename(source_path))
    _guard_path(target, "data snapshot", WORKSPACE)
    if os.path.exists(target):
        try:
            os.chmod(target, 0o644)
        except OSError:
            pass
    partial = target + ".partial"
    shutil.copyfile(source_path, partial)
    actual = publication.sha256_file(partial)
    if actual.lower() != frozen_sha:
        os.remove(partial)
        raise SchemeRefusal(
            "MS_SCHEME_DATA_MISMATCH",
            "the dataset changed while it was being snapshotted (copy sha256 %s, frozen %s)" % (actual, frozen_sha))
    os.replace(partial, target)
    try:
        os.chmod(target, 0o444)
    except OSError:
        pass
    return target


def _same_path(left: str, right: str) -> bool:
    return os.path.normcase(os.path.realpath(os.path.abspath(str(left)))) == \
        os.path.normcase(os.path.realpath(os.path.abspath(str(right))))


def _scheme_step_args(step: Dict[str, Any], source_path: str, snapshot_path: str) -> Dict[str, Any]:
    args = copy.deepcopy(step["args"])
    if args.get("data") not in (None, ""):
        if not (_same_path(args["data"], source_path) or _same_path(args["data"], snapshot_path)):
            raise SchemeRefusal(
                "MS_SCHEME_INVALID",
                "step %s: args.data differs from the frozen data.path; a scheme freezes one dataset"
                % step["step_id"])
        args["data"] = snapshot_path
    elif step["module"] != "sample-size" and "data" in _flags(step["module"]):
        # sample-size advertises --data solely to produce a precise unsupported
        # option refusal. Design-only steps must not acquire participant input.
        args["data"] = snapshot_path
    return args


def _verify_step_input(result: Dict[str, Any], step_args: Dict[str, Any], snapshot_path: str,
                       frozen_sha: str) -> Optional[str]:
    """None when the step consumed the frozen bytes; otherwise the reason it did not."""
    if "data" not in step_args:
        return None
    if publication.sha256_file(snapshot_path).lower() != frozen_sha:
        return "the data snapshot changed during the step (sha256 differs from the frozen value)"
    records = [r for r in (result.get("inputs") or [])
               if isinstance(r, dict) and r.get("path") and _same_path(r["path"], snapshot_path)]
    if not records:
        return "the step manifest records no input hash for the frozen data snapshot"
    if any(str(r.get("sha256", "")).lower() != frozen_sha for r in records):
        return "the step manifest's input sha256 differs from the frozen value"
    return None


def run_scheme(scheme: Dict[str, Any], engine: str = DEFAULT_ENGINE,
               force: bool = False) -> Dict[str, Any]:
    """Run a frozen analysis scheme; return its scheme manifest (a dict).

    A cross-process file lock (shared with the review attachment) serialises
    everything that writes the scheme directory.
    """
    data_record = _validate_scheme(scheme)
    frozen = str(scheme["frozen_hash"]).lower()
    execution_identity = _scheme_execution_identity(frozen)
    scheme_dir = _scheme_dir(frozen, execution_identity)
    _linux_preflight(engine, scheme_dir)
    _guard_path(scheme_dir, "scheme directory", WORKSPACE)
    os.makedirs(scheme_dir, exist_ok=True)
    manifest_path = os.path.join(scheme_dir, SCHEME_MANIFEST_NAME)
    with file_lock.file_lock(_scheme_lock_path(scheme_dir), timeout=SCHEME_LOCK_TIMEOUT_S):
        _bind_scheme_identity(scheme_dir, frozen, execution_identity)
        if os.path.isfile(manifest_path) and not force:
            with io.open(manifest_path, encoding="utf-8") as fh:
                existing = json.load(fh)
            existing["idempotent_return"] = True
            existing["reused_from"] = manifest_path
            publication.write_json(manifest_path, existing)
            return existing
        source_path = _verify_scheme_data(data_record)
        frozen_sha = str(data_record["sha256"]).lower()
        snapshot_path = _snapshot_scheme_data(scheme_dir, source_path, frozen_sha)
        contract, _errors = publication.normalize_study_contract(scheme["study_contract"])
        # Pre-validate every step exactly as medstat_run does, before running any.
        _build_cmd(_entry_path(scheme["steps"][0]["module"]), [], engine)
        prepared = []
        for step in scheme["steps"]:
            args = _scheme_step_args(step, source_path, snapshot_path)
            try:
                pre_argv = _to_argv(step["module"], args, cwd=WORKSPACE)
                _linux_preflight(engine, None, pre_argv)
            except ValueError as exc:
                raise SchemeRefusal("MS_SCHEME_INVALID", "step %s: %s" % (step["step_id"], exc)) from exc
            prepared.append(args)
        if os.path.isfile(manifest_path):          # force=True: keep the superseded record
            stamp = _dt.datetime.now(_dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
            os.replace(manifest_path,
                       os.path.join(scheme_dir, "scheme_manifest.superseded-%s.json" % stamp))
        publication.write_json(os.path.join(scheme_dir, "scheme.json"), scheme)
        started = _dt.datetime.now(_dt.timezone.utc).isoformat().replace("+00:00", "Z")
        records: List[Dict[str, Any]] = []
        halted = False
        integrity_failure = False
        for step, args in zip(scheme["steps"], prepared):
            record: Dict[str, Any] = {
                "step_id": step["step_id"], "module": step["module"],
                "required": bool(step["required"]), "purpose": step.get("purpose"),
                "status": "skipped", "run_id": None, "outdir": None, "exit_code": None,
                "publication_status": None, "manifest_path": None, "manifest_sha256": None,
                "input_verified": None, "error": None, "stderr_tail": "", "stderr_redacted": True,
            }
            if halted:
                record["error"] = "skipped: an earlier step failed a required or integrity check"
                records.append(record)
                continue
            step_args = dict(args)
            step_args["outdir"] = os.path.join(scheme_dir, "steps", step["step_id"])
            try:
                result = _execute_run(step["module"], step_args, engine, contract)
                record.update({
                    "status": _step_status(result), "run_id": result.get("run_id"),
                    "outdir": result.get("outdir"), "exit_code": result.get("exit_code"),
                    "publication_status": result.get("status"),
                })
                pm = os.path.join(str(result.get("outdir")), *publication.MANIFEST_REL.split("/"))
                if os.path.isfile(pm):
                    record["manifest_path"] = pm
                    record["manifest_sha256"] = publication.sha256_file(pm)
                if record["status"] == "failed":
                    record["stderr_tail"] = _scheme_stderr_tail(result.get("stderr_tail", ""))
                    record["error"] = "engine exit_code=%s timed_out=%s" % (
                        result.get("exit_code"), result.get("timed_out"))
                problem = _verify_step_input(result, args, snapshot_path, frozen_sha)
                record["input_verified"] = None if "data" not in args else problem is None
                if problem:
                    record["status"] = "failed"
                    record["integrity_error"] = problem
                    record["error"] = "input integrity: " + problem
                    integrity_failure = True
            except Exception as exc:                              # noqa: BLE001
                record["status"] = "failed"
                record["error"] = "%s: %s" % (type(exc).__name__, exc)
            records.append(record)
            if (record["status"] == "failed" and record["required"]) or integrity_failure:
                halted = True
        manifest = {
            **execution_identity,
            "schema_version": SCHEME_MANIFEST_VERSION,
            "scheme_id": scheme["scheme_id"],
            "frozen_hash": frozen,
            "status": "failed" if integrity_failure else aggregate_scheme_status(records),
            "integrity_failure": integrity_failure,
            "engine": engine,
            "started_utc": started,
            "finished_utc": _dt.datetime.now(_dt.timezone.utc).isoformat().replace("+00:00", "Z"),
            "scheme_dir": scheme_dir,
            "data": {"path": source_path, "source_path": source_path, "snapshot_path": snapshot_path,
                     "sha256": frozen_sha, "verified": True, "snapshot_verified": True},
            "steps": records,
            "step_counts": {name: sum(1 for r in records if r["status"] == name)
                            for name in ("completed", "failed", "non_estimable", "skipped")},
            "provenance": scheme.get("provenance"),
            "forced": bool(force),
        }
        publication.write_json(manifest_path, manifest)
        return manifest


@tool()
def medstat_run_scheme(scheme: Dict[str, Any], engine: str = DEFAULT_ENGINE,
                       force: bool = False) -> str:
    """Run a frozen analysis scheme (analysis_scheme.v1) and return its scheme manifest.

    The scheme declares a StudyContract v1, one dataset (path + sha256), and an
    ordered list of module steps {step_id, module, args, required, purpose}.
    Before anything runs, frozen_hash (SHA-256 of the canonical JSON of the
    scheme without frozen_hash) and the data file's sha256 are verified; a
    mismatch is a typed refusal (MS_SCHEME_HASH_MISMATCH / MS_SCHEME_DATA_MISMATCH).
    Every step then goes through the same validation, guards, manifest and
    publication review as medstat_run. Steps run sequentially; a failed required
    step skips the rest. Aggregate status: completed, completed_with_failures
    (only non-required steps failed), failed (a required step failed) or
    non_estimable (passed through from a required step). The manifest is written
    to <runs root>/schemes/<first 16 execution-identity hash characters>/scheme_manifest.json.
    The complete frozen_hash remains in the identity/manifest and collisions refuse. A repeat call with
    the same frozen_hash returns that manifest unchanged unless force=true.
    No network access; no reviewer is invoked.
    """
    return _dumps(run_scheme(scheme, engine=engine, force=force))


# --------------------------------------------------------------------------
# Advisory LLM review (WP-I3). Outside medstat_run / medstat_run_scheme: those
# never import or call the reviewer. The review never edits estimates,
# reviewer_decisions or human statuses; it only adds a separate artifact and an
# `llm_review` reference to the manifest.
# --------------------------------------------------------------------------

_HEX64 = re.compile(r"^[0-9a-f]{64}$")


def _resolve_scheme_dir(scheme_id: str) -> str:
    """A frozen_hash (64 hex) or a scheme_id (newest matching scheme manifest)."""
    root = os.path.join(RUNS_ROOT, "schemes")
    text = str(scheme_id).strip().lower()
    matches = []
    if os.path.isdir(root):
        for name in os.listdir(root):
            candidate = os.path.join(root, name, SCHEME_MANIFEST_NAME)
            if not (re.fullmatch(r"[0-9a-f]{16}|[0-9a-f]{64}", name) and os.path.isfile(candidate)):
                continue
            try:
                with io.open(candidate, encoding="utf-8") as fh:
                    manifest = json.load(fh)
                    if (manifest.get("frozen_hash") == text or manifest.get("execution_hash") == text
                            if _HEX64.match(text) else manifest.get("scheme_id") == scheme_id):
                        matches.append((os.path.getmtime(candidate), os.path.join(root, name)))
            except (OSError, ValueError):
                continue
    if not matches:
        raise review_slot.ReviewRefusal("MS_REVIEW_TARGET_MISSING", "no scheme with scheme_id %r" % scheme_id)
    return sorted(matches)[-1][1]


def review_run(run_id: str, backend: Optional[str] = None, dry_run: bool = False) -> Dict[str, Any]:
    try:
        normalized = str(uuid.UUID(str(run_id)))
    except ValueError as exc:
        raise ValueError("invalid run_id UUID: %s" % run_id) from exc
    record = publication.lookup_registry(RUN_REGISTRY, normalized)
    target = os.path.realpath(os.path.abspath(str(record["outdir"])))
    _guard_path(target, "outdir", WORKSPACE)
    manifest = publication.read_publication_manifest(target)
    if not manifest:
        raise review_slot.ReviewRefusal("MS_REVIEW_TARGET_MISSING", "run %s has no publication manifest" % normalized)
    section = review_slot.build_run_section(target, label=None)
    contract = (manifest.get("request") or {}).get("study_contract")
    result = review_slot.run_review(target, [section], kind="run", study_contract=contract,
                                    backend=backend, dry_run=dry_run)
    result["run_id"] = normalized
    result["outdir"] = target
    if result.get("reference") is not None:
        try:
            _validate_publication(normalized, None, None, manifest_extra={"llm_review": result["reference"]})
            result["manifest_update"] = {"ok": True}
        except Exception as exc:                                  # noqa: BLE001
            result["manifest_update"] = {"ok": False, "error": "%s: %s" % (type(exc).__name__, exc)}
    return result


def _scheme_generation(manifest_path: str) -> Tuple[str, Dict[str, Any]]:
    """(digest of the scheme manifest without its llm_review member, the manifest).

    The digest identifies one scheme run ("generation"): a forced rerun writes a
    new manifest and therefore a new digest, whereas attaching a review does not
    change it.
    """
    with io.open(manifest_path, encoding="utf-8") as fh:
        manifest = json.load(fh)
    body = {k: v for k, v in manifest.items() if k != "llm_review"}
    canonical = json.dumps(body, sort_keys=True, separators=(",", ":"), ensure_ascii=False)
    return _sha256_bytes(canonical.encode("utf-8")), manifest


def review_scheme(scheme_id: str, backend: Optional[str] = None, dry_run: bool = False) -> Dict[str, Any]:
    """Review every step of a scheme.

    The (possibly slow) review runs in a staging directory outside the scheme
    directory and is bound to the generation digest read at its start. Under
    the scheme's file lock (the one the runner takes) the digest is re-read; if
    the scheme was rerun meanwhile the result is archived under
    stale_reviews/ and nothing in the live scheme directory is touched,
    otherwise the review files are moved into review/ and ONLY the llm_review
    member of the freshly re-read manifest is replaced.
    """
    scheme_dir = _resolve_scheme_dir(scheme_id)
    _guard_path(scheme_dir, "scheme directory", WORKSPACE)
    manifest_path = os.path.join(scheme_dir, SCHEME_MANIFEST_NAME)
    generation, scheme_manifest = _scheme_generation(manifest_path)
    contract = None
    scheme_json = os.path.join(scheme_dir, "scheme.json")
    if os.path.isfile(scheme_json):
        with io.open(scheme_json, encoding="utf-8") as fh:
            contract = json.load(fh).get("study_contract")
    sections, step_rows = [], []
    for record in scheme_manifest.get("steps", []):
        step_rows.append({k: record.get(k) for k in ("step_id", "module", "required", "purpose", "status")})
        outdir = record.get("outdir")
        if outdir and os.path.isdir(str(outdir)):
            _guard_path(str(outdir), "step outdir", WORKSPACE)
            sections.append(review_slot.build_run_section(os.path.realpath(str(outdir)), label=record.get("step_id")))
    if not sections:
        raise review_slot.ReviewRefusal("MS_REVIEW_TARGET_MISSING", "the scheme has no finished step to review")
    scheme_info = {"scheme_id": scheme_manifest.get("scheme_id"), "frozen_hash": scheme_manifest.get("frozen_hash"),
                   "status": scheme_manifest.get("status"), "steps": step_rows}
    with tempfile.TemporaryDirectory(prefix="medstat-review-stage-") as stage:
        result = review_slot.run_review(stage, sections, kind="scheme", study_contract=contract,
                                        scheme=scheme_info, backend=backend, dry_run=dry_run)
        result["scheme_id"] = scheme_manifest.get("scheme_id")
        result["frozen_hash"] = scheme_manifest.get("frozen_hash")
        result["scheme_dir"] = scheme_dir
        result["scheme_generation_sha256"] = generation
        staged = os.path.join(stage, "review")
        with file_lock.file_lock(_scheme_lock_path(scheme_dir), timeout=REVIEW_LOCK_TIMEOUT_S):
            current, manifest_now = _scheme_generation(manifest_path)
            if current != generation:
                archive = os.path.join(scheme_dir, "stale_reviews", str(result.get("review_id")))
                shutil.copytree(staged, archive, dirs_exist_ok=True)
                result["status_before_archive"] = result.get("status")
                result["status"] = "stale"
                result["reference"] = None
                result["manifest_update"] = {
                    "ok": False,
                    "error": "the scheme was rerun while the review was running; the result was archived "
                             "under stale_reviews/ and the live scheme directory was not touched"}
                result["archived_to"] = archive
                return result
            shutil.copytree(staged, os.path.join(scheme_dir, "review"), dirs_exist_ok=True)
            if result.get("reference") is not None:
                reference = dict(result["reference"])
                reference["scheme_generation_sha256"] = generation
                result["reference"] = reference
                manifest_now["llm_review"] = reference
                publication.write_json(manifest_path, manifest_now)
                result["manifest_update"] = {"ok": True}
    return result


@tool()
def medstat_review(run_id: Optional[str] = None, scheme_id: Optional[str] = None,
                   backend: Optional[str] = None, dry_run: bool = False) -> str:
    """Advisory LLM review of a finished run or scheme: result logic and wording only.

    Provide exactly one of run_id or scheme_id (a frozen_hash or a scheme_id).
    The reviewer sees aggregates only (effect rows, QC and publication
    findings, model diagnostics, the StudyContract and the drafted text; counts
    1..9 are shown as "<10"; row-level keys are refused). It checks claim
    strength against design and estimand, causal wording, that the text's
    numbers equal the effect table, interval/P/direction consistency,
    diagnostics adequacy and required limitations. It never edits estimates,
    reviewer decisions or human statuses and is never called by medstat_run or
    medstat_run_scheme.

    backend: a name from the JSON file in MEDSTAT_REVIEW_BACKENDS (codex_exec,
    command or none). With no backend configured, or dry_run=true, only the
    packet and prompt are written. The answer must validate against
    llm_review.v1; anything else is recorded as a failed review, never repaired.
    Files: <outdir or scheme dir>/review/{review_packet.json, review_prompt.md,
    llm_review.json, llm_review_receipt.json}; the manifest gains an
    `llm_review` reference (reviewer_type automated_llm) unless dry_run.
    """
    if bool(run_id) == bool(scheme_id):
        raise ValueError("provide exactly one of run_id or scheme_id")
    result = (review_run(run_id, backend, dry_run) if run_id
              else review_scheme(scheme_id, backend, dry_run))
    return _dumps(result)


@tool()
def medstat_read(path: str) -> str:
    """Read one artifact produced by medstat_run.

    Text artifacts (.md .csv .txt .json .yml .yaml .tsv) come back verbatim,
    capped at 60,000 characters. Oversized JSON returns a small valid JSON
    shape summary instead of a syntactically invalid raw slice. Figures and
    other binaries return only their path and size -- image bytes are never
    returned. The path must resolve under the allowed roots.
    """
    if not _under_allowed_root(path) or _has_link_or_reparse(path):
        return _dumps({
            "error": "path refused",
            "path": path,
            "allowed_roots": ALLOWED_ROOTS,
            "fix": "pass a path under one of allowed_roots",
        })
    full = os.path.abspath(path)
    if not os.path.isfile(full):
        return _dumps({"error": "not a file", "path": full})
    size = os.path.getsize(full)
    ext = os.path.splitext(full)[1].lower()
    if ext not in TEXT_EXT:
        return _dumps({
            "path": full, "bytes": size, "kind": "binary",
            "note": "content not returned; open the file directly to view it",
        })
    with io.open(full, encoding="utf-8", errors="replace") as fh:
        text = fh.read()
    if len(text) > READ_LIMIT:
        if ext == ".json":
            try:
                data = json.loads(text)
                if isinstance(data, dict):
                    shape = {
                        "type": "object", "count": len(data),
                        "keys": [str(key)[:160] for key in list(data)[:100]],
                    }
                elif isinstance(data, list):
                    shape = {"type": "array", "count": len(data)}
                else:
                    shape = {"type": type(data).__name__}
                return _dumps({
                    "path": full,
                    "bytes": size,
                    "truncated": True,
                    "character_count": len(text),
                    "summary": shape,
                    "note": "oversized JSON was summarized; read the file directly for full content",
                })
            except json.JSONDecodeError as exc:
                return _dumps({
                    "path": full,
                    "bytes": size,
                    "truncated": True,
                    "error": "oversized artifact is not valid JSON: %s" % exc,
                })
        text = (text[:READ_LIMIT]
                + "\n\n[TRUNCATED at %d of %d characters]" % (READ_LIMIT, len(text)))
    return text


# --------------------------------------------------------------------------
# Resources
# --------------------------------------------------------------------------

@resource("medstat://router", name="medstat router",
              description="The medstat routing map: which of the 27 modules answers "
                          "which kind of statistics question.",
              mime_type="text/markdown")
def resource_router() -> str:
    with io.open(ROUTER_SKILL, encoding="utf-8") as fh:
        return fh.read()


@resource("medstat://skill/{module}", name="medstat module SKILL.md",
              description="Full SKILL.md for one medstat module.",
              mime_type="text/markdown")
def resource_skill(module: str) -> str:
    with io.open(_skill_path(module), encoding="utf-8") as fh:
        return fh.read()


@resource("medstat://help/{module}", name="medstat module --help",
              description="Raw --help text for one medstat module: the "
                          "authoritative flag contract for medstat_run.",
              mime_type="text/plain")
def resource_help(module: str) -> str:
    return _help_text(module)


_FASTMCP = None


def _fastmcp():
    """The FastMCP app over the same registry, built on first use (it costs ~2.5 s to import)."""
    global _FASTMCP
    if _FASTMCP is None:
        from mcp.server.fastmcp import FastMCP

        app = FastMCP("medstat")
        for fn in TOOLS.values():
            app.tool()(fn)
        for uri, (fn, options) in RESOURCES.items():
            app.resource(uri, **options)(fn)
        _FASTMCP = app
    return _FASTMCP


def __getattr__(name):
    # `server.mcp` stays available to older callers without importing FastMCP at import time.
    if name == "mcp":
        return _fastmcp()
    raise AttributeError(name)


def legacy_stdio() -> None:
    log.info("medstat MCP shell starting (stdio); suite=%s", SUITE)
    _fastmcp().run()


if __name__ == "__main__":
    legacy_stdio()
