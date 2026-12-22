"""Request-local DUA clearance and path provenance checks."""
import contextvars
import gzip
import json
import os
import re
import tempfile
import zlib
from functools import lru_cache
from pathlib import Path
from urllib.parse import parse_qs

from . import runner

CLEARED_AGENTS = frozenset({"claude"})
OUTSIDE_NOTE = (
    "This client is not cleared for access-restricted (DUA) data: omicstat refuses, "
    "with OS_DUA_REFUSED, any input, run or artifact that comes from MIMIC, eICU, "
    "PhysioNet or INSPIRE data. Everything else works as for any other client."
)
_identity = contextvars.ContextVar("omicstat_identity", default=None)
# A dataset name counts as a whole word: "mimic_iv", "mimiciv", "eicu-crd" and
# "physionet.org" match; ordinary words such as "inspired" or "mimicry" do not.
_dataset = re.compile(r"(?i)(?:^|[^a-z])(mimic(?:iii|ii|iv)?|eicu|physionet|inspire)(?![a-z])")
_names = {name.lower(): name for name in ("MIMIC", "eICU", "PhysioNet", "INSPIRE")}
_columns = {"hadm_id", "stay_id", "icustay_id", "patientunitstayid",
            "patienthealthsystemstayid", "caregiver_id"}


class AccessRefused(ValueError):
    """The caller is outside the data use agreement."""


def _forced(value):
    return value.strip().lower() not in ("", "0", "false", "no")


def current_agent() -> str:
    caller = _identity.get()
    return caller["agent"] if caller else os.getenv("OMICSTAT_AGENT", "").strip().lower()


def is_outside() -> bool:
    caller = _identity.get()
    forced = caller["outside"] if caller else _forced(os.getenv("OMICSTAT_OUTSIDE", ""))
    return forced or current_agent() not in CLEARED_AGENTS


def http_identity(app):
    async def wrapped(scope, receive, send):
        if scope["type"] != "http":
            return await app(scope, receive, send)
        query = parse_qs(scope.get("query_string", b"").decode("latin1"), keep_blank_values=True)
        headers = {k.lower(): v.decode("latin1") for k, v in scope.get("headers", [])}

        def value(key):
            return query[key][0] if key in query else headers.get(("x-omicstat-" + key).encode(), "")

        token = _identity.set({"agent": value("agent").strip().lower(),
                               "outside": _forced(value("outside"))})
        try:
            return await app(scope, receive, send)
        finally:
            _identity.reset(token)

    return wrapped


def instructions(base: str | None) -> str | None:
    if not is_outside():
        return base
    return base + "\n\n" + OUTSIDE_NOTE if base else OUTSIDE_NOTE


def _absolute(path, base):
    return os.path.abspath(os.path.join(base, os.path.expanduser(path)))


def _pieces(value):
    if isinstance(value, (dict, list, tuple)):
        for item in value.values() if isinstance(value, dict) else value:
            yield from _pieces(item)
    elif isinstance(value, str):
        yield from filter(None, value.split(","))


def input_paths(args, path_flags, base):
    for key, value in args.items():
        flag = str(key).lstrip("-")
        if flag != "outdir":
            for piece in _pieces(value):
                if flag in path_flags or runner.looks_like_path(piece):
                    yield "--" + flag, _absolute(piece, base)


def _header(path):
    if not re.search(r"\.(csv|tsv|txt|tab)(\.gz)?$", path, re.I) or not os.path.isfile(path):
        return None
    try:
        opener = gzip.open if path.lower().endswith(".gz") else open
        with opener(path, "rb") as stream:
            line = stream.readline(65536).decode("utf-8-sig", "replace").partition("\r")[0]
    except (OSError, EOFError, zlib.error):
        return None
    for token in re.split(r"[,\t;| ]+", line):
        column = token.strip().strip("\"'").lower()
        if column in _columns:
            return f"its header carries the row-level identifier column '{column}'"


@lru_cache(maxsize=256)
def _manifest(path, mtime_ns):
    try:
        with path.open(encoding="utf-8") as stream:
            data = json.load(stream)
        return data if isinstance(data, dict) else {}
    except (OSError, ValueError):
        return {}


def _holding_run(path):
    directory = path if path.is_dir() else path.parent
    for root in (directory, *directory.parents):
        for kernel, rel in ((True, "provenance/publication_manifest.json"), (False, "manifest.json")):
            manifest = root / rel
            try:
                stamp = manifest.stat().st_mtime_ns
            except OSError:
                continue
            if kernel or {"tool", "inputs"} <= _manifest(manifest, stamp).keys():
                return root, manifest, stamp


def _inputs(root, manifest, data, runs):
    if manifest.name == "manifest.json":
        if isinstance(data.get("inputs"), dict):
            yield from data["inputs"]
        values = data.get("params")
    else:
        request = data.get("request")
        values = request.get("args") if isinstance(request, dict) else None
        upstream = data.get("upstream_runs")
        for entry in upstream if isinstance(upstream, list) else []:
            name = entry
            if isinstance(entry, dict):
                name = entry.get("outdir") or entry.get("run_id")
            if not isinstance(name, str) or not name:
                continue
            if os.path.basename(name) == name and name not in (".", ".."):
                # Handoffs may name a sibling or a UUID under another module.
                candidates = {root.parent / name, runs / name}
                if runs.is_dir():
                    candidates.update(module / name for module in runs.iterdir())
                for candidate in sorted(candidates):
                    if candidate.is_dir():
                        yield str(candidate)
                yield name
            else:
                yield name
    yield from filter(runner.looks_like_path, _pieces(values))


def _derived(root, manifest, stamp, config, visited, depth):
    if depth >= visited.get(manifest, 16):
        return None
    visited[manifest] = depth
    base, _, runs = config
    for item in _inputs(root, manifest, _manifest(manifest, stamp), runs):
        path = _absolute(item, base)
        if runner.under_allowed_root(path, [root]):
            continue
        reason = _check(path, config, visited, depth + 1)
        if reason:
            return f"it was computed from access-restricted input '{item}' ({reason})"


# Only complete traversals are reusable. A nested result can depend on which
# ancestors were already visited and how much of the depth budget remains.
@lru_cache(maxsize=512)
def _verdict(root, manifest, stamp, config):
    return _derived(root, manifest, stamp, config, {}, 0)


def _check(path, config, visited=None, depth=0):
    real = os.path.realpath(path)
    for candidate in (path, real):
        for part in Path(candidate).parts:
            match = _dataset.search(part)
            if match:
                name = next(v for k, v in _names.items() if match.group(1).lower().startswith(k))
                return f"its path names the {name} dataset ('{part}')"
    for root in config[1]:
        if runner.under_allowed_root(real, [root]):
            return f"it lies under the access-restricted root {root}"
    reason = _header(path)
    if reason:
        return reason
    run = _holding_run(Path(real))
    if run:
        if visited is None:
            return _verdict(*run, config)
        return _derived(*run, config, visited, depth)


def restriction(path: str, base: str | None = None) -> str | None:
    base = os.path.abspath(base or os.getenv("OMICSTAT_WORKSPACE") or os.getcwd())
    roots = tuple(os.path.expanduser(p) for p in os.getenv("OMICSTAT_DUA_ROOTS", "").split(os.pathsep) if p)
    runs = Path(os.getenv("OMICSTAT_RUNS_ROOT") or Path(tempfile.gettempdir()) / "omicstat-runs")
    return _check(_absolute(path, base), (base, roots, runs))


def refuse_restricted(items, what: str) -> None:
    if is_outside():
        for label, path in items:
            reason = restriction(path)
            if reason:
                agent = current_agent()
                who = f"agent '{agent}'" if agent else "an unnamed client"
                subject = f"{what} {label}".rstrip()
                raise AccessRefused(
                    f"OS_DUA_REFUSED: {subject} '{path}' is access-restricted (DUA) data "
                    f"because {reason}; this client ({who}) is not cleared for DUA data."
                )
