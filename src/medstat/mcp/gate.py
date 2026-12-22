"""Per-operation DUA policy. Only code_id is used by the resident front."""
import ast
from contextlib import closing
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import re
import sqlite3
import tempfile
import uuid

PACKAGE = Path(__file__).resolve().parents[2]          # src/: lab-evidence sits beside medstat
ROW_IDENTIFIERS = {"subject_id", "hadm_id", "stay_id", "icustay_id", "patientunitstayid",
                   "patienthealthsystemstayid", "uniquepid", "caregiver_id"}
SCHEME = re.compile(r"[0-9a-f]{16}(?:[0-9a-f]{48})?")
RUN = re.compile(r"[0-9a-f]{8}(?:-[0-9a-f]{4}){3}-[0-9a-f]{12}")


def code_id(mcp_dir):
    digest = hashlib.sha256()
    for path in sorted(Path(mcp_dir).glob("*.py"), key=lambda p: p.name):
        if not path.name.startswith("test_"):
            digest.update(path.name.encode() + b"\0" + path.read_bytes().replace(b"\r\n", b"\n") + b"\0")
    return digest.hexdigest()[:12]


def cleared_agents():
    path = Path(os.getenv("MEDSTAT_CLEARANCE_FILE", PACKAGE / "lab-evidence/labev/identity.py"))
    try:
        for node in ast.parse(path.read_text(encoding="utf-8-sig")).body:
            if not isinstance(node, (ast.Assign, ast.AnnAssign)):
                continue
            targets = node.targets if isinstance(node, ast.Assign) else [node.target]
            if not any(isinstance(t, ast.Name) and t.id == "CLEARED_AGENTS" for t in targets):
                continue
            value = node.value
            if (isinstance(value, ast.Call) and isinstance(value.func, ast.Name)
                    and value.func.id == "frozenset" and len(value.args) == 1 and not value.keywords):
                value = value.args[0]
            if isinstance(value, (ast.Set, ast.Tuple, ast.List)) and all(
                    isinstance(v, ast.Constant) and isinstance(v.value, str) for v in value.elts):
                return frozenset(v.value for v in value.elts), str(path)
            break
        raise ValueError("missing or invalid literal CLEARED_AGENTS")
    except (OSError, SyntaxError, ValueError) as exc:
        return frozenset({"claude"}), f"fallback: {exc}"


def is_cleared(agent, outside_raw):
    return ((agent or "").strip().lower() in cleared_agents()[0]
            and (outside_raw or "").strip().lower() in ("", "0", "false", "no"))


def _json(path):
    return json.loads(Path(path).read_bytes().decode("utf-8-sig"))


def _record(path):
    try:
        obj = _json(path)
        if isinstance(obj, dict):
            return obj
    except (OSError, ValueError):
        pass
    return {}


def _resolve(raw, base):
    value = os.path.expanduser(os.fspath(raw))
    if re.match(r"^/[a-zA-Z]/", value):
        value = value[1].upper() + ":" + value[2:]
    path = os.path.realpath(os.path.abspath(os.path.join(base, value)))
    if os.name == "nt":
        import ctypes
        ancestor = Path(path)
        while not ancestor.exists() and ancestor.parent != ancestor:
            ancestor = ancestor.parent
        buf = ctypes.create_unicode_buffer(32768)
        size = ctypes.windll.kernel32.GetLongPathNameW(str(ancestor), buf, len(buf))
        if 0 < size < len(buf):
            path = str(Path(buf.value) / Path(path).relative_to(ancestor))
        path = path.removeprefix("\\\\?\\")
    return path


def normalize(raw, base):
    return _resolve(raw, base).replace("\\", "/").lower().rstrip("/")


def _under(path, root):
    return path == root or path.startswith(root + "/")


def _header(path):
    file = Path(path)
    if file.suffix.lower() not in {".csv", ".tsv", ".txt", ".tab", ".psv", ".dat"}:
        return
    try:
        if file.is_file():
            with file.open("rb") as stream:
                line = stream.readline(65536).decode("utf-8-sig", "replace")
            for field in re.split("[,\t;|]", line):
                name = field.strip().strip("'\"").strip().lower()
                if name in ROW_IDENTIFIERS:
                    return name
    except OSError:
        pass


class _Policy:
    """One consistent snapshot per check, including ancestry lookups."""
    def __init__(self):
        self.report = {}
        self.patterns = []
        self.projects = []
        path = Path(os.getenv("MEDSTAT_DUA_PATTERNS_FILE", Path(__file__).with_name("dua_patterns.json")))
        status = "ok"
        try:
            cfg = _json(path)
            data = os.getenv("AME5_DATA") or cfg.get("data")
            if "MEDSTAT_DUA_PATTERNS_FILE" not in os.environ and data:
                override = Path(data) / "config.json"
                if override.exists():
                    path = override
                    cfg = {**cfg, **_json(path)}
            names = cfg["dua"]["patterns"]
            if not isinstance(names, list) or not all(isinstance(n, str) for n in names):
                raise ValueError("expected a list of dataset patterns")
            self.patterns = [re.compile(n, re.I) for n in names]
        except (OSError, ValueError, TypeError, KeyError, AttributeError, re.error) as exc:
            status = f"unreadable: {exc}"
        self.report["patterns"] = dict(status=status, path=str(path), count=len(self.patterns))

        home = Path(os.getenv("LABEV_HOME") or PACKAGE / "lab-evidence/state")
        path = Path(os.getenv("MEDSTAT_DUA_LEDGER", home / "evidence.db"))
        status = "ok"
        try:
            with closing(sqlite3.connect(path.absolute().as_uri() + "?mode=ro", uri=True, timeout=1)) as db:
                db.execute("PRAGMA query_only=1")
                rows = db.execute("SELECT id, root FROM project WHERE dua=1 AND root<>''")
                self.projects = [(key, normalize(root, ".")) for key, root in rows]
        except (OSError, sqlite3.Error, ValueError, TypeError) as exc:
            status = f"unreadable: {exc}"
        self.report["ledger"] = dict(status=status, path=str(path), count=len(self.projects))

    def direct(self, raw, base):
        path = _resolve(raw, base)
        normalized = path.replace("\\", "/").lower().rstrip("/")
        reasons = [f"it lies in the DUA-restricted lab-evidence project '{key}'"
                   for key, root in self.projects if _under(normalized, root)]
        for pattern in self.patterns:
            if match := pattern.search(normalized):
                reasons.append(f"its path names the restricted dataset '{match.group()}'")
        if name := _header(path):
            reasons.append(f"its header carries the row identifier '{name}'")
        return reasons

    def restricted(self, key, root, base):
        root = Path(root)
        key = str(key).lower()
        scheme = SCHEME.fullmatch(key)
        if not scheme:
            try:
                key = str(uuid.UUID(key))
            except ValueError:
                return None
        entry = _record(root / "_access" / (key + ".json"))
        if entry.get("dua") is True:
            return True
        fallback = False if entry.get("dua") is False else None
        if scheme:
            folder = Path(entry.get("outdir") or root / "schemes" / key)
            data = _record(folder / "scheme.json").get("data") or {}
            return bool(self.direct(data["path"], base)) if data.get("path") else fallback
        out = entry.get("outdir") or _record(root / "_registry" / (key + ".json")).get("outdir")
        if not out:
            return fallback
        manifest = _record(Path(out) / "provenance/publication_manifest.json")
        if not manifest:
            return fallback
        args = (manifest.get("request") or {}).get("args") or {}
        paths = list(_arg_paths(args, base))
        paths.extend(i["path"] for i in manifest.get("inputs") or [] if isinstance(i, dict) and i.get("path"))
        return any(self.direct(p, base) for p in paths)

    def classify(self, raw, base, root):
        reasons = self.direct(raw, base)
        path = normalize(raw, base)
        parts = path.split("/")
        unknown = None
        for i, key in enumerate(parts):
            run = RUN.fullmatch(key)
            if run or (i and parts[i-1] == "schemes" and SCHEME.fullmatch(key)):
                restricted = self.restricted(key, root, base)
                if restricted:
                    reasons.append(f"it belongs to run {key[:8]}, which used DUA data")
                elif restricted is None and run and _under(path, normalize(root, ".")):
                    unknown = key
        return reasons, unknown


def sources():
    return _Policy().report


def classify_path(raw, base, runs_root=None):
    if runs_root is None:
        import server
        runs_root = os.getenv("MEDSTAT_RUNS_ROOT") or server.RUNS_ROOT
    return _Policy().classify(raw, base, runs_root)[0]


def run_is_restricted(key, runs_root, workspace=None):
    if workspace is None:
        import server
        workspace = server.WORKSPACE
    return _Policy().restricted(key, runs_root, workspace)


def write_index(runs_root, key, kind, outdir, inputs, reasons):
    folder = Path(runs_root) / "_access"
    folder.mkdir(parents=True, exist_ok=True)
    if not (RUN.fullmatch(key) or SCHEME.fullmatch(key)):
        raise ValueError("invalid access key")
    obj = dict(key=key, kind=kind, outdir=str(outdir), dua=bool(reasons), reasons=reasons,
               inputs=[normalize(p, ".") for p in inputs], written_at=datetime.now(timezone.utc).isoformat())
    with tempfile.NamedTemporaryFile(dir=folder, delete=False) as tmp:
        tmp.write(json.dumps(obj).encode())
    os.replace(tmp.name, folder / (key + ".json"))


def _arg_paths(args, base):
    import server
    for flag, value in args.items():
        for item in value if isinstance(value, list) else [value]:
            if not isinstance(item, str):
                continue
            if flag.lstrip("-") == "outdir":
                yield item
                continue
            for piece in item.split(","):
                piece = piece.strip()
                if server._looks_like_path(piece) or os.path.isfile(os.path.join(base, piece)):
                    yield piece


def _paths(tool, args, base):
    if tool == "medstat_run":
        yield from _arg_paths(args.get("args") or {}, base)
    if tool == "medstat_run_scheme":
        scheme = args.get("scheme") or {}
        if path := (scheme.get("data") or {}).get("path"):
            yield path
        for step in scheme.get("steps") or []:
            yield from _arg_paths(step.get("args") or {}, base)
    if tool == "medstat_read" and args.get("path"):
        yield args["path"]
    if args.get("outdir"):
        yield args["outdir"]


def input_evidence(tool, args, workspace):
    policy = _Policy()
    paths = list(_paths(tool, args, workspace))
    reasons = [r for p in paths for r in policy.direct(p, workspace)]
    return [normalize(p, workspace) for p in paths], reasons


def _backend(args):
    if str(args.get("dry_run")).lower() == "true":
        return None
    cfg = _record(os.getenv("MEDSTAT_REVIEW_BACKENDS", ""))
    name = args.get("backend") or cfg.get("default")
    entry = (cfg.get("backends") or {}).get(name) or {}
    if name and entry.get("type") != "none" and entry.get("dua_cleared") is not True:
        return name


def _refusal(code, text):
    return {"code": code, "message": f"{code}: {text}"}


def check_call(tool, arguments, client, *, runs_root, workspace):
    if tool in ("medstat_list_modules", "medstat_describe") or tool.startswith("resources/"):
        return None
    agent = client.get("agent", "").strip().lower()
    outside = client.get("outside", "")
    cleared = is_cleared(agent, outside)
    backend = _backend(arguments) if tool == "medstat_review" else None
    if cleared and not backend:
        return None
    who = f"agent={agent}" if agent else "no agent named"
    if not cleared and is_cleared(agent, ""):
        who += " with outside=1"
    policy = _Policy()

    def unverifiable(subject, source, path):
        return _refusal("MS_DUA_UNVERIFIABLE",
                        f"medstat cannot read {source} ({path}) to tell whether {subject} is "
                        f"access-restricted (DUA) data, and this client ({who}) is not cleared, "
                        "so the call is refused; hand it to Claude.")

    paths = list(_paths(tool, arguments, workspace))
    targets = [(kind, arguments[kind + "_id"]) for kind in ("run", "scheme")
               if arguments.get(kind + "_id")]
    if paths or targets:
        subject = paths[0] if paths else "%s %s" % targets[0]
        for key, label in (("patterns", "the dataset-name list"), ("ledger", "the restricted-project ledger")):
            source = policy.report[key]
            if source["status"] == "ok":
                continue
            if not cleared:
                return unverifiable(subject, label, source["path"])
            return _refusal("MS_DUA_UNVERIFIABLE",
                            f"medstat cannot read {label} ({source['path']}) to tell whether {subject} is "
                            f"access-restricted (DUA) data, and review backend '{backend}' is not cleared "
                            "for it; call medstat_review with dry_run=true and read the packet with Claude.")

    def denied(subject, reason):
        return _refusal("MS_DUA_REFUSED", f"{subject} is access-restricted (DUA) data ({reason}); "
                        f"this client ({who}) is not cleared for it, so hand this work to Claude.")

    for path in paths:
        reasons, unknown = policy.classify(path, workspace, runs_root)
        if reasons:
            return denied(path, reasons[0])
        if unknown and tool == "medstat_read":
            return unverifiable(path, "the run access record", Path(runs_root) / "_access" / (unknown + ".json"))

    for kind, value in targets:
        subject = f"{kind} {value}"
        key = str(value).strip().lower()
        if kind == "scheme" and not SCHEME.fullmatch(key):
            import server
            try:
                key = Path(server._resolve_scheme_dir(value)).name
            except server.review_slot.ReviewRefusal:
                continue
        restricted = policy.restricted(key, runs_root, workspace)
        if restricted is False:
            continue
        if backend:
            return _refusal("MS_DUA_REFUSED", f"{subject} is access-restricted (DUA) data and review "
                            f"backend '{backend}' is not cleared for it; call medstat_review with "
                            "dry_run=true and read the packet with Claude.")
        if restricted is None:
            return unverifiable(subject, "the run access record", Path(runs_root) / "_access" / (key + ".json"))
        return denied(subject, f"it belongs to run {key[:8]}, which used DUA data")


def instructions(client):
    text = ("medstat runs medical statistics modules (validated R engines) and returns compact JSON "
            "manifests. Start with medstat_list_modules or the medstat://router resource; read "
            "medstat_describe(module) before using flags you have not used; medstat_run(module, args) "
            "takes the module's CLI flags without dashes. Numbers in a response are a 4-significant-digit "
            "preview; full-precision tables are in the run directory.")
    if not is_cleared(client.get("agent", ""), client.get("outside", "")):
        names = " / ".join(p.pattern.replace(r"\b", "") for p in _Policy().patterns) or "a restricted dataset"
        text += ("\n\nThis client is not cleared for access-restricted (DUA) data: medstat refuses data "
                 f"files, runs and outputs whose path names {names} or that lie in a DUA-restricted "
                 "lab-evidence project. Hand such work to Claude.")
    return text
