"""Read-only module-lock verification; never generates a scientific baseline.

Lock v2 (omicstat.module_lock.v2) separates what may block execution from what
is only advisory:

  code_hashes     executable module scripts, calls_registry.json,
                  tests/golden_manifest.csv and any other non-prose bound file.
                  Any change blocks (PUB-LOCK-001).
  shared_runtime  one fingerprint over the lane's shared runtime
                  (skills/_shared/scripts/*.R; plus skills/_shared/py/ospy for
                  the Python lane).  A change blocks.
  image_digest    the image ID the golden baseline was produced in.  When the
                  caller supplies the runtime identity of a container run, it
                  must match.  A native run must use the sealed R version.
  doc_hashes      advisory bound files: SKILL.md, references/*.md, PACK.md,
                  the acceptance harness under tests/, and the sealing tools
                  (tools/) and environment definitions (env/), which are not
                  executed by a run (the image digest binds the environment).
                  Drift is reported in doc_drift and never blocks.

A v1 lock (one "files" map) is verified with the same classification.
"""
from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Tuple

LOCK_V1 = "omicstat.module_lock.v1"
LOCK_V2 = "omicstat.module_lock.v2"


def file_sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def is_doc_path(relative: str) -> bool:
    """Advisory bound files: prose, acceptance harness, sealing tools, env definitions."""
    if relative.lower().endswith(".md") or relative.startswith(("tools/", "env/")):
        return True
    parts = relative.split("/")
    in_tests = len(parts) > 3 and parts[0] == "skills" and parts[2] == "tests"
    in_shared_tests = relative.startswith("skills/_shared/py/tests/")
    return (in_tests and parts[-1] != "golden_manifest.csv") or in_shared_tests


def module_lane(root: Path, module: str) -> str:
    try:
        lane = json.loads((root / "skills" / module / "module.json").read_text(encoding="utf-8")).get("lane")
    except (OSError, ValueError, AttributeError):
        lane = None
    if lane in ("R", "py"):
        return lane
    return "py" if list((root / "skills" / module / "scripts").glob("run_*.py")) else "R"


def shared_runtime_files(root: Path, lane: str) -> List[Path]:
    files = [p for p in (root / "skills/_shared/scripts").rglob("*.R") if p.is_file()]
    if lane == "py":
        files += [p for p in (root / "skills/_shared/py/ospy").rglob("*.py")
                  if p.is_file() and "__pycache__" not in p.parts]
    return sorted(files, key=lambda p: p.relative_to(root).as_posix())


def shared_runtime_fingerprint(root: Path, lane: str) -> Dict[str, Any]:
    """sha256 over sha256sum-style lines "<sha256>  <relpath>" sorted by path (C order)."""
    lines = "".join("%s  %s" % (file_sha(p), p.relative_to(root).as_posix()) + chr(10)
                    for p in shared_runtime_files(root, lane))
    return dict(lane=lane, fingerprint=hashlib.sha256(lines.encode("utf-8")).hexdigest(),
                files=lines.count(chr(10)))


def is_shared_runtime_path(relative: str) -> bool:
    return (relative.startswith("skills/_shared/scripts/") and relative.endswith(".R")) or \
        (relative.startswith("skills/_shared/py/ospy/") and relative.endswith(".py"))


def split_hashes(files: Dict[str, str]) -> Tuple[Dict[str, str], Dict[str, str]]:
    """Split a v1 file inventory into (code_hashes, doc_hashes); shared runtime files
    are dropped because the shared_runtime fingerprint covers them."""
    code, doc = dict(), dict()
    for relative, digest in files.items():
        if is_shared_runtime_path(relative):
            continue
        (doc if is_doc_path(relative) else code)[relative] = digest
    return code, doc


def sealed_image(record: Dict[str, Any]) -> Optional[str]:
    if record.get("image_digest"):
        return record["image_digest"]
    env = record.get("environment") or dict()
    value = env.get("image") or env.get("image_id")
    return value if isinstance(value, str) and value.startswith("sha256:") else None


def _check_inventory(root: Path, inventory: Any, problems: List[str]) -> List[str]:
    """Return the relative paths whose bytes differ or are missing; invalid paths go to problems."""
    drift = []
    if not isinstance(inventory, dict):
        return drift
    for relative, want in inventory.items():
        if (not isinstance(relative, str) or Path(relative).is_absolute()
                or ".." in Path(relative).parts or chr(92) in relative):
            problems.append("invalid relative inventory path")
            continue
        candidate = root / relative
        if not candidate.resolve().is_relative_to(root.resolve()):
            problems.append("inventory path escapes the repository")
            continue
        if not candidate.is_file():
            drift.append("missing bound file: " + relative)
            continue
        if not isinstance(want, str) or file_sha(candidate) != want:
            drift.append("changed bound file: " + relative)
    return drift


def _check_runtime(record: Dict[str, Any], runtime: Optional[Dict[str, Any]]) -> List[str]:
    if not runtime:
        return []
    problems = []
    if runtime.get("engine") == "container":
        actual, sealed = runtime.get("image_id"), sealed_image(record)
        if actual and sealed and actual != sealed:
            problems.append("runtime image %s differs from the sealed image %s" % (actual, sealed))
    elif runtime.get("engine") == "native":
        sealed_r = (record.get("environment") or dict()).get("r")
        actual_r = str(runtime.get("r") or "")
        found = re.search(r"([0-9]+[.][0-9]+[.][0-9]+)", actual_r)
        if sealed_r and found and found.group(1) != sealed_r:
            problems.append("native R %s differs from the sealed R %s" % (found.group(1), sealed_r))
    return problems


def verify_module_seal(root: Path, module: str, runtime: Optional[Dict[str, Any]] = None) -> dict:
    """Return ok/status/problems (blocking) plus doc_drift (advisory)."""
    if not re.fullmatch(r"[a-z0-9-]+", module):
        return dict(ok=False, problems=["invalid module identifier"], doc_drift=[])
    root = Path(root)
    folder = root / "skills" / module
    if module.startswith("omicstat-selftest") or not folder.is_dir():
        return dict(ok=True, status="not_analysis_module", problems=[], doc_drift=[])
    try:
        record = json.loads((folder / "module_lock.json").read_text())
    except (OSError, ValueError):
        return dict(ok=False, status="pending", problems=["module_lock.json missing or invalid"], doc_drift=[])
    if not isinstance(record, dict):
        return dict(ok=False, status="invalid", problems=["module lock must be a JSON object"], doc_drift=[])
    problems: List[str] = []
    if record.get("schema") not in (LOCK_V1, LOCK_V2) or record.get("module") != module:
        problems.append("module lock schema/identity mismatch")
    if record.get("schema") == LOCK_V2:
        code, doc = record.get("code_hashes"), record.get("doc_hashes") or dict()
    else:
        files = record.get("files")
        code, doc = split_hashes(files) if isinstance(files, dict) else (None, dict())
    if not isinstance(code, dict) or not code:
        return dict(ok=False, status="invalid", problems=problems + ["empty executable-code inventory"],
                    doc_drift=[])
    if "skills/%s/tests/golden_manifest.csv" % module not in code:
        problems.append("golden manifest is not bound by the module lock")
    if "skills/%s/scripts/calls_registry.json" % module not in code:
        problems.append("calls registry is not bound by the module lock")
    entries = list((folder / "scripts").glob("run_*.R")) + list((folder / "scripts").glob("run_*.py"))
    if not entries or any(p.relative_to(root).as_posix() not in code for p in entries):
        problems.append("entry script is not bound by the module lock")
    problems += _check_inventory(root, code, problems)
    if record.get("schema") == LOCK_V2:
        sealed = record.get("shared_runtime") or dict()
        current = shared_runtime_fingerprint(root, sealed.get("lane") or module_lane(root, module))
        if sealed.get("fingerprint") != current["fingerprint"]:
            problems.append("shared runtime changed since the module was sealed (fingerprint %s, sealed %s)"
                            % (current["fingerprint"][:12], str(sealed.get("fingerprint"))[:12]))
    problems += _check_runtime(record, runtime)
    doc_drift = _check_inventory(root, doc, problems)
    return dict(ok=not problems, status="verified" if not problems else "invalid",
                problems=problems, doc_drift=doc_drift)


def build_v2(root: Path, module: str, record: Dict[str, Any]) -> Dict[str, Any]:
    """Convert a verified v1 lock record into v2 (used by tools/migrate_module_locks.py)."""
    code, doc = split_hashes(record["files"])
    out = dict(schema=LOCK_V2, module=module, module_version=record.get("module_version"),
               code_hashes=code, doc_hashes=doc,
               shared_runtime=shared_runtime_fingerprint(root, module_lane(root, module)),
               image_digest=sealed_image(record), packages=record.get("packages"),
               environment=record.get("environment"))
    return out
