"""Module registry and pipeline DAG: the single source of truth for routing.

skills/*/module.json is the authored record of every module.  tools/sync_registry.py
compiles the accepted ones into skills/omicstat/registry.json (and the synced
table of the router SKILL.md); the MCP server reads only registry.json.
skills/omicstat/pipelines.json is the empirical pipeline DAG checked against
the registry by validate_pipelines() / tools/check_pipelines.py.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Tuple

SUITE_ROOT = Path(__file__).resolve().parents[1]
REGISTRY_REL = "skills/omicstat/registry.json"
PIPELINES_REL = "skills/omicstat/pipelines.json"
REGISTRY_SCHEMA = "omicstat.registry.v1"
PIPELINES_SCHEMA = "omicstat.pipelines.v1"

# Fields copied from module.json into each registry record, in output order.
_RECORD_FIELDS = ("name", "lane", "domain", "entry", "version", "status", "qc_prefix")


def _read_json(path: Path) -> Any:
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def default_images(root: Path = SUITE_ROOT) -> Dict[str, str]:
    """The lane images every module uses unless module.json names another one."""
    images = {}
    for lane, rel in (("R", "env/r-env.json"), ("py", "env/py/py-env.json")):
        path = root / rel
        if path.is_file():
            cfg = _read_json(path)
            images[lane] = "%s:%s" % (cfg["image"], cfg["image_tag"])
    return images


def module_records(root: Path = SUITE_ROOT) -> List[Dict[str, Any]]:
    """Every skills/*/module.json, sorted by routing order then name."""
    records = [_read_json(p) for p in (root / "skills").glob("*/module.json")]
    records.sort(key=lambda m: (m["routing"]["order"], m["name"]))
    return records


def build_registry(modules: Iterable[Dict[str, Any]], root: Path = SUITE_ROOT) -> Dict[str, Any]:
    """Compile module.json records into the registry document.

    Only accepted modules are routed.  A lane_image that merely repeats the
    lane default is refused: it would silently pin the module to an old image
    when the default is promoted.
    """
    modules = list(modules)
    names = [m["name"] for m in modules]
    if len(set(names)) != len(names):
        raise ValueError("duplicate module name in module.json records")
    orders = [m["routing"]["order"] for m in modules]
    if len(set(orders)) != len(orders):
        raise ValueError("routing.order collision in module.json records")
    defaults = default_images(root)
    out = []
    for m in modules:
        if m.get("status") != "accepted":
            continue
        if not (root / "skills" / m["name"] / m["entry"]).is_file():
            raise ValueError("missing entry script for %s: %s" % (m["name"], m["entry"]))
        image = m.get("lane_image")
        if image and image == defaults.get(m["lane"]):
            raise ValueError("%s: lane_image %s duplicates the %s lane default; remove it"
                             % (m["name"], image, m["lane"]))
        record = {key: m[key] for key in _RECORD_FIELDS if key in m}
        record["order"] = m["routing"]["order"]
        record["question"] = m["routing"]["question"]
        record["handoff"] = {"inputs": list(m["handoff"]["inputs"]),
                             "outputs": list(m["handoff"]["outputs"])}
        if image:
            record["lane_image"] = image
        out.append(record)
    return {
        "schema": REGISTRY_SCHEMA,
        "generated_by": "tools/sync_registry.py",
        "source": "skills/*/module.json (status == accepted)",
        "count": len(out),
        "modules": out,
    }


def load_registry(path: Optional[Path] = None) -> Dict[str, Any]:
    """Read and shape-check registry.json; raise RuntimeError when unusable."""
    path = Path(path) if path else SUITE_ROOT / REGISTRY_REL
    try:
        doc = _read_json(path)
    except (OSError, ValueError) as exc:
        raise RuntimeError("could not parse the module registry %s (%s); "
                           "run: python3 tools/sync_registry.py" % (path, exc)) from exc
    modules = doc.get("modules") if isinstance(doc, dict) else None
    if (not isinstance(doc, dict) or doc.get("schema") != REGISTRY_SCHEMA
            or not isinstance(modules, list)):
        raise RuntimeError("could not parse the module registry %s: expected schema %s "
                           "with a modules list" % (path, REGISTRY_SCHEMA))
    for record in modules:
        if not (isinstance(record, dict) and isinstance(record.get("name"), str)
                and isinstance(record.get("entry"), str)):
            raise RuntimeError("could not parse the module registry %s: malformed record %r"
                               % (path, record))
    return doc


def module_entries(registry: Dict[str, Any]) -> Dict[str, str]:
    """name -> entry script (relative to the module directory), in routing order."""
    return {record["name"]: record["entry"] for record in registry["modules"]}


def load_pipelines(path: Optional[Path] = None) -> Dict[str, Any]:
    path = Path(path) if path else SUITE_ROOT / PIPELINES_REL
    doc = _read_json(path)
    if not isinstance(doc, dict) or doc.get("schema") != PIPELINES_SCHEMA:
        raise ValueError("%s is not an %s document" % (path, PIPELINES_SCHEMA))
    return doc


def validate_pipelines(pipelines: Dict[str, Any], registry: Dict[str, Any]) -> Tuple[List[str], List[str]]:
    """Return (errors, warnings) for every pipeline node and handoff edge.

    Errors: unknown module, undeclared planned gap, a planned id that shadows a
    real module, a step candidate that is undeclared in candidate_modules or is
    already installed (accepted modules belong under alternatives), a from_run edge whose handoff type the upstream does not emit
    or the downstream explicitly does not accept, a file edge without an
    artifact, a duplicate pipeline id, an edge running against the step order.
    Steps marked upstream (FASTQ, alignment, calling) need no module.
    Warnings: a from_run edge into a module whose handoff.inputs are not yet
    declared in module.json (Stage 2 must declare them).
    """
    errors: List[str] = []
    warnings: List[str] = []
    modules = {record["name"]: record for record in registry["modules"]}
    planned = pipelines.get("planned_modules") or {}
    for gap in planned:
        if gap in modules:
            errors.append("planned module %s shadows an installed module" % gap)
    candidates = pipelines.get("candidate_modules") or {}
    for name in candidates:
        if name in modules:
            errors.append("candidate module %s is installed; list it under alternatives" % name)

    def check_edge(where: str, edge: Dict[str, Any]) -> None:
        src, dst, mode = edge.get("from"), edge.get("to"), edge.get("mode")
        for end in (src, dst):
            if end not in modules:
                errors.append("%s: edge endpoint %r is not an installed module" % (where, end))
        if src not in modules or dst not in modules:
            return
        if mode == "from_run":
            via = edge.get("via")
            outputs = modules[src]["handoff"]["outputs"]
            inputs = modules[dst]["handoff"]["inputs"]
            if via not in outputs:
                errors.append("%s: %s -> %s via %r, but %s emits only %s"
                              % (where, src, dst, via, src, outputs or "nothing"))
            elif inputs and via not in inputs:
                errors.append("%s: %s -> %s via %r, but %s accepts only %s"
                              % (where, src, dst, via, dst, inputs))
            elif not inputs:
                warnings.append("%s: %s -> %s via %r is unverified: %s declares no handoff.inputs"
                                % (where, src, dst, via, dst))
        elif mode == "file":
            if not edge.get("artifact"):
                errors.append("%s: file edge %s -> %s names no artifact" % (where, src, dst))
        elif mode == "co_occurrence":
            if not edge.get("note"):
                errors.append("%s: co_occurrence edge %s -> %s needs a note" % (where, src, dst))
        else:
            errors.append("%s: edge %s -> %s has unknown mode %r" % (where, src, dst, mode))

    seen = set()
    for pipe in pipelines.get("pipelines", []):
        pid = pipe.get("id")
        if pid in seen:
            errors.append("duplicate pipeline id %s" % pid)
        seen.add(pid)
        position: Dict[str, int] = {}
        for index, step in enumerate(pipe.get("steps", [])):
            names = ([step["module"]] if step.get("module") else []) + list(step.get("alternatives", []))
            for name in names:
                if name not in modules:
                    errors.append("%s step %d (%s): %r is not an installed module"
                                  % (pid, index, step.get("stage"), name))
                position.setdefault(name, index)
            for name in step.get("candidates", []):
                if name not in candidates:
                    errors.append("%s step %d (%s): candidate %r is not declared in candidate_modules"
                                  % (pid, index, step.get("stage"), name))
            for gap in step.get("planned", []):
                if gap not in planned:
                    errors.append("%s step %d (%s): planned gap %r is not declared in planned_modules"
                                  % (pid, index, step.get("stage"), gap))
            if not names and not step.get("planned") and not step.get("upstream") and not step.get("candidates"):
                errors.append("%s step %d (%s) names no module, planned gap or upstream work"
                              % (pid, index, step.get("stage")))
        for edge in pipe.get("edges", []):
            check_edge(pid, edge)
            for end in (edge.get("from"), edge.get("to")):
                if end in modules and end not in position:
                    errors.append("%s: edge endpoint %s is not a step of this pipeline" % (pid, end))
            src, dst = edge.get("from"), edge.get("to")
            if src in position and dst in position and position[src] >= position[dst]:
                errors.append("%s: edge %s -> %s runs against the step order" % (pid, src, dst))
    for index, edge in enumerate(pipelines.get("empirical_edges", [])):
        check_edge("empirical_edges[%d]" % index, edge)
    return errors, warnings
