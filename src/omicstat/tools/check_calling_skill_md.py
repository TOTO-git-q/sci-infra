#!/usr/bin/env python3
"""Check rewritten module SKILL.md files against docs/CALLING_SKILL_MD_SPEC.md.

  python3 tools/check_calling_skill_md.py skills/<module>/SKILL.md [...]
  python3 tools/check_calling_skill_md.py --all      # every file already in the new format

Exit 1 when any file fails.  Values are checked against their sources: the
registry (lane), pipelines.json (modality, empirical_hits) and the module's
os_flag(...) declarations (every --flag and every args key of the example; the
example names every required flag except --outdir, plus --development-mode
when the module refuses to run without it).
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from omicstat_core.spec import build_registry, load_pipelines, module_records  # noqa: E402

MAX_LINES = 60
SECTIONS = ["When to Use / Do Not Use", "Canonical Pipeline Position", "Key Parameters & Empirical Defaults",
            "Minimal Calling Example", "Guardrails & Refusals", "Outputs & Figures"]
FRONT_KEYS = ["name", "description", "modality", "lane", "empirical_hits"]
FORBIDDEN = [r"\bpending\b", "待独立", r"\bS3\b", r"\bcandidate\b", r"\bacceptance\b", r"reference_advise"]
ALWAYS_FLAGS = {"help", "study-contract", "study-contract-sha256"}
FLAG_DECL = re.compile(r"os_flag\(\s*[\"\x27]([A-Za-z0-9][A-Za-z0-9-]*)[\"\x27]")
CLI_FLAG = re.compile(r"(?<![A-Za-z0-9-])--([A-Za-z0-9][A-Za-z0-9-]*)")
REQUIRED_DECL = re.compile(r"\brequired\s*=\s*(?:TRUE|True)\b")
# The development gate: the entry (or a shared script it names) stops unless --development-mode.
DEV_GATE = re.compile(r"!\s*isTRUE\(\s*\w+\[\[\s*[\"\x27]development-mode[\"\x27]\s*\]\]\s*\)")
SUPPLIED_BY_SERVER = {"outdir"}
FLOW_LIST = re.compile(r"^\[\s*(?:[A-Za-z_][A-Za-z0-9_.-]*\s*(?:,\s*[A-Za-z_][A-Za-z0-9_.-]*\s*)*)?\]$")


def declared_flags(module: str) -> set:
    flags = set(ALWAYS_FLAGS)
    for path in (ROOT / "skills" / module / "scripts").glob("*"):
        if path.suffix in (".R", ".py"):
            flags.update(FLAG_DECL.findall(path.read_text(encoding="utf-8", errors="replace")))
    return flags


def os_flag_calls(src: str):
    """Yield (flag, call text with string-literal contents blanked) per os_flag(...)."""
    for match in re.finditer(r"os_flag\(", src):
        i, depth, quote, out = match.end(), 1, None, []
        while i < len(src) and depth:
            ch = src[i]
            if quote:
                if ch == chr(92):
                    i += 2
                    continue
                if ch == quote:
                    quote = None
                    out.append(ch)
            elif ch in "\"\x27":
                quote = ch
                out.append(ch)
            else:
                depth += (ch == "(") - (ch == ")")
                out.append(ch)
            i += 1
        name = FLAG_DECL.match(src, match.start())
        yield (name.group(1) if name else None), "".join(out)


def required_flags(module: str) -> set:
    """Flags every run must pass: os_flag(..., required=TRUE) minus --outdir (set by
    the server), plus --development-mode when the module is development-gated."""
    need, gated = set(), False
    shared = ROOT / "skills" / "_shared" / "scripts"
    for path in sorted((ROOT / "skills" / module / "scripts").glob("*")):
        if path.suffix not in (".R", ".py"):
            continue
        src = path.read_text(encoding="utf-8", errors="replace")
        need.update(flag for flag, body in os_flag_calls(src) if flag and REQUIRED_DECL.search(body))
        named = [shared / n for n in sorted(set(re.findall(r"([A-Za-z0-9_]+[.]R)\b", src)))]
        texts = [src] + [p.read_text(encoding="utf-8", errors="replace") for p in named if p.is_file()]
        gated = gated or any(DEV_GATE.search(t) for t in texts)
    if gated:
        need.add("development-mode")
    return need - SUPPLIED_BY_SERVER


def module_modalities(pipelines: dict, module: str) -> set:
    found = set()
    for pipe in pipelines["pipelines"]:
        for step in pipe["steps"]:
            if module == step.get("module") or module in step.get("alternatives", []) + step.get("candidates", []):
                found.add(pipe["modality"])
    return found or {"utility"}


def parse_front(lines):
    if not lines or lines[0] != "---":
        return None, 0
    try:
        end = lines.index("---", 1)
    except ValueError:
        return None, 0
    front = dict()
    for line in lines[1:end]:
        key, _, value = line.partition(":")
        front[key.strip()] = value.strip()
    return front, end


def check(path: Path, registry: dict, pipelines: dict) -> list:
    problems = []
    module = path.parent.name
    text = path.read_text(encoding="utf-8")
    lines = text.rstrip("\n").split("\n")
    if len(lines) > MAX_LINES:
        problems.append("%d lines (limit %d)" % (len(lines), MAX_LINES))
    front, end = parse_front(lines)
    if front is None:
        return problems + ["missing or unclosed YAML front matter"]
    if list(front) != FRONT_KEYS:
        problems.append("front matter keys must be exactly %s, got %s" % (FRONT_KEYS, list(front)))
    record = next((m for m in registry["modules"] if m["name"] == module), None)
    if front.get("name") != module:
        problems.append("name %r does not match directory %r" % (front.get("name"), module))
    if record and front.get("lane") != record["lane"]:
        problems.append("lane %r differs from registry %r" % (front.get("lane"), record["lane"]))
    hits = pipelines.get("module_hits", dict()).get(module, 0)
    if front.get("empirical_hits") != str(hits):
        problems.append("empirical_hits %r differs from pipelines.json module_hits %d" % (front.get("empirical_hits"), hits))
    if not FLOW_LIST.match(front.get("modality", "")):
        problems.append("modality must be a YAML flow list such as [bulk_rnaseq, scrnaseq]: %r" % front.get("modality"))
    declared_modality = set(x.strip() for x in front.get("modality", "").strip("[]").split(",") if x.strip())
    if declared_modality != module_modalities(pipelines, module):
        problems.append("modality %s differs from pipelines.json %s"
                        % (sorted(declared_modality), sorted(module_modalities(pipelines, module))))
    description = front.get("description", "").strip(chr(34))
    if not 60 <= len(description) <= 200:
        problems.append("description must be 60-200 characters (%d)" % len(description))
    body = lines[end + 1:]
    headings, in_code = [], False
    for line in body:
        if line.startswith("```"):
            in_code = not in_code
        elif not in_code and line.startswith("#"):
            headings.append(line)
    if headings != ["## " + s for s in SECTIONS]:
        problems.append("headings must be exactly the six sections in order; got %s" % headings)
    for pattern in FORBIDDEN:
        if re.search(pattern, text, re.IGNORECASE):
            problems.append("forbidden wording: %s" % pattern.replace("\\b", ""))
    block = re.search(r"```json\n(.*?)\n```", text, re.DOTALL)
    flags = declared_flags(module)
    if not block:
        problems.append("no ```json calling example")
    else:
        try:
            example = json.loads(block.group(1))
        except ValueError as exc:
            problems.append("calling example is not valid JSON: %s" % exc)
            example = None
        if example is not None:
            if not isinstance(example, dict) or example.get("module") != module:
                problems.append("calling example must be an object with module %r" % module)
            elif set(example) - {"module", "args", "engine", "study_contract"}:
                problems.append("calling example has keys outside omicstat_run: %s"
                                % sorted(set(example) - {"module", "args", "engine", "study_contract"}))
            elif not isinstance(example.get("args"), dict):
                problems.append("calling example needs an args object")
            else:
                unknown = sorted(k for k in example["args"] if k.lstrip("-") not in flags)
                if unknown:
                    problems.append("example args not declared by the module: %s" % unknown)
                missing = sorted(required_flags(module) - {k.lstrip("-") for k in example["args"]})
                if missing:
                    problems.append("calling example omits required flag(s): %s" % ["--" + f for f in missing])
    unknown_flags = sorted(set(CLI_FLAG.findall(text)) - flags)
    if unknown_flags:
        problems.append("flags not declared by the module: %s" % ["--" + f for f in unknown_flags])
    return problems


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paths", nargs="*", type=Path)
    parser.add_argument("--all", action="store_true", help="every SKILL.md already in the calling format")
    args = parser.parse_args()
    registry = build_registry(module_records(ROOT), ROOT)
    pipelines = load_pipelines(ROOT / "skills/omicstat/pipelines.json")
    paths = list(args.paths)
    if args.all:
        paths += [p for p in sorted((ROOT / "skills").glob("*/SKILL.md"))
                  if p.parent.name != "omicstat" and "## Minimal Calling Example" in p.read_text(encoding="utf-8")]
    failed = 0
    for path in paths:
        problems = check(path.resolve(), registry, pipelines)
        status = "FAIL" if problems else "PASS"
        failed += bool(problems)
        print("%s %s" % (status, path))
        for problem in problems:
            print("  - " + problem)
    print("%d file(s) checked, %d failed" % (len(paths), failed))
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
