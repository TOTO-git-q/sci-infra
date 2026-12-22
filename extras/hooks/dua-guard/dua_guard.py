"""PreToolUse hook: before work leaves for a model that is not cleared for restricted data, look at where it points.

The standing rule: data under a DUA goes to Claude only, never to AGY, Codex or AI Studio.  A sentence in an
instruction file holds for as long as somebody is reading it, and an agent working through the night is exactly the
case where nobody is.  So the rule is checked at the three doors themselves.

A call is one of the doors when it is
  * the Antigravity tool (mcp__antigravity__ask_antigravity) or a direct `agy` command,
  * a command that sends a question to AI Studio (ask_studio.mjs),
  * a command that dispatches Codex (the pattern codex-guard uses, read from codex-guard, not copied here).
It points at restricted data when a folder or file it names (its working folder, a path in the command, a path
mentioned in the prompt) lies inside a project that the evidence ledger holds as DUA-restricted, or carries the
name of a restricted dataset.  Both lists live elsewhere and are only read here: the projects in lab-evidence's
ledger (project.dua, project.root), the dataset names in AmeHarness's config (dua.patterns).  This file keeps no
list of its own, so there is nothing here that can fall out of step with them.

Then the user is asked, and told what matched.  The hook does not refuse by itself: it sees paths, not content, and
a new project counts as restricted until somebody clears it.  With nobody there to answer, asking means waiting,
which is the safe direction.  Each time it asks is one line in asked.tsv.

    python dua_guard.py --selftest     made-up calls through the real decision; exit 0 when each is judged right
"""
from __future__ import annotations

import importlib.util
import json
import os
import re
import sqlite3
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEDGER = Path(os.environ.get("LABEV_HOME") or HERE.parents[2] / "src/lab-evidence/state") / "evidence.db"
HARNESS_DEFAULTS = HERE / "rules.json"
CODEX_GUARD = HERE.parent / "codex-guard" / "codex_guard.py"
ASKED = HERE / "asked.tsv"

AGY_TOOL = "mcp__antigravity__ask_antigravity"
AGY_CLI = re.compile(r"(^|[\s;&|(\"'\\/])agy(\.exe)?[\"']?\s+\S", re.IGNORECASE)
ASK_STUDIO = re.compile(r"ask_studio\.mjs", re.IGNORECASE)
PATHISH = re.compile(r"""(?:[A-Za-z]:[\\/]|\\\\|~[\\/]|/(?=[\w.~-]))[^\s"'<>|;,)(`]*""")


# ---------------------------------------------------------------- the two lists, read where they live
def restricted_projects() -> list[tuple[str, str]] | None:
    """(project, folder) for every DUA-restricted project that has a folder; None when the ledger cannot be read."""
    try:
        c = sqlite3.connect(LEDGER, timeout=1)
        try:
            c.execute("PRAGMA query_only=1")
            rows = c.execute("SELECT id, root FROM project WHERE dua=1 AND root<>''").fetchall()
        finally:
            c.close()
    except sqlite3.Error:
        return None
    return [(pid, norm(root)) for pid, root in rows if norm(root)]


def dataset_patterns() -> list[re.Pattern] | None:
    """AmeHarness's names of restricted datasets (its defaults, replaced by its own override file when there is one)."""
    try:
        cfg = json.loads(HARNESS_DEFAULTS.read_text(encoding="utf-8"))
        override = Path(os.environ.get("AME5_DATA") or cfg.get("data") or "") / "config.json"
        if override.is_file():
            cfg = {**cfg, **json.loads(override.read_text(encoding="utf-8"))}
        return [re.compile(p, re.IGNORECASE) for p in cfg["dua"]["patterns"]]
    except (OSError, ValueError, KeyError, TypeError, re.error):
        return None


def codex_dispatch() -> re.Pattern | None:
    try:
        spec = importlib.util.spec_from_file_location("codex_guard", CODEX_GUARD)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod.CODEX_START
    except Exception:
        return None


# ---------------------------------------------------------------- one call
def norm(path: str) -> str:
    p = str(path or "").strip().strip("\"'").replace("\\", "/")
    if p.startswith("~/"):
        p = Path.home().as_posix() + p[1:]
    m = re.match(r"^/([A-Za-z])/", p)            # a Git Bash path: /e/dev/x is E:/dev/x
    if m:
        p = f"{m.group(1)}:/{p[3:]}"
    return p.rstrip("/").lower()


def door(tool: str, tin: dict, codex: re.Pattern | None) -> tuple[str, str, bool] | None:
    """-> (which model the call goes to, the text to read paths from, whether that text is a command line)."""
    if tool == AGY_TOOL:
        return "Antigravity", f"{tin.get('cwd') or ''}\n{tin.get('prompt') or ''}", False
    if tool in ("Bash", "PowerShell"):
        cmd = str(tin.get("command") or "")
        if ASK_STUDIO.search(cmd):
            return "AI Studio", cmd, True
        if AGY_CLI.search(cmd):
            return "Antigravity", cmd, True
        if codex is not None and codex.search(cmd):
            return "Codex", cmd, True
    return None


def findings(text: str, is_command: bool, folders: list[str], projects, patterns) -> list[str]:
    """What in this call points at restricted data, said so that the user can judge it."""
    why: list[str] = []
    named = [f for f in folders if f] + PATHISH.findall(text)
    seen = set()
    for raw in named:
        p = norm(raw)
        if not p or p in seen:
            continue
        seen.add(p)
        hit = next((pid for pid, root in projects or [] if p == root or p.startswith(root + "/")), None)
        if hit:
            why.append(f"{raw} 在受限课题「{hit}」的文件夹里")
            continue
        pat = next((x for x in patterns or [] if x.search(p)), None)
        if pat:
            why.append(f"{raw} 的路径里有受限数据集的名字（{pat.search(p).group(0)}）")
    if is_command and not why:                   # a command line is flags and file names, not prose: read all of it
        pat = next((x for x in patterns or [] if x.search(text)), None)
        if pat:
            why.append(f"命令里出现了受限数据集的名字（{pat.search(text).group(0)}）")
    return why


def decide(payload: dict, projects, patterns, codex) -> tuple[str, list[str]] | None:
    """-> (door, reasons) when the user has to be asked, else None."""
    hit = door(str(payload.get("tool_name") or ""), payload.get("tool_input") or {}, codex)
    if hit is None:
        return None
    model, text, is_command = hit
    if projects is None and patterns is None:
        return model, ["守卫读不到受限课题表（lab-evidence 账本）也读不到数据集名单（AmeHarness 配置），无法判断这次调用指向哪里"]
    why = findings(text, is_command, [str(payload.get("cwd") or "")], projects, patterns)
    return (model, why) if why else None


def main() -> None:
    try:
        payload = json.loads(sys.stdin.buffer.read().decode("utf-8", "replace") or "{}")
    except ValueError:
        return
    codex = codex_dispatch()
    if door(str(payload.get("tool_name") or ""), payload.get("tool_input") or {}, codex) is None:
        return                                   # not one of the doors: nothing was read, nothing is said
    verdict = decide(payload, restricted_projects(), dataset_patterns(), codex)
    if verdict is None:
        return
    model, why = verdict
    try:
        new = not ASKED.is_file()
        with open(ASKED, "a", encoding="utf-8", newline="\n") as f:
            if new:
                f.write("when\tdoor\tsession_folder\twhy\n")
            f.write(f"{time.strftime('%Y-%m-%d %H:%M:%S')}\t{model}\t{payload.get('cwd') or ''}\t{' | '.join(why)}\n")
    except OSError:
        pass
    reason = (f"这次调用要把活交给 {model}，它没有获准接触 DUA 数据，而调用指向了受限内容：" + "；".join(why[:4])
              + ("……" if len(why) > 4 else "")
              + "。确认交出去的东西里没有行级数据、ID、小于 10 的格子再放行。"
              + ("课题其实不含受限数据的话，用 lab-evidence 的 brief(project=…, dua=false) 解除，以后就不再问。"
                 if any("受限课题" in w for w in why) else ""))
    out = {"hookSpecificOutput": {"hookEventName": "PreToolUse", "permissionDecision": "ask",
                                  "permissionDecisionReason": reason}}
    sys.stdout.buffer.write(json.dumps(out, ensure_ascii=False).encode("utf-8"))


# ---------------------------------------------------------------- the guard tested as it runs
def selftest() -> int:
    projects, patterns, codex = restricted_projects(), dataset_patterns(), codex_dispatch()
    fake_root = "e:/_dua_guard_selftest/cohort"
    with_fake = (projects or []) + [("selftest", fake_root)]
    name = patterns[0].pattern.strip("\\b") if patterns else "mimic"
    cases = [  # (what, payload, projects to judge with, must the user be asked?)
        ("AGY started inside a restricted project", {"tool_name": AGY_TOOL, "cwd": "E:\\_dua_guard_selftest\\cohort\\analysis",
                                                     "tool_input": {"prompt": "summarise the tables"}}, with_fake, True),
        ("AGY told to read a file of a restricted dataset", {"tool_name": AGY_TOOL, "cwd": "E:\\tmp\\plain",
                                                            "tool_input": {"prompt": f"read E:\\data\\{name}\\derived\\cohort.csv"}}, projects, True),
        ("AI Studio given a file from a restricted project", {"tool_name": "Bash", "cwd": "E:\\tmp\\plain", "tool_input": {
            "command": 'node "D:/research/tools/ask-studio/ask_studio.mjs" --file /e/_dua_guard_selftest/cohort/t1.csv'}}, with_fake, True),
        ("AGY asked an ordinary question from an ordinary folder", {"tool_name": AGY_TOOL, "cwd": "E:\\tmp\\plain",
                                                                   "tool_input": {"prompt": "what does this error message mean?"}}, with_fake, False),
        ("an ordinary command inside a restricted project", {"tool_name": "Bash", "cwd": "E:\\_dua_guard_selftest\\cohort",
                                                            "tool_input": {"command": "git status"}}, with_fake, False),
    ]
    if codex is not None:
        cases.append(("Codex dispatched inside a restricted project", {"tool_name": "Bash", "cwd": "E:\\_dua_guard_selftest\\cohort", "tool_input": {
            "command": "python codex_batch.py review --prompt-file q.md"}}, with_fake, True))
    results = []
    for what, payload, projs, want in cases:
        asked = decide(payload, projs, patterns, codex) is not None
        results.append({"case": what, "asked": asked, "right": asked == want})
    sources = {"ledger": projects is not None, "dataset_names": patterns is not None, "codex_pattern": codex is not None}
    good = all(r["right"] for r in results) and all(sources.values())
    print(json.dumps({"ok": good, "sources_readable": sources, "restricted_projects_with_folder": len(projects or []),
                      "cases": results}, ensure_ascii=False, indent=1))
    return 0 if good else 1


if __name__ == "__main__":
    if "--selftest" in sys.argv[1:]:
        sys.stdout.reconfigure(encoding="utf-8")
        sys.exit(selftest())
    try:
        main()
    except Exception:       # a guard that crashes must not block ordinary work; --selftest (run daily) shows it broken
        pass
