"""PreToolUse hook: ask before Codex only when dispatches bunch up.

- Only a real dispatch counts: codex_batch.py review / review-batch / run-batch, the legacy
  launcher scripts, a direct node codex.js launch, or `codex exec|review|resume|...`.
  Reading, grepping or testing the scripts never counts and never asks.
- Version / help checks never ask.
- Up to four dispatches within 60 seconds pass silently; the fifth gets the prompt.
"""
from __future__ import annotations

import json
import re
import sys
import time
from pathlib import Path

CODEX_START = re.compile(
    r"codex_batch\.py[\"']?\s+(review|review-batch|run-batch)\b"          # call-gpt dispatch subcommands
    r"|codex_run\.ps1|codex_exec\.sh|review_paths\.sh"                    # legacy call-gpt launchers
    r"|codex\.js"                                                         # direct node launch
    r"|(^|[\s;&|(\"'])codex(\.exe|\.cmd|\.ps1)?\s+(exec|e|review|resume|app-server|mcp)\b",
    re.IGNORECASE,
)
INFO_ONLY = re.compile(r"codex\.js\"?\s+(--version|-V|--help|-h)\b", re.IGNORECASE)
STATE = Path(__file__).with_name("recent_launches.json")
WINDOW_SEC = 60
FREE_PER_WINDOW = 4


def recent_launches(now: float) -> list[float]:
    try:
        stamps = json.loads(STATE.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return []
    return [t for t in stamps if isinstance(t, (int, float)) and now - t < WINDOW_SEC]


def main() -> None:
    try:
        payload = json.loads(sys.stdin.buffer.read().decode("utf-8", "replace") or "{}")
    except ValueError:
        return
    cmd = str((payload.get("tool_input") or {}).get("command") or "")
    if not CODEX_START.search(cmd):
        return
    if INFO_ONLY.search(cmd) and "codex_batch.py" not in cmd:
        return
    now = time.time()
    stamps = recent_launches(now)
    STATE.write_text(json.dumps(stamps + [now]), encoding="utf-8")
    if len(stamps) < FREE_PER_WINDOW:
        return
    out = {"hookSpecificOutput": {
        "hookEventName": "PreToolUse",
        "permissionDecision": "ask",
        "permissionDecisionReason": "一分钟内第 5 次派活给 Codex，按用户规定（2026-12-16）需要用户本人点允许。",
    }}
    sys.stdout.buffer.write(json.dumps(out, ensure_ascii=False).encode("utf-8"))


if __name__ == "__main__":
    main()
