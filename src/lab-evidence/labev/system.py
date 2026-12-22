"""What the keeper found, said to the session that is about to rely on it.

tools/keeper.py tests the system's promises once a day and writes the answers to health.json.  brief() is the first
call of a working session, so this is where a fault is told: to the first agent that could be misled by it, at the
moment it starts, instead of to whoever happens to audit the machine next.

Silence means every check passed recently.  It never means nobody looked: when the keeper itself has gone quiet,
that is the thing reported.  A ledger with no health.json beside it (a test home, a machine without the keeper) has
nothing to report.
"""
from __future__ import annotations

import datetime as _dt
import json
from pathlib import Path

from .store import HOME, ago

QUIET_AFTER_HOURS = 36      # the keeper checks every 20 h; past this its scheduled task is probably gone


def report(home: Path = HOME) -> str:
    path = home / "health.json"
    try:
        health = json.loads(path.read_text(encoding="utf-8"))
        checked = _dt.datetime.strptime(health["checked"], "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=_dt.timezone.utc)
        checks = health["checks"]
    except (OSError, ValueError, KeyError):
        return ""
    hours = (_dt.datetime.now(_dt.timezone.utc) - checked).total_seconds() / 3600
    bad = [c for c in checks if c.get("status") != "ok"]
    if hours > QUIET_AFTER_HOURS:
        return (f"\n\nSYSTEM  the keeper last checked this machine {ago(health['checked'])}; nothing below was verified "
                f"since. Its scheduled task may be gone: python tools/keeper.py install")
    if not bad:
        return ""
    out = [f"\n\nSYSTEM  {len(bad)} of {len(checks)} checks need a look (keeper, {ago(health['checked'])})"]
    for c in bad:
        out.append(f"  {'✗' if c.get('status') == 'fail' else '!'} {c.get('line', '')}")
        if c.get("fix"):
            out.append(f"      → {c['fix']}")
    return "\n".join(out)
