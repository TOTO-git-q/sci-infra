"""Who is who: which agents are cleared for restricted data, and which code is answering.

CLEARED_AGENTS is the whole list of agents that may see access-restricted (DUA) projects.  The server judges every
client by it and the keeper judges every registration by it; nothing else decides clearance.

code_id() is one short id for the program text of the server.
A result is only as reproducible as the code that produced it is known.  The daemon computes this id once, when it
starts, and says it at /health; the keeper computes it again from the files on disk.  When the two differ, the
process that answers is older than the code on disk, and whatever it writes belongs to no commit — the same reason
an experiment log records the commit beside every number.  The id covers server.py and labev/*.py: the text that
decides what a tool call does.
"""
from __future__ import annotations

import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CLEARED_AGENTS = frozenset({"claude"})


def code_files(root: Path = ROOT) -> list[Path]:
    return [root / "server.py", *sorted((root / "labev").glob("*.py"))]


def code_id(root: Path = ROOT) -> str:
    h = hashlib.sha256()
    for f in code_files(root):
        h.update(f.name.encode("utf-8") + b"\0")
        h.update(f.read_bytes().replace(b"\r\n", b"\n") + b"\0")     # a checkout that changed line endings is the same code
    return h.hexdigest()[:12]
