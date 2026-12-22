"""Snapshots of the ledger: the one file here that cannot be computed again.

The terrain can be rebuilt from the libraries and the vectors from the text.  A recorded value exists once.  Work
that runs unattended will sooner or later write something wrong in bulk, and what makes that survivable is the same
thing that makes an experiment loop safe to leave running overnight: going back one step is cheap and always
possible.  A snapshot is that step for the ledger.

It is taken with SQLite's online backup, which is safe while the daemon is writing, and it only counts after it has
been opened and looked at:
  * the copy passes SQLite's integrity check and is a ledger of the current format;
  * nothing the ledger promises never to lose has become fewer since the snapshot before.  Passages are immutable,
    value versions are only added, sources, notes and events are never deleted — so a ledger in which one of them
    shrank was damaged or rewritten.  While that stands unexplained, no older snapshot is pruned.
A ledger that has not changed makes no new file.  Every snapshot that was kept, refused or pruned is one line in
snapshots.tsv, so the history of the backups survives the backups themselves.

Kept: every snapshot of the last 24 hours, the last of each day for 35 days, the last of each month for ever.
The newest one is also copied to a second physical disk when LABEV_MIRROR (or mirror=) names a folder there:
snapshots that share a disk with the ledger do not survive that disk.

Going back:  stop the daemon, copy the snapshot over state/evidence.db, delete evidence.db-wal and evidence.db-shm,
start the daemon, then `python tools/keeper.py snapshot --accept-shrink` to say the step back was meant.
"""
from __future__ import annotations

import datetime as _dt
import hashlib
import json
import os
import re
import shutil
import sqlite3
from pathlib import Path

from .store import HOME, SCHEMA_VERSION

GROW_ONLY = ("passage", "value", "source", "note", "event")      # rows are added to these, never removed
COUNTED = ("project",) + GROW_ONLY
KEEP_ALL_HOURS = 24
KEEP_DAILY_DAYS = 35
_NAME = re.compile(r"evidence\.(\d{8}-\d{6})\.db$")
_STAMP = "%Y%m%d-%H%M%S"
LOG_COLUMNS = ("when", "status", "file", "bytes", "sha256", "counts", "note")


def snapshot_dir(home: Path = HOME) -> Path:
    return home / "backups" / "ledger"


def _sha(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def inspect(path: Path) -> dict:
    """Open a snapshot as the fixed file it is and say what is in it.  Raises when it is not a sound ledger."""
    c = sqlite3.connect(f"{path.resolve().as_uri()}?immutable=1", uri=True)
    try:
        verdict = c.execute("PRAGMA quick_check").fetchone()[0]
        if verdict != "ok":
            raise ValueError(f"integrity check says: {verdict}")
        version = c.execute("PRAGMA user_version").fetchone()[0]
        if version != SCHEMA_VERSION:
            raise ValueError(f"ledger format {version}, this code writes {SCHEMA_VERSION}")
        return {t: c.execute(f"SELECT count(*) FROM {t}").fetchone()[0] for t in COUNTED}
    finally:
        c.close()


def history(folder: Path) -> list[dict]:
    log = folder / "snapshots.tsv"
    if not log.is_file():
        return []
    rows = []
    for line in log.read_text(encoding="utf-8").splitlines()[1:]:
        cells = line.split("\t")
        if len(cells) == len(LOG_COLUMNS):
            rows.append(dict(zip(LOG_COLUMNS, cells)))
    return rows


def latest(folder: Path) -> dict | None:
    """The last snapshot that was judged (kept or refused) — what the next one is compared with."""
    return next((r for r in reversed(history(folder)) if r["status"] in ("kept", "shrank")), None)


ACCEPTED = "a step back, accepted"


def unexplained_shrink(folder: Path) -> bool:
    """True from a snapshot that shrank until somebody says the step back was meant."""
    for r in reversed(history(folder)):
        if r["status"] == "shrank":
            return True
        if r["status"] == "kept" and r["note"].startswith(ACCEPTED):
            return False
    return False


def _log(folder: Path, status: str, file: str = "", size: int = 0, sha: str = "", counts: dict | None = None,
         note: str = "") -> dict:
    row = {"when": _dt.datetime.now().strftime("%Y-%m-%d %H:%M:%S"), "status": status, "file": file,
           "bytes": str(size), "sha256": sha, "counts": json.dumps(counts or {}, sort_keys=True),
           "note": note.replace("\t", " ").replace("\n", " ")}
    log = folder / "snapshots.tsv"
    new = not log.is_file()
    with open(log, "a", encoding="utf-8", newline="\n") as f:
        if new:
            f.write("\t".join(LOG_COLUMNS) + "\n")
        f.write("\t".join(row[k] for k in LOG_COLUMNS) + "\n")
    return row


def _prune(folder: Path, now: _dt.datetime) -> list[str]:
    files = sorted(p for p in folder.iterdir() if _NAME.search(p.name))
    stamps = {p: _dt.datetime.strptime(_NAME.search(p.name).group(1), _STAMP) for p in files}
    last_of_day: dict[str, Path] = {}
    last_of_month: dict[str, Path] = {}
    for p in files:                                    # sorted, so the last one seen wins
        last_of_day[stamps[p].strftime("%Y%m%d")] = p
        last_of_month[stamps[p].strftime("%Y%m")] = p
    gone = []
    for p in files:
        age = now - stamps[p]
        keep = (age <= _dt.timedelta(hours=KEEP_ALL_HOURS)
                or (age <= _dt.timedelta(days=KEEP_DAILY_DAYS) and last_of_day[stamps[p].strftime("%Y%m%d")] == p)
                or last_of_month[stamps[p].strftime("%Y%m")] == p)
        if not keep:
            p.unlink()
            gone.append(p.name)
    return gone


def _mirror(snap: Path, sha: str, counts: dict, mirror: Path) -> str:
    """-> '' when the copy on the second disk is the snapshot, else why it is not."""
    try:
        mirror.mkdir(parents=True, exist_ok=True)
        tmp = mirror / "evidence.latest.db.tmp"
        shutil.copyfile(snap, tmp)
        if _sha(tmp) != sha:
            tmp.unlink()
            return "the copy on the second disk does not match the snapshot"
        os.replace(tmp, mirror / "evidence.latest.db")
        (mirror / "evidence.latest.json").write_bytes(json.dumps(
            {"snapshot": snap.name, "sha256": sha, "counts": counts,
             "copied": _dt.datetime.now().strftime("%Y-%m-%d %H:%M:%S")}, indent=1).encode("utf-8"))
        return ""
    except OSError as exc:
        return f"second disk not written ({type(exc).__name__}: {exc})"


def snapshot(home: Path = HOME, mirror: str | Path | None = None, accept_shrink: bool = False) -> dict:
    """Take one snapshot if the ledger changed.  -> the line written to snapshots.tsv, or {'status': 'unchanged'}."""
    ledger = home / "evidence.db"
    folder = snapshot_dir(home)
    folder.mkdir(parents=True, exist_ok=True)
    mirror = Path(mirror) if mirror else (Path(os.environ["LABEV_MIRROR"]) if os.environ.get("LABEV_MIRROR") else None)
    now = _dt.datetime.now()
    tmp = folder / f".taking-{os.getpid()}.db"
    try:
        src = sqlite3.connect(ledger, timeout=15)
        dst = sqlite3.connect(tmp)
        try:
            src.execute("PRAGMA query_only=1")
            src.backup(dst)
        finally:
            dst.close()
            src.close()
        counts = inspect(tmp)
        sha = _sha(tmp)
    except (sqlite3.Error, ValueError, OSError) as exc:
        tmp.unlink(missing_ok=True)
        return _log(folder, "failed", note=f"{type(exc).__name__}: {exc}")
    prev = latest(folder)
    paused = unexplained_shrink(folder)
    if prev and prev["sha256"] == sha:
        tmp.unlink()
        if accept_shrink and paused:
            return _log(folder, "kept", prev["file"], int(prev["bytes"]), sha, counts, ACCEPTED)
        return {"status": "unchanged", "file": prev["file"], "sha256": sha, "counts": json.dumps(counts, sort_keys=True)}
    before = json.loads(prev["counts"]) if prev else {}
    shrank = {t: (before[t], counts[t]) for t in GROW_ONLY if t in before and counts[t] < before[t]}
    name = f"evidence.{now.strftime(_STAMP)}.db"
    os.replace(tmp, folder / name)
    notes = []
    if mirror:
        problem = _mirror(folder / name, sha, counts, mirror)
        if problem:
            notes.append(problem)
    size = (folder / name).stat().st_size
    if shrank and not accept_shrink:
        notes.insert(0, "fewer rows than the snapshot before in " + ", ".join(f"{t} ({a} -> {b})" for t, (a, b) in shrank.items())
                     + ": nothing older is pruned until this is explained (keeper.py snapshot --accept-shrink)")
        return _log(folder, "shrank", name, size, sha, counts, "; ".join(notes))
    if accept_shrink and (shrank or paused):
        notes.insert(0, ACCEPTED + "".join(f": {t} {a} -> {b}" for t, (a, b) in shrank.items()))
    row = _log(folder, "kept", name, size, sha, counts, "; ".join(notes))
    if not unexplained_shrink(folder):
        for gone in _prune(folder, now):
            _log(folder, "pruned", gone)
    return row
