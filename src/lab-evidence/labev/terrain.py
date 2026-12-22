"""Refresh the local terrain from consistent snapshots of a remote library host."""
import argparse
import ctypes
import hashlib
import json
import lzma
import os
import shlex
import shutil
import sqlite3
import subprocess
import sys
import threading
import time
from collections import deque
from contextlib import closing, contextmanager
from datetime import datetime, timedelta
from pathlib import Path

from .store import HOME

HOST = os.environ.get("LABEV_GT103") or ""       # ssh target that holds the libraries; empty = build locally
LOCAL_ONLY = "terrain: no remote library host (LABEV_GT103 is not set); build it locally with build_corpus.py"
LIBS = ("omics", "vaccine", "clinical")
REMOTE_LIBS = "~/literature/libs"
REMOTE_CACHE = "~/.cache/labev-terrain"
BLOCK = 1 << 18
ROOT = Path(__file__).resolve().parents[1]
NO_WINDOW = getattr(subprocess, "CREATE_NO_WINDOW", 0)
STEPS = [
    (["build_corpus.py", "assemble"], 3600, True),
    (["tools/fetch_abstracts.py"], 1200, False),
    (["build_corpus.py", "abstracts"], 600, True),
    (["build_corpus.py", "embed"], 21600, True),
    (["build_corpus.py", "finish"], 3600, True),
]

REMOTE_PROGRAM = r"""
import hashlib, json, lzma, shutil, sqlite3, subprocess, sys
from contextlib import closing
from pathlib import Path

cmd = json.load(sys.stdin)
cache = Path(cmd["cache"]).expanduser()
block = cmd["block"]
if cmd["op"] == "snapshot":
    cache.mkdir(parents=True, exist_ok=True)
    result = {}
    for lib in cmd["libs"]:
        path = cache / (lib + ".sqlite")
        tmp = path.with_suffix(".sqlite.tmp")
        tmp.unlink(missing_ok=True)
        src = Path(cmd["src"]).expanduser() / path.name
        with closing(sqlite3.connect(src.resolve().as_uri() + "?mode=ro", uri=True)) as db:
            with closing(sqlite3.connect(tmp)) as dst:
                db.backup(dst)
        tmp.replace(path)
        digest = hashlib.sha256()
        hashes = []
        with path.open("rb") as f:
            while data := f.read(block):
                digest.update(data)
                hashes.append(hashlib.sha256(data).hexdigest())
        result[lib] = dict(bytes=path.stat().st_size, sha256=digest.hexdigest(), blocks=hashes)
    print(json.dumps(result))
elif cmd["op"] == "blocks":
    def write_blocks(out):
        with (cache / (cmd["lib"] + ".sqlite")).open("rb") as f:
            for i in cmd["idx"]:
                f.seek(i * block)
                out.write(f.read(block))

    if shutil.which("xz"):
        with subprocess.Popen(["xz", "-1", "-T0", "-c"], stdin=subprocess.PIPE,
                              creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0)) as proc:
            write_blocks(proc.stdin)
        sys.exit(proc.returncode)
    else:
        with lzma.LZMAFile(sys.stdout.buffer, "wb", preset=1) as out:
            write_blocks(out)
else:
    raise ValueError(cmd["op"])
"""


def _remote(cmd: dict, timeout: float) -> bytes:
    """Send JSON separately so paths never need shell interpolation."""
    argv = ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=10", HOST,
            "python3", "-c", shlex.quote(REMOTE_PROGRAM)]
    try:
        result = subprocess.run(argv, input=json.dumps(cmd).encode(), capture_output=True,
                                timeout=timeout, creationflags=NO_WINDOW, check=True)
    except (subprocess.CalledProcessError, subprocess.TimeoutExpired) as exc:
        tail = (exc.stderr or b"")[-2000:].decode("utf8", "replace")
        raise RuntimeError(f"ssh {cmd['op']} failed ({getattr(exc, 'returncode', 'timeout')}): {tail}") from exc
    return result.stdout


def _stamp(path):
    stat = path.stat()
    return dict(bytes=stat.st_size, mtime_ns=stat.st_mtime_ns)


def _hash(path):
    digest = hashlib.sha256()
    with path.open("rb") as f:
        while data := f.read(BLOCK):
            digest.update(data)
    return digest.hexdigest()


def _rebuild(lib, path, info, count, full):
    """Reuse matching blocks in place in the candidate, then fill its gaps."""
    part = path.with_suffix(".sqlite.part")
    missing = []
    with part.open("wb") as out:
        if full or not path.exists():
            missing = list(range(len(info["blocks"])))
        else:
            with path.open("rb") as old:
                for i, expected in enumerate(info["blocks"]):
                    data = old.read(BLOCK)
                    if hashlib.sha256(data).hexdigest() == expected:
                        out.seek(i * BLOCK)
                        out.write(data)
                    else:
                        missing.append(i)
        for start in range(0, len(missing), 512):
            idx = missing[start:start + 512]
            packed = _remote(dict(op="blocks", lib=lib, cache=REMOTE_CACHE, block=BLOCK, idx=idx), 900)
            count["compressed"] += len(packed)
            data = memoryview(lzma.decompress(packed))
            count["raw"] += len(data)
            for j, i in enumerate(idx):
                out.seek(i * BLOCK)
                out.write(data[j * BLOCK:(j + 1) * BLOCK])
        out.truncate(info["bytes"])
    if _hash(part) != info["sha256"]:
        return False
    os.replace(part, path)
    return True


def _sync(counts, cache):
    """Cache only verified local hashes, independently of build success."""
    staging = HOME / "import_staging"
    staging.mkdir(exist_ok=True)
    snapshots = json.loads(_remote(dict(op="snapshot", libs=list(LIBS), src=REMOTE_LIBS,
                                        cache=REMOTE_CACHE, block=BLOCK), 900))
    for lib in LIBS:
        counts[lib] = dict(compressed=0, raw=0)
        info = snapshots[lib]
        path = staging / f"{lib}.sqlite"
        digest = None
        if path.exists():
            stamp = _stamp(path)
            saved = cache.get(lib, {})
            if all(saved.get(k) == v for k, v in stamp.items()):
                digest = saved.get("sha256")
            digest = digest or _hash(path)
        if digest != info["sha256"]:
            try:
                try:
                    valid = _rebuild(lib, path, info, counts[lib], False)
                except lzma.LZMAError:
                    valid = False
                if not valid and not _rebuild(lib, path, info, counts[lib], True):
                    raise ValueError(f"{lib}: sha256 mismatch after full retry")
            finally:
                path.with_suffix(".sqlite.part").unlink(missing_ok=True)
        cache[lib] = dict(_stamp(path), sha256=info["sha256"])


def _now():
    return datetime.now()


def _read(name="terrain.json"):
    try:
        return json.loads((HOME / name).read_bytes())
    except (FileNotFoundError, ValueError):
        return {}


@contextmanager
def _guard():
    """Serialize short state edits and lock takeovers across processes."""
    HOME.mkdir(parents=True, exist_ok=True)
    with (HOME / "terrain.guard").open("a+b") as f:
        if os.name == "nt":
            import msvcrt
            msvcrt.locking(f.fileno(), msvcrt.LK_LOCK, 1)
        else:
            import fcntl
            fcntl.flock(f, fcntl.LOCK_EX)
        yield


def _update(**fields):
    with _guard():
        state = _read()
        state.setdefault("requested_at", None)
        state.setdefault("request_reason", "")
        state.update(fields)
        tmp = HOME / "terrain.json.tmp"
        tmp.write_text(json.dumps(state, indent=2), encoding="utf8")
        for attempt in range(20):
            try:
                os.replace(tmp, HOME / "terrain.json")
                return state
            except PermissionError:
                if attempt == 19:
                    raise
                time.sleep(.02)


def _alive(pid):
    if pid <= 0:
        return False
    if os.name != "nt":
        try:
            os.kill(pid, 0)
            return True
        except ProcessLookupError:
            return False
    kernel = ctypes.windll.kernel32
    kernel.OpenProcess.restype = ctypes.c_void_p
    handle = ctypes.c_void_p(kernel.OpenProcess(0x1000, False, pid))
    if not handle:
        return False
    try:
        code = ctypes.c_ulong()
        return bool(kernel.GetExitCodeProcess(handle, ctypes.byref(code))) and code.value == 259
    finally:
        kernel.CloseHandle(handle)


def _time(value):
    if not value:
        return datetime.min
    dt = datetime.fromisoformat(value)
    return dt.astimezone().replace(tzinfo=None) if dt.tzinfo else dt


def _running():
    lock = _read("terrain.lock")
    if _now() - _time(lock.get("started")) < timedelta(hours=8) and _alive(lock.get("pid", 0)):
        return lock
    return None


def _current(path, cache):
    """Compare against the published inputs even after an interrupted build."""
    with closing(sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True)) as db:
        row = db.execute("SELECT value FROM meta WHERE key='snapshots'").fetchone()
    snapshots = json.loads(row[0]) if row else {}
    return all(snapshots.get(lib, {}).get("sha256") == cache[lib]["sha256"] for lib in LIBS)


def _step(args, timeout, log):
    """Drain both streams while the main thread enforces a wall-clock deadline."""
    python = Path(sys.executable).with_name("python.exe")
    cmd = [str(python) if python.exists() else sys.executable, "-X", "utf8", "-u",
           *args, "--state", str(HOME)]
    with subprocess.Popen(cmd, cwd=ROOT, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, creationflags=NO_WINDOW, text=True,
                          encoding="utf8", errors="replace") as child:
        def drain():
            for line in child.stdout:
                log(line.rstrip())

        reader = threading.Thread(target=drain)
        reader.start()
        try:
            code = child.wait(timeout)
        except subprocess.TimeoutExpired:
            child.kill()
            child.wait()
            raise
        finally:
            reader.join()
        if code:
            raise RuntimeError(f"exit code {code}")


def _attempt(force, started):
    record = dict(started=started, seconds={}, bytes_fetched={}, failed_step=None, error="")
    cache = _read().get("staging", {})
    tail = deque(maxlen=20)
    fields = {}
    step = "sync"
    manifest = "corpus.manifest.json"
    with (HOME / "terrain.log").open("a", encoding="utf8") as stream:
        def log(message):
            for line in message.splitlines() or [""]:
                tail.append(f"{_now().isoformat(timespec='seconds')} {line}")
                print(tail[-1], file=stream, flush=True)

        try:
            log("sync")
            _sync(record["bytes_fetched"], cache)
            step = "manifest"
            before = _read(manifest)
            path = HOME / before["file"] if before.get("file") else None
            size = path.stat().st_size if path and path.exists() else 0
            if not force and size and _current(path, cache):
                record["state"] = "current"
            else:
                step = "disk"
                required = 3 * (size or (1 << 30))
                if shutil.disk_usage(HOME).free < required:
                    raise RuntimeError(f"need {required} bytes free on {HOME}")
                for args, timeout, fatal in STEPS:
                    step = args[1] if args[0] == "build_corpus.py" else Path(args[0]).stem
                    if args[0] == "-c" and len(args) > 2:
                        step = args[2]
                    log(f"starting {step}")
                    start = time.monotonic()
                    try:
                        _step(args, timeout, log)
                    except Exception as exc:
                        if fatal:
                            raise
                        log(f"{step} failed (continuing): {exc}")
                    finally:
                        record["seconds"][step] = round(time.monotonic() - start, 3)
                record["state"] = "ok"
            step = "manifest"
            after = _read(manifest)
            fields["last_ok"] = dict(ended=_now().isoformat(), version=after.get("corpus_version", "?"),
                                     papers_before=before.get("coverage", {}).get("papers", 0),
                                     papers_after=after.get("coverage", {}).get("papers", 0))
            log(record["state"])
        except Exception as exc:
            log(f"{step} failed: {exc}")
            record.update(state="failed", failed_step=step, error="\n".join(tail))
    record["ended"] = _now().isoformat()
    _update(last_attempt=record, staging=cache, **fields)
    return record


def follow(force: bool = False) -> dict:
    """Hold one lock across the run and at most one pending refresh."""
    path = HOME / "terrain.lock"
    with _guard():
        started = _now().isoformat()
        running = _running()
        if not running:
            path.unlink(missing_ok=True)
            owner = dict(pid=os.getpid(), started=started)
            with path.open("x", encoding="utf8") as f:
                json.dump(owner, f)
    if running:
        record = dict(state="already_running", started=started, ended=_now().isoformat(),
                      pid=running["pid"], failed_step=None, error="", seconds={}, bytes_fetched={})
        _update(last_attempt=record)
        return record
    for turn in range(2):
        record = None
        again = False
        try:
            record = _attempt(force, started)
        finally:
            # Decide and unlock atomically with respect to request writers.
            with _guard():
                if _read(path.name) == owner:
                    try:
                        if turn == 0 and record and record["state"] in ("ok", "current"):
                            again = _time(_read().get("requested_at")) > _time(started)
                    finally:
                        if not again:
                            path.unlink()
        if not again:
            return record
        started = _now().isoformat()


def follow_command(action: str = "follow") -> list[str]:
    """The command line of a detached follower. A process created through WMI does not inherit this process's
    environment, so the variables the follower reads travel on the command line itself."""
    pythonw = Path(sys.executable).with_name("pythonw.exe")
    keep = {k: os.environ[k] for k in ("LABEV_HOME", "LABEV_GT103", "LABEV_MODEL_DIR") if os.environ.get(k)}
    boot = (f"import os, runpy, sys; os.environ.update({keep!r}); sys.argv = ['labev.terrain', {action!r}]; "
            "runpy.run_module('labev.terrain', run_name='__main__', alter_sys=True)")
    return [str(pythonw) if pythonw.exists() else sys.executable, "-X", "utf8", "-B", "-c", boot]


def launch() -> int | None:
    """Start a follower in the background and return its pid.

    The keeper runs as a scheduled task with a five-minute limit, and Windows ends what a task started together
    with the task, while a first refresh takes longer than that. So on Windows the follower is created through WMI,
    the way daemon_silent.vbs starts the daemon (its parent is then WmiPrvSE, outside the task)."""
    cmd = follow_command()
    if os.name == "nt":
        script = ("$r = Invoke-CimMethod -ClassName Win32_Process -MethodName Create -Arguments "
                  "@{CommandLine = $env:LABEV_LAUNCH; CurrentDirectory = $env:LABEV_LAUNCH_DIR}; "
                  "if ($r.ReturnValue -eq 0) { $r.ProcessId } else { exit 3 }")
        env = dict(os.environ, LABEV_LAUNCH=subprocess.list2cmdline(cmd), LABEV_LAUNCH_DIR=str(ROOT))
        try:
            out = subprocess.run(["powershell.exe", "-NoProfile", "-NonInteractive", "-Command", script], env=env,
                                 stdin=subprocess.DEVNULL, capture_output=True, text=True, timeout=60,
                                 creationflags=NO_WINDOW)
            if out.returncode == 0 and out.stdout.strip().isdigit():
                return int(out.stdout.strip())
        except (OSError, subprocess.SubprocessError):
            pass                      # no WMI here: a detached child below is the next best thing
    flags = NO_WINDOW
    if os.name == "nt":
        flags |= subprocess.DETACHED_PROCESS | subprocess.CREATE_NEW_PROCESS_GROUP | subprocess.BELOW_NORMAL_PRIORITY_CLASS
    for extra in (getattr(subprocess, "CREATE_BREAKAWAY_FROM_JOB", 0), 0):
        try:
            return subprocess.Popen(cmd, cwd=ROOT, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                                    stderr=subprocess.DEVNULL, close_fds=True, creationflags=flags | extra).pid
        except OSError:
            if not extra:
                raise


def request(reason: str) -> str:
    """Persist the request before checking for an active follower."""
    if not HOST:
        return LOCAL_ONLY
    _update(requested_at=_now().isoformat(), request_reason=reason)
    running = _running()
    if running:
        since = _time(running["started"])
        return f"a terrain refresh is running since {since:%H:%M}; it runs once more afterwards to include this"
    return f"terrain refresh started (pid {launch()})"


def _due(last, now):
    due = now.replace(hour=6, minute=30, second=0, microsecond=0)
    if _time(last.get("started")) >= due:
        due += timedelta(days=1)
    if last.get("state") == "failed":
        due = max(due, _time(last.get("ended") or last["started"]) + timedelta(hours=6))
    return due


def _last(data):
    """The last attempt. A follower that left its lock but never wrote a result (killed, a power cut) counts as a
    failed attempt, so it is reported and waited out like any other failure instead of relaunched every tick."""
    last = data.get("last_attempt", {})
    lock = _read("terrain.lock")
    if lock.get("started") and _time(lock["started"]) > _time(last.get("started")) and not _running():
        return dict(state="failed", started=lock["started"], ended=lock["started"], failed_step="",
                    error=f"the follower (pid {lock.get('pid')}) stopped without recording a result")
    return last


def keeper_hook(state: dict) -> None:
    """Decide locally. Only the detached child contacts the library host."""
    if not HOST:
        return
    if _running():
        return
    data = _read()
    last = _last(data)
    now = _now()
    if _time(data.get("requested_at")) > _time(last.get("started")) or now >= _due(last, now):
        if launch() is not None:
            state["terrain_launched"] = time.time()


def _summary(data):
    ok = data.get("last_ok")
    if not ok:
        return "terrain: never refreshed"
    papers = ok["papers_after"]
    return (f"terrain {ok['version']}: last refreshed {ok['ended']} "
            f"({papers} papers, {papers - ok['papers_before']:+d})")


def _failure(last):
    lines = last.get("error", "").splitlines()
    for i, line in enumerate(lines):
        if line.endswith(f" starting {last.get('failed_step')}"):
            lines = lines[i + 1:]
            break
    first = next((line for line in lines if "error" in line.lower() or "failed:" in line.lower()),
                 lines[0] if lines else "")
    at = f" at {last['failed_step']}" if last.get("failed_step") else ""
    return f"last refresh failed{at}: {first}"


def check() -> dict:
    if not HOST:
        return dict(status="ok", line=LOCAL_ONLY, fix="")
    data = _read()
    last = _last(data)
    line = _summary(data)
    fix = f"python -m labev.terrain follow (log: {HOME / 'terrain.log'})"
    if last.get("state") == "failed":
        return dict(status="warn", line=f"terrain: {_failure(last)}", fix=fix)
    if last or data.get("last_ok"):
        if _now() - _time(data.get("last_ok", {}).get("ended")) >= timedelta(hours=36):
            return dict(status="warn", line=line + " (no success for 36 h)", fix=fix)
    return dict(status="ok", line=line, fix="")


def status_line() -> str:
    if not HOST:
        return LOCAL_ONLY
    data = _read()
    last = _last(data)
    line = _summary(data)
    running = _running()
    if running:
        line += f", running since {running['started']}"
    elif last.get("state") == "failed":
        line += ", " + _failure(last)
    now = _now()
    due = _due(last, now)
    return line + (f", next automatic {due:%Y-%m-%d %H:%M}" if due > now else ", next automatic due now")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("follow").add_argument("--force", action="store_true")
    commands.add_parser("status")
    commands.add_parser("request").add_argument("reason", nargs="+")
    args = parser.parse_args()
    if args.command == "follow":
        if not HOST:
            print(LOCAL_ONLY)
            return 2
        result = follow(args.force)
        print(json.dumps(result))
        return int(result["state"] == "failed")
    print(status_line() if args.command == "status" else request(" ".join(args.reason)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
