"""Engine execution and request guarding for the MCP facade.

Path guard
  Path-valued flags are known from each module's own --help ("--flag <path>")
  and every one of their values is guarded, whatever it looks like: relative
  extensionless paths, "~" expansion, comma lists.  Other values are guarded
  when they look like a path or contain a ".." component.  A guarded value is
  rendered as the absolute path that was checked, so what runs is what passed.

Execution
  run_process() starts the engine in its own session, gives the container
  router a fresh --cidfile, and polls: on timeout or cancellation it stops the
  container BY ID (docker kill) and then kills the process group BY PID.  A
  thread started for an MCP request learns about cancellation through the
  CANCEL context variable.  Budget bounds the post-run probes so a run cannot
  exceed its total time.
"""
from __future__ import annotations

import contextvars
import datetime as _dt
import logging
import os
import re
import signal
import subprocess
import tempfile
import threading
import time
import uuid
from typing import Any, Dict, Iterable, List, Optional, Sequence, Set, Tuple

log = logging.getLogger("omicstat-mcp")
IS_WINDOWS = os.name == "nt"

# Host control-plane variables; never handed to an engine process or container.
HOST_ONLY_ENV = ("OMICSTAT_RUN_STATE_PATH", "OMICSTAT_CIDFILE")
CANCEL: "contextvars.ContextVar[Optional[threading.Event]]" = contextvars.ContextVar(
    "omicstat_cancel", default=None)


class Cancelled(BaseException):
    """The MCP request was cancelled; the engine was stopped."""


class Budget:
    """A monotonic deadline shared by a run and its post-run probes."""

    def __init__(self, seconds: float):
        self.deadline = time.monotonic() + max(0.0, float(seconds))

    def remaining(self) -> float:
        return max(0.0, self.deadline - time.monotonic())

    def cap(self, seconds: float) -> int:
        """A probe timeout no longer than the remaining budget (at least 1 s)."""
        return max(1, int(min(float(seconds), self.remaining())))

    def exhausted(self) -> bool:
        return self.remaining() <= 0.0


# ---------------------------------------------------------------------------
# Path guard
# ---------------------------------------------------------------------------

_ABS_PATH = re.compile(r"^([A-Za-z]:[\\/]|\\\\|/)")
_REL_PATH = re.compile(r"^\.{0,2}[\\/]|[\\/][^\\/]+\.[A-Za-z0-9]{1,6}$")
_PATH_FLAG = re.compile(r"^\s*--([A-Za-z0-9][A-Za-z0-9-]*)\s+<path>", re.MULTILINE)
_SEP = re.compile(r"[\\/]")


def path_flags(help_text: str) -> Set[str]:
    """Flags whose --help line declares the <path> type (CONVENTIONS sec 14)."""
    return set(_PATH_FLAG.findall(help_text or ""))


def looks_like_path(value: str) -> bool:
    if not value or len(value) > 4096:
        return False
    if _ABS_PATH.search(value) or value.startswith("~"):
        return True
    if ".." in _SEP.split(value):
        return True
    # A relative path otherwise counts only with a separator AND an extension,
    # so that a label such as "mg/dL" is not mistaken for one.
    return bool(_REL_PATH.search(value))


def under_allowed_root(path: str, roots: Sequence[str]) -> bool:
    try:
        real = os.path.realpath(os.path.abspath(path))
    except Exception:                                          # noqa: BLE001
        return False
    for root in roots:
        root_abs = os.path.realpath(os.path.abspath(root))
        try:
            inside = os.path.commonpath([os.path.normcase(real), os.path.normcase(root_abs)]) == os.path.normcase(root_abs)
        except ValueError:
            inside = False
        if inside:
            return True
    return False


def has_link_or_reparse(path: str) -> bool:
    """Reject every existing component that could redirect an allowed path."""
    path = os.path.abspath(path)
    drive, tail = os.path.splitdrive(path)
    current = drive + os.sep if drive else os.sep
    for part in _SEP.split(tail):
        if not part:
            continue
        current = os.path.join(current, part)
        if not os.path.lexists(current):
            continue
        try:
            st = os.lstat(current)
        except OSError:
            return True
        if os.path.islink(current) or bool(getattr(st, "st_file_attributes", 0) & 0x400):
            return True
    return False


def guard_path(value: str, what: str, base: str, roots: Sequence[str]) -> str:
    """Refuse a path outside the roots or through a link; return the checked absolute path."""
    text = str(value)
    if any(part == ".." for part in _SEP.split(text)):
        raise ValueError("path refused: %s contains an explicit '..' component" % what)
    expanded = os.path.expanduser(text) if text.startswith("~") else text
    if expanded.startswith("~"):
        raise ValueError("path refused: %s = %r: unexpandable home reference" % (what, value))
    resolved = os.path.abspath(expanded if os.path.isabs(expanded) else os.path.join(base, expanded))
    if not under_allowed_root(resolved, roots):
        raise ValueError("path refused: %s = %r resolves outside the allowed roots (%s)"
                         % (what, value, "; ".join(roots)))
    if has_link_or_reparse(resolved):
        raise ValueError("path refused: %s traverses a symlink/junction/reparse point" % what)
    return resolved


def stringify(value: Any) -> str:
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, float):
        return repr(value) if value != int(value) else str(int(value))
    return str(value)


def build_argv(args: Dict[str, Any], known: Sequence[str], path_typed: Set[str], base: str,
               roots: Sequence[str], unknown_flag_error) -> List[str]:
    """{flag: value} to argv, refusing unknown flags and guarding every path value."""
    argv: List[str] = []
    for key, value in args.items():
        flag = str(key).lstrip("-")
        if flag not in known:
            raise unknown_flag_error(flag)
        if value is None:
            continue
        if isinstance(value, bool):
            if value:
                argv.append("--" + flag)
            continue
        pieces = [stringify(v) for v in value] if isinstance(value, (list, tuple)) else [stringify(value)]
        if flag in path_typed:
            pieces = [guard_path(p, "--" + flag, base, roots) for q in pieces for p in q.split(",") if p != ""]
        else:
            for piece in [p for q in pieces for p in ([q] + q.split(",") if "," in q else [q])]:
                if looks_like_path(piece):
                    guard_path(piece, "--" + flag, base, roots)
        argv.extend(["--" + flag, ",".join(pieces)])
    return argv


# ---------------------------------------------------------------------------
# Execution
# ---------------------------------------------------------------------------

_ACTIVE: Dict[int, Tuple[subprocess.Popen, Optional[str]]] = dict()
_ACTIVE_LOCK = threading.Lock()
_POLL_S = 0.5


def docker_cmd() -> List[str]:
    return ["wsl", "-e", "docker"] if IS_WINDOWS else ["docker"]


def engine_env(base: Optional[Dict[str, str]] = None) -> Dict[str, str]:
    """A copy of the environment without host control-plane variables."""
    env = dict(os.environ if base is None else base)
    for key in HOST_ONLY_ENV:
        env.pop(key, None)
    return env


def _stop_container(cidfile: Optional[str]) -> None:
    """Stop the run container by its ID; the docker client alone would leave it running."""
    if not cidfile:
        return
    try:
        with open(cidfile, encoding="ascii") as fh:
            cid = fh.read().strip()
    except OSError:
        return
    if not re.fullmatch(r"[0-9a-f]{12,64}", cid):
        return
    try:
        subprocess.run(docker_cmd() + ["kill", cid], stdin=subprocess.DEVNULL,
                       capture_output=True, timeout=30, check=False)
    except Exception as exc:                                  # noqa: BLE001
        log.error("docker kill failed for container %s: %s", cid, exc)


def _kill_tree(proc: subprocess.Popen) -> None:
    """Kill the whole process tree BY PID (never by name)."""
    try:
        if IS_WINDOWS:
            subprocess.run(["taskkill", "/F", "/T", "/PID", str(proc.pid)], capture_output=True, timeout=60)
        else:
            os.killpg(os.getpgid(proc.pid), signal.SIGKILL)
    except Exception as exc:                                  # noqa: BLE001
        log.error("tree kill failed for pid %s: %s", proc.pid, exc)


def _terminate(proc: subprocess.Popen, cidfile: Optional[str]) -> None:
    _stop_container(cidfile)
    _kill_tree(proc)
    try:
        proc.kill()
    except OSError:
        pass


def terminate_all() -> int:
    """Stop every engine this process started (server shutdown path)."""
    with _ACTIVE_LOCK:
        active = list(_ACTIVE.values())
    for proc, cidfile in active:
        if proc.poll() is None:
            _terminate(proc, cidfile)
    return len(active)


def active_count() -> int:
    with _ACTIVE_LOCK:
        return sum(1 for proc, _ in _ACTIVE.values() if proc.poll() is None)


def run_process(cmd: List[str], cwd: str, timeout: float, env: Dict[str, str],
                cancel: Optional[threading.Event] = None):
    """Run to completion; return (rc, stdout, stderr, duration_s, timed_out).

    Raises Cancelled after stopping the engine when ``cancel`` (or the CANCEL
    context variable) is set while it runs.
    """
    cancel = cancel or CANCEL.get()
    cidfile = os.path.join(tempfile.gettempdir(), "omicstat-cid-%s" % uuid.uuid4().hex)
    env = engine_env(env)
    env["OMICSTAT_CIDFILE"] = cidfile          # read by bin/omicstat-r-route.sh
    head = docker_cmd() + ["run"]
    if cmd[:len(head)] == head:                # a direct docker run probe
        cmd = head + ["--init", "--cidfile", cidfile] + cmd[len(head):]
    started = _dt.datetime.now()
    deadline = time.monotonic() + max(0.0, float(timeout))
    # stdin MUST be DEVNULL: the server stdin is the MCP protocol channel.
    proc = subprocess.Popen(cmd, cwd=cwd, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                            stderr=subprocess.PIPE, env=env, start_new_session=not IS_WINDOWS)
    with _ACTIVE_LOCK:
        _ACTIVE[proc.pid] = (proc, cidfile)
    timed_out = cancelled = False
    raw_out = raw_err = b""
    try:
        while True:
            step = min(_POLL_S, max(0.0, deadline - time.monotonic()))
            try:
                raw_out, raw_err = proc.communicate(timeout=step if step > 0 else 0.01)
                break
            except subprocess.TimeoutExpired:
                if cancel is not None and cancel.is_set():
                    cancelled = True
                elif time.monotonic() < deadline:
                    continue
                else:
                    timed_out = True
                _terminate(proc, cidfile)
                raw_out, raw_err = proc.communicate()
                break
    finally:
        with _ACTIVE_LOCK:
            _ACTIVE.pop(proc.pid, None)
        try:
            os.remove(cidfile)
        except OSError:
            pass
    if cancelled:
        raise Cancelled("omicstat run cancelled by the client; engine stopped")
    duration = round((_dt.datetime.now() - started).total_seconds(), 2)
    out = (raw_out or b"").decode("utf-8", "replace").replace("\r\n", "\n")
    err = (raw_err or b"").decode("utf-8", "replace").replace("\r\n", "\n")
    return proc.returncode, out, err, duration, timed_out


def probe(cmd: List[str], timeout: float, env: Optional[Dict[str, str]] = None,
          cwd: Optional[str] = None) -> Tuple[int, str]:
    """A short helper command under the same cancellation and cleanup rules."""
    rc, out, _err, _dur, timed_out = run_process(cmd, cwd or os.getcwd(), timeout, env or dict(os.environ))
    return (rc if not timed_out else -1), out
