"""Exit paths for the stdio MCP server so it never outlives its client.

  stdin EOF          the caller runs mcp.run(); when it returns, shutdown().
  SIGHUP / SIGTERM   handlers call shutdown() (POSIX).
  parent death       the watchdog notices the parent PID changed (re-parented).
  idle               no request for OMICSTAT_MCP_IDLE_TIMEOUT_S seconds while no
                     engine runs (default 14400; 0 disables).  This is the path
                     that catches a transport (e.g. Tailscale SSH) that keeps
                     the pipe open after the remote client has gone.

shutdown() stops every engine started by this process (container by ID, process
group by PID) and exits with os._exit, so no worker thread can keep a dead
server alive.
"""
from __future__ import annotations

import logging
import os
import signal
import threading
import time
from contextlib import contextmanager
from typing import Callable, Iterator, Optional

log = logging.getLogger("omicstat-mcp")
DEFAULT_IDLE_TIMEOUT_S = 14400


def idle_timeout_s(value: Optional[str] = None) -> int:
    raw = os.environ.get("OMICSTAT_MCP_IDLE_TIMEOUT_S", str(DEFAULT_IDLE_TIMEOUT_S)) if value is None else value
    try:
        seconds = int(raw)
    except (TypeError, ValueError):
        raise ValueError("OMICSTAT_MCP_IDLE_TIMEOUT_S must be a non-negative integer")
    if seconds < 0:
        raise ValueError("OMICSTAT_MCP_IDLE_TIMEOUT_S must be a non-negative integer")
    return seconds


class Lifecycle:
    def __init__(self, terminate: Callable[[], int], busy: Callable[[], int],
                 idle_timeout: int, poll_s: float = 15.0):
        self._terminate = terminate
        self._engines_busy = busy
        self.idle_timeout = idle_timeout
        self.poll_s = poll_s
        self._last = time.monotonic()
        self._requests = 0
        self._lock = threading.Lock()
        self._parent = os.getppid()
        self._stopping = threading.Event()

    def touch(self) -> None:
        with self._lock:
            self._last = time.monotonic()

    @contextmanager
    def request(self) -> Iterator[None]:
        """Mark one MCP request as in flight (never idle while it runs)."""
        with self._lock:
            self._requests += 1
            self._last = time.monotonic()
        try:
            yield
        finally:
            with self._lock:
                self._requests -= 1
                self._last = time.monotonic()

    def idle_for(self) -> float:
        with self._lock:
            if self._requests or self._engines_busy():
                return 0.0
            return time.monotonic() - self._last

    def check(self) -> Optional[str]:
        """The reason to exit now, or None."""
        if os.name != "nt" and os.getppid() != self._parent:
            return "parent process %d exited" % self._parent
        if self.idle_timeout and self.idle_for() >= self.idle_timeout:
            return "idle for %d s with no request and no running engine" % self.idle_timeout
        return None

    def shutdown(self, reason: str, code: int = 0) -> None:
        if self._stopping.is_set():
            return
        self._stopping.set()
        stopped = 0
        try:
            stopped = self._terminate()
        finally:
            log.info("omicstat MCP shell exiting: %s (%d engine(s) stopped)", reason, stopped)
            logging.shutdown()
            os._exit(code)

    def _watch(self) -> None:
        while not self._stopping.wait(self.poll_s):
            reason = self.check()
            if reason:
                self.shutdown(reason)

    def start(self) -> None:
        if os.name != "nt":
            for sig in (signal.SIGHUP, signal.SIGTERM):
                signal.signal(sig, lambda signum, _frame: self.shutdown("signal %d" % signum, 128 + signum))
        threading.Thread(target=self._watch, name="omicstat-watchdog", daemon=True).start()
