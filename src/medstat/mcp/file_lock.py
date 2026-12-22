"""Cross-process advisory file lock (fcntl on POSIX, msvcrt on Windows). ASCII only.

Used by the scheme runner and by the review slot's manifest attachment so that
two processes (for example an MCP server and the GT103 automation importing
`server` directly) never write the same scheme directory at once. A
per-process threading lock per path is layered on top because OS file locks do
not reliably exclude two threads of the same process on every platform.
"""

import contextlib
import os
import threading
import time
from typing import Dict, Iterator

try:                                   # POSIX
    import fcntl                       # type: ignore
except ImportError:                    # Windows
    fcntl = None                       # type: ignore
try:                                   # Windows
    import msvcrt                      # type: ignore
except ImportError:                    # POSIX
    msvcrt = None                      # type: ignore

_THREAD_LOCKS: Dict[str, threading.Lock] = {}
_GUARD = threading.Lock()


class LockTimeout(RuntimeError):
    """The lock could not be acquired within the timeout."""


def _thread_lock(key: str) -> threading.Lock:
    with _GUARD:
        return _THREAD_LOCKS.setdefault(key, threading.Lock())


def _try_lock(handle) -> bool:
    try:
        if fcntl is not None:
            fcntl.flock(handle.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        else:
            handle.seek(0)
            msvcrt.locking(handle.fileno(), msvcrt.LK_NBLCK, 1)
        return True
    except OSError:
        return False


def _unlock(handle) -> None:
    try:
        if fcntl is not None:
            fcntl.flock(handle.fileno(), fcntl.LOCK_UN)
        else:
            handle.seek(0)
            msvcrt.locking(handle.fileno(), msvcrt.LK_UNLCK, 1)
    except OSError:
        pass


@contextlib.contextmanager
def file_lock(path: str, timeout: float = 3600.0, poll: float = 0.2) -> Iterator[None]:
    """Hold an exclusive lock on `path` (created if missing) for the with-block."""
    key = os.path.normcase(os.path.abspath(path))
    tlock = _thread_lock(key)
    deadline = time.monotonic() + timeout
    if not tlock.acquire(timeout=max(0.0, timeout)):
        raise LockTimeout("could not acquire the in-process lock for %s within %s s" % (path, timeout))
    handle = None
    try:
        os.makedirs(os.path.dirname(key), exist_ok=True)
        handle = open(key, "a+b")
        if handle.seek(0, os.SEEK_END) == 0:
            handle.write(b"\0")        # msvcrt.locking needs a byte to lock
            handle.flush()
        while not _try_lock(handle):
            if time.monotonic() >= deadline:
                raise LockTimeout("could not acquire the file lock %s within %s s" % (path, timeout))
            time.sleep(poll)
        try:
            yield
        finally:
            _unlock(handle)
    finally:
        if handle is not None:
            handle.close()
        tlock.release()
