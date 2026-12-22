"""Sub-millisecond Win32 native process probe for rhythm-game zero-interference guard."""
from __future__ import annotations

import ctypes
from ctypes import wintypes
import os
import threading
import time

from .config import GAME_PROCESSES

_CACHE_LOCK = threading.Lock()
_CACHED_AT = 0.0
_CACHED_GAME: str | None = None
_TTL_SEC = 3.0

if os.name == "nt":
    _TH32CS_SNAPPROCESS = 0x00000002
    _INVALID_HANDLE_VALUE = ctypes.c_void_p(-1).value

    class _PROCESSENTRY32W(ctypes.Structure):
        _fields_ = [
            ("dwSize", wintypes.DWORD),
            ("cntUsage", wintypes.DWORD),
            ("th32ProcessID", wintypes.DWORD),
            ("th32DefaultHeapID", ctypes.c_size_t),
            ("th32ModuleID", wintypes.DWORD),
            ("cntThreads", wintypes.DWORD),
            ("th32ParentProcessID", wintypes.DWORD),
            ("pcPriClassBase", ctypes.c_long),
            ("dwFlags", wintypes.DWORD),
            ("szExeFile", wintypes.WCHAR * wintypes.MAX_PATH),
        ]

    _kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
    _CreateToolhelp32Snapshot = _kernel32.CreateToolhelp32Snapshot
    _CreateToolhelp32Snapshot.argtypes = [wintypes.DWORD, wintypes.DWORD]
    _CreateToolhelp32Snapshot.restype = wintypes.HANDLE
    _Process32FirstW = _kernel32.Process32FirstW
    _Process32FirstW.argtypes = [wintypes.HANDLE, ctypes.POINTER(_PROCESSENTRY32W)]
    _Process32FirstW.restype = wintypes.BOOL
    _Process32NextW = _kernel32.Process32NextW
    _Process32NextW.argtypes = [wintypes.HANDLE, ctypes.POINTER(_PROCESSENTRY32W)]
    _Process32NextW.restype = wintypes.BOOL
    _CloseHandle = _kernel32.CloseHandle
    _CloseHandle.argtypes = [wintypes.HANDLE]
    _CloseHandle.restype = wintypes.BOOL


def _scan_win32_games(watch: set[str]) -> str | None:
    if os.name != "nt":
        return None
    snap = _CreateToolhelp32Snapshot(_TH32CS_SNAPPROCESS, 0)
    if not snap or snap == _INVALID_HANDLE_VALUE:
        return None
    try:
        entry = _PROCESSENTRY32W()
        entry.dwSize = ctypes.sizeof(_PROCESSENTRY32W)
        if not _Process32FirstW(snap, ctypes.byref(entry)):
            return None
        while True:
            exe = entry.szExeFile.lower()
            if exe in watch:
                return entry.szExeFile
            if not _Process32NextW(snap, ctypes.byref(entry)):
                break
        return None
    finally:
        _CloseHandle(snap)


def active_rhythm_game(*, force: bool = False) -> str | None:
    """Return running rhythm-game executable name (e.g. 'MajdataPlay.exe'), or None.
    Supports ENGRAM_FAKE_GAME env var for deterministic staging tests without launching a game."""
    fake = os.environ.get("ENGRAM_FAKE_GAME", "").strip()
    if fake:
        return fake
    global _CACHED_AT, _CACHED_GAME
    now = time.monotonic()
    if not force and _CACHED_AT > 0.0 and (now - _CACHED_AT) < _TTL_SEC:
        return _CACHED_GAME
    with _CACHE_LOCK:
        now = time.monotonic()
        if not force and _CACHED_AT > 0.0 and (now - _CACHED_AT) < _TTL_SEC:
            return _CACHED_GAME
        _CACHED_GAME = _scan_win32_games(set(GAME_PROCESSES))
        _CACHED_AT = now
        return _CACHED_GAME
