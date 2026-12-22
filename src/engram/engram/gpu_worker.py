"""Isolated disposable GPU worker subprocess for Harrier-0.6B embeddings.

The main HTTP MCP daemon NEVER imports torch or creates a CUDA context (0.0 MB VRAM forever).
This module acts both as:
  1) The child worker entrypoint (`python -m engram.gpu_worker <model_dir>`), which loads Harrier-0.6B in FP16 on CUDA
     and answers JSON-line `encode` requests with base64 float32 vectors.
  2) `HarrierWorkerClient` in the parent daemon, which spawns the child lazily and kills it immediately by exact PID
     when MajdataPlay/Sinmai starts or after idle timeout, guaranteeing kernel-level 0.0 MB VRAM reclamation.
"""
from __future__ import annotations

import base64
import json
import os
import subprocess
import sys
import threading
import time
from pathlib import Path
from typing import Sequence

import numpy as np

from .game_guard import active_rhythm_game


def _kill_exact_pid(pid: int) -> None:
    if pid <= 0:
        return
    if os.name == "nt":
        subprocess.run(
            ["taskkill.exe", "/PID", str(pid), "/T", "/F"],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
            creationflags=subprocess.CREATE_NO_WINDOW,
            check=False,
        )
    else:
        try:
            os.kill(pid, 9)
        except OSError:
            pass


class HarrierWorkerClient:
    model_id = "harrier-oss-v1-0.6b"
    dim = 1024

    def __init__(self, model_dir: Path, python_exe: Path, *, idle_sec: float = 300.0) -> None:
        self.model_dir = Path(model_dir)
        self.python_exe = Path(python_exe)
        self.idle_sec = idle_sec
        self._lock = threading.Lock()
        self._proc: subprocess.Popen | None = None
        self._last_used = 0.0
        self._vram_mb = 0
        self._device = "unloaded"
        self.error: str | None = None
        self._watchdog = threading.Thread(target=self._watch_loop, name="engram-gpu-guard", daemon=True)
        self._watchdog.start()

    @property
    def available(self) -> bool:
        return (self.model_dir / "model.safetensors").is_file() and self.python_exe.is_file()

    @property
    def alive(self) -> bool:
        return self._proc is not None and self._proc.poll() is None

    def evict(self, reason: str = "") -> bool:
        """Immediately terminate the GPU worker subprocess by exact PID so OS reclaims 100% of CUDA context."""
        with self._lock:
            return self._evict_locked()

    def _evict_locked(self) -> bool:
        if self._proc is None:
            return False
        proc = self._proc
        self._proc = None
        self._vram_mb = 0
        self._device = "evicted"
        try:
            if proc.stdin:
                proc.stdin.close()
        except Exception:
            pass
        if proc.poll() is None:
            _kill_exact_pid(proc.pid)
            try:
                proc.wait(timeout=3)
            except Exception:
                pass
        return True

    def _watch_loop(self) -> None:
        while True:
            time.sleep(3.0)
            if not self.alive:
                continue
            if active_rhythm_game() is not None:
                self.evict("rhythm_game_active")
            elif self.idle_sec > 0 and (time.monotonic() - self._last_used) > self.idle_sec:
                self.evict("idle_timeout")

    def _ensure_started_locked(self) -> bool:
        if active_rhythm_game() is not None:
            self._evict_locked()
            return False
        if self._proc is not None and self._proc.poll() is None:
            return True
        self._evict_locked()
        if not self.available:
            self.error = f"Harrier model or python missing ({self.model_dir}, {self.python_exe})"
            return False

        pkg_root = str(Path(__file__).resolve().parent.parent)
        env = os.environ.copy()
        env["PYTHONUTF8"] = "1"
        env["HF_HUB_OFFLINE"] = "1"
        existing_pp = env.get("PYTHONPATH", "")
        env["PYTHONPATH"] = f"{pkg_root}{os.pathsep}{existing_pp}" if existing_pp else pkg_root

        creationflags = getattr(subprocess, "CREATE_NO_WINDOW", 0)
        proc = subprocess.Popen(
            [str(self.python_exe), "-m", "engram.gpu_worker", str(self.model_dir)],
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=subprocess.DEVNULL,
            env=env,
            creationflags=creationflags,
        )
        assert proc.stdout is not None
        line = proc.stdout.readline().decode("utf-8", errors="replace").strip()
        if not line:
            _kill_exact_pid(proc.pid)
            self.error = "gpu_worker exited during startup"
            return False
        try:
            hello = json.loads(line)
        except ValueError:
            _kill_exact_pid(proc.pid)
            self.error = f"invalid worker handshake: {line[:120]}"
            return False
        if not hello.get("ok"):
            _kill_exact_pid(proc.pid)
            self.error = hello.get("error", "worker init failed")
            return False

        self._proc = proc
        self.dim = int(hello.get("dim", 1024))
        self._device = str(hello.get("device", "cuda"))
        self._vram_mb = int(hello.get("vram_mb", 0))
        self._last_used = time.monotonic()
        self.error = None
        return True

    def encode(self, texts: Sequence[str], *, query: bool, batch_size: int = 48) -> np.ndarray | None:
        if not texts:
            return np.zeros((0, self.dim), dtype=np.float32)
        if active_rhythm_game() is not None:
            self.evict("rhythm_game_active")
            return None

        with self._lock:
            if not self._ensure_started_locked():
                return None
            assert self._proc is not None and self._proc.stdin is not None and self._proc.stdout is not None
            out_chunks: list[np.ndarray] = []
            try:
                for s in range(0, len(texts), batch_size):
                    if active_rhythm_game() is not None:
                        self._evict_locked()
                        return None
                    chunk = list(texts[s : s + batch_size])
                    req = json.dumps({"op": "encode", "texts": chunk, "query": bool(query)}, ensure_ascii=False) + "\n"
                    self._proc.stdin.write(req.encode("utf-8"))
                    self._proc.stdin.flush()
                    resp_line = self._proc.stdout.readline().decode("utf-8", errors="replace").strip()
                    if not resp_line:
                        raise RuntimeError("gpu_worker closed pipe")
                    resp = json.loads(resp_line)
                    if not resp.get("ok"):
                        raise RuntimeError(resp.get("error", "encode failed"))
                    raw = base64.b64decode(resp["b64"])
                    arr = np.frombuffer(raw, dtype=np.float32).reshape(len(chunk), self.dim).copy()
                    self._vram_mb = int(resp.get("vram_mb", self._vram_mb))
                    out_chunks.append(arr)
                self._last_used = time.monotonic()
                return np.vstack(out_chunks) if len(out_chunks) > 1 else out_chunks[0]
            except Exception as exc:
                self.error = repr(exc)
                self._evict_locked()
                return None

    def status(self) -> dict:
        return {
            "model": self.model_id,
            "worker_alive": self.alive,
            "worker_pid": self._proc.pid if self.alive and self._proc else None,
            "device": self._device if self.alive else "offline (0 MB VRAM)",
            "vram_mb": self._vram_mb if self.alive else 0,
            "daemon_cuda": "torch" in sys.modules,
            "rhythm_game": active_rhythm_game(),
            "error": self.error,
        }


def _worker_main(model_dir_str: str) -> int:
    os.environ.setdefault("HF_HUB_OFFLINE", "1")
    sys.stdout.reconfigure(encoding="utf-8")
    sys.stdin.reconfigure(encoding="utf-8")
    try:
        import torch
        from transformers import AutoModel, AutoTokenizer

        mdir = Path(model_dir_str)
        prompts = json.loads((mdir / "config_sentence_transformers.json").read_text(encoding="utf-8"))
        query_prefix = prompts["prompts"]["web_search_query"]
        if not torch.cuda.is_available():
            print(json.dumps({"ok": False, "error": "CUDA unavailable for Harrier worker"}), flush=True)
            return 1
        tok = AutoTokenizer.from_pretrained(str(mdir))
        model = AutoModel.from_pretrained(str(mdir), dtype=torch.float16).to("cuda").eval()
        dim = int(model.config.hidden_size)
        vram_mb = round(torch.cuda.memory_reserved() / (1024 * 1024))
        print(json.dumps({"ok": True, "device": "cuda", "dim": dim, "vram_mb": vram_mb}), flush=True)
    except Exception as exc:
        print(json.dumps({"ok": False, "error": repr(exc)}), flush=True)
        return 1

    for raw_line in sys.stdin:
        line = raw_line.strip()
        if not line:
            continue
        try:
            req = json.loads(line)
            if req.get("op") == "quit":
                return 0
            texts: list[str] = req["texts"]
            is_q = bool(req.get("query"))
            if is_q:
                texts = [query_prefix + t for t in texts]
            order = sorted(range(len(texts)), key=lambda i: len(texts[i]))
            ordered = [texts[i] for i in order]
            with torch.inference_mode():
                x = tok(ordered, padding=True, truncation=True, max_length=512, return_tensors="pt").to("cuda")
                h = model(**x).last_hidden_state
                if tok.padding_side == "left":
                    v = h[:, -1]
                else:
                    v = h[torch.arange(h.shape[0], device="cuda"), x["attention_mask"].sum(1) - 1]
                v = torch.nn.functional.normalize(v.float(), dim=-1).cpu().numpy()
            restored = np.empty_like(v)
            for pos, orig in enumerate(order):
                restored[orig] = v[pos]
            b64 = base64.b64encode(restored.astype(np.float32, copy=False).tobytes()).decode("ascii")
            vram_mb = round(torch.cuda.memory_reserved() / (1024 * 1024))
            print(json.dumps({"ok": True, "b64": b64, "vram_mb": vram_mb}), flush=True)
        except Exception as exc:
            print(json.dumps({"ok": False, "error": repr(exc)}), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(_worker_main(sys.argv[1]))
