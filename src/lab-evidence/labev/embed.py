"""Local bilingual sentence embeddings (multilingual-e5 ONNX, CPU). Optional: everything degrades to lexical search.

The model directory is shared with engram (read-only): model.onnx + tokenizer.json.

Every stored vector carries the id of the embedding profile that produced it (model file, tokenizer, prefix rule,
length limit, pooling).  Vectors of another profile are never compared with these: they are treated as missing.

One text per inference, always.  The model is dynamically quantised: the quantisation range of every layer is taken
from the whole batch, so a text embedded next to other texts gets a slightly different vector each time (cosine
about 0.988 against the same text embedded alone).  Embedded alone, a text always gets the same vector, which is
what a stored digest can vouch for and what a rebuilt index can reproduce.
"""
from __future__ import annotations

import hashlib
import os
import threading
from pathlib import Path

import numpy as np

MODEL_DIR = Path(os.environ.get("LABEV_MODEL_DIR", str(Path(__file__).resolve().parents[3] / "models/engram-embed")))
DIM = 768
MAX_TOKENS = 384
MAX_CHARS = 2400
VEC_BYTES = DIM * 2          # float16

_lock = threading.Lock()
_run_lock = threading.Lock()
_state: dict = {"session": None, "tok": None, "inputs": set(), "error": None, "profile": None}


def available() -> bool:
    return _state["error"] is None and (MODEL_DIR / "model.onnx").is_file() and (MODEL_DIR / "tokenizer.json").is_file()


def _sha(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def profile() -> dict | None:
    """What exactly produces these vectors.  `id` changes whenever any ingredient does."""
    if _state["profile"] is not None:
        return _state["profile"]
    if not available():
        return None
    with _lock:
        if _state["profile"] is None:
            model_sha, tok_sha = _sha(MODEL_DIR / "model.onnx"), _sha(MODEL_DIR / "tokenizer.json")
            src = MODEL_DIR / "MODEL_SOURCE.txt"
            p = {"model": src.read_text(encoding="utf-8").strip().replace("\n", " / ") if src.is_file() else "unknown",
                 "model_sha256": model_sha, "tokenizer_sha256": tok_sha, "prefix": "query: | passage: ",
                 "max_tokens": MAX_TOKENS, "max_chars": MAX_CHARS, "pooling": "attention-masked mean", "normalized": "l2",
                 "batch": 1, "dim": DIM, "dtype": "float16", "bytes": VEC_BYTES}
            p["id"] = f"e5b-{model_sha[:12]}-{tok_sha[:8]}-L{MAX_TOKENS}-qp-b1"
            _state["profile"] = p
    return _state["profile"]


def profile_id() -> str:
    p = profile()
    return p["id"] if p else ""


def _load() -> bool:
    if _state["session"] is not None:
        return True
    with _lock:
        if _state["session"] is not None:
            return True
        if not available():
            _state["error"] = _state["error"] or f"embedding model not found in {MODEL_DIR}"
            return False
        try:
            import onnxruntime as ort
            from tokenizers import Tokenizer

            ort.set_default_logger_severity(3)
            opts = ort.SessionOptions()
            threads = int(os.environ.get("LABEV_EMBED_THREADS") or max(1, min(6, (os.cpu_count() or 4) - 1)))
            opts.intra_op_num_threads = threads
            opts.inter_op_num_threads = 1
            sess = ort.InferenceSession(str(MODEL_DIR / "model.onnx"), sess_options=opts,
                                        providers=["CPUExecutionProvider"])
            tok = Tokenizer.from_file(str(MODEL_DIR / "tokenizer.json"))
            tok.enable_truncation(max_length=MAX_TOKENS)
            pad = tok.token_to_id("<pad>")
            tok.enable_padding(pad_id=pad if pad is not None else 1, pad_token="<pad>")
            # the tokenizer is ready before the session is published: a second thread that sees the session can use both
            _state.update(tok=tok, inputs={i.name for i in sess.get_inputs()})
            _state["session"] = sess
            return True
        except Exception as exc:  # model is optional; remember why and move on
            _state["error"] = repr(exc)
            return False


def prepare(text: str, query: bool = False) -> str:
    """The exact string that is embedded (its digest is stored next to the vector)."""
    return ("query: " if query else "passage: ") + " ".join((text or "").split())[:MAX_CHARS]


def digest(text: str) -> str:
    return hashlib.sha256(prepare(text).encode("utf-8")).hexdigest()


def encode(texts: list[str], query: bool = False) -> np.ndarray | None:
    """L2-normalised float32 (N, 768), or None when the model is unavailable.  Each text is run on its own."""
    if not texts:
        return np.zeros((0, DIM), dtype=np.float32)
    if not _load():
        return None
    out = np.zeros((len(texts), DIM), dtype=np.float32)
    sess, tok, names = _state["session"], _state["tok"], _state["inputs"]
    for i, text in enumerate(texts):
        enc = tok.encode(prepare(text, query))
        ids = np.array([enc.ids], dtype=np.int64)
        mask = np.array([enc.attention_mask], dtype=np.int64)
        feeds = {"input_ids": ids, "attention_mask": mask}
        if "token_type_ids" in names:
            feeds["token_type_ids"] = np.zeros_like(ids)
        with _run_lock:  # tools run in parallel threads; one inference at a time keeps the CPU from thrashing
            hidden = sess.run(None, feeds)[0].astype(np.float32)
        m = mask[:, :, None].astype(np.float32)
        pooled = (hidden * m).sum(axis=1) / np.clip(m.sum(axis=1), 1e-9, None)
        out[i] = pooled[0] / max(float(np.linalg.norm(pooled[0])), 1e-12)
    return out


def pack(v: np.ndarray) -> bytes:
    b = np.asarray(v).astype(np.float16).tobytes()
    if len(b) != VEC_BYTES:
        raise ValueError(f"a vector must be {VEC_BYTES} bytes (float16 x {DIM}), got {len(b)}")
    return b


def unpack(b: bytes) -> np.ndarray:
    if len(b) != VEC_BYTES:
        raise ValueError(f"a stored vector must be {VEC_BYTES} bytes, got {len(b)}")
    return np.frombuffer(b, dtype=np.float16).astype(np.float32)


def renorm(v: np.ndarray) -> np.ndarray:
    """L2-normalise again (after averaging, or after the float16 round trip)."""
    v = np.asarray(v, dtype=np.float32)
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    return v / np.clip(n, 1e-12, None)


def status() -> str:
    if _state["error"]:
        return f"off ({_state['error']})"
    return "loaded" if _state["session"] is not None else ("ready" if available() else "missing")
