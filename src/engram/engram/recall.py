"""Engram v5 recall: three memory systems, evidence in nats, thresholds measured on unrelated questions.

Recall opens when the question's best candidate beats what unrelated questions reach (family-wise alpha over the
two statistics) or the question names one of memory's private names. Once open, each verified card is shown when
its cross-encoder logit beats all but a fraction alpha of the candidates unrelated questions bring up (or its
first-stage evidence alone clears the opening bar). Every memory system (semantic / episodic / procedural) gets its
own verification slots, so one kind never crowds out another.
"""
from __future__ import annotations

import json
import math
import threading
from dataclasses import dataclass, field
from datetime import date
from pathlib import Path

import numpy as np

from .config import SYSTEM_OF_KIND, SYSTEMS
from .index import MemoryIndex
from .text import date_windows, extract_atoms, norm

_MAD_TO_SIGMA = 1.4826
_EULER = 0.5772156649015329
# Candidates per memory system that the cross-encoder verifies: the CPU budget of one recall (~50 ms a pair).
VERIFY_PER_SYSTEM = 6
# Two calibrated statistics can open recall: first-stage evidence (T1) and the cross-encoder logit (BGE).
N_STATISTICS = 2
# Locked v4 conformal BGE floor (3rd largest of 99 unrelated questions): used only until this corpus is calibrated.
V4_BGE_FLOOR = -1.8273550271987915


def log_sf(z: float) -> float:
    if z < 37.0:
        return math.log(0.5 * math.erfc(z / math.sqrt(2.0)))
    return -0.5 * z * z - math.log(z * math.sqrt(2.0 * math.pi))


class BgeRerankerOnnx:
    """Pure CPU INT8 ONNX Cross-Encoder (0.0 MB VRAM, spinning disabled)."""

    def __init__(self, model_dir: Path, threads: int = 6, max_len: int = 128) -> None:
        self.model_dir = Path(model_dir)
        self.threads = threads
        self.max_len = max_len
        self._lock = threading.Lock()
        self._sess = None
        self._tok = None
        self._inputs: set[str] = set()
        self._pad_id = 1
        self.error: str | None = None

    @property
    def available(self) -> bool:
        return (self.model_dir / "model_int8.onnx").is_file() and (self.model_dir / "tokenizer.json").is_file()

    def _ensure_loaded(self) -> bool:
        if self._sess is not None:
            return True
        with self._lock:
            if self._sess is not None:
                return True
            if not self.available:
                self.error = f"reranker missing in {self.model_dir}"
                return False
            try:
                import onnxruntime as ort
                from tokenizers import Tokenizer

                ort.set_default_logger_severity(3)
                opts = ort.SessionOptions()
                opts.intra_op_num_threads = self.threads
                opts.inter_op_num_threads = 1
                opts.add_session_config_entry("session.intra_op.allow_spinning", "0")
                opts.graph_optimization_level = ort.GraphOptimizationLevel.ORT_ENABLE_ALL
                sess = ort.InferenceSession(
                    str(self.model_dir / "model_int8.onnx"),
                    sess_options=opts,
                    providers=["CPUExecutionProvider"],
                )
                self._inputs = {i.name for i in sess.get_inputs()}
                tok = Tokenizer.from_file(str(self.model_dir / "tokenizer.json"))
                tok.enable_truncation(max_length=self.max_len)
                self._pad_id = tok.token_to_id("<pad>") or 1
                self._tok = tok
                self._sess = sess          # last: a tokenizer that fails to load must read as 'no reranker'
                self.error = None
                return True
            except Exception as exc:
                self.error = repr(exc)
                return False

    def score_pairs(self, query: str, passages: list[str], micro_batch: int = 6) -> np.ndarray | None:
        if not passages:
            return np.zeros((0,), dtype=np.float64)
        if not self._ensure_loaded():
            return None
        assert self._sess is not None and self._tok is not None
        with self._lock:
            self._tok.no_padding()
            encs = self._tok.encode_batch([(query, p) for p in passages])
            n = len(passages)
            order = sorted(range(n), key=lambda i: len(encs[i].ids))
            out = np.empty((n,), dtype=np.float64)
            for s in range(0, n, micro_batch):
                grp = order[s : s + micro_batch]
                max_l = max(len(encs[i].ids) for i in grp)
                ids = np.full((len(grp), max_l), self._pad_id, dtype=np.int64)
                mask = np.zeros((len(grp), max_l), dtype=np.int64)
                for r_i, idx in enumerate(grp):
                    seq = encs[idx].ids
                    ids[r_i, : len(seq)] = seq
                    mask[r_i, : len(seq)] = 1
                feeds = {"input_ids": ids, "attention_mask": mask}
                if "token_type_ids" in self._inputs:
                    feeds["token_type_ids"] = np.zeros_like(ids)
                logits = self._sess.run(None, feeds)[0].reshape(-1)
                for r_i, idx in enumerate(grp):
                    out[idx] = float(logits[r_i])
            return out


def gumbel_fit(maxima: list[float]) -> tuple[float, float]:
    """Method-of-moments Gumbel fit to per-question maxima (the extreme-value law of a max)."""
    m = np.asarray(maxima, dtype=np.float64)
    beta = float(m.std(ddof=1)) * math.sqrt(6.0) / math.pi
    return float(m.mean()) - _EULER * beta, max(beta, 1e-9)


def gumbel_quantile(mu: float, beta: float, a: float) -> float:
    """Level that an unrelated question's best candidate exceeds with probability a."""
    return mu - beta * math.log(-math.log(1.0 - a))


@dataclass(frozen=True)
class Calibration:
    """How unrelated questions score against this corpus, measured through the same pipeline as real ones.

    t1 / t1_lit / bge: Gumbel laws (mu, beta) of an unrelated question's best candidate (first stage with and
    without dense evidence, cross-encoder); reach / reach_lit: share of unrelated questions that get that far;
    bge_card: the logit that only a fraction alpha of all verified candidates of unrelated questions exceed."""

    alpha: float
    n_ref: int
    n_questions: int
    reach: float
    reach_lit: float
    t1: tuple[float, float]
    t1_lit: tuple[float, float]
    bge: tuple[float, float]
    bge_card: float
    per_system: int
    model: str = ""
    computed_at: str = ""

    def _tail(self, reach: float) -> float:
        # Family-wise alpha split over the two statistics, for questions that reach the statistic at all.
        return min(0.5, self.alpha / N_STATISTICS / max(reach, 1e-9))

    def t1_gate(self, n_now: int, dense: bool) -> tuple[float, float, float]:
        mu, beta = self.t1 if dense else self.t1_lit
        # The max of n exponential-tailed scores moves by beta*log(n): carry the law to today's corpus size.
        mu += beta * math.log(max(1, n_now) / max(1, self.n_ref))
        return mu, beta, gumbel_quantile(mu, beta, self._tail(self.reach if dense else self.reach_lit))

    def bge_gate(self) -> tuple[float, float, float]:
        mu, beta = self.bge
        return mu, beta, gumbel_quantile(mu, beta, self._tail(self.reach))

    @classmethod
    def fit(cls, ns: dict, *, alpha: float, n_ref: int, per_system: int, model: str, computed_at: str) -> "Calibration":
        cards = np.sort(np.asarray(ns["bge_cards"], dtype=np.float64))
        if len(ns["bge"]) < 3 or len(ns["t1_lit"]) < 3 or cards.size == 0:
            raise ValueError("校准问题太少：至少要有 3 条走到精排的无关问题")
        rank = min(cards.size, math.ceil((cards.size + 1) * (1.0 - alpha)))  # conformal rank of the (1-alpha) level
        nq = max(1, int(ns["questions"]))
        return cls(
            alpha=alpha,
            n_ref=n_ref,
            n_questions=nq,
            reach=len(ns["bge"]) / nq,
            reach_lit=len(ns["t1_lit"]) / nq,
            t1=gumbel_fit(ns["t1"]),
            t1_lit=gumbel_fit(ns["t1_lit"]),
            bge=gumbel_fit(ns["bge"]),
            bge_card=float(cards[rank - 1]),
            per_system=per_system,
            model=model,
            computed_at=computed_at,
        )

    def to_json(self) -> str:
        return json.dumps(self.__dict__, ensure_ascii=False)

    @classmethod
    def from_json(cls, raw: str) -> "Calibration":
        d = json.loads(raw)
        for k in ("t1", "t1_lit", "bge"):
            d[k] = tuple(d[k])
        return cls(**d)


@dataclass
class Evidence:
    t1: np.ndarray
    dense: bool
    best_ud: dict[int, int]
    best_pc: dict[int, str]
    q_priv_top: set[str]
    windows: list[tuple[date, date]]


def first_stage(
    ix: MemoryIndex, q_raw: str, qvec: np.ndarray | None, allowed: np.ndarray, today: date, *, dates: bool = True
) -> Evidence:
    """Per-card evidence in nats: dense best-unit surprise + literal MDL savings + core-name surprise + date fit.

    dates=False when the text is a card rather than a question: a card's own dates say when it happened, not which
    day's memories it asks about."""
    qn = norm(q_raw)
    allowed_idx = np.flatnonzero(allowed)
    n_allowed = max(1, int(allowed_idx.size))
    t1 = np.zeros(len(ix), dtype=np.float64)

    best_ud: dict[int, int] = {}
    dense = qvec is not None and ix.has_vectors
    if dense:
        sims = ix.V @ ix.center(qvec)
        usable = ix.unit_has_vec() & allowed[ix.unit_card_arr]
        if usable.sum() > 1:
            s_u = sims[usable]
            med = float(np.median(s_u))
            sigma = _MAD_TO_SIGMA * float(np.median(np.abs(s_u - med)))
            if sigma > 0:
                z_u = np.where(usable, (sims - med) / sigma, -np.inf)
                for i in allowed_idx:
                    ii = int(i)
                    rng = ix.units_of(ii)
                    if rng.stop > rng.start:
                        zz = z_u[rng.start : rng.stop]
                        kl = int(np.argmax(zz))
                        if np.isfinite(zz[kl]):
                            # Bonferroni over the card's own units: surprise of its best unit, in nats.
                            t1[ii] += max(0.0, -(math.log(int(np.isfinite(zz).sum())) + log_sf(float(zz[kl]))))
                            best_ud[ii] = rng.start + kl
        else:
            dense = False

    best_pc: dict[int, str] = {}
    for ii, (sv, pc) in ix.lex.evidence(qn, allowed.tolist()).items():
        t1[ii] += sv
        if pc:
            best_pc[ii] = pc

    q_atoms = extract_atoms(q_raw)
    for a in q_atoms:
        dfa = ix.df_active.get(a, 0)
        if dfa == 0:
            continue
        # Surprise of a random card naming this atom in its title / tags / project / hook.
        idf = math.log(n_allowed / min(dfa, n_allowed)) if dfa < n_allowed else 0.0
        if idf <= 0:
            continue
        for i in allowed_idx:
            ii = int(i)
            if a in ix.core_atoms[ii]:
                t1[ii] += idf

    windows = date_windows(q_raw, today) if dates else []
    if windows:
        in_win = np.zeros(len(ix), dtype=bool)
        for i in allowed_idx:
            d = (ix.rows[int(i)].get("event_date") or "")[:10]
            if d and any(a.isoformat() <= d <= b.isoformat() for a, b in windows):
                in_win[int(i)] = True
        n_in = int(in_win.sum())
        if n_in:
            # Surprise of a random card falling inside the span the question names.
            t1[in_win] += math.log(n_allowed / n_in)

    q_priv = {a for a in q_atoms if a in ix.private_lexicon}
    q_priv_top = {a for a in q_priv if not any(a != b and a in b for b in q_priv)}
    return Evidence(t1, dense, best_ud, best_pc, q_priv_top, windows)


def evidence_lines(ix: MemoryIndex, ii: int, ev: Evidence) -> list[str]:
    rng = ix.units_of(ii)
    picked: list[str] = []
    if ix.hooks[ii] and rng.stop > rng.start + 1:
        picked.append(ix.unit_texts[rng.start + 1])
    ud = ev.best_ud.get(ii)
    if ud is not None and ud != rng.start and ix.unit_texts[ud] not in picked:
        picked.append(ix.unit_texts[ud])
    pc = ev.best_pc.get(ii)
    if pc:
        up = next((u for u in rng if u != rng.start and pc in norm(ix.unit_texts[u])), None)
        if up is not None and ix.unit_texts[up] not in picked:
            picked.append(ix.unit_texts[up])
    if not picked and rng.stop > rng.start + 1:
        picked.append(ix.unit_texts[rng.start + 1])
    return picked[:2]


def bge_window(ix: MemoryIndex, ii: int, lines: list[str]) -> str:
    r = ix.rows[ii]
    ptag = f"[{r['project']}] " if r["project"] != "global" else ""
    return f"{ptag}{r['title']}\n" + " ".join(lines)[:230]


def verify_set(ix: MemoryIndex, ev: Evidence, allowed: np.ndarray, per_system: int) -> list[int]:
    """The strongest first-stage candidates of each memory system, plus the best card naming a private name."""
    out: list[int] = []
    cand = [int(i) for i in np.flatnonzero(allowed) if ev.t1[int(i)] > 0]
    for s in SYSTEMS:
        pool = sorted((i for i in cand if SYSTEM_OF_KIND.get(ix.rows[i]["kind"]) == s), key=lambda i: (-ev.t1[i], ix.ids[i]))
        out += pool[:per_system]
    if ev.q_priv_top and not any(ev.q_priv_top & ix.strict_core_atoms[i] for i in out):
        named = [i for i in cand if ev.q_priv_top & ix.strict_core_atoms[i]]
        if named:
            out.append(max(named, key=lambda i: (ev.t1[i], ix.ids[i])))
    return out


@dataclass
class Hit:
    i: int
    score: float
    system: str
    gate_e: int
    gate_z: float | None
    t1: float
    matched_lines: list[str]
    sibling_ids: list[str] = field(default_factory=list)


@dataclass
class RecallResult:
    query: str
    ix: MemoryIndex
    hits: list[Hit]
    gated_shut: bool
    mode: str
    limit: int
    loose: bool
    windows: list[tuple[date, date]] = field(default_factory=list)


def _is_single_public_token(q_raw: str, q_priv: set[str]) -> bool:
    if q_priv:
        return False
    s = q_raw.strip()
    if any("\u4e00" <= c <= "\u9fff" for c in s):
        return len(s) <= 2
    return len(s.split()) <= 1


def score_recall(
    ix: MemoryIndex,
    query: str,
    qvec: np.ndarray | None,
    reranker: BgeRerankerOnnx | None,
    allowed: np.ndarray,
    *,
    calib: Calibration | None,
    limit: int = 8,
    loose: bool = False,
    mode_reason: str = "",
    today: date | None = None,
    dates: bool = True,
) -> RecallResult:
    q_raw = (query or "").strip()
    today = today or date.today()
    if not q_raw or not allowed.any():
        return RecallResult(q_raw, ix, [], True, "empty", limit, loose)

    ev = first_stage(ix, q_raw, qvec, allowed, today, dates=dates)
    mode = mode_reason or ("hybrid" if ev.dense else "literal")
    if not loose and _is_single_public_token(q_raw, ev.q_priv_top):
        return RecallResult(q_raw, ix, [], True, mode_reason or "single_public_token", limit, loose, ev.windows)
    cand = [int(i) for i in np.flatnonzero(allowed) if ev.t1[int(i)] > 0]
    if not cand:
        return RecallResult(q_raw, ix, [], True, mode, limit, loose, ev.windows)

    per_system = calib.per_system if calib else VERIFY_PER_SYSTEM
    vset = verify_set(ix, ev, allowed, per_system)
    lines = {ii: evidence_lines(ix, ii, ev) for ii in vset}
    z_map: dict[int, float] = {}
    if reranker is not None and not mode.startswith("game:"):
        logits = reranker.score_pairs(q_raw, [bge_window(ix, ii, lines[ii]) for ii in vset])
        if logits is None:
            mode = "no_rerank"
        else:
            z_map = {ii: float(z) for ii, z in zip(vset, logits)}

    if calib:
        mu1, b1, th1 = calib.t1_gate(int(allowed.sum()), ev.dense)
        mu2, b2, th2 = calib.bge_gate()
        card2 = calib.bge_card
    else:  # uncalibrated corpus: v4 behaviour, first-stage evidence alone never opens recall
        mu1, b1, th1 = 0.0, 1.0, math.inf
        mu2, b2, th2 = V4_BGE_FLOOR, 1.0, V4_BGE_FLOOR
        card2 = V4_BGE_FLOOR

    def named(ii: int) -> bool:
        return bool(ev.q_priv_top & ix.strict_core_atoms[ii])

    opened = (
        loose
        or any(z > th2 for z in z_map.values())
        or any(ev.t1[ii] > th1 for ii in cand)
        or any(named(ii) for ii in vset)
    )
    if not opened:
        return RecallResult(q_raw, ix, [], True, mode, limit, loose, ev.windows)
    if loose:
        kept = set(cand)
    else:
        # The question is about memory; show each card that beats what unrelated questions' candidates reach.
        # A named private word opens recall but does not vouch for every card carrying it: the cross-encoder
        # still judges each one, and only without its verdict (game mode, reranker down) does the name decide.
        kept = {ii for ii in vset if (z_map[ii] > card2 if ii in z_map else named(ii))}
        kept |= {ii for ii in cand if ev.t1[ii] > th1}
    if not kept:
        return RecallResult(q_raw, ix, [], True, mode, limit, loose, ev.windows)

    def strength(ii: int) -> float:
        # Common currency: how far beyond the null law of its own statistic, in units of that law's scale.
        u = (ev.t1[ii] - mu1) / b1
        if ii in z_map:
            u = max(u, (z_map[ii] - mu2) / b2)
        return u if math.isfinite(u) else float(ev.t1[ii])

    score = {ii: strength(ii) for ii in kept}
    order = sorted(kept, key=lambda i: (-score[i], ix.ids[i]))
    hits = _select(ix, order, score, ev, z_map, lines, limit, named)
    return RecallResult(q_raw, ix, hits, not hits, mode, limit, loose, ev.windows)


def _select(ix, order, score, ev, z_map, lines, limit, named) -> list[Hit]:
    """Strongest first; cards of one source document in one memory system share a line and take no extra slot."""
    hits: list[Hit] = []
    by_source: dict[tuple[str, str], Hit] = {}
    for ii in order:
        r = ix.rows[ii]
        system = SYSTEM_OF_KIND.get(r["kind"], "semantic")
        sr = (r.get("source_ref") or "").strip()
        ln = lines.get(ii) or evidence_lines(ix, ii, ev)
        parent = by_source.get((system, sr)) if sr else None
        if parent is not None:
            parent.sibling_ids.append(ix.ids[ii])
            for x in ln:
                if len(parent.matched_lines) < 3 and x not in parent.matched_lines:
                    parent.matched_lines.append(x)
            continue
        if len(hits) >= limit:
            continue
        h = Hit(ii, score[ii], system, int(named(ii)), z_map.get(ii), float(ev.t1[ii]), list(ln))
        hits.append(h)
        if sr:
            by_source[(system, sr)] = h
    return hits


def null_statistics(
    ix: MemoryIndex,
    questions: list[str],
    qvecs: list[np.ndarray],
    reranker: BgeRerankerOnnx,
    allowed: np.ndarray,
    per_system: int,
    today: date | None = None,
) -> dict:
    """Run unrelated questions through the real pipeline and keep what calibration needs."""
    today = today or date.today()
    out: dict = {"questions": len(questions), "t1": [], "t1_lit": [], "bge": [], "bge_cards": []}
    for q, v in zip(questions, qvecs):
        ev = first_stage(ix, q, v, allowed, today)
        if _is_single_public_token(q, ev.q_priv_top):
            continue  # the pipeline shuts these before any statistic is read
        ev_lit = first_stage(ix, q, None, allowed, today)
        if (ev_lit.t1[allowed] > 0).any():
            out["t1_lit"].append(float(ev_lit.t1[allowed].max()))
        vset = verify_set(ix, ev, allowed, per_system)
        if not vset:
            continue
        logits = reranker.score_pairs(q, [bge_window(ix, ii, evidence_lines(ix, ii, ev)) for ii in vset])
        if logits is None:
            raise RuntimeError("精排器不可用，无法校准")
        lg = [float(x) for x in logits]
        out["t1"].append(float(ev.t1[allowed].max()))
        out["bge"].append(max(lg))
        out["bge_cards"].extend(lg)
    return out
