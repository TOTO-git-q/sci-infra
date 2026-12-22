"""Watch literature for the libraries and ingest single papers into them, with a job log of every ingest."""
import json
import os
import threading
import time
import urllib.error
import urllib.request
import uuid
from concurrent.futures import Future
from datetime import datetime
from http.client import HTTPException
from urllib.parse import unquote, urlsplit

from . import corpus, lit
from .store import HOME

URL = os.environ.get("LABEV_LIT_URL") or ""
LIBRARIES = ("omics", "vaccine", "clinical")
WAIT_S = 40
_CHOICES = ("Which library?\nomics = methods of omics analyses\n"
            "vaccine = vaccine immunology\nclinical = clinical articles")
_lock = threading.RLock()
_running = {}


class StockError(RuntimeError):
    """A transport or MCP tool error."""


def _line(value):
    return " ".join(str(value).splitlines())


def _bounded(fn, seconds):
    """Bound wall time even when socket reads keep making partial progress."""
    future = Future()

    def run():
        try:
            future.set_result(fn())
        except Exception as exc:
            future.set_exception(exc)

    threading.Thread(target=run, daemon=True).start()
    return future.result(timeout=seconds)


def _response(stream, rid):
    if stream.headers.get_content_type() != "text/event-stream":
        return json.load(stream)
    match = None
    for line in stream:
        if line.startswith(b"data:"):
            try:
                item = json.loads(line[5:])
            except ValueError:
                continue
            if isinstance(item, dict) and item.get("id") == rid:
                match = item
    if match is None:
        raise StockError("No matching MCP event")
    return match


def _rpc(tool, args, timeout):
    """Try the gateway first, negotiating a session only if required."""
    end = time.monotonic() + timeout
    opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
    headers = {"Content-Type": "application/json", "Accept": "application/json, text/event-stream"}

    def post(method, params, rid=None):
        body = dict(jsonrpc="2.0", method=method, params=params)
        if rid is not None:
            body["id"] = rid
        req = urllib.request.Request(URL, json.dumps(body).encode(), headers)
        left = end - time.monotonic()
        if left <= 0:
            raise TimeoutError()
        with opener.open(req, timeout=left) as stream:
            if method == "initialize" and stream.headers.get("Mcp-Session-Id"):
                headers["Mcp-Session-Id"] = stream.headers["Mcp-Session-Id"]
            if rid is None:
                return
            reply = _response(stream, rid)
            if not isinstance(reply, dict) or reply.get("id") != rid:
                raise StockError("Invalid MCP response")
            return reply

    params = {"name": tool, "arguments": args}
    try:
        reply = post("tools/call", params, 1)
        error = str(reply.get("error", "")).lower()
        session = "session" in error or "initialize" in error
    except urllib.error.HTTPError as exc:
        exc.close()
        if exc.code not in (400, 404, 405):
            raise
        session = True
    if session:
        init = post("initialize", {"protocolVersion": "2025-06-18", "capabilities": {},
                                   "clientInfo": {"name": "lab-evidence", "version": "4"}}, 2)
        if init.get("error"):
            raise StockError(init["error"])
        post("notifications/initialized", {})
        reply = post("tools/call", params, 3)
    if reply.get("error"):
        raise StockError(reply["error"])
    result = reply.get("result") or {}
    text = (result.get("content") or [{}])[0].get("text", "")
    if result.get("isError"):
        raise StockError(text or "MCP tool failed")
    data = result.get("structuredContent")
    if isinstance(data, dict) and isinstance(data.get("result"), str):
        data = json.loads(data["result"])
    elif not isinstance(data, dict):
        data = json.loads(text)
    if not isinstance(data, dict):
        raise StockError("Expected an MCP result object")
    return data


def call(tool: str, args: dict, timeout: float) -> dict:
    """Call a literature tool within one deadline across the handshake."""
    if not URL:
        raise StockError("no literature service is configured. Set LABEV_LIT_URL to an HTTP endpoint of src/literature, "
                         "or use the literature MCP tools and src/literature directly")
    try:
        return _bounded(lambda: _rpc(tool, args, timeout), timeout)
    except (OSError, HTTPException, ValueError, StockError) as exc:
        raise StockError(f"{URL}: {_line(exc) or 'timed out'}") from exc


def _append(entry):
    with _lock:
        HOME.mkdir(parents=True, exist_ok=True)
        with (HOME / "stock.jsonl").open("a", encoding="utf-8") as log:
            log.write(json.dumps(entry, ensure_ascii=False) + "\n")


def jobs(limit: int = 8) -> list[dict]:
    """Fold the append-only log by job, keeping separate attempts distinct."""
    path = HOME / "stock.jsonl"
    with _lock:
        if not path.exists() or limit <= 0:
            return []
        with path.open(encoding="utf-8") as log:
            lines = log.readlines()
        active = {jid for jid, _ in _running.values()}
    seen, recent = set(), []
    for line in reversed(lines):
        try:
            row = json.loads(line)
        except ValueError:
            continue
        jid = row.get("job_id")
        if jid and jid in seen:
            continue
        seen.add(jid)
        if row.get("state") == "started" and jid not in active:
            if time.time() - datetime.fromisoformat(row["at"]).timestamp() > 2400:
                row["state"] = "unknown (lab-evidence restarted while it ran)"
        recent.append(row)
        if len(recent) == limit:
            break
    return recent


def _model(data):
    m = data.get("model_call")
    if not m:
        return ""
    effective, asked = m.get("effective_model"), m.get("requested_model")
    line = (f"model: {effective} (asked {asked}, effort {m.get('effort')}), "
            f"{m.get('duration_s')} s, {m.get('tokens')} tokens, receipt {m.get('receipt')}")
    if effective and asked and effective != asked:
        line += " (effective model differs from requested model)"
    return line


def _runs(last):
    """The nightly jobs and the latest ingest, one short phrase each, in local time."""
    out = []
    for job in ("crawl", "embed", "ingest"):
        run = last.get(job) if isinstance(last, dict) else None
        if not isinstance(run, dict):
            continue
        try:
            at = datetime.fromisoformat(str(run.get("started_at")).replace("Z", "+00:00")).astimezone()
            when = f"{at:%m-%d %H:%M}"
        except ValueError:
            when = str(run.get("started_at"))
        out.append(f"{job} {when} {run.get('status') or 'unfinished'}")
    return "; ".join(out)


def _status():
    lines = []
    try:
        data = call("reference_status", {}, 12)
        libs = data.get("libraries")
        if isinstance(libs, dict):
            for name, info in libs.items():
                if not isinstance(info, dict):
                    lines.append(f"{name}: {info}")
                    continue
                line = (f"{name}: {info.get('papers', '?')} papers, {info.get('atoms', '?')} "
                        f"evidence items ({info.get('atoms_verified', '?')} verified)")
                runs = _runs(info.get("last_runs"))
                if runs:
                    line += f"; {runs}"
                lines.append(_line(line))
        if not libs or not isinstance(libs, dict):
            lines.append(f"libraries: {_line(data)}")
        if data.get("extraction_model"):
            lines.append(f"extraction_model: {data['extraction_model']}")
    except StockError as exc:
        lines.append(f"Literature service unreachable: {exc}")
    try:
        from .terrain import status_line
        lines.append(status_line())
    except (ImportError, AttributeError):
        local = corpus.get()
        if local.available():
            lines.append(f"terrain {local.meta().get('corpus_version', '?')}: "
                         f"{local.coverage().get('papers', '?')} papers")
    for job in jobs(8):
        d = job.get("outcome") or {}
        title = (d.get("paper") or {}).get("title", "")
        atoms = f"atoms added: {d['atoms_added']}" if "atoms_added" in d else ""
        lines.append(_line(" ".join(str(x) for x in (
            job["at"], job["kind"], job["identifier"], job["library"], job["state"],
            d.get("status"), title, atoms, d.get("error") or d.get("reason") or d.get("message"),
            _model(d), job.get("terrain")) if x)))
    return "\n".join(lines)


def _said(signal, key="new"):
    """The statement an ingest signal points at (the service gives every one as {"new": {"statement": …}, …}), with the
    paper it stands in when that is another paper."""
    atom = signal.get(key) or {}
    paper = atom.get("paper") or {}
    where = paper.get("pmcid") or paper.get("doi") or paper.get("paper_key")
    return (atom.get("statement") or "?") + (f" ({where})" if where else "")


# what lit.ingest reports about a new paper against its library, one line per item
_SIGNALS = {
    "conflicts": lambda s: f"{s.get('type') or 'conflict'}: {_said(s)} | against {_said(s, 'existing')}",
    "outliers": lambda s: (f"{_said(s)} | {s.get('value')} {s.get('unit') or ''}, library {s.get('library_min')}–"
                           f"{s.get('library_max')} (median {s.get('median')}, {s.get('n_papers')} papers)"),
    "first_seen": lambda s: f"{s.get('label') or s.get('hook_key')}: {_said(s)}",
    "gaps_answered": lambda s: f"{_said(s)} | answers {_said(s, 'gap')}",
}


def _outcome(job):
    d = job["outcome"]
    status = d.get("status", "error")
    p = d.get("paper") or {}
    title = p.get("title") or job["identifier"]
    if status != "ingested":
        detail = d.get("reason") or d.get("error") or d.get("message") or job["identifier"]
        if status in ("not_found", "no_fulltext"):
            detail = "Europe PMC has no open-access full text; nothing was stored"
        elif status == "already_in_library":
            detail = f"{title} in {job['library']}, {d.get('atoms', '?')} atoms"
        return _line(f"{status}: {detail} {_model(d)} {job['terrain'] or ''}").strip()
    ids = ", ".join(f"{k}: {p[k]}" for k in ("paper_key", "doi", "pmid", "pmcid") if p.get(k))
    lines = [f"ingested into {job['library']}: {title} ({ids})",
             f"atoms added: {d.get('atoms_added')}, dropped: {d.get('atoms_dropped')}, "
             f"text stored: {d.get('text_stored')}"]
    for key, show in _SIGNALS.items():
        items = d.get(key) or []
        lines.append(f"{key}: {len(items)}")
        for item in items[:3]:
            lines.append("  " + _line(show(item) if isinstance(item, dict) else item))
    lines.extend(filter(None, (_model(d), job["terrain"])))
    return "\n".join(lines)


def _finish(job):
    """Preserve the remote outcome even if scheduling a refresh fails."""
    identifier, library = job["identifier"], job["library"]
    try:
        d = call("literature_ingest", dict(identifier=identifier, library=library), 1800)
    except Exception as exc:
        d = {"status": "error", "error": _line(exc)}
    if isinstance(d.get("paper"), dict):
        d["paper"] = {k: v for k, v in d["paper"].items()
                      if k in ("paper_key", "doi", "pmid", "pmcid", "title", "year")}
    status = d.get("status", "error")
    if status in ("ingested", "stored_not_extracted"):
        try:
            from .terrain import request
            job["terrain"] = request(f"ingest {identifier} into {library}")
        except (ImportError, AttributeError):
            job["terrain"] = "terrain refresh not available"
        except Exception as exc:
            job["terrain"] = f"terrain refresh failed: {_line(exc)}"
    state = "failed" if status in ("error", "bad_identifier") else "done"
    job.update(at=_now(), outcome=d, state=state)
    _append(job)


def _now():
    return datetime.now().astimezone().isoformat(timespec="seconds")


def _start(job, wait):
    key = job["identifier"], job["library"]
    started = job["at"][11:16]

    def worker():
        try:
            _finish(job)
        finally:
            with _lock:
                _running.pop(key)

    with _lock:
        if key in _running:
            return f"{key[0]} into {key[1]} already running since {_running[key][1]}"
        job.update(state="started", job_id=uuid.uuid4().hex)
        _append(job)
        _running[key] = job["job_id"], started
        thread = threading.Thread(target=worker, daemon=True)
        thread.start()
    thread.join(max(0, wait))
    if thread.is_alive():
        return f"started {started}; stock() shows the outcome (usually 1–3 minutes)"
    return _outcome(job)


def stock(paper: str = "", watch: str = "", library: str = "", daily_cap: int = 5,
          project: str = "", agent: str = "") -> str:
    """Show stock, subscribe a query, or ingest one paper. An ingest may spend a model call on the service side: ask
    the user before the first one."""
    end = time.monotonic() + 44
    library, paper, watch = library.strip().lower(), paper.strip(), watch.strip()
    if library and library not in LIBRARIES:
        return "Unknown library. Choose " + ", ".join(LIBRARIES)
    if not paper and not watch:
        return _status()
    if paper and watch:
        return "Specify either paper or watch."
    job = dict(at=_now(), library=library, project=project, agent=agent, terrain=None, outcome=None)
    if watch:
        if not library:
            return _CHOICES
        args = dict(query=watch, library=library, daily_cap=max(1, min(20, daily_cap)))
        try:
            d = call("literature_watch", args, 25)
        except StockError as exc:
            d = {"status": "error", "error": str(exc)}
        job.update(kind="watch", identifier=watch, state="answered", outcome=d)
        _append(job)
        answer = json.dumps(d, ensure_ascii=False)
        if d.get("status") == "watching":
            answer += "\nNew matching papers arrive with the nightly crawl and reach find after the next terrain refresh."
        return answer

    try:
        url = urlsplit(paper) if paper.lower().startswith(("http://", "https://")) else None
    except ValueError:
        return "Invalid link. Supply a DOI, PMID or PMCID."
    if url and url.hostname in ("doi.org", "dx.doi.org", "www.doi.org"):
        paper = unquote(url.path.lstrip("/"))
    kind, value = lit.parse_key(paper)
    if kind not in ("doi", "pmid", "pmcid"):
        return "Unrecognised identifier. Supply a DOI, PMID, PMCID or corresponding link."
    local = corpus.get()
    pid = local.identify(**{kind: value}) if local.available() else None
    record = (local.paper(pid) or {}) if pid is not None else {}
    libs = record.get("libs") or []
    title = record.get("title")
    info = f"{title or value} ({value}), libraries: {', '.join(libs)}\n" if record else ""
    if library and library in libs:
        return info + f"already in {library}: nothing to ingest"
    if not library:
        return info + _CHOICES
    job.update(kind="ingest", identifier=value)
    return _start(job, min(WAIT_S, end - time.monotonic()))
