"""Resident loopback/stdio transport. Engine operations live in fresh workers."""
import argparse
from collections import Counter
from concurrent.futures import Future
from contextlib import nullcontext
from datetime import datetime, timezone
import hashlib
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
import logging
import os
from pathlib import Path
import signal
import socket
import subprocess
import sys
import tempfile
import threading
import time
from urllib.parse import parse_qs, urlsplit
import uuid

import gate

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
HIDDEN = getattr(subprocess, "CREATE_NO_WINDOW", 0)


def now():
    return datetime.now(timezone.utc).isoformat()


def encode(value):
    return json.dumps(value, separators=(",", ":")).encode()


def error(code, message, request_id=None):
    return {"jsonrpc": "2.0", "id": request_id, "error": {"code": code, "message": message}}


def stop(proc):
    if proc.poll() is not None:
        return
    if os.name == "nt":
        subprocess.run(["taskkill", "/T", "/F", "/PID", str(proc.pid)],
                       capture_output=True, creationflags=HIDDEN)
    else:
        try:
            os.killpg(proc.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass


class Front:
    def __init__(self, args):
        self.args = args
        self.started = time.monotonic()
        self.code = gate.code_id(HERE)
        self.lock = threading.Lock()
        self.slots = threading.BoundedSemaphore(args.max_workers)
        self.active = {}
        self.sessions = Counter()
        self.calls = {}
        self.last = None
        self.engine_at = float("-inf")
        self.env = dict(os.environ, PYTHONUTF8="1", PYTHONIOENCODING="utf-8")
        self.suite = Path(self.env.get("MEDSTAT_SUITE_ROOT") or REPO).absolute()
        roots = self.env.get("MEDSTAT_ALLOWED_ROOTS", "").split(os.pathsep) + args.allowed_root
        self.env["MEDSTAT_ALLOWED_ROOTS"] = os.pathsep.join(os.path.abspath(p.strip()) for p in roots if p.strip())
        temp = Path(tempfile.gettempdir())
        default = temp / "medstat-runs"
        if os.name != "nt":
            default = Path((self.env.get("MEDSTAT_LINUX_READ_ROOTS") or
                            "/srv/research/mimic/automation").split(os.pathsep)[0]) / "medstat_runs"
        self.root = Path(args.runs_root or self.env.get("MEDSTAT_RUNS_ROOT") or default).absolute()
        self.env["MEDSTAT_RUNS_ROOT"] = str(self.root)
        self.logs = self.root / "_service"
        self.logs.mkdir(parents=True, exist_ok=True)
        (self.logs / "service.pid").write_bytes(str(os.getpid()).encode())
        logging.basicConfig(filename=self.logs / "service.log", level=logging.INFO,
                            format="%(asctime)s %(levelname)s %(message)s", encoding="utf8")
        logging.info("medstat start pid=%d code=%s", os.getpid(), self.code)

    def worker(self, op, params, client, key=None):
        call = op == "tools/call"
        start = time.monotonic()
        meta = {}
        proc = None
        stderr = b""
        try:
            with self.slots if call else nullcontext():
                python = Path(sys.executable)
                if python.name.lower() == "pythonw.exe":
                    python = python.with_name("python.exe")
                proc = subprocess.Popen([python, "-X", "utf8", "-B", HERE / "worker.py"],
                                        stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                        cwd=REPO, env=self.env, creationflags=HIDDEN, start_new_session=os.name != "nt")
                with self.lock:
                    self.active[proc.pid] = (key, proc)
                try:
                    data = encode(dict(op=op, params=params, client=client))
                    stdout, stderr = proc.communicate(data, timeout=self.args.worker_timeout)
                except subprocess.TimeoutExpired:
                    stop(proc)
                    _, stderr = proc.communicate()
                    raise RuntimeError("Worker timed out")
                finally:
                    with self.lock:
                        self.active.pop(proc.pid, None)
            if proc.returncode:
                raise RuntimeError(f"Worker exited with code {proc.returncode}")
            reply = json.loads(stdout)
            meta = reply.pop("meta")
            if meta.get("refused"):
                logging.info("refused op=%s agent=%s", op, client.get("agent") or "(none)")
            elif meta["is_error"]:
                logging.error("worker error op=%s stderr=%s", op, stderr[-2000:].decode("utf8", "replace"))
            return reply
        except Exception as exc:
            logging.error("%s failed: %s stderr=%s", op, exc, stderr[-2000:].decode("utf8", "replace"))
            return {"error": {"code": -32603, "message": str(exc)}}
        finally:
            if call:
                self.record(params, client, meta, time.monotonic() - start)

    def record(self, params, client, meta, elapsed):
        agent = client["agent"] or "(none)"
        arguments = json.dumps(params.get("arguments") or {}, sort_keys=True, separators=(",", ":"))
        entry = dict(ts=now(), agent=agent, cleared=meta.get("cleared", False),
                     session=client["session"], transport=client["transport"], tool=params.get("name"),
                     module=meta.get("module"), run_ids=meta.get("run_ids", []),
                     is_error=meta.get("is_error", True), refused=meta.get("refused", False),
                     duration_s=round(elapsed, 4), worker_code=meta.get("worker_code"),
                     args_sha256=hashlib.sha256(arguments.encode()).hexdigest())
        with self.lock:
            self.last = entry["ts"]
            counts = self.calls.setdefault(agent, dict(ok=0, error=0, refused=0))
            counts["refused" if entry["refused"] else "error" if entry["is_error"] else "ok"] += 1
            with (self.logs / "calls.jsonl").open("ab") as stream:
                stream.write(encode(entry) + b"\n")

    def rpc(self, msg, client):
        if isinstance(msg, list):
            if not msg:
                return error(-32600, "Invalid Request")
            return [result for item in msg if (result := self.rpc(item, client)) is not None] or None
        if not isinstance(msg, dict) or not isinstance(msg.get("method"), str):
            return error(-32600, "Invalid Request")
        method = msg["method"]
        params = msg.get("params") or {}
        if not isinstance(params, dict):
            return error(-32602, "Invalid params", msg.get("id"))
        identity = (client["session"], client["agent"])
        if method == "ping" and "id" in msg:
            return {"jsonrpc": "2.0", "id": msg["id"], "result": {}}
        if "id" not in msg:
            if method == "notifications/cancelled":
                with self.lock:
                    victims = [p for k, p in self.active.values() if k == (identity, params.get("requestId"))]
                for proc in victims:
                    stop(proc)
            return None
        if method == "initialize":
            with self.lock:
                self.sessions[client["agent"] or "(none)"] += 1
        reply = self.worker(method, params, client, (identity, msg["id"]))
        return {"jsonrpc": "2.0", "id": msg["id"], **reply}

    def engine(self):
        def git(*args):
            return subprocess.check_output(["git", *args], cwd=self.suite, creationflags=HIDDEN,
                                           stderr=subprocess.DEVNULL, timeout=5, text=True).strip()
        if time.monotonic() - self.engine_at >= 10:
            try:
                head = git("rev-parse", "--short", "HEAD")
                dirty = bool(git("status", "--porcelain"))
            except (OSError, subprocess.SubprocessError):
                head, dirty = None, False
            self.cached_engine = dict(suite=str(self.suite), head=head, dirty=dirty)
            self.engine_at = time.monotonic()
        return self.cached_engine

    def health(self, client):
        view = self.worker("gate_view", {}, client)
        disk = gate.code_id(HERE)
        try:
            version = (REPO / "VERSION").read_text(encoding="utf8").strip()
        except OSError:
            version = ""
        configured = self.env["MEDSTAT_ALLOWED_ROOTS"].split(os.pathsep)
        roots = [self.suite, self.env.get("MEDSTAT_WORKSPACE") or self.suite, self.root, tempfile.gettempdir()]
        engine = self.engine()
        with self.lock:
            return dict(name="medstat", version=version or "0.0.0-dev", pid=os.getpid(),
                        host=self.args.host, port=self.args.port, uptime_sec=round(time.monotonic()-self.started, 2),
                        front_code=self.code, front_code_on_disk=disk, worker_code_on_disk=disk,
                        engine=engine, runs_root=str(self.root),
                        allowed_roots=list(dict.fromkeys(str(p) for p in roots + configured if p)),
                        sessions=dict(total=sum(self.sessions.values()), by_agent=dict(self.sessions)),
                        calls=dict(by_agent={a: c.copy() for a, c in self.calls.items()}),
                        running=len(self.active), last_call_at=self.last, gate=view.get("result", view))


def loopback(value, origin=False):
    try:
        parsed = urlsplit(value if origin else "//" + value)
        return (parsed.hostname in ("127.0.0.1", "localhost", "::1") and parsed.username is None
                and not parsed.path and not parsed.query and not parsed.fragment
                and (parsed.port is None or parsed.port > 0))
    except ValueError:
        return False


class Handler(BaseHTTPRequestHandler):
    protocol_version = "HTTP/1.1"

    def log_message(self, fmt, *args):
        pass  # Avoid logging URLs and client data.

    def send_json(self, status, data=None, headers=None):
        body = encode(data) if data is not None else b""
        self.send_response(status)
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(body)))
        for key, value in (headers or {}).items():
            self.send_header(key, value)
        self.end_headers()
        self.wfile.write(body)

    def stream(self, msg, client):
        future = Future()

        def run():
            try:
                future.set_result(self.server.front.rpc(msg, client))
            except Exception as exc:
                future.set_result(error(-32603, str(exc), msg["id"]))

        threading.Thread(target=run).start()
        self.send_response(200)
        self.send_header("Content-Type", "text/event-stream")
        self.send_header("Cache-Control", "no-cache")
        self.send_header("Connection", "close")
        self.end_headers()
        self.wfile.flush()
        while True:
            try:
                result = future.result(timeout=self.server.front.args.keepalive)
                break
            except TimeoutError:
                self.wfile.write(b": keepalive\n\n")
                self.wfile.flush()
        self.wfile.write(b"event: message\ndata: " + encode(result) + b"\n\n")

    def handle_method(self):
        hosts = self.headers.get_all("Host", [])
        if len(hosts) != 1 or not loopback(hosts[0]) or any(
                not loopback(o, True) for o in self.headers.get_all("Origin", [])):
            self.close_connection = True
            return self.send_json(403)
        url = urlsplit(self.path)
        query = parse_qs(url.query, keep_blank_values=True)
        agent = query.get("agent", [self.headers.get("X-Medstat-Agent", "")])[0]
        flags = query.get("outside", []) + self.headers.get_all("X-Medstat-Outside", [])
        outside = next((v for v in flags if v.strip().lower() not in ("", "0", "no", "false")), "")
        client = dict(agent=agent.strip().lower(), outside=outside, transport="http",
                      session=self.headers.get("Mcp-Session-Id", ""))
        front = self.server.front
        if self.command == "GET" and url.path == "/health":
            return self.send_json(200, front.health(client))
        if url.path != "/mcp":
            self.close_connection = True
            return self.send_json(404)
        if self.command == "GET":
            return self.send_json(405, headers={"Allow": "POST, DELETE"})
        if self.command == "DELETE":
            return self.send_json(200, {"ok": True})
        try:
            size = int(self.headers.get("Content-Length", "0"))
            if size <= 0:
                raise ValueError
            msg = json.loads(self.rfile.read(size))
        except ValueError:
            self.close_connection = True
            return self.send_json(400, error(-32700, "Parse error"))
        if (isinstance(msg, dict) and msg.get("method") == "tools/call" and "id" in msg
                and "text/event-stream" in self.headers.get("Accept", "").lower()):
            return self.stream(msg, client)
        headers = {}
        if any(isinstance(m, dict) and m.get("method") == "initialize" and "id" in m
               for m in (msg if isinstance(msg, list) else [msg])):
            headers["Mcp-Session-Id"] = client["session"] = uuid.uuid4().hex
        result = front.rpc(msg, client)
        self.send_json(202 if result is None else 200, result, headers)

    do_GET = do_POST = do_DELETE = handle_method


def stdio(front):
    client = dict(agent=os.getenv("MEDSTAT_AGENT", "").strip().lower(), outside=os.getenv("MEDSTAT_OUTSIDE", ""),
                  transport="stdio", session=uuid.uuid4().hex)
    lock = threading.Lock()

    def respond(line):
        try:
            result = front.rpc(json.loads(line), client)
        except ValueError:
            result = error(-32700, "Parse error")
        if result is not None:
            with lock:
                sys.stdout.buffer.write(encode(result) + b"\n")
                sys.stdout.buffer.flush()

    for line in sys.stdin.buffer:
        threading.Thread(target=respond, args=(line,)).start()


class Server(ThreadingHTTPServer):
    # On Windows SO_REUSEADDR lets a second process bind a port that is already
    # serving, and the two then share connections at random. Bind exclusively,
    # so a second front fails to start instead.
    allow_reuse_address = os.name != "nt"

    def server_bind(self):
        if os.name == "nt":
            self.socket.setsockopt(socket.SOL_SOCKET, socket.SO_EXCLUSIVEADDRUSE, 1)
        super().server_bind()


def main():
    parser = argparse.ArgumentParser()
    transport = parser.add_mutually_exclusive_group(required=True)
    transport.add_argument("--http", action="store_true")
    transport.add_argument("--stdio", action="store_true")
    parser.add_argument("--host", choices=["127.0.0.1"], default="127.0.0.1")
    parser.add_argument("--port", type=int, default=18934)
    parser.add_argument("--runs-root")
    parser.add_argument("--allowed-root", action="append", default=[])
    parser.add_argument("--max-workers", type=int, default=4)
    parser.add_argument("--keepalive", type=float, default=15)
    parser.add_argument("--worker-timeout", type=float, default=2400)
    args = parser.parse_args()
    if min(args.max_workers, args.keepalive, args.worker_timeout) <= 0:
        parser.error("worker limits and intervals must be positive")
    if args.stdio:
        stdio(Front(args))
    else:
        with Server((args.host, args.port), Handler) as http:
            args.port = http.server_port
            http.front = Front(args)
            http.serve_forever()


if __name__ == "__main__":
    main()
