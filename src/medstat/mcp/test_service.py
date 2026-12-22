from contextlib import contextmanager
import http.client
import json
import os
from pathlib import Path
import shutil
import socket
import sqlite3
import subprocess
import sys
import time

import pytest

from test_tool_specs import reference, scratch, tmp_path

MCP = Path(__file__).resolve().parent


def request(port, method="GET", path="/health", body=None, **headers):
    conn = http.client.HTTPConnection("127.0.0.1", port, timeout=50)
    try:
        conn.request(method, path, json.dumps(body) if body is not None else None, headers)
        response = conn.getresponse()
        data = response.read()
        if data and response.getheader("Content-Type") == "application/json":
            data = json.loads(data)
        return response.status, response.headers, data
    finally:
        conn.close()


def rpc(port, op, params=None, query="", **headers):
    msg = dict(jsonrpc="2.0", id=5, method=op, params=params or {})
    status, head, body = request(port, "POST", "/mcp" + query, msg, **headers)
    assert status == 200
    return head, body


def call(port, name, args=None, query="", **headers):
    return rpc(port, "tools/call", dict(name=name, arguments=args or {}), query, **headers)[1]["result"]


@contextmanager
def serve(base, mcp=MCP):
    with socket.socket() as sock:
        sock.bind(("127.0.0.1", 0))
        port = sock.getsockname()[1]
    root = base / "runs"
    clearance = base / "identity.py"
    clearance.write_bytes(b"CLEARED_AGENTS = {'claude'}")
    patterns = base / "config.json"
    patterns.write_bytes(b'{"dua":{"patterns":["zetadata"]}}')
    ledger = base / "test.db"
    db = sqlite3.connect(ledger)
    db.execute("CREATE TABLE project(id, root, dua)")
    db.close()
    env = dict(os.environ, MEDSTAT_CLEARANCE_FILE=str(clearance), MEDSTAT_DUA_PATTERNS_FILE=str(patterns),
               MEDSTAT_DUA_LEDGER=str(ledger), MEDSTAT_SUITE_ROOT=str(mcp.parent),
               MEDSTAT_WORKSPACE=str(mcp.parent))
    # Give the test process a private shutdown signal independent of taskkill permissions.
    launch = ("import sys, threading; sys.path.insert(0, sys.argv.pop(1)); import service; "
              "threading.Thread(target=service.main, daemon=True).start(); sys.stdin.buffer.read()")
    proc = subprocess.Popen([sys.executable, "-B", "-c", launch, mcp, "--http", "--port", str(port),
                             "--runs-root", root, "--allowed-root", base, "--keepalive", "0.2"],
                            env=env, stdin=subprocess.PIPE,
                            creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
    try:
        deadline = time.monotonic() + 15
        while not (root / "_service/service.pid").exists():
            assert proc.poll() is None and time.monotonic() < deadline
            time.sleep(0.05)
        yield port, proc.pid, root
    finally:
        proc.stdin.close()
        proc.wait(timeout=10)


@pytest.fixture(scope="module")
def front():
    with scratch() as folder, serve(folder) as info:
        yield info


def test_identity(front):
    port = front[0]
    for query in ("", "?agent=agy", "?agent=codex", "?outside=0", "?agent=claude&outside=1", "?agent=claude"):
        headers, body = rpc(port, "initialize", query=query)
        assert len(headers["Mcp-Session-Id"]) == 32
        assert ("not cleared for access-restricted" in body["result"]["instructions"]) == (query != "?agent=claude")


def test_registry_and_calls(front):
    port, pid, _ = front
    assert rpc(port, "tools/list")[1]["result"]["tools"] == reference()["tools"]
    texts = []
    for agent in ("agy", "claude", "codex"):
        result = call(port, "medstat_list_modules", query="?agent=" + agent)
        assert not result["isError"]
        texts.append(result["content"][0]["text"])
    assert len(set(texts)) == 1 and json.loads(texts[0])["count"] > 0
    health = request(port)[2]
    assert health["pid"] == pid
    for agent in ("agy", "claude", "codex"):
        assert health["calls"]["by_agent"][agent]["ok"] >= 1
    assert health["gate"]["worker_code"] == health["worker_code_on_disk"]


def test_stream(front):
    port, _, root = front
    params = dict(name="medstat_describe", arguments={"module": "rcs-analysis"})
    headers, body = rpc(port, "tools/call", params, Accept="application/json, text/event-stream")
    assert headers["Content-Type"] == "text/event-stream"
    assert b": keepalive\n\n" in body
    result = json.loads(body.split(b"event: message\ndata: ")[1])
    assert result["id"] == 5 and not result["result"]["isError"]
    assert "## --help" in result["result"]["content"][0]["text"]
    assert list((root / "_cache/help").glob("rcs-analysis-*.txt"))


def test_read_and_session_isolation(front):
    port, _, root = front
    file = root / "zetadata/public.txt"
    file.parent.mkdir()
    file.write_bytes(b"synthetic")
    session = rpc(port, "initialize", query="?agent=claude")[0]["Mcp-Session-Id"]
    args = {"path": str(file)}
    for query in ("?agent=agy", ""):
        denied = call(port, "medstat_read", args, query, **{"Mcp-Session-Id": session})
        assert denied["isError"] and "MS_DUA_REFUSED" in denied["content"][0]["text"]
    ok = call(port, "medstat_read", args, **{"X-Medstat-Agent": "claude"})
    assert ok["content"][0]["text"] == "synthetic"
    assert str(file.name) not in (root / "_service/calls.jsonl").read_text()


def test_http(front):
    port = front[0]
    assert request(port, path="/mcp")[0] == 405
    assert request(port, "DELETE", "/mcp")[2] == {"ok": True}
    assert request(port, Host="example.invalid")[0] == 403
    assert request(port, Origin="https://example.invalid")[0] == 403
    note = dict(jsonrpc="2.0", method="notifications/initialized")
    assert request(port, "POST", "/mcp", note)[0] == 202
    messages = [note, dict(jsonrpc="2.0", id=1, method="resources/list")]
    assert request(port, "POST", "/mcp", messages)[2][0]["result"]["resources"] == reference()["resources"]
    assert rpc(port, "ping")[1]["result"] == {}


def test_exclusive_port():
    import service
    with service.Server(("127.0.0.1", 0), service.Handler) as first:
        with pytest.raises(OSError):
            service.Server(("127.0.0.1", first.server_port), service.Handler)


def test_fresh_workers(tmp_path):
    mcp = tmp_path / "mcp"
    shutil.copytree(MCP, mcp, ignore=shutil.ignore_patterns("__pycache__", ".pytest_cache"))
    skills = tmp_path / "skills"
    rules = Path("_shared/publication/content_rules_v1.json")
    (skills / rules).parent.mkdir(parents=True)
    shutil.copyfile(MCP.parent / "skills" / rules, skills / rules)
    router = skills / "medstat/SKILL.md"
    router.parent.mkdir(parents=True)

    def add(name):
        module = skills / name
        (module / "scripts").mkdir(parents=True)
        (module / "scripts/run_demo.R").write_bytes(b"# stub")
        (module / "SKILL.md").write_bytes(b"---\ndescription: demo\n---\n")
        with router.open("ab") as stream:
            stream.write(f"| `{name}` | `scripts/run_demo.R` |\n".encode())

    add("first")
    with serve(tmp_path, mcp) as (port, pid, root):
        def modules():
            return json.loads(call(port, "medstat_list_modules")["content"][0]["text"])
        assert modules()["count"] == 1
        add("second")
        assert "second" in str(modules()["modules"])
        old = request(port)[2]
        with (mcp / "server.py").open("ab") as stream:
            stream.write(b"\n# edit\n")
        health = request(port)[2]
        assert old["pid"] == health["pid"] == pid
        assert old["worker_code_on_disk"] != health["worker_code_on_disk"]
        assert modules()["count"] == 2
        last = json.loads((root / "_service/calls.jsonl").read_bytes().splitlines()[-1])
        assert last["worker_code"] == health["worker_code_on_disk"]
