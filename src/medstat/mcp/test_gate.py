import ctypes
import json
import os
import sqlite3
import uuid

import pytest

from test_tool_specs import tmp_path
import gate
import server


def put(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(json.dumps(obj).encode())


@pytest.fixture(autouse=True)
def policy(tmp_path, monkeypatch):
    monkeypatch.setenv("MEDSTAT_CLEARANCE_FILE", str(tmp_path / "identity.py"))
    monkeypatch.setenv("MEDSTAT_DUA_PATTERNS_FILE", str(tmp_path / "patterns.json"))
    monkeypatch.setenv("MEDSTAT_DUA_LEDGER", str(tmp_path / "ledger.db"))
    monkeypatch.setenv("MEDSTAT_REVIEW_BACKENDS", str(tmp_path / "review.json"))
    monkeypatch.setenv("MEDSTAT_RUNS_ROOT", str(tmp_path))
    monkeypatch.setattr(server, "RUNS_ROOT", str(tmp_path))
    (tmp_path / "identity.py").write_bytes(b"CLEARED_AGENTS = frozenset({'claude'})")
    put(tmp_path / "patterns.json", {"dua": {"patterns": ["zetadata", r"\bomega\b"]}})
    put(tmp_path / "review.json", {"default": "remote", "backends": {
        "remote": {"type": "command"}, "local": {"type": "command", "dua_cleared": True},
        "off": {"type": "none"}}})
    db = sqlite3.connect(tmp_path / "ledger.db")
    db.execute("CREATE TABLE project(id, root, dua)")
    db.executemany("INSERT INTO project VALUES(?,?,?)", [
        ("secret", str(tmp_path / "Long Protected Folder"), 1), ("empty", "", 1),
        ("clear", str(tmp_path), 0)])
    db.commit()
    db.close()


def check(tool, agent="agy", outside="", **args):
    return gate.check_call("medstat_" + tool, args, dict(agent=agent, outside=outside),
                           runs_root=server.RUNS_ROOT, workspace=server.RUNS_ROOT)


def test_clearance(tmp_path):
    path = tmp_path / "identity.py"
    for literal in ("frozenset({'agent'})", "{'agent'}", "['agent']", "('agent',)"):
        path.write_bytes(("raise AssertionError\nCLEARED_AGENTS=" + literal).encode())
        assert gate.cleared_agents() == (frozenset({"agent"}), str(path))
        for value in ("", " 0", "False", "NO"):
            assert gate.is_cleared(" Agent ", value)
        assert not gate.is_cleared("agent", "yes")
    for bad in (b"(", b"CLEARED_AGENTS = compute()", b"CLEARED_AGENTS = [1]"):
        path.write_bytes(bad)
        assert gate.cleared_agents()[1].startswith("fallback: ")
    path.unlink()
    assert gate.is_cleared("claude", "") and not gate.is_cleared("agy", "")


def test_projects(tmp_path):
    assert gate.sources()["ledger"]["count"] == 1
    for path in ("Long Protected Folder", "./Long Protected Folder/dir/x.txt"):
        assert gate.classify_path(path, tmp_path) == ["it lies in the DUA-restricted lab-evidence project 'secret'"]
    assert not gate.classify_path("Long Protected Folder2", tmp_path)
    assert gate.classify_path("x/OMEGA.csv", tmp_path) == ["its path names the restricted dataset 'omega'"]
    assert not gate.classify_path("x/omega2.csv", tmp_path)


@pytest.mark.skipif(os.name != "nt", reason="Windows aliases")
def test_windows_paths(tmp_path):
    folder = tmp_path / "Long Protected Folder"
    folder.mkdir()
    buf = ctypes.create_unicode_buffer(32768)
    assert ctypes.windll.kernel32.GetShortPathNameW(str(folder), buf, len(buf))
    bash = "/" + folder.drive[0].lower() + folder.as_posix()[2:]
    for alias in (buf.value, bash, "\\\\?\\" + str(folder)):
        assert gate.classify_path(alias + "/new/test.csv", tmp_path)


@pytest.mark.parametrize("column", sorted(gate.ROW_IDENTIFIERS))
def test_header(column, tmp_path):
    path = tmp_path / "plain.tsv"
    path.write_bytes(('x;\t| " ' + column.upper() + ' " ,z\n').encode("utf-8-sig"))
    assert gate.classify_path(path, tmp_path) == [f"its header carries the row identifier '{column}'"]
    assert check("run", args={"data": ["ordinary", "foo,plain.tsv"]})["code"] == "MS_DUA_REFUSED"
    path.write_bytes(b"name\nsubject_id")
    assert not gate.classify_path(path, tmp_path)


def test_calls():
    path = "dir/zetadata.csv"
    message = (f"MS_DUA_REFUSED: {path} is access-restricted (DUA) data (its path names the restricted "
               "dataset 'zetadata'); this client (agent=agy) is not cleared for it, so hand this work to Claude.")
    for tool, args in [("read", dict(path=path)), ("run", dict(args={"data": ["a," + path]})),
                       ("run", dict(args={"outdir": path})), ("validate_publication", dict(outdir=path)),
                       ("run_scheme", dict(scheme={"data": {"path": path}})),
                       ("run_scheme", dict(scheme={"steps": [{"args": {"x": path}}]}))]:
        assert check(tool, **args) == {"code": "MS_DUA_REFUSED", "message": message}
        assert check(tool, agent="claude", **args) is None
    for agent, who in [("", "no agent named"), ("claude", "agent=claude with outside=1"), ("codex", "agent=codex")]:
        assert check("read", agent, "1", path=path)["message"] == message.replace("agent=agy", who)


@pytest.mark.parametrize("name,label", [("ledger.db", "the restricted-project ledger"),
                                        ("patterns.json", "the dataset-name list")])
def test_unreadable(tmp_path, name, label):
    path = tmp_path / name
    path.unlink()
    assert check("read", path="safe.csv")["message"] == (
        f"MS_DUA_UNVERIFIABLE: medstat cannot read {label} ({path}) to tell whether safe.csv is "
        "access-restricted (DUA) data, and this client (agent=agy) is not cleared, so the call is refused; "
        "hand it to Claude.")
    assert not path.exists()
    assert check("read", "claude", path="safe.csv") is None
    refused = check("review", "claude", run_id=str(uuid.uuid4()), backend="remote")
    assert refused["code"] == "MS_DUA_UNVERIFIABLE" and "review backend 'remote' is not cleared" in refused["message"]
    assert check("review", run_id=str(uuid.uuid4()), dry_run=True)["code"] == "MS_DUA_UNVERIFIABLE"
    assert check("run", args={"x": "number"}) is None
    for tool in ("list_modules", "describe"):
        assert check(tool, path="omega.csv") is None
    if name == "patterns.json":
        assert "a restricted dataset" in gate.instructions({"agent": "agy"})


def test_manifest_and_index(tmp_path):
    key = str(uuid.uuid4())
    out = tmp_path / "demo" / key
    assert gate.run_is_restricted(key, tmp_path) is None
    assert check("read", path=str(out / "x"))["code"] == "MS_DUA_UNVERIFIABLE"
    assert check("validate_publication", run_id=key)["code"] == "MS_DUA_UNVERIFIABLE"
    put(tmp_path / "_registry" / (key + ".json"), dict(outdir=str(out)))
    manifest = out / "provenance/publication_manifest.json"
    put(manifest, {"request": {"args": {"data": ["./omega.csv"]}}})
    assert gate.run_is_restricted(key, tmp_path)
    assert check("validate_publication", run_id=key)["code"] == "MS_DUA_REFUSED"
    gate.write_index(tmp_path, key, "run", out, [], [])
    put(manifest, {"inputs": [{"path": "zetadata.csv"}]})
    assert gate.run_is_restricted(key, tmp_path)
    put(manifest, {"inputs": [{"path": "public.csv"}]})
    assert gate.run_is_restricted(key, tmp_path) is False
    gate.write_index(tmp_path, key, "run", out, [str(tmp_path / "File.csv")], ["private"])
    assert gate.classify_path(out / "x", tmp_path) == [f"it belongs to run {key[:8]}, which used DUA data"]
    assert check("review", run_id=key, dry_run=True)["code"] == "MS_DUA_REFUSED"


@pytest.mark.parametrize("size", [16, 64])
def test_scheme(tmp_path, size):
    key = "a" * size
    folder = tmp_path / "schemes" / key
    put(folder / "scheme.json", {"data": {"path": "zetadata.csv"}})
    put(folder / "scheme_manifest.json", {"scheme_id": "demo"})
    assert gate.classify_path(folder / "results.json", tmp_path)
    assert not gate.classify_path(tmp_path / key / "results.json", tmp_path)
    for name in ("demo", key):
        assert check("review", scheme_id=name, dry_run=True)["code"] == "MS_DUA_REFUSED"
    assert check("review", scheme_id="missing") is None


def test_backends(tmp_path):
    key = str(uuid.uuid4())
    for reasons in (None, ["private"], []):
        if reasons is not None:
            gate.write_index(tmp_path, key, "run", tmp_path / key, [], reasons)
        for backend in (None, "remote"):
            result = check("review", "claude", run_id=key, backend=backend)
            if reasons == []:
                assert result is None
            else:
                assert result["message"] == (
                    f"MS_DUA_REFUSED: run {key} is access-restricted (DUA) data and review backend 'remote' "
                    "is not cleared for it; call medstat_review with dry_run=true and read the packet with Claude.")
        for args in (dict(backend="local"), dict(backend="off"), dict(dry_run=True)):
            assert check("review", "claude", run_id=key, **args) is None


def test_instructions():
    base = gate.instructions({"agent": "claude"})
    assert base.endswith("full-precision tables are in the run directory.")
    assert gate.instructions({"agent": "agy"}) == base + (
        "\n\nThis client is not cleared for access-restricted (DUA) data: medstat refuses data files, runs "
        "and outputs whose path names zetadata / omega or that lie in a DUA-restricted lab-evidence project. "
        "Hand such work to Claude.")
