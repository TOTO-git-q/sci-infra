"""The keeper: what looks after the research system while nobody is looking.

Work that runs unattended is only as trustworthy as the things it never has to ask a person about.  The keeper is
that list, written as code.  The scheduled task "lab-evidence keeper" runs it every ten minutes
(python tools/keeper.py install), and one run does three things:

  daemons   a service whose port nobody listens on, two runs in a row, is started again through its own launcher:
            the file Windows runs at login, so there is one description of how each daemon starts.  Nothing is
            ever stopped from here.
  ledger    at most once an hour, a verified snapshot if the ledger changed (labev/backup.py).
  checks    once a day, every promise the system makes about itself is tested instead of trusted, and the answers
            go to state/health.json.  brief() tells whatever is not ok to the next session that starts work.

    python tools/keeper.py            one run (what the scheduled task does)
    python tools/keeper.py check      run every check now and print the answers
    python tools/keeper.py snapshot   take a ledger snapshot now   [--accept-shrink]
    python tools/keeper.py install    register the scheduled task  (uninstall removes it)

A check is written the way an evaluation is: it does the thing and looks at what comes back.  The DUA gate is
probed with registrations that should be refused; the exit guard is fed made-up calls; the daemon is asked which
code it runs.  A check that only read a setting would pass on the day the setting stopped meaning anything.

Whatever the keeper does or finds wrong is one line in state/keeper.tsv.
"""
from __future__ import annotations

import datetime as _dt
import json
import os
import re
import socket
import sqlite3
import subprocess
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from labev import backup, identity  # noqa: E402
from labev import terrain  # noqa: E402
from labev.store import HOME, now  # noqa: E402

# ---------------------------------------------------------------- this machine, as data
STARTUP = Path(os.environ.get("APPDATA", "")) / "Microsoft" / "Windows" / "Start Menu" / "Programs" / "Startup"
MEDSTAT_SERVICE = Path(os.environ.get("MEDSTAT_SERVICE_VBS")       # finds its repository by its own place; starts through WMI
                       or ROOT.parents[1] / "scripts" / "services.vbs")
DAEMONS = (
    {"name": "lab-evidence", "port": 18933, "launcher": MEDSTAT_SERVICE},
    {"name": "engram", "port": 18932, "launcher": MEDSTAT_SERVICE},
    {"name": "medstat", "port": 18934, "launcher": MEDSTAT_SERVICE},
)
LABEV = "http://127.0.0.1:18933"
ENGRAM = "http://127.0.0.1:18932"
MEDSTAT = "http://127.0.0.1:18934"
OMICSTAT = os.environ.get("LABEV_OMICSTAT") or ""        # set it when omicstat runs as an HTTP service
GATED = tuple(s for s in (        # the services that keep DUA data behind the one rule in labev/identity.py
    {"name": "lab-evidence", "mcp": LABEV + "/mcp"},
    {"name": "medstat", "mcp": MEDSTAT + "/mcp"},
    {"name": "omicstat", "mcp": OMICSTAT and OMICSTAT + "/mcp"},
) if s["mcp"])
MIRROR = Path(os.environ.get("LABEV_MIRROR") or ROOT / "mirror")   # point it at another physical disk
GT103 = os.environ.get("LABEV_GT103") or ""              # ssh target of a remote library host, if any
USER = Path.home()
REGISTRATIONS = {                 # where each agent's MCP servers are registered
    "claude": USER / ".claude.json",
    "codex": USER / ".codex" / "config.toml",
    "agy": USER / ".gemini" / "config" / "mcp_config.json",
}
CLAUDE_SETTINGS = USER / ".claude" / "settings.json"
TASK = "lab-evidence keeper"
SNAPSHOT_EVERY_S = 3600
CHECK_EVERY_S = 20 * 3600
RUNS_LOOKBACK_DAYS = 30
NO_WINDOW = 0x08000000            # the keeper runs without a console; neither may anything it starts open one
_OPENER = urllib.request.build_opener(urllib.request.ProxyHandler({}))      # loopback must not go through a proxy


# ---------------------------------------------------------------- small tools
def _log(what: str, status: str, detail: str) -> None:
    path = HOME / "keeper.tsv"
    new = not path.is_file()
    with open(path, "a", encoding="utf-8", newline="\n") as f:
        if new:
            f.write("when\twhat\tstatus\tdetail\n")
        f.write(f"{_dt.datetime.now():%Y-%m-%d %H:%M:%S}\t{what}\t{status}\t" + detail.replace("\t", " ").replace("\n", " ") + "\n")


def _run(cmd: list[str], timeout: float, env: dict | None = None) -> tuple[int, str]:
    try:
        p = subprocess.run(cmd, capture_output=True, timeout=timeout, env=env, stdin=subprocess.DEVNULL,
                           creationflags=NO_WINDOW)
        return p.returncode, (p.stdout or b"").decode("utf-8", "replace").strip()
    except (OSError, subprocess.TimeoutExpired) as exc:
        return -1, type(exc).__name__


def _http(method: str, url: str, body: dict | None = None, headers: dict | None = None, timeout: float = 6):
    """-> (status, parsed JSON or None, response headers)."""
    data = json.dumps(body).encode("utf-8") if body is not None else None
    req = urllib.request.Request(url, data=data, method=method,
                                 headers={"Content-Type": "application/json", "Accept": "application/json", **(headers or {})})
    try:
        with _OPENER.open(req, timeout=timeout) as r:
            raw = r.read()
            return r.status, (json.loads(raw.decode("utf-8")) if raw else None), dict(r.headers)
    except urllib.error.HTTPError as exc:
        return exc.code, None, dict(exc.headers or {})
    except (OSError, ValueError):
        return 0, None, {}


def _git(folder: Path, *args: str, timeout: float = 15) -> tuple[int, str]:
    env = {**os.environ, "GIT_TERMINAL_PROMPT": "0", "GCM_INTERACTIVE": "never"}     # never wait for a password nobody will type
    return _run(["git", "-C", str(folder), *args], timeout, env)


def _state() -> dict:
    try:
        return json.loads((HOME / "keeper.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def _save(name: str, data: dict) -> None:
    tmp = HOME / (name + ".tmp")
    tmp.write_bytes(json.dumps(data, ensure_ascii=False, indent=1).encode("utf-8"))
    os.replace(tmp, HOME / name)


# ---------------------------------------------------------------- daemons
def watch_daemons(state: dict) -> None:
    down = state.setdefault("down", {})
    for d in DAEMONS:
        with socket.socket() as s:
            s.settimeout(2)
            up = s.connect_ex(("127.0.0.1", d["port"])) == 0
        if up:
            if down.pop(d["name"], 0) >= 2:
                _log("daemon", "back", f"{d['name']} answers on {d['port']} again")
            continue
        down[d["name"]] = n = down.get(d["name"], 0) + 1
        if n == 2 or (n > 2 and n % 6 == 2):     # one silent run can be a restart in progress; two is a daemon that is gone
            if d["launcher"].is_file():
                subprocess.Popen(["wscript.exe", "//B", "//Nologo", str(d["launcher"])], creationflags=NO_WINDOW)
                _log("daemon", "started", f"nothing listened on {d['port']} for {n} runs: ran {d['launcher'].name}")
            else:
                _log("daemon", "failed", f"{d['name']} is down and its launcher {d['launcher']} is missing")


# ---------------------------------------------------------------- ledger
def keep_ledger(state: dict, force: bool = False, accept_shrink: bool = False) -> dict | None:
    if not force and time.time() - state.get("snapshot_tried", 0) < SNAPSHOT_EVERY_S:
        return None
    state["snapshot_tried"] = time.time()
    row = backup.snapshot(HOME, mirror=MIRROR, accept_shrink=accept_shrink)
    if row["status"] in ("failed", "shrank"):
        _log("ledger", row["status"], row.get("note", ""))
    elif row["status"] == "kept":
        _log("ledger", "snapshot", row["file"] + (f" ({row['note']})" if row.get("note") else ""))
    return row


# ---------------------------------------------------------------- checks
def _ok(line: str) -> dict:
    return {"status": "ok", "line": line, "fix": ""}


def _warn(line: str, fix: str = "") -> dict:
    return {"status": "warn", "line": line, "fix": fix}


def _fail(line: str, fix: str = "") -> dict:
    return {"status": "fail", "line": line, "fix": fix}


def check_daemon_code() -> dict:
    """The process that answers is the code on disk."""
    status, h, _ = _http("GET", LABEV + "/health")
    if status != 200 or not h:
        return _fail("the lab-evidence daemon does not answer on 18933",
                     f"the keeper starts it again within 20 minutes; by hand: wscript \"{DAEMONS[0]['launcher']}\"")
    disk = identity.code_id()
    if h.get("code") != disk:
        return _warn(f"the daemon runs code {h.get('code') or 'from before it could say which'}, the files on disk are "
                     f"{disk}: what answers is not what was last written",
                     f"restart it: taskkill /PID {_daemon_pid()} /F, then wscript \"{DAEMONS[0]['launcher']}\"")
    return _ok(f"the daemon runs the code on disk ({disk}), up {h['uptime_sec'] / 3600:.0f} h, {h['sessions']} sessions")


def _daemon_pid() -> str:
    try:
        return (HOME / "daemon.pid").read_text(encoding="utf-8").strip()
    except OSError:
        return "<pid>"


def _instructions(url: str) -> str | None:
    """-> what a service tells the client that connects with this URL, or None when it did not answer an initialize.
    lab-evidence answers in JSON; the FastMCP services may answer as an event stream."""
    req = urllib.request.Request(url, method="POST", data=json.dumps({
        "jsonrpc": "2.0", "id": 1, "method": "initialize",
        "params": {"protocolVersion": "2025-06-18", "capabilities": {}, "clientInfo": {"name": "keeper-probe", "version": "0"}},
    }).encode("utf-8"), headers={"Content-Type": "application/json", "Accept": "application/json, text/event-stream"})
    try:
        with _OPENER.open(req, timeout=15) as r:
            raw, sid = r.read().decode("utf-8", "replace"), r.headers.get("Mcp-Session-Id")
    except (OSError, ValueError):
        return None
    if sid:
        _http("DELETE", url, headers={"Mcp-Session-Id": sid})
    for chunk in [raw] + [line[5:] for line in raw.splitlines() if line.startswith("data:")]:
        try:
            msg = json.loads(chunk)
        except ValueError:
            continue
        if isinstance(msg, dict) and isinstance(msg.get("result"), dict):
            return msg["result"].get("instructions") or ""
    return None


def check_dua_gate() -> dict:
    """A client that does not name a cleared agent is outside, at every service that keeps DUA data.  Asked of the
    running services, not read from their code."""
    marker = "not cleared for access-restricted"
    cases = [("", True), ("?agent=agy", True), ("?agent=codex", True), ("?outside=0", True),
             ("?agent=claude&outside=1", True), ("?agent=claude", False)]
    wrong, silent, held = [], [], []
    for svc in GATED:
        bad = []
        for query, want_outside in cases:
            text = _instructions(svc["mcp"] + query)
            if text is None:
                silent.append(svc["name"])
                break
            if (marker in text) != want_outside:
                bad.append(query.lstrip("?") or "no agent named")
        else:
            (wrong.append(f"{svc['name']} treats [" + "], [".join(bad) + "] the wrong way round") if bad
             else held.append(svc["name"]))
    if wrong:
        return _fail("the DUA gate is wrong: " + "; ".join(wrong),
                     "the rule is CLEARED_AGENTS in labev/identity.py; the service may be running older code")
    if silent:
        return _warn("the DUA gate could not be probed at " + ", ".join(silent) + ": no answer to an initialize",
                     "see daemon_code, medstat_engine and gt103")
    return _ok(f"the DUA gate of {', '.join(held)} was probed with {len(cases) - 1} registrations that must be outside "
               "and all were; agent=claude is inside")


def check_registrations() -> dict:
    """Every agent's registration names the agent it really is: each gate believes what a registration says."""
    cleared = identity.CLEARED_AGENTS
    problems, seen = [], {}
    for agent, path in REGISTRATIONS.items():
        try:
            text = path.read_text(encoding="utf-8", errors="replace")
        except OSError:
            continue
        for svc in GATED:
            where = urllib.parse.urlsplit(svc["mcp"])
            for m in re.finditer(re.escape(where.netloc + where.path) + r"(\?[^\"'\s]*)?", text):
                named = (urllib.parse.parse_qs((m.group(1) or "?")[1:]).get("agent") or [""])[0].lower()
                seen.setdefault(agent, {})[svc["name"]] = named or "-"
                if agent in cleared and named != agent:
                    problems.append(f"{path.name} registers {svc['name']} without agent={agent}: its sessions are kept from DUA data")
                if agent not in cleared and named in cleared:
                    problems.append(f"{path.name} belongs to {agent} but registers {svc['name']} as '{named}': it would be given DUA data")
        if agent not in cleared and re.search(r"(LABEV|MEDSTAT|OMICSTAT)_AGENT\W{1,6}(" + "|".join(cleared) + r")\b",
                                              text, re.IGNORECASE):
            problems.append(f"{path.name} belongs to {agent} but starts a gated service with a cleared agent's name")
    if problems:
        return _fail("; ".join(problems), "correct the registration: the services cannot tell clients apart, they believe this value")
    if not seen:
        return _ok("no client registers a gated service over HTTP")
    return _ok("registrations name their agents honestly: " + "; ".join(
        f"{agent} ({', '.join(f'{s} as {n!r}' for s, n in names.items())})" for agent, names in seen.items()))


def check_ledger() -> dict:
    """The ledger can be taken one step back, and has not lost anything it promised to keep."""
    folder = backup.snapshot_dir(HOME)
    last = backup.latest(folder)
    if backup.unexplained_shrink(folder):
        return _fail(f"the ledger holds fewer rows than an earlier snapshot ({last['note'][:150]})",
                     "compare with the snapshots in state/backups/ledger; if the step back was meant: python tools/keeper.py snapshot --accept-shrink")
    if not last:
        return _warn("the ledger has never been snapshotted", "python tools/keeper.py snapshot")
    taken = _dt.datetime.strptime(last["when"], "%Y-%m-%d %H:%M:%S").timestamp()
    changed = max((p.stat().st_mtime for p in (HOME / "evidence.db", HOME / "evidence.db-wal") if p.is_file()), default=0)
    if changed - taken > 3 * 3600:
        return _warn(f"the ledger changed {(changed - taken) / 3600:.0f} h after its last snapshot ({last['when']})",
                     "python tools/keeper.py snapshot; if it keeps happening the scheduled task is not running")
    counts = json.loads(last["counts"])
    try:
        on_mirror = json.loads((MIRROR / "evidence.latest.json").read_text(encoding="utf-8")).get("sha256")
    except (OSError, ValueError):
        on_mirror = None
    if on_mirror != last["sha256"]:
        return _warn(f"the newest snapshot ({last['file']}) is not on the second disk ({MIRROR})",
                     "python tools/keeper.py snapshot copies it again at the next change; check that the disk is there")
    return _ok(f"ledger snapshot {last['file']} ({counts.get('value', '?')} value versions, {counts.get('passage', '?')} passages), "
               f"verified, and on the second disk")


def check_committed() -> dict:
    """The code that runs is a commit, so a result can say which code produced it."""
    rc, out = _git(ROOT, "status", "--porcelain")
    rc2, head = _git(ROOT, "rev-parse", "--short", "HEAD")
    if rc != 0 or rc2 != 0:
        return _warn("git did not answer for the lab-evidence folder")
    changed = [line.split(maxsplit=1)[-1] for line in out.splitlines() if line.strip()]
    if changed:
        return _warn(f"{len(changed)} file(s) differ from commit {head} ({', '.join(changed[:4])}{' …' if len(changed) > 4 else ''}): "
                     "the code that runs is not recorded anywhere", f"git -C \"{ROOT}\" status, then commit or put back")
    return _ok(f"lab-evidence on disk is commit {head}, nothing uncommitted")


def _medstat_health() -> dict | None:
    """medstat 1.0.0 is one resident service; its /health says which engine and which code answer."""
    status, h, _ = _http("GET", MEDSTAT + "/health")
    return h if status == 200 and isinstance(h, dict) and isinstance(h.get("engine"), dict) else None


def _medstat_session_servers() -> int:
    """Before the service every session started its own medstat server, and a session opened then still runs that
    old program until medstat is reconnected there."""
    ps = ("Get-CimInstance Win32_Process -Filter \"Name='python.exe' or Name='pythonw.exe'\" | "
          "Where-Object { $_.CommandLine -like '*medstat*mcp*server.py*' } | Measure-Object | ForEach-Object { $_.Count }")
    rc, out = _run(["powershell", "-NoProfile", "-NonInteractive", "-Command", ps], 25)
    return int(out.strip()) if rc == 0 and out.strip().isdigit() else 0


def check_medstat_engine() -> dict:
    """The statistics engine is the current one and the service runs the code on disk: numbers from two engine
    versions are not one series."""
    h = _medstat_health()
    if not h:
        return _fail("the medstat service does not answer on 18934",
                     f"the keeper starts it again within 20 minutes; by hand: wscript \"{MEDSTAT_SERVICE}\"")
    engine, head = Path(h["engine"].get("suite") or "."), h["engine"].get("head") or "?"
    if h.get("front_code") != h.get("front_code_on_disk"):
        return _warn(f"the medstat service runs front code {h.get('front_code')}, the files on disk are "
                     f"{h.get('front_code_on_disk')}: what answers is not what was last written (workers and the R engine "
                     "take new code at their next call, the front does not)",
                     f"taskkill /PID {h.get('pid')} /T /F, then wscript \"{MEDSTAT_SERVICE}\"")
    if h["engine"].get("dirty"):
        return _warn(f"the medstat engine has uncommitted changes on top of {head}: runs from it belong to no commit",
                     f"git -C \"{engine}\" status")
    fetched = _git(engine, "fetch", "--quiet", "origin", timeout=40)[0] == 0
    rc, behind = _git(engine, "rev-list", "--count", "HEAD..origin/main")
    if rc != 0:
        return _warn(f"the medstat engine at {engine} did not answer git")
    try:
        fetch_age = (time.time() - (engine / ".git" / "FETCH_HEAD").stat().st_mtime) / 86400
    except OSError:
        fetch_age = 9999
    if int(behind) > 0:
        return _warn(f"the medstat engine ({head}) is {behind} commit(s) behind origin/main: its results are not comparable "
                     "with the current engine's", f"git -C \"{engine}\" merge --ff-only origin/main")
    if not fetched and fetch_age > 7:
        return _warn(f"the medstat remote was not reachable and was last fetched {fetch_age:.0f} days ago: engine {head} may be behind",
                     f"git -C \"{engine}\" fetch origin")
    old = _medstat_session_servers()
    if old:
        return _warn(f"{old} open session(s) still run their own medstat server from before the service: there the old "
                     "program answers", "reconnect medstat in those sessions, or close them")
    return _ok(f"medstat {h.get('version')} answers on 18934 with engine {head}, level with origin/main"
               + (" (fetched just now)" if fetched else f" (as fetched {fetch_age:.0f} d ago)"))


def check_medstat_runs() -> dict:
    """Every finished run is either a recorded result or a recorded dead end.  A run that is neither was tried and
    then forgotten, and the next session will try it again."""
    from labev import medstat as M
    h = _medstat_health()
    root = Path(h["runs_root"]) if h and h.get("runs_root") else M.runs_root()
    cutoff = time.time() - RUNS_LOOKBACK_DAYS * 86400
    finished = []
    for f in (root / "_registry").glob("*.json"):
        try:
            if f.stat().st_mtime < cutoff:
                continue
            entry = json.loads(f.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        if entry.get("status") in M.OK_STATUS and entry.get("run_id"):
            finished.append((f.stat().st_mtime, entry))
    if not finished:
        return _ok(f"no finished medstat run of the last {RUNS_LOOKBACK_DAYS} days is waiting to be recorded")
    c = sqlite3.connect(HOME / "evidence.db", timeout=5)
    try:
        c.execute("PRAGMA query_only=1")
        origins = " ".join(o or "" for (o,) in c.execute("SELECT DISTINCT origin FROM value WHERE origin LIKE '%medstat_run%'"))
        notes = " ".join(t or "" for (t,) in c.execute("SELECT text FROM note"))
    finally:
        c.close()
    loose = sorted((x for x in finished if x[1]["run_id"] not in origins and x[1]["run_id"][:8] not in notes), reverse=True)
    if not loose:
        return _ok(f"all {len(finished)} finished medstat runs of the last {RUNS_LOOKBACK_DAYS} days are recorded or noted")
    newest = loose[0][1]
    return _warn(f"{len(loose)} finished medstat run(s) of the last {RUNS_LOOKBACK_DAYS} days are in no ledger and in no note "
                 f"(newest: {newest.get('module')} {newest['run_id'][:8]}, {newest.get('outdir', '')})",
                 "record(file='<run dir>') keeps the result; note(kind='dead_end', text='medstat <first 8 of run id>: why it "
                 "was dropped') keeps the fact that it was tried")


def check_exit_guard() -> dict:
    """The doors to models that are not cleared are guarded, and the guard still judges right."""
    try:
        settings = json.loads(CLAUDE_SETTINGS.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return _warn(f"{CLAUDE_SETTINGS} could not be read")
    guards = [str(a) for group in settings.get("hooks", {}).get("PreToolUse", []) for h in group.get("hooks", [])
              for a in (h.get("args") or [h.get("command", "")]) if "dua_guard" in str(a)]
    if not guards:
        return _warn("no hook guards the doors to AGY, AI Studio and Codex: the DUA rule holds only as long as it is remembered",
                     "add dua_guard.py as a PreToolUse hook in ~/.claude/settings.json")
    if not Path(guards[0]).is_file():
        return _fail(f"settings.json runs a guard that is not there: {guards[0]}")
    rc, out = _run([sys.executable, "-X", "utf8", "-B", guards[0], "--selftest"], 30)
    try:
        verdict = json.loads(out)
    except ValueError:
        return _fail("the exit guard did not finish its self-test", f"python \"{guards[0]}\" --selftest")
    if rc != 0 or not verdict.get("ok"):
        unread = [k for k, v in verdict.get("sources_readable", {}).items() if not v]
        misjudged = [c["case"] for c in verdict.get("cases", []) if not c["right"]]
        return _fail("the exit guard judges wrong: " + "; ".join(([f"cannot read {', '.join(unread)}"] if unread else []) + misjudged),
                     f"python \"{guards[0]}\" --selftest")
    return _ok(f"the exit guard judged {len(verdict['cases'])} made-up calls right "
               f"({verdict['restricted_projects_with_folder']} restricted project folder(s) known to it)")


def check_engram() -> dict:
    status, h, _ = _http("GET", ENGRAM + "/health")
    if status != 200 or not h or h.get("status") != "ok":
        return _fail("engram (the shared memory) does not answer on 18932",
                     f"the keeper starts it again within 20 minutes; by hand: wscript \"{DAEMONS[1]['launcher']}\"")
    if h.get("missing_vectors"):
        return _warn(f"{h['missing_vectors']} memory cards have no vector yet and cannot be recalled by meaning")
    return _ok(f"engram answers: {h.get('active', '?')} cards, all indexed")


def check_gt103() -> dict:
    """The other half of the system: the host where restricted data and the literature libraries live."""
    probe = ("systemctl --user --failed --no-legend | wc -l; df --output=pcent / | tail -1; "
             "systemctl --user is-enabled lit-crawl.timer lit-extract.timer lit-embed.timer 2>&1 | tr '\\n' ' '")
    if not GT103:
        return _ok("remote checks disabled")
    rc, out = _run(["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=8", GT103, probe], 30)
    lines = [x.strip() for x in out.splitlines() if x.strip()]
    if rc != 0 or len(lines) < 3:
        return _warn("GT103 did not answer over ssh: nothing on it was verified today", "check Tailscale and the host")
    failed, used, timers = int(lines[0]), int(lines[1].rstrip("%")), lines[2].split()
    problems = ([f"{failed} failed service(s)"] if failed else []) + ([f"disk {used}% full"] if used >= 90 else [])
    if problems:
        return _warn("GT103: " + ", ".join(problems), f"ssh {GT103} systemctl --user --failed")
    half = timers[:3] == ["enabled", "disabled", "enabled"]
    return _ok(f"GT103 answers: no failed service, disk {used}%"
               + ("; papers are still crawled and embedded while extraction stays paused" if half else ""))


def check_terrain() -> dict:
    return terrain.check()


CHECKS = (check_daemon_code, check_dua_gate, check_registrations, check_ledger, check_committed, check_medstat_engine,
          check_medstat_runs, check_exit_guard, check_engram, check_gt103)
CHECKS = CHECKS + (check_terrain,)


def run_checks() -> dict:
    results = []
    for fn in CHECKS:
        t0 = time.time()
        try:
            r = fn()
        except Exception as exc:      # a check that breaks has verified nothing, and says so
            r = _warn(f"the check itself broke ({type(exc).__name__}: {exc}), so this was not verified")
        results.append({"id": fn.__name__[6:], **r, "seconds": round(time.time() - t0, 1)})
    health = {"checked": now(), "checks": results}
    _save("health.json", health)
    for r in results:
        if r["status"] != "ok":
            _log("check", r["status"], f"{r['id']}: {r['line']}")
    return health


# ---------------------------------------------------------------- the scheduled task
def install() -> int:
    pyw = Path(sys.executable).with_name("pythonw.exe")
    ps = (f"$a = New-ScheduledTaskAction -Execute '{pyw}' -Argument '-X utf8 -B \"{Path(__file__).resolve()}\"' "
          f"-WorkingDirectory '{ROOT}'; "
          "$t = New-ScheduledTaskTrigger -Once -At (Get-Date).AddMinutes(1) -RepetitionInterval (New-TimeSpan -Minutes 10); "
          "$s = New-ScheduledTaskSettingsSet -AllowStartIfOnBatteries -DontStopIfGoingOnBatteries -StartWhenAvailable "
          "-MultipleInstances IgnoreNew -ExecutionTimeLimit (New-TimeSpan -Minutes 5); "
          f"Register-ScheduledTask -TaskName '{TASK}' -Action $a -Trigger $t -Settings $s -Force "
          "-Description 'Restarts the lab-evidence and engram daemons when they are gone, snapshots the evidence ledger, "
          "checks the research system once a day. tools/keeper.py' | Out-Null; "
          f"(Get-ScheduledTask -TaskName '{TASK}').State")
    rc, out = _run(["powershell", "-NoProfile", "-NonInteractive", "-Command", ps], 60)
    print(f"scheduled task '{TASK}': {out or 'not registered'}")
    return 0 if rc == 0 else 1


def uninstall() -> int:
    rc, out = _run(["schtasks", "/Delete", "/TN", TASK, "/F"], 30)
    print(out or f"scheduled task '{TASK}' was not there")
    return 0 if rc == 0 else 1


# ---------------------------------------------------------------- one run
def tick() -> None:
    state = _state()
    for step in (watch_daemons, keep_ledger, terrain.keeper_hook):
        try:
            step(state)
        except Exception as exc:
            _log(step.__name__, "failed", f"{type(exc).__name__}: {exc}")
    due = time.time() - state.get("checked", 0) > CHECK_EVERY_S
    if due:
        state["checked"] = time.time()
    _save("keeper.json", state)
    if due:
        run_checks()


def main(argv: list[str]) -> int:
    cmd = argv[1] if len(argv) > 1 else ""
    if not cmd:
        tick()
        return 0
    sys.stdout.reconfigure(encoding="utf-8")
    if cmd == "check":
        health = run_checks()
        state = _state()
        state["checked"] = time.time()
        _save("keeper.json", state)
        for r in health["checks"]:
            print(f"{ {'ok': '  ok', 'warn': '   !', 'fail': '   ✗'}[r['status']] }  {r['id']:<15} {r['line']}  [{r['seconds']}s]")
            if r["fix"]:
                print(f"{'':<22} → {r['fix']}")
        bad = sum(1 for r in health["checks"] if r["status"] != "ok")
        print(f"\n{len(health['checks']) - bad} ok, {bad} to look at · written to {HOME / 'health.json'}")
        return 1 if any(r["status"] == "fail" for r in health["checks"]) else 0
    if cmd == "snapshot":
        state = _state()
        row = keep_ledger(state, force=True, accept_shrink="--accept-shrink" in argv)
        _save("keeper.json", state)
        print(f"{row['status']}: {row.get('file', '')}  {row.get('counts', '')}  {row.get('note', '')}".rstrip())
        return 0 if row["status"] in ("kept", "unchanged") else 1
    if cmd == "install":
        return install()
    if cmd == "uninstall":
        return uninstall()
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv))
