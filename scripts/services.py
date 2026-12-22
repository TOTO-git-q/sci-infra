"""The three resident services on 127.0.0.1, shared by every Claude Code window:

    services.py start | stop | status | autostart | no-autostart

engram :18932, lab-evidence :18933, medstat :18934 (SCI_INFRA_PORT moves the first one, the others follow).
Logs and process ids are in state/services/. Run it with .venvs/core/Scripts/python.exe."""
import json, os, subprocess, sys, time, urllib.request
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from setup import environment, executable, root, src, state
import psutil

PORT = int(os.environ.get("SCI_INFRA_PORT") or 18932)
RESIDENT = {
    "engram": (PORT, ["-m", "engram.mcp_server", "--transport", "http"], ["--prewarm"]),
    "lab-evidence": (PORT + 1, ["server.py", "--transport", "http"], ["--prewarm"]),
    "medstat": (PORT + 2, ["mcp/service.py", "--http"], []),
}
HOME = state / "services"
_open = urllib.request.build_opener(urllib.request.ProxyHandler({})).open        # loopback never goes through a proxy


def url(name):
    return f"http://127.0.0.1:{RESIDENT[name][0]}"


def health(name, timeout=2):
    try:
        with _open(url(name) + "/health", timeout=timeout) as reply:
            return json.load(reply)
    except (OSError, ValueError):
        return None


def listener(port):
    for c in psutil.net_connections("tcp4"):
        if c.status == psutil.CONN_LISTEN and c.laddr.port == port:
            return c.pid
    return None


def ours(name):
    """The process this copy started, if it still runs (a reused process id does not count)."""
    try:
        rec = json.loads((HOME / f"{name}.json").read_text(encoding="utf8"))
        proc = psutil.Process(rec["pid"])
        return proc if abs(proc.create_time() - rec["created"]) < 1 else None
    except (OSError, ValueError, KeyError, psutil.Error):
        return None


def owned(name):
    """Does the program that listens on the port belong to this copy?"""
    proc, pid = ours(name), listener(RESIDENT[name][0])
    return bool(proc and pid and (pid == proc.pid or pid in {c.pid for c in proc.children(recursive=True)}))


def start():
    HOME.mkdir(parents=True, exist_ok=True)
    env = environment()
    py = executable("core")
    # medstat reads the ledger to know which folders are restricted, so an empty ledger must exist before it starts
    subprocess.run([str(py), "-X", "utf8", "-B", "-c", "from labev.store import Store; Store()"],
                   cwd=src / "lab-evidence", env=env, check=True)
    failed = 0
    for name, (port, argv, tail) in RESIDENT.items():
        if owned(name):
            print(f"{name}: already running on {port}")
            continue
        if pid := listener(port):
            print(f"{name}: port {port} is taken by another program, process {pid}. If it is an older copy of this package, "
                  f"stop it first (taskkill /PID {pid} /T /F), then start again.")
            failed += 1
            continue
        pyw = py.with_name("pythonw.exe")
        cmd = [str(pyw if pyw.exists() else py), "-X", "utf8", "-B", *argv, "--host", "127.0.0.1", "--port", str(port), *tail]
        with (HOME / f"{name}.log").open("ab") as log:
            flags = 0x00000008 | 0x00000200 if os.name == "nt" else 0         # DETACHED_PROCESS, NEW_PROCESS_GROUP
            proc = subprocess.Popen(cmd, cwd=src / name, env=env, stdin=subprocess.DEVNULL, stdout=log, stderr=log,
                                    creationflags=flags, start_new_session=os.name != "nt")
        rec = dict(pid=proc.pid, created=psutil.Process(proc.pid).create_time(), port=port)
        (HOME / f"{name}.json").write_text(json.dumps(rec), encoding="utf8")
        for _ in range(60):
            if health(name) or proc.poll() is not None:
                break
            time.sleep(0.5)
        ok = bool(health(name))
        failed += not ok
        print(f"{name}: " + (f"running on {port}" if ok else f"did not start, see {HOME / (name + '.log')}"))
    return 1 if failed else 0


def stop():
    for name in RESIDENT:
        proc = ours(name)
        if proc:
            for p in [*proc.children(recursive=True), proc]:
                try:
                    p.kill()
                except psutil.NoSuchProcess:
                    pass
            psutil.wait_procs([proc], timeout=10)
        (HOME / f"{name}.json").unlink(missing_ok=True)
        print(f"{name}: " + ("stopped" if proc else "was not running from this copy"))
    return 0


def status():
    down = 0
    for name, (port, *_) in RESIDENT.items():
        h = health(name)
        down += not h
        print(f"{name}: " + (f"answers on {port}, version {h.get('version')}" + ("" if owned(name) else " (NOT from this copy)")
                             if h else f"no answer on {port}"))
    return 1 if down else 0


def startup_file():
    return Path(os.environ["APPDATA"]) / "Microsoft/Windows/Start Menu/Programs/Startup/sci-infra-services.vbs"


def autostart():
    startup_file().write_text(f'CreateObject("WScript.Shell").Run "wscript.exe ""{root / "scripts/services.vbs"}""", 0, False\r\n',
                              encoding="utf-16", newline="")
    print("starts at login:", startup_file())
    return 0


def no_autostart():
    startup_file().unlink(missing_ok=True)
    print("no longer starts at login")
    return 0


if __name__ == "__main__":
    actions = {"start": start, "stop": stop, "status": status, "autostart": autostart, "no-autostart": no_autostart}
    if len(sys.argv) != 2 or sys.argv[1] not in actions:
        raise SystemExit(__doc__)
    raise SystemExit(actions[sys.argv[1]]())
