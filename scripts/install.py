"""Install this copy for Claude Code, or move an older copy (v4) into it. Safe to run again.

1  Python environment (.venvs/core), empty literature libraries
2  data of the older copy, when --upgrade-from is given (copied, the older copy is left alone)
3  models, when --models is given (SHA-256 checked)
4  the three resident services: engram, lab-evidence, medstat
5  skills, linked into the Claude Code skills folder
6  MCP registration in Claude Code, user scope
7  CLAUDE.md.ready: the text to merge into your own CLAUDE.md"""
import argparse, contextlib, io, json, os, shutil, sqlite3, subprocess, sys
from contextlib import closing
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import setup
from setup import executable, root, src, state

CLAUDE_HOME = Path(os.environ.get("CLAUDE_CONFIG_DIR") or Path.home() / ".claude")
RUN_MS = 1800000                                                    # a statistics run may take minutes


def run(*cmd, **kw):
    return subprocess.run([str(c) for c in cmd], check=True, cwd=root, **kw)


def copy(source, target):
    target.parent.mkdir(parents=True, exist_ok=True)
    if source.suffix not in (".db", ".sqlite"):
        shutil.copy2(source, target)
        return
    # a database is its main file plus a -wal beside it: let SQLite read both and write one complete file
    with closing(sqlite3.connect(source.resolve().as_uri() + "?mode=ro", uri=True)) as a, closing(sqlite3.connect(target)) as b:
        a.backup(b)


def upgrade(old):
    """v4 kept memory in src/engram/data, the ledger in runs/lab-evidence-state and runs in runs/medstat-runs."""
    if not (old / "src/engram").is_dir():
        raise SystemExit(f"{old} is not a copy of this package")
    for db in (old / "src/engram/data/engram.sqlite", old / "runs/lab-evidence-state/evidence.db"):
        if db.is_file():
            try:
                os.rename(db, db)                                   # Windows refuses while a program holds the file
            except PermissionError:
                raise SystemExit(f"{db} is in use. Close Claude Code windows and stop the older engram first: "
                                 "netstat -ano | findstr :18932   then   taskkill /PID <number> /T /F")
    for a, b in ((old / "src/engram/data", state / "engram"), (old / "runs/lab-evidence-state", src / "lab-evidence/state"),
                 (old / "runs/medstat-runs", root / "runs/medstat"), (old / "models", root / "models")):
        if not a.is_dir():
            continue
        n, kept = 0, []
        for f in a.rglob("*"):
            target = b / f.relative_to(a)
            if not f.is_file() or f.name in ("daemon.pid", "now.md") or f.name.endswith(("-wal", "-shm")):
                continue
            if target.exists():
                kept.append(target)
                continue
            copy(f, target)
            n += 1
        print(f"      {n} file(s) from {a}")
        for db in (k for k in kept if k.name in ("engram.sqlite", "evidence.db")):
            print(f"      KEPT {db}: this copy already has one, so the older one was NOT taken over. "
                  "To take it over, stop the services, move this file away and run the command again")


def link_skills(old):
    import _winapi
    dest = CLAUDE_HOME / "skills"
    dest.mkdir(parents=True, exist_ok=True)
    new, kept = 0, []
    folders = [*(root / "skills").iterdir(), *(src / "medstat/skills").iterdir()]
    for folder in sorted(f for f in folders if (f / "SKILL.md").is_file() or f.name == "_shared"):
        link = dest / folder.name
        if os.path.lexists(link):
            try:
                there = Path(os.readlink(link).removeprefix("\\\\?\\"))
            except OSError:
                there = None                                        # a real folder: it is the user's own
            if there == folder:
                continue
            if not (there and old and there.is_relative_to(old)):
                kept.append(folder.name)
                continue
            os.rmdir(link)                                          # removes the link, never what it points at
        _winapi.CreateJunction(str(folder), str(link))
        new += 1
    print(f"      {new} linked into {dest}" + (f"; left as they are because you already have them: {', '.join(kept)}" if kept else ""))


def register(extra):
    claude = shutil.which("claude")
    import services
    servers = {n: {"type": "http", "url": services.url(n) + "/mcp?agent=claude"} for n in services.RESIDENT}
    servers["medstat"]["timeout"] = RUN_MS
    for name in extra:
        servers[name] = {"type": "stdio", "command": str(executable(setup.services[name][0])),
                         "args": [str(root / "scripts/serve.py"), name, "claude"], "timeout": RUN_MS}
    if not claude:
        (root / "claude-mcp.json").write_text(json.dumps({"mcpServers": servers}, indent=2), encoding="utf8")
        print("      Claude Code is not on PATH. Install it and run this again; the settings are in claude-mcp.json")
        return
    settings = Path(os.environ["CLAUDE_CONFIG_DIR"]) / ".claude.json" if os.environ.get("CLAUDE_CONFIG_DIR") else Path.home() / ".claude.json"
    backup = settings.with_name(".claude.json.before-sci-infra-v5")
    if settings.is_file() and not backup.exists():
        shutil.copy2(settings, backup)
    for name, entry in servers.items():
        subprocess.run([claude, "mcp", "remove", "-s", "user", name], capture_output=True)
        done = subprocess.run([claude, "mcp", "add-json", "-s", "user", name, json.dumps(entry)], capture_output=True, text=True, encoding="utf8")
        print(f"      {name}: " + ("registered" if done.returncode == 0 else "FAILED " + (done.stderr or done.stdout).strip()))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--upgrade-from", type=Path, metavar="FOLDER", help="the older copy whose memory, ledger, runs and models to take over")
    ap.add_argument("--models", nargs="*", default=[], choices=["e5", "bge", "harrier", "cellgemma"])
    ap.add_argument("--mirror", action="store_true", help="download models through hf-mirror.com")
    ap.add_argument("--data", nargs="*", type=Path, default=[], metavar="FOLDER", help="folders with your data that medstat may read and write")
    ap.add_argument("--r-packages", action="store_true", help="install the R packages medstat uses (about 120, takes a while)")
    ap.add_argument("--also", nargs="*", default=[], choices=["omicstat", "literature"], help="register these too")
    ap.add_argument("--autostart", action="store_true", help="start the services at login")
    ap.add_argument("--no-skills", action="store_true")
    ap.add_argument("--no-register", action="store_true")
    opt = ap.parse_args()
    if sys.version_info < (3, 11):
        raise SystemExit("Python 3.11 or newer is needed")
    old = opt.upgrade_from.resolve() if opt.upgrade_from else None

    if Path(sys.prefix).resolve() != (setup.envs / "core").resolve():
        print("[1/7] Python environment", flush=True)
        setup.install("core")
        # the rest needs the packages just installed
        raise SystemExit(subprocess.call([str(executable("core")), "-X", "utf8", "-B", __file__, *sys.argv[1:]]))
    run(sys.executable, "scripts/setup.py", "config")
    run(sys.executable, "scripts/init_libraries.py")
    if opt.r_packages:
        setup.r_packages()
    elif not setup.rscript():
        print("      R was not found: medstat can be read but not run until it is installed")
    if opt.data:
        state.mkdir(exist_ok=True)
        roots = list(dict.fromkeys([*setup.data_roots(), *(str(p.resolve()) for p in opt.data)]))
        (state / "data_roots.json").write_text(json.dumps(roots, ensure_ascii=False, indent=1), encoding="utf8")
    print("[2/7] Older copy")
    upgrade(old) if old else print("      none given")
    print("[3/7] Models")
    if opt.models:
        run(sys.executable, "scripts/models.py", "fetch", *opt.models, *(["--mirror"] if opt.mirror else []))
    else:
        print("      none asked for")
    if not (root / "models/bge-reranker-v2-m3-int8/model_int8.onnx").is_file():
        print("      bge is missing: engram will only find cards whose names appear in the question. Add it with --models e5 bge")
    print("[4/7] Services", flush=True)
    import services
    if opt.data:
        with contextlib.redirect_stdout(io.StringIO()):
            services.stop()                                         # medstat reads its folders when it starts
    failed = services.start()
    if opt.autostart:
        services.autostart()
    print("[5/7] Skills")
    print("      skipped") if opt.no_skills else link_skills(old)
    print("[6/7] Claude Code")
    print("      skipped") if opt.no_register else register(opt.also)
    print("[7/7] CLAUDE.md.ready")
    text = (root / "CLAUDE.md.template").read_text(encoding="utf8")
    (root / "CLAUDE.md.ready").write_text(text.replace("<SCI_INFRA_ROOT>", root.as_posix()), encoding="utf8")
    print("\nDone. Check with: claude mcp list" if not failed else "\nA service did not start: read the lines above.")
    return failed


if __name__ == "__main__":
    raise SystemExit(main())
