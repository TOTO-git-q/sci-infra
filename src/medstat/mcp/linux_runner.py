"""Linux container adapter: pinned R image, no network, read-only inputs, scoped output.

Used by mcp/server.py when the MCP shell runs on a POSIX host and the engine is
"container".  Windows hosts keep the PowerShell/WSL router.  Argument
construction is separated from execution (`build`) so it can be tested
without Docker.

Environment (all read at call time):
  MEDSTAT_LINUX_IMAGE        pinned image reference (default: DEFAULT_IMAGE, a digest)
  MEDSTAT_LINUX_READ_ROOTS   os.pathsep-separated host directories mounted
                             read-only at identical paths (default:
                             DEFAULT_READ_ROOT)
  MEDSTAT_RUNS_ROOT          parent of run output leaves (default:
                             <first read root>/medstat_runs)
  MEDSTAT_SUITE_ROOT         suite checkout (default: parent of this directory)
  MEDSTAT_LINUX_LABEL_PREFIX container label prefix (default: medstat.runner)
  MEDSTAT_LINUX_DOCKER       docker binary (default: /usr/bin/docker)

Security properties (all kept from the reviewed original): no network,
read-only root filesystem, all capabilities dropped, no-new-privileges, caller
uid:gid, cpu/memory/pids limits, tmpfs scratch, suite and read roots mounted
read-only, ONLY the pre-existing output leaf mounted read-write, symlink and
traversal guards on every path, SIGTERM or timeout removes the container.
"""
from pathlib import Path
import os
import signal
import subprocess
import sys
import threading
import uuid

# medstat-r:20261017-m09 = d8fe83e1 (medstat-r:latest 2026-10-04) + PyMuPDF==1.26.6 for the M-09 content gate
DEFAULT_IMAGE = "sha256:3a0a85e78a1f5dc493aff564604fc4a9726b9d1f1f8a1ee6319ca6f22e81d3f6"
DEFAULT_READ_ROOT = "/srv/research/mimic/automation"
DEFAULT_DOCKER = "/usr/bin/docker"
DEFAULT_LABEL_PREFIX = "medstat.runner"

# Backward-compatible module attribute (server.py reads it for the image probe).
IMAGE = DEFAULT_IMAGE


def image():
    return os.environ.get("MEDSTAT_LINUX_IMAGE") or DEFAULT_IMAGE


def suite_root():
    value = os.environ.get("MEDSTAT_SUITE_ROOT")
    return Path(value).absolute() if value else Path(__file__).resolve().parents[1]


def read_roots():
    raw = os.environ.get("MEDSTAT_LINUX_READ_ROOTS") or DEFAULT_READ_ROOT
    roots = [Path(item).absolute() for item in raw.split(os.pathsep) if item.strip()]
    if not roots:
        roots = [Path(DEFAULT_READ_ROOT)]
    return roots


def runs_root():
    value = os.environ.get("MEDSTAT_RUNS_ROOT")
    return Path(value).absolute() if value else read_roots()[0] / "medstat_runs"


def _within(path, root):
    return path.is_relative_to(root.resolve())


def checked(path, root):
    """Absolute, symlink-free path that lies under `root`; otherwise ValueError."""
    p = Path(path).absolute()
    if p.resolve() != p or not _within(p, root):
        raise ValueError("Unsafe Linux adapter path")
    return p


def _argv_paths(value):
    """Absolute-path candidates inside one argv value (comma lists are split)."""
    text = str(value)
    pieces = [text] + text.split(",") if "," in text else [text]
    return [piece for piece in pieces if piece.startswith("/")]


def allowed_roots():
    """Every host directory a container run may read: suite, read roots, runs root."""
    return [suite_root()] + read_roots() + [runs_root()]


def check_argv_paths(argv):
    """ValueError when an absolute path-valued argument lies outside allowed_roots()."""
    allowed = allowed_roots()
    for value in argv:
        for piece in _argv_paths(value):
            if not any(_within(Path(piece).resolve(), root) for root in allowed):
                raise ValueError("path %r is outside the Linux runner roots (%s)"
                                 % (piece, ", ".join(str(r) for r in allowed)))


def config_errors(server_runs_root, server_suite, parent=None):
    """Inconsistencies between the server's roots and the runner's; [] when consistent.

    The server (run allocation, MCP argument guards) and the runner (container
    mounts, path guards) must agree on the suite and the runs root, and an
    explicit output parent must sit under that runs root; otherwise a run would
    be allocated and then refused by the runner.
    """
    errors = []
    if Path(server_runs_root).absolute().resolve() != runs_root().resolve():
        errors.append("server runs root %s differs from the runner's %s (set MEDSTAT_RUNS_ROOT)"
                      % (server_runs_root, runs_root()))
    if Path(server_suite).absolute().resolve() != suite_root().resolve():
        errors.append("server suite root %s differs from the runner's %s" % (server_suite, suite_root()))
    for root in read_roots():
        if not root.is_dir():
            errors.append("read root %s is not a directory (MEDSTAT_LINUX_READ_ROOTS)" % root)
    if parent is not None and not _within(Path(parent).absolute().resolve(), runs_root()):
        errors.append("output parent %s is outside the runs root %s" % (parent, runs_root()))
    return errors


def _owner_start():
    try:
        return Path("/proc/%d/stat" % os.getpid()).read_text().split()[21]
    except (OSError, IndexError):
        return "0"


def build(script, argv, name):
    suite = suite_root()
    roots = read_roots()
    runs = runs_root()
    prefix = os.environ.get("MEDSTAT_LINUX_LABEL_PREFIX") or DEFAULT_LABEL_PREFIX
    docker = os.environ.get("MEDSTAT_LINUX_DOCKER") or DEFAULT_DOCKER
    argv = [str(item) for item in argv]
    if script != "-e":
        checked(script, suite)
    out = None
    if "--outdir" in argv:
        out = checked(argv[argv.index("--outdir") + 1], runs)
        if not out.is_dir():
            raise ValueError("Output leaf must already exist")
    # Every path-bearing value must sit under the suite, a read root or the
    # runs root. The MCP argument layer guards them independently as well.
    allowed = [suite] + roots + [runs]
    for value in argv:
        for piece in _argv_paths(value):
            resolved = Path(piece).resolve()
            if not any(_within(resolved, root) for root in allowed):
                raise ValueError("Input outside local automation/suite")
    uid = getattr(os, "getuid", lambda: 0)()
    gid = getattr(os, "getgid", lambda: 0)()
    cmd = [docker, "run", "--rm", "--name", name,
           "--label", "%s=medstat" % prefix,
           "--label", "%s.owner_pid=%d" % (prefix, os.getpid()),
           "--label", "%s.owner_start=%s" % (prefix, _owner_start()),
           "--network", "none", "--read-only", "--cap-drop", "ALL",
           "--security-opt", "no-new-privileges",
           "--user", "%d:%d" % (uid, gid),
           "--cpus", "2", "--memory", "4g", "--memory-swap", "4g", "--pids-limit", "256",
           "--tmpfs", "/tmp:rw,nosuid,nodev,size=536870912",
           "-e", "OMP_NUM_THREADS=2", "-e", "OPENBLAS_NUM_THREADS=2", "-e", "MKL_NUM_THREADS=2"]
    mounted = []
    ro_roots = [suite] + roots
    # The runs root is mounted read-only too when it is not already inside a
    # read root, so side calls (effect-table validator) can read finished runs.
    if not any(_within(runs.resolve(), root) for root in roots + [suite]) and runs.is_dir():
        ro_roots.append(runs)
    for root in ro_roots:
        if str(root) not in mounted and root.is_dir():
            mounted.append(str(root))
            cmd += ["-v", "%s:%s:ro" % (root, root)]
    if out:
        cmd += ["-v", "%s:%s:rw" % (out, out), "-w", str(out)]
    return cmd + [image(), "Rscript", script] + argv


def run(script, argv, timeout=1500):
    name = "medstat-run-" + uuid.uuid4().hex
    docker = os.environ.get("MEDSTAT_LINUX_DOCKER") or DEFAULT_DOCKER

    class Cancelled(BaseException):
        pass

    prior = None
    if threading.current_thread() is threading.main_thread():
        prior = signal.getsignal(signal.SIGTERM)

        def cancelled(signum, frame):
            raise Cancelled()

        signal.signal(signal.SIGTERM, cancelled)
    try:
        p = subprocess.run(build(script, argv, name), stdin=subprocess.DEVNULL, timeout=timeout)
        return p.returncode
    except subprocess.TimeoutExpired:
        return 124
    except (Cancelled, KeyboardInterrupt):
        return 130
    finally:
        if prior is not None:
            signal.signal(signal.SIGTERM, signal.SIG_IGN)
        subprocess.run([docker, "rm", "-f", name], stdout=subprocess.DEVNULL,
                       stderr=subprocess.DEVNULL, timeout=20)
        if prior is not None:
            signal.signal(signal.SIGTERM, prior)


if __name__ == "__main__":
    raise SystemExit(run(sys.argv[1], sys.argv[2:]))
