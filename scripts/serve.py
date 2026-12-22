"""Start one service over stdio:  serve.py <service> [agent].  Without an agent name the client is outside:
it cannot see access-restricted projects or data."""
import subprocess, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from setup import environment, executable, services, src
if len(sys.argv) not in (2, 3) or sys.argv[1] not in services:
    raise SystemExit("Select " + ", ".join(services))
profile, folder, argv = services[sys.argv[1]]
raise SystemExit(subprocess.call([str(executable(profile)), *argv], cwd=src/folder,
                                 env=environment(sys.argv[2] if len(sys.argv) == 3 else "")))
