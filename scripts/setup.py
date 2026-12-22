"""Build an isolated environment only for the requested component, and describe this copy to its services."""
import argparse, json, os, re, shutil, subprocess, sys, venv
from pathlib import Path
root = Path(__file__).resolve().parents[1]
envs = root / ".venvs"
src = root / "src"
state = root / "state"
req = {
    "core": ["-c","scripts/core.lock.txt","-e","src/engram","fastmcp==3.4.5","mcp==1.28.0","-r","src/medstat/mcp/requirements.txt",
             "-r","src/omicstat/mcp/requirements.txt","lxml","beautifulsoup4","pillow","openpyxl","python-pptx",
             "python-docx","psutil","pandas","httpx","huggingface_hub"],
    "cell": ["torch","numpy","transformers==5.25.1","accelerate","safetensors","huggingface_hub"]
}
services = {
    "engram": ("core","engram",["-m","engram.mcp_server"]),
    "lab-evidence": ("core","lab-evidence",["server.py"]),
    "medstat": ("core","medstat",["mcp/service.py","--stdio"]),
    "omicstat": ("core","omicstat",["mcp/server.py"]),
    "literature": ("core","literature",["-m","lit.mcp_server","--libs-dir",str(src/"literature/libs")])
}
def executable(profile):
    return envs / profile / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
def data_roots():
    """Folders outside this copy that medstat may read and write (scripts/install.py --data)."""
    try:
        return json.loads((state/"data_roots.json").read_text(encoding="utf8"))
    except FileNotFoundError:
        return []
def rscript():
    """The newest R on this computer: the Windows installer does not put it on PATH."""
    if os.environ.get("MEDSTAT_RSCRIPT"):
        return os.environ["MEDSTAT_RSCRIPT"]
    found = []
    for base in ("ProgramFiles", "LOCALAPPDATA"):
        folder = Path(os.environ.get(base) or "-") / ("R" if base == "ProgramFiles" else "Programs/R")
        for exe in folder.glob("R-*/bin/Rscript.exe"):
            found.append(([int(n) for n in re.findall(r"\d+", exe.parents[1].name)], str(exe)))
    return max(found)[1] if found else shutil.which("Rscript") or ""
def environment(agent=""):
    """The settings every service starts with. All state stays inside this copy.

    `agent` names the one client of a stdio process. Only a name in src/lab-evidence/labev/identity.py
    (CLEARED_AGENTS) may touch access-restricted data; an unnamed client is outside. HTTP clients name
    themselves in their own address (?agent=claude), so the resident services are started without a name."""
    env = dict(os.environ, PYTHONUTF8="1", PYTHONDONTWRITEBYTECODE="1",
        ENGRAM_HOME=str(src/"engram"), ENGRAM_PROJECT_ROOTS=str(src), ENGRAM_TRASH_MANIFESTS=str(state/"engram/trash/*.tsv"),
        ENGRAM_DB_PATH=str(state/"engram/engram.sqlite"), ENGRAM_NOW_PATH=str(state/"engram/now.md"),
        ENGRAM_MANAGED_FILES=os.environ.get("ENGRAM_MANAGED_FILES",""), ENGRAM_WORKER_PYTHON=str(executable("core")),
        ENGRAM_HARRIER_DIR=str(root/"models/harrier-oss-v1-0.6b"), ENGRAM_RERANKER_DIR=str(root/"models/bge-reranker-v2-m3-int8"),
        LABEV_MODEL_DIR=str(root/"models/engram-embed"), LABEV_HOME=str(src/"lab-evidence/state"),
        MEDSTAT_SUITE_ROOT=str(src/"medstat"), MEDSTAT_RUNS_ROOT=str(root/"runs/medstat"),
        MEDSTAT_DUA_PATTERNS_FILE=str(root/"config/dua_patterns.json"), MEDSTAT_DEFAULT_ENGINE=os.environ.get("MEDSTAT_DEFAULT_ENGINE") or "native",
        MEDSTAT_ALLOWED_ROOTS=os.pathsep.join([str(root/"runs"), *data_roots()]),
        OMICSTAT_SUITE_ROOT=str(src/"omicstat"), OMICSTAT_RUNS_ROOT=str(root/"runs/omicstat"))
    if rscript():
        env["MEDSTAT_RSCRIPT"] = rscript()
    for name in ("LABEV", "MEDSTAT", "OMICSTAT"):
        env.pop(name + "_OUTSIDE", None)
        env[name + "_AGENT"] = agent
    return env
def install(profile):
    if not executable(profile).exists():
        venv.create(envs/profile, with_pip=True)
    subprocess.run([str(executable(profile)),"-m","pip","install","--disable-pip-version-check","-q",*req[profile]],check=True,cwd=root)
def r_packages(names=()):
    if not rscript():
        print("R was not found. Install it from https://cran.r-project.org/bin/windows/base/ and run: python scripts/setup.py r")
        return 1
    return subprocess.run([rscript(), str(root/"scripts/install_r_deps.R"), *names], stdin=subprocess.DEVNULL).returncode
def main():
    if sys.argv[1:2] == ["r"]:
        raise SystemExit(r_packages(sys.argv[2:]))
    ap = argparse.ArgumentParser(description=__doc__ + " `r` installs the R packages medstat uses.")
    ap.add_argument("profiles",nargs="+",choices=list(req)+["config"])
    for name in ap.parse_args().profiles:
        if name != "config":
            install(name)
    cfg = {}
    for name,(profile,folder,argv) in services.items():
        if executable(profile).exists():
            cfg[name] = {"command":str(executable(profile)),"args":[str(root/"scripts/serve.py"),name]}
    dest=root/"mcp.generated.json"
    dest.write_text(json.dumps({"mcpServers":cfg},indent=2),encoding="utf8")
    print("stdio configuration for other clients:", dest)
if __name__ == "__main__":
    main()
