"""Offline check. Requires only Python 3.11+ and the extracted source tree."""
import hashlib, json, sys
from pathlib import Path
root=Path(__file__).resolve().parents[1]
errors=[]
def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()
expected=json.loads((root/"SHA256.json").read_text(encoding="utf8"))
for rel,sha in expected.items():
    p=root/rel
    if not p.is_file() or digest(p)!=sha:
        errors.append(rel)
if errors:
    raise SystemExit("Missing/changed:\n"+"\n".join(errors))
print(len(expected),"files match")
sys.dont_write_bytecode=True
om=root/"src/omicstat"
sys.path.insert(0,str(om/"mcp"))
from module_seal import verify_module_seal
reg=json.loads((om/"skills/omicstat/registry.json").read_text(encoding="utf8"))["modules"]
count=0
drift=[]
for item in reg:
    name=item["name"]
    if not (om/"skills"/name/item["entry"]).is_file():
        errors.append(name+" missing entry")
    if name.startswith("omicstat-selftest"):
        continue
    res=verify_module_seal(om,name)
    if not res["ok"]:
        errors.append(name+str(res["problems"]))
    drift.extend(res.get("doc_drift",[]))
    count+=1
# the same identity a run writes into its record; without it every run is blocked
import importlib.util
for name in ("medstat","omicstat"):
    spec=importlib.util.spec_from_file_location(name+"_identity",root/"src"/name/"mcp/package_identity.py")
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    if mod.load_and_verify(root/"src"/name) is None:
        errors.append(name+": the code differs from the one that was shipped")
med=list((root/"src/medstat/skills").glob("*/SKILL.md"))
print("MedStat:",len(med)-1,"OmicStat:",len(reg),"analysis/display:",count,"advisory differences:",len(drift))
if errors or (len(med),len(reg),count)!=(35,62,60):
    raise SystemExit(str(errors) or "Module inventory mismatch")
print("Offline source checks OK")
