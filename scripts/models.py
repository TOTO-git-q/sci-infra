"""Inspect the model inventory. Only an explicit fetch accesses the network."""
import argparse, hashlib, json, os
from pathlib import Path

base = Path(__file__).resolve().parents[1] / "models"
data = json.loads((base / "manifest.json").read_text(encoding="utf8"))

def same(path, rec):
    if not path.is_file() or path.stat().st_size != rec["bytes"]:
        return False
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest() == rec["sha256"]

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("action", nargs="?", default="list", choices=["list","verify","fetch"])
    ap.add_argument("names", nargs="*")
    ap.add_argument("--mirror", action="store_true", help="fetch through hf-mirror.com; the SHA-256 check stays the same")
    args = ap.parse_args()
    if args.action == "fetch" and not args.names:
        ap.error("Specify e5, bge, harrier or cellgemma")
    if set(args.names) - set(data):
        ap.error("Unknown model. Choose from " + ", ".join(data))
    if args.action == "fetch":
        os.environ.setdefault("HF_HOME", str(base / ".hf"))
        if args.mirror:
            os.environ["HF_ENDPOINT"] = "https://hf-mirror.com"
        from huggingface_hub import hf_hub_download
    failed = []
    for name in args.names or data:
        model = data[name]
        folder = base / model["dir"]
        print(name, model["repo"], round(sum(x["bytes"] for x in model["files"].values())/1e9,3), "GB", folder)
        if args.action == "list":
            continue
        for rel, rec in model["files"].items():
            target = folder / rel
            if same(target,rec):
                continue
            if args.action == "verify" or target.exists():
                failed.append(str(target))
                continue
            stage = base / ".incoming" / name
            temp = Path(hf_hub_download(repo_id=model["repo"], filename=rec["remote"],
                        revision=model["revision"], local_dir=stage))
            if not same(temp,rec):
                raise SystemExit("Source hash differs, file not installed: " + str(temp))
            target.parent.mkdir(parents=True, exist_ok=True)
            if target.exists():
                raise SystemExit("Refusing to overwrite: " + str(target))
            temp.rename(target)
    if failed:
        raise SystemExit("Missing or different files (existing files kept):\n" + "\n".join(failed))
    if args.action != "list":
        print("SHA-256 OK")
if __name__ == "__main__":
    main()
