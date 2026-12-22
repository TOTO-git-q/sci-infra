"""Call any lab-evidence tool from a terminal (same code path as the MCP server).

    python cli.py brief project=demo-study
    python cli.py find query="height osteosarcoma risk" limit=8
    python cli.py record file="user@research.invalid:/srv/research/demo-study/results/evidence.json" prefix=mr.
    python cli.py check '{"target": "draft.md", "refs": false}'

Arguments are key=value (values that parse as JSON — numbers, true/false, lists — are taken as JSON) or one JSON object.
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import server  # noqa: E402  (preloads the native libraries first, like the MCP server does)


def main(argv: list[str]) -> int:
    if len(argv) < 2 or argv[1] in ("-h", "--help"):
        print(__doc__)
        print("tools:", ", ".join(server.TOOLS))
        return 0
    name, rest = argv[1], argv[2:]
    args: dict = {}
    if len(rest) == 1 and rest[0].lstrip().startswith("{"):
        args = json.loads(rest[0])
    else:
        for item in rest:
            key, sep, val = item.partition("=")
            if not sep:
                print(f"expected key=value, got {item!r}")
                return 2
            try:
                args[key] = json.loads(val)
            except ValueError:
                args[key] = val
    sys.stdout.reconfigure(encoding="utf-8")
    text, is_error = server.call_tool(name, args)
    print(text)
    return 1 if is_error else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
