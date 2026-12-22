"""One request per process. Reserve the original stdout exclusively for JSON."""
import inspect
import json
from pathlib import Path
import re
import sys
import time

if __name__ == "__main__":
    protocol_out, sys.stdout = sys.stdout, sys.stderr

import gate
import server

ROOT = Path(__file__).resolve().parent


class RPCError(Exception):
    def __init__(self, code, message):
        super().__init__(message)
        self.code = code


def version():
    try:
        return (ROOT.parent / "VERSION").read_text(encoding="utf8").strip() or "0.0.0-dev"
    except OSError:
        return "0.0.0-dev"


def content(text, error=False):
    return {"content": [{"type": "text", "text": text}], "isError": error}


def index_runs(name, text, evidence, meta):
    result = json.loads(text)
    scheme = name == "medstat_run_scheme"
    for row in result.get("steps", []) if scheme else [result]:
        if row.get("run_id"):
            meta["run_ids"].append(row["run_id"])
            if row.get("outdir"):
                gate.write_index(server.RUNS_ROOT, row["run_id"], "run", row["outdir"], *evidence)
    if scheme and result.get("scheme_dir"):
        folder = Path(result["scheme_dir"])
        gate.write_index(server.RUNS_ROOT, folder.name, "scheme", folder, *evidence)


def call(params, client, meta):
    name = params.get("name")
    if name not in server.TOOLS:
        raise RPCError(-32602, f"Unknown tool: {name}")
    fn = server.TOOLS[name]
    try:
        supplied = params.get("arguments") or {}
        args = {}
        for key, param in inspect.signature(fn).parameters.items():
            if key not in supplied:
                if param.default is inspect.Parameter.empty:
                    raise ValueError(f"missing required argument '{key}'")
                continue
            value = supplied[key]
            if param.annotation is bool and isinstance(value, str) and value.lower() in ("true", "false"):
                value = value.lower() == "true"
            args[key] = value
        meta["module"] = args.get("module")
        refusal = gate.check_call(name, args, client, runs_root=server.RUNS_ROOT, workspace=server.WORKSPACE)
        if refusal:
            meta["refused"] = True
            return content(refusal["message"], True)
        writing = name in ("medstat_run", "medstat_run_scheme")
        if writing:
            evidence = gate.input_evidence(name, args, server.WORKSPACE)
        text = fn(**args)
        if writing:
            index_runs(name, text, evidence, meta)
        elif args.get("run_id"):
            meta["run_ids"] = [args["run_id"]]
        return content(text)
    except Exception as exc:
        return content(f"Error executing tool {name}: {exc}", True)


def dispatch(op, params, client, meta):
    if op == "initialize":
        protocol = params.get("protocolVersion")
        if not isinstance(protocol, str) or not re.fullmatch(r"\d{4}-\d{2}-\d{2}", protocol):
            protocol = "2025-06-18"
        return {"protocolVersion": protocol, "serverInfo": {"name": "medstat", "version": version()},
                "instructions": gate.instructions(client),
                "capabilities": {"tools": {"listChanged": False},
                                 "resources": {"subscribe": False, "listChanged": False}}}
    if op == "tools/list":
        return {"tools": server.tool_specs()}
    if op == "tools/call":
        return call(params, client, meta)
    if op == "resources/list":
        return {"resources": server.resource_specs()[0]}
    if op == "resources/templates/list":
        return {"resourceTemplates": server.resource_specs()[1]}
    if op == "resources/read":
        uri = params.get("uri", "")
        for template, (fn, options) in server.RESOURCES.items():
            pattern = re.escape(template).replace(r"\{module\}", r"([^/]+)")
            if match := re.fullmatch(pattern, uri):
                return {"contents": [{"uri": uri, "mimeType": options["mime_type"],
                                      "text": fn(*match.groups())}]}
        raise RPCError(-32602, f"Unknown resource: {uri}")
    if op == "gate_view":
        agents, source = gate.cleared_agents()
        return {"clearance": {"agents": sorted(agents), "source": source},
                "sources": gate.sources(), "worker_code": meta["worker_code"]}
    raise RPCError(-32601, "Method not found")


def main():
    start = time.monotonic()
    meta = dict(worker_code=gate.code_id(ROOT), cleared=False, refused=False, is_error=True,
                run_ids=[], module=None)
    try:
        req = json.load(sys.stdin)
        client = req.get("client", {})
        meta["cleared"] = gate.is_cleared(client.get("agent", ""), client.get("outside", ""))
        result = dispatch(req["op"], req.get("params") or {}, client, meta)
        meta["is_error"] = result.get("isError", False)
        response = {"result": result}
    except Exception as exc:
        response = {"error": {"code": getattr(exc, "code", -32603), "message": str(exc)}}
    meta["duration_s"] = round(time.monotonic() - start, 4)
    json.dump(dict(response, meta=meta), protocol_out)


if __name__ == "__main__":
    main()
