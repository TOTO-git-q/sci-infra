"""Offline checks for DUA provenance, caller isolation and tool boundaries."""
import gzip
import inspect
import json
import os
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import patch
import uuid

from mcp.server.transport_security import TransportSecuritySettings
from starlette.testclient import TestClient

import server
from omicstat_core import access


class AccessTests(unittest.TestCase):
    def setUp(self):
        # Inherit the temp root ACL on Windows (mkdtemp uses a private ACL).
        self.root = Path(tempfile.gettempdir()).resolve() / uuid.uuid4().hex
        self.root.mkdir()
        self.addCleanup(shutil.rmtree, self.root)
        self.enterContext(patch.dict(os.environ, OMICSTAT_WORKSPACE=str(self.root),
                                     OMICSTAT_RUNS_ROOT=str(self.root / "runs"),
                                     OMICSTAT_DUA_ROOTS="", OMICSTAT_OUTSIDE=""))
        os.environ.pop("OMICSTAT_AGENT", None)
        self.enterContext(patch.object(server, "ALLOWED_ROOTS", [str(self.root)]))
        self.enterContext(patch.object(server, "WORKSPACE", str(self.root)))

    def write(self, name, content):
        path = self.root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(content, encoding="utf-8")
        return str(path)

    def kernel(self, name, args=None, upstream=None):
        self.write(name + "/provenance/publication_manifest.json", json.dumps({
            "request": {"args": args or {}}, "upstream_runs": upstream or []
        }))
        return str(self.root / name)

    def test_names_and_roots(self):
        for name in ("MIMIC", "eICU", "PhysioNet", "INSPIRE"):
            part = "raw-" + name.lower() + "3"
            self.assertEqual(access.restriction(part + "/x.csv"),
                             f"its path names the {name} dataset ('{part}')")
        self.assertIsNone(access.restriction("respire/x.csv"))
        for word in ("inspired_design.csv", "mimicry/x.csv", "PhysioNetChallenge/x.csv"):
            self.assertIsNone(access.restriction(word), word)
        for part, name in (("mimiciv", "MIMIC"), ("MIMIC-IV", "MIMIC"), ("mimic_iii", "MIMIC"),
                           ("physionet.org", "PhysioNet"), ("eicu-crd", "eICU"),
                           ("inspire-ward-deterioration", "INSPIRE")):
            self.assertEqual(access.restriction(part + "/x.csv"),
                             f"its path names the {name} dataset ('{part}')")
        root = str(self.root / "private")
        os.environ["OMICSTAT_DUA_ROOTS"] = os.pathsep.join([str(self.root / "other"), root])
        self.assertEqual(access.restriction("private/x"),
                         f"it lies under the access-restricted root {root}")
        self.assertIsNone(access.restriction("private2/x"))

    def test_headers(self):
        path = self.write("pbmc3k/counts.csv", "gene,count\nstay_id,1")
        self.assertIsNone(access.restriction(path))
        for name in ("table.tab", "table.csv.gz"):
            path = self.root / name
            opener = gzip.open if name.endswith(".gz") else open
            with opener(path, "wb") as stream:
                stream.write(b'index| "HADM_ID";value\n')
            self.assertEqual(access.restriction(str(path)),
                             "its header carries the row-level identifier column 'hadm_id'")

    def test_provenance(self):
        source = self.write("source.csv", "stay_id,x")
        first = self.kernel("runs/a/first", {"data": ["a," + source]})
        second = self.kernel("runs/b/second", upstream=["first"])
        third = self.kernel("third", upstream=[second])
        reason = (f"it was computed from access-restricted input '{source}' "
                  "(its header carries the row-level identifier column 'stay_id')")
        self.assertEqual(access.restriction(first), reason)
        self.assertIn(reason, access.restriction(os.path.join(third, "plots", "p.pdf")))
        for inputs, params in (({source: "digest"}, {}), ({}, {"x": [source]})):
            name = "im" + str(len(inputs))
            self.write(name + "/manifest.json", json.dumps({
                "tool": "t", "inputs": inputs, "params": params}))
            self.assertEqual(access.restriction(name), reason)

    def test_cycle_and_internal_outputs(self):
        a = self.kernel("a", {"out": str(self.root / "a/mimic.csv")},
                        [str(self.root / "b")])
        self.kernel("b", upstream=[a])
        self.assertIsNone(access.restriction(a))

    def test_identity(self):
        self.assertTrue(access.is_outside())
        self.assertEqual(access.instructions("x"), "x\n\n" + access.OUTSIDE_NOTE)
        with self.assertRaises(access.AccessRefused) as raised:
            access.refuse_restricted([("", "mimic.csv")], "file")
        self.assertEqual(str(raised.exception),
                         "OS_DUA_REFUSED: file 'mimic.csv' is access-restricted (DUA) data "
                         "because its path names the MIMIC dataset ('mimic.csv'); "
                         "this client (an unnamed client) is not cleared for DUA data.")
        os.environ["OMICSTAT_AGENT"] = " Claude "
        self.assertFalse(access.is_outside())
        self.assertIsNone(access.instructions(None))
        access.refuse_restricted([("", "mimic.csv")], "file")
        os.environ["OMICSTAT_OUTSIDE"] = "1"
        self.assertTrue(access.is_outside())
        os.environ.update(OMICSTAT_AGENT="agy", OMICSTAT_OUTSIDE="no")
        self.assertTrue(access.is_outside())

    def test_before_allocation_or_import(self):
        run = self.kernel("previous", {"data": str(self.root / "mimic.csv")})
        with patch.object(server, "_import_output_tree") as copy:
            with self.assertRaises(access.AccessRefused):
                server.omicstat_validate_publication(outdir=run)
            copy.assert_not_called()
        with patch.object(server, "_entry_path", return_value="x"), \
                patch.object(server, "_flags", return_value=["from-run"]), \
                patch.object(server, "_help_text", return_value="  --from-run <path>"), \
                patch.object(server, "_allocate_run_directory") as allocate:
            with self.assertRaisesRegex(access.AccessRefused, "input --from-run"):
                server.omicstat_run("example", {"from-run": ["plain,previous"]})
            allocate.assert_not_called()

    def test_http(self):
        os.environ["OMICSTAT_AGENT"] = "claude"
        restricted = self.write("mimic.txt", "private")
        neutral = self.write("neutral.txt", "public")
        mcp = server.mcp
        self.assertNotIn("stateless_http", inspect.signature(mcp.streamable_http_app).parameters)
        with patch.object(mcp, "settings", mcp.settings.model_copy()):
            mcp.settings.stateless_http = True
            mcp.settings.json_response = True
            mcp.settings.streamable_http_path = "/mcp"
            mcp.settings.transport_security = TransportSecuritySettings(enable_dns_rebinding_protection=False)
            app = mcp.streamable_http_app()
        with TestClient(app) as client:
            def rpc(query, method, params, **headers):
                response = client.post("/mcp" + query, headers={
                    "accept": "application/json, text/event-stream", **headers
                }, json={"jsonrpc": "2.0", "id": 1, "method": method, "params": params})
                response.raise_for_status()
                return response.json()["result"]

            def read(query, path):
                return rpc(query, "tools/call", {"name": "omicstat_read",
                           "arguments": {"path": path}})["content"][0]["text"]

            init = {"protocolVersion": "2025-06-18", "capabilities": {},
                    "clientInfo": {"name": "test", "version": "1"}}
            for query in ("?agent=agy", "?agent=claude&outside=1", ""):
                self.assertEqual(rpc(query, "initialize", init)["instructions"], access.OUTSIDE_NOTE)
            for query in ("?agent=claude", "?agent=Claude&agent=agy", ""):
                self.assertNotIn("instructions", rpc(query, "initialize", init,
                                                      **{"x-omicstat-agent": "claude"}))
            error = json.loads(read("?agent=agy", restricted))["error"]
            self.assertTrue(error.startswith("OS_DUA_REFUSED:"))
            self.assertIn("agent 'agy'", error)
            self.assertEqual(read("?agent=claude", restricted), "private")
            self.assertEqual(read("?agent=agy", neutral), "public")


if __name__ == "__main__":
    unittest.main()
