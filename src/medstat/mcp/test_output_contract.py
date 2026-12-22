"""Output contracts: metadata, legacy compatibility, and real smoke inventories.

Set MEDSTAT_SMOKE_OUTPUTS to a JSON mapping {module: [output_directory, ...]}
to apply the same checks to engine output. No engine output is rewritten.
"""
from __future__ import annotations

import csv
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

import jsonschema
import module_output
import publication
import server

ROOT = Path(__file__).resolve().parents[1]
SCHEMAS = ROOT / "skills" / "_shared" / "schemas"


def typed_csv_row(row, schema):
    """CSV has no types; apply the declared row schema without losing strings."""
    out = {}
    for key, value in row.items():
        types = schema.get("properties", {}).get(key, {}).get("type", [])
        if value in ("NA", "NaN", "") and "null" in types:
            out[key] = None
        elif "boolean" in types:
            if value not in ("TRUE", "FALSE", "true", "false"):
                raise ValueError("invalid boolean: " + value)
            out[key] = value.lower() == "true"
        elif "integer" in types:
            number = float(value)
            if not number.is_integer():
                raise ValueError("non-integer count: " + value)
            out[key] = int(number)
        elif "number" in types:
            # Table 1's overall cell permits either a numeric value or a
            # formatted summary string. Do not coerce valid "mean (CI)" text.
            try:
                out[key] = float(value)
            except ValueError:
                if "string" not in types:
                    raise
                out[key] = value
        else:
            out[key] = value
    return out


def validate_inventory(module, outdir, rscript=None):
    contract = module_output.load_contract(module)
    if contract is None:
        raise AssertionError("missing contract: " + module)
    paths, errors = publication.safe_walk_under(str(outdir))
    if errors:
        raise AssertionError(errors)
    if not paths:
        raise AssertionError("empty smoke output: " + str(outdir))
    for rel, path in paths:
        meta = module_output.declared_metadata(rel, module)
        if meta is None or meta["kind"] == "other":
            raise AssertionError("undeclared output: " + module + ":" + rel)
        if meta["role"] in ("table1", "case_flow"):
            schema = json.loads((SCHEMAS / (meta["schema"] + ".schema.json")).read_text())
            with open(path, encoding="utf-8-sig", newline="") as stream:
                reader = csv.DictReader(stream)
                missing = set(schema["required"]) - set(reader.fieldnames or [])
                if missing:
                    raise AssertionError(rel + ": missing columns " + ",".join(sorted(missing)))
                for row in reader:
                    jsonschema.validate(typed_csv_row(row, schema), schema)
        if meta["role"] == "effect_table":
            if not rscript:
                raise AssertionError("Rscript required for canonical effect validation")
            proc = subprocess.run([rscript, str(ROOT / "skills/_shared/scripts/validate_effect_table_cli.R"),
                                   path], capture_output=True, text=True)
            if proc.returncode or not json.loads(proc.stdout).get("ok"):
                raise AssertionError(rel + ": " + proc.stdout + proc.stderr)
    return len(paths)


class OutputContractTests(unittest.TestCase):
    def test_all_34_modules_have_valid_contracts(self):
        schema = json.loads((SCHEMAS / "module_output.v1.schema.json").read_text())
        modules = server._modules()
        self.assertEqual(34, len(modules))
        for module in modules:
            with self.subTest(module=module):
                contract = module_output.load_contract(module)
                self.assertIsNotNone(contract)
                jsonschema.validate(contract, schema)

    def test_declared_special_directories_and_flat_outputs(self):
        cases = [
            ("agreement", "machine/study_results.json", "machine", "results"),
            ("hierarchical-endpoints", "machine/study_results.json", "machine", "results"),
            ("target-trial", "report/methods_results_draft.md", "draft", "draft"),
            ("dose-response-meta", "supplementary/study_checks.csv", "table", "supplementary"),
            ("missing-data", "objects/imputations.rds", "object", "serialized_object"),
            ("survey-design", "study_design.rds", "object", "serialized_object"),
            ("rcs-analysis", "study_results.json", "machine", "results"),
            ("baseline-table", "study_table1_data.csv", "table", "table1"),
            ("trend-analysis", "study_effect_table.csv", "table", "effect_table"),
        ]
        for module, path, kind, role in cases:
            with self.subTest(module=module, path=path):
                meta = publication.artifact_metadata(path, module)
                self.assertEqual((kind, role), (meta["kind"], meta["role"]))
                self.assertEqual(kind != "object", meta["exportable"])

    def test_legacy_categories_and_path_fallback(self):
        self.assertEqual("tables", publication.classify_artifact("tables/data.csv"))
        self.assertEqual("figures", publication.classify_artifact("figures/plot.png"))
        self.assertEqual("draft", publication.classify_artifact("report/results.md"))
        self.assertEqual("machine", publication.classify_artifact("study_results.json"))
        self.assertEqual("object", publication.classify_artifact("provenance/model.rds"))
        self.assertEqual("path_fallback", publication.artifact_metadata("unknown.xyz")["metadata_source"])

    def test_server_and_index_agree_without_mutating_engine_bytes(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "study_results.json"
            path.write_text('{"estimate":1.23}\n')
            before = path.read_bytes()
            groups, count = server._scan_artifacts(tmp, "rcs-analysis")
            records, errors = publication.collect_file_records(tmp, module="rcs-analysis")
            self.assertEqual([], errors)
            self.assertEqual(1, count)
            for key in ("kind", "role", "schema", "exportable"):
                self.assertEqual(records[0][key], groups["machine"][0][key])
            self.assertEqual(before, path.read_bytes())

    def test_unknown_extension_is_not_silently_declared(self):
        self.assertIsNone(module_output.declared_metadata("unexpected.xyz", "assoc-workflow"))

    @unittest.skipUnless(os.environ.get("MEDSTAT_SMOKE_OUTPUTS"), "real smoke output mapping not supplied")
    def test_real_smoke_outputs(self):
        mapping = json.loads(Path(os.environ["MEDSTAT_SMOKE_OUTPUTS"]).read_text())
        self.assertEqual(set(server._modules()), set(mapping))
        for module, paths in mapping.items():
            self.assertTrue(paths, module)
            for path in paths:
                with self.subTest(module=module, path=path):
                    validate_inventory(module, path, os.environ.get("MEDSTAT_TEST_RSCRIPT"))


if __name__ == "__main__":
    unittest.main()
