"""M-02 declarative headline extraction and frozen exchange comparisons."""
from __future__ import annotations

import csv
import hashlib
import json
import os
from pathlib import Path
import tempfile
import unittest

import jsonschema
import headline
import module_output
import publication
import server

ROOT = Path(__file__).resolve().parents[1]
SCHEMA = json.loads((ROOT / "skills/_shared/schemas/headline.v1.schema.json").read_text())
EXTERNAL_FIXTURES = os.environ.get("MEDSTAT_HEADLINE_FIXTURES")


class HeadlineTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.fixture = Path(self.tmp.name)
        (self.fixture / "study_model_progression.csv").write_text(
            "analysis_id,term,level,effect_type,estimate,ci_low,ci_high,ci_level,p_value,n_unweighted,n_events,contrast\n"
            "model1,x,NA,OR,1.1,1,1.2,0.95,0.04,100,20,per_unit\n"
            "model3,x,NA,OR,1.2,1.1,1.3,0.95,0.02,100,20,per_unit\n")

    def extract(self, module, directory, manifest=None):
        records, errors = publication.collect_file_records(str(directory), module=module)
        self.assertEqual(errors, [])
        result = headline.extract_headline(module, directory, records, manifest)
        self.assertIn("headline", result)
        self.assertIn("headline_withheld", result)
        if result["headline"] is not None:
            self.assertIsNone(result["headline_withheld"])
            jsonschema.validate(result["headline"], SCHEMA)
        else:
            self.assertTrue(result["headline_withheld"])
        return result

    def test_all_34_have_a_declared_rule_and_explicit_missing_result(self):
        with tempfile.TemporaryDirectory() as tmp:
            for module in server._modules():
                with self.subTest(module=module):
                    self.assertIn("headline_rule", module_output.load_contract(module))
                    self.assertIsNone(self.extract(module, tmp)["headline"])

    @unittest.skipUnless(EXTERNAL_FIXTURES, "private exchange regression directory not supplied")
    def test_ten_published_assoc_rcs_topics_match_without_refitting(self):
        count = 0
        for path in sorted(Path(EXTERNAL_FIXTURES).glob("*/expected.json")):
            case = json.loads(path.read_text())
            if case.get("comparison") != "numeric":
                continue
            with self.subTest(topic=path.parent.name):
                case = json.loads(path.read_text())
                for source in case["sources"]:
                    raw = (path.parent / source["local"]).read_bytes()
                    self.assertEqual(hashlib.sha256(raw).hexdigest(), source["sha256"])
                    self.assertEqual(hashlib.sha1(b"blob " + str(len(raw)).encode() + b"\0" + raw).hexdigest(), source["git_blob"])
                result = self.extract(case["module"], path.parent)["headline"]
                self.assertIsNotNone(result)
                expected = case["expected"]
                for key in ("estimate", "ci_low", "ci_high", "p_value"):
                    self.assertEqual(result[key], expected[key], key)
                self.assertEqual(result["n_unweighted"], expected["n"])
                if "n_events" in expected:
                    self.assertEqual(result["n_events"], expected["n_events"])
                if case["module"] == "rcs-analysis":
                    self.assertEqual(result["shape"], expected["direction_or_shape"])
                count += 1
        self.assertEqual(count, 10)

    def test_ambiguous_categorical_result_is_not_arbitrarily_row_one(self):
        path = self.fixture / "study_model_progression.csv"
        path.write_text("analysis_id,term,level,effect_type,estimate,contrast\n"
                        "model3,x,ref,OR,1,reference\n"
                        "model3,x,A,OR,1.2,vs_reference\n"
                        "model3,x,B,OR,1.4,vs_reference\n")
        result = self.extract("assoc-workflow", self.fixture)
        self.assertEqual(result["headline_withheld"], "headline_ambiguous:multiple_declared_primary_rows")

    def test_primary_continuous_row_precedes_categorical_alternatives(self):
        path = self.fixture / "study_model_progression.csv"
        with path.open("a") as stream:
            stream.write("model3,x,A,OR,1.4,1.1,1.8,0.95,0.01,100,20,vs_reference\n")
        result = self.extract("assoc-workflow", self.fixture)["headline"]
        self.assertEqual(result["estimate"], 1.2)
        self.assertEqual(result["contrast"], "per_unit")

    def test_failed_and_degenerate_engines_withhold_existing_effects(self):
        path = self.fixture
        for manifest, reason in [({"exit_code": 1}, "engine_failed"),
                                 ({"timed_out": True}, "engine_failed"),
                                 ({"degenerate_estimates": [{"term": "x"}]}, "degenerate_estimate")]:
            self.assertEqual(self.extract("assoc-workflow", path, manifest)["headline_withheld"], reason)

    def test_nonfinite_estimate_never_reaches_json(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "x_model_progression.csv"
            path.write_text("analysis_id,term,level,effect_type,estimate\nmodel3,x,NA,OR,Inf\n")
            self.assertEqual(self.extract("assoc-workflow", tmp)["headline_withheld"], "nonfinite_or_invalid_estimate")

    def test_suppression_marker_is_not_zero_or_imputed_count(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "x_model_progression.csv"
            path.write_text("analysis_id,term,level,effect_type,estimate,n_unweighted,n_events\nmodel3,x,NA,OR,1.2,120,<10\n")
            self.assertEqual(self.extract("assoc-workflow", tmp)["headline"]["n_events"], "<10")

    def test_exported_source_bytes_remain_identical(self):
        path = self.fixture
        before = {str(p): p.read_bytes() for p in path.rglob("*") if p.is_file()}
        self.extract("assoc-workflow", path)
        self.assertEqual(before, {str(p): p.read_bytes() for p in path.rglob("*") if p.is_file()})

    @unittest.skipUnless(os.environ.get("MEDSTAT_SMOKE_OUTPUTS"), "real smoke mapping not supplied")
    def test_every_real_module_output_has_headline_or_reason(self):
        mapping = json.loads(Path(os.environ["MEDSTAT_SMOKE_OUTPUTS"]).read_text())
        self.assertEqual(set(mapping), set(server._modules()))
        for module, paths in mapping.items():
            for path in paths:
                with self.subTest(module=module, path=path):
                    self.extract(module, path)


if __name__ == "__main__":
    unittest.main()
