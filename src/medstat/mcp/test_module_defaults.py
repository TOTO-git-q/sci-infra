"""Minimal declarative defaults never invent an estimand or unsupported model."""
import copy
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import unittest

import jsonschema
from test_output_contract import validate_inventory

ROOT = Path(__file__).resolve().parents[1]
MODULES = ("interaction-analysis", "competing-risks", "survival-nonph", "longitudinal-change")
R = os.environ.get("MEDSTAT_TEST_RSCRIPT") or shutil.which("Rscript")


class DefaultsTests(unittest.TestCase):
    def test_schema_and_all_declared_flags_exist(self):
        schema = json.loads((ROOT / "skills/_shared/schemas/module_output.v1.schema.json").read_text())
        for module in MODULES:
            with self.subTest(module=module):
                doc = json.loads((ROOT / "skills" / module / "outputs.json").read_text())
                jsonschema.validate(doc, schema)
                d = doc["defaults"]
                scripts = list((ROOT / "skills" / module / "scripts").glob("run_*.R"))
                declared = set(re.findall(r"--([a-z][a-z0-9-]*)", "\n".join(p.read_text() for p in scripts)))
                flags = set(d["always"]) | set(d["input_role_to_flag"].values()) | set(d["required_user_flags"])
                for group in (d["outcome_unit_to_flag"], d["exposure_unit_to_flag"]):
                    for values in group.values(): flags.update(values)
                for values in d["required_flags_by_outcome_unit"].values(): flags.update(values)
                self.assertLessEqual(flags, declared)
                self.assertEqual(d["always"]["seed"], 103)
                bad = copy.deepcopy(doc); bad["defaults"]["always"]["seed"] = 999
                with self.assertRaises(jsonschema.ValidationError): jsonschema.validate(bad, schema)
                bad = copy.deepcopy(doc); bad["defaults"]["unknown"] = True
                with self.assertRaises(jsonschema.ValidationError): jsonschema.validate(bad, schema)

    def test_scientific_choices_not_guessed(self):
        defs = {m: json.loads((ROOT / "skills" / m / "outputs.json").read_text())["defaults"] for m in MODULES}
        self.assertNotIn("continuous", defs["interaction-analysis"]["outcome_unit_to_flag"])
        self.assertEqual(defs["interaction-analysis"]["outcome_unit_to_flag"]["binary"], {"model": "logistic"})
        self.assertIn("objective", defs["competing-risks"]["required_user_flags"])
        self.assertIn("primary", defs["survival-nonph"]["required_user_flags"])
        self.assertNotIn("continuous", defs["survival-nonph"]["exposure_unit_to_flag"])
        for unit in ("binary", "count"):
            d = defs["longitudinal-change"]
            self.assertEqual(d["required_flags_by_outcome_unit"][unit], ["engine"])
            self.assertNotIn("engine", d["outcome_unit_to_flag"][unit])
        self.assertEqual(defs["longitudinal-change"]["input_role_to_flag"]["person"], "subject")
        doc = json.loads((ROOT / "skills/longitudinal-change/outputs.json").read_text())
        row = next(r for r in doc["artifacts"] if r["glob"] == "*interaction_test.csv")
        self.assertEqual(row["role"], "model_test")  # global F tests, not effect estimates
        self.assertIsNone(row["schema"])

    @unittest.skipUnless(R, "real R --help requires MEDSTAT_TEST_RSCRIPT")
    def test_actual_four_help_commands(self):
        for module in MODULES:
            with self.subTest(module=module):
                script = next((ROOT / "skills" / module / "scripts").glob("run_*.R"))
                p = subprocess.run([R, str(script), "--help"], capture_output=True, text=True, timeout=90)
                self.assertEqual(p.returncode, 0, p.stderr)
                self.assertIn("--seed", p.stdout)

    @unittest.skipUnless(os.environ.get("MEDSTAT_DEFAULTS_SMOKES"), "set external four-module synthetic smoke mapping")
    def test_four_real_seed103_smoke_outputs(self):
        mapping = json.loads(Path(os.environ["MEDSTAT_DEFAULTS_SMOKES"]).read_text())
        self.assertEqual(set(mapping), set(MODULES))
        for module, path in mapping.items():
            with self.subTest(module=module):
                receipt = json.loads((Path(path).parent / "receipt.json").read_text())
                self.assertEqual(receipt["returncode"], 0)
                cmd = receipt["command"]
                self.assertEqual(cmd[cmd.index("--seed") + 1], "103")
                self.assertGreater(validate_inventory(module, Path(path), R), 0)


if __name__ == "__main__":
    unittest.main()
