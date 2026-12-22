"""Real R opt-in completed-imputation smoke tests; invented data only."""
import csv
import json
import math
import os
from pathlib import Path
import random
import shutil
import subprocess
import tempfile
import unittest

from test_output_contract import validate_inventory
import module_output
import publication

ROOT = Path(__file__).resolve().parents[1]
R = os.environ.get("MEDSTAT_TEST_RSCRIPT") or shutil.which("Rscript")


@unittest.skipUnless(R, "set MEDSTAT_TEST_RSCRIPT for real R acceptance")
class ExistingMiTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp = tempfile.TemporaryDirectory(prefix="medstat-mi-", dir=os.environ.get("MEDSTAT_TEST_TMP"))
        cls.root = Path(cls.temp.name)
        cls.data = cls.root / "invented.csv"
        rng = random.Random(103)
        base = [(rng.gauss(0, 1), rng.uniform(30, 70), i % 2, rng.uniform(1, 3), i // 30 + 1, i // 10 + 1) for i in range(240)]
        with cls.data.open("w", newline="") as f:
            w = csv.writer(f); w.writerow(["x", "age", "sex", "w", "strata", "psu", "y", "b", "_MULT_"])
            for imp in range(1, 6):
                for i, (x, age, sex, weight, stratum, psu) in enumerate(base):
                    # Outcome is observed and therefore identical across sets.
                    w.writerow([x + .03 * (imp - 3) * (i % 7 - 3), age, sex, weight, stratum, psu,
                                .5*x + age*.02 + math.sin(i), int(i % 5 < 2), imp])

    @classmethod
    def tearDownClass(cls):
        cls.temp.cleanup()

    def run_cli(self, module, script, extra, name, success=True):
        out = self.root / name
        cmd = [R, str(ROOT / "skills" / module / "scripts" / script), "--data", str(self.data),
               "--imputation-var", "_MULT_", "--outdir", str(out), "--prefix", "test"] + extra
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=180)
        self.assertEqual(p.returncode == 0, success, p.stdout + p.stderr)
        return out, p

    def test_two_people_five_sets_and_pooling_boundaries(self):
        p = subprocess.run([R, str(ROOT / "skills/_shared/tests/test_existing_mi.R")], capture_output=True, text=True, timeout=60)
        self.assertEqual(p.returncode, 0, p.stdout + p.stderr)

    def test_actual_three_weighted_clis_and_artifact_schemas(self):
        survey = ["--weights", "w", "--svy-strata", "strata", "--svy-psu", "psu"]
        configs = [
            ("assoc-workflow", "run_assoc.R", ["--exposure", "x", "--outcome", "b", "--model", "logistic", "--model2", "age", "--model3", "age,sex"]),
            ("rcs-analysis", "run_rcs.R", ["--exposure", "x", "--outcome", "y", "--model", "linear", "--covars", "age,sex"]),
            ("baseline-table", "run_table1.R", ["--vars", "x,sex", "--factor-vars", "sex", "--strata", "sex"]),
        ]
        for module, script, args in configs:
            with self.subTest(module=module):
                out, _ = self.run_cli(module, script, args + survey, module)
                self.assertGreater(validate_inventory(module, out, R), 3)
                doc = json.loads((out / "test_results.json").read_text())
                self.assertEqual(doc["m"], 5); self.assertEqual(doc["n_unweighted"], 240)
                rows = list(csv.DictReader((out / "qc/test_mi_counts.csv").open()))
                self.assertTrue(all(int(r["n_unweighted"]) <= 240 for r in rows))
                self.assertTrue(all(float(r["df_complete"]) < 240 for r in rows))
                pool = list(csv.DictReader((out / "tables/test_mi_pooling.csv").open()))
                self.assertTrue(any(float(r["between_variance"]) > 0 for r in pool))
                for row in pool:
                    self.assertAlmostEqual(float(row["total_variance"]), float(row["within_variance"]) + 1.2*float(row["between_variance"]), places=10)
                    self.assertGreater(float(row["design_df"]), 0)
                if module == "rcs-analysis":
                    sidecars, errors = publication.safe_walk_under(str(out)); self.assertFalse(errors)
                    meta = module_output.resolve_figure_metadata("test_curve.png", module_output.declared_metadata("test_curve.png", module), sidecars)
                    self.assertEqual(meta["figure_type"], "rcs_curve_ci"); self.assertEqual(meta["min_mark_n"], 240)
                    curve = list(csv.DictReader((out / "test_curve_data.csv").open()))
                    self.assertTrue(any(float(r["se"]) == 0 and float(r["estimate"]) == 0 for r in curve))
                if module == "assoc-workflow":
                    # Independent direct survey + mitools computation, not
                    # the new pooling wrapper, validates coefficients/df/V.
                    code = f'''
                    d <- read.csv({json.dumps(str(self.data))},check.names=FALSE)
                    sets <- split(d,d[["_MULT_"]])
                    ds <- lapply(sets,function(z) survey::svydesign(ids=~psu,strata=~strata,weights=~w,nest=TRUE,data=z))
                    fits <- lapply(ds,function(z) survey::svyglm(b~x+age+sex,design=z,family=quasibinomial()))
                    ref <- mitools::MIcombine(fits,df.complete=min(vapply(ds,survey::degf,numeric(1))))
                    got <- read.csv({json.dumps(str(out / "tables/test_mi_pooling.csv"))})
                    got <- got[got$analysis_id=="model3",]; got <- got[match(names(coef(ref)),got$term),]
                    stopifnot(max(abs(got$estimate-coef(ref)))<1e-10,
                      max(abs(got$total_variance-diag(vcov(ref))))<1e-10,
                      max(abs(got$design_df-ref$df))<1e-10)
                    '''
                    p = subprocess.run([R, "-e", code], capture_output=True, text=True, timeout=60)
                    self.assertEqual(p.returncode, 0, p.stdout + p.stderr)

    def test_unsupported_analysis_is_not_silently_dropped(self):
        _, p = self.run_cli("assoc-workflow", "run_assoc.R", ["--exposure", "x", "--outcome", "b", "--model", "logistic", "--subgroups", "sex"], "unsupported", False)
        self.assertIn("does not support", p.stderr)

    def test_imputation_column_preserved_and_legacy_path_opt_in(self):
        for module, script in [("assoc-workflow", "run_assoc.R"), ("rcs-analysis", "run_rcs.R"), ("baseline-table", "run_table1.R")]:
            text = (ROOT / "skills" / module / "scripts" / script).read_text()
            self.assertIn('if (!is.null(opt[["imputation-var"]]))', text)
        self.assertIn("_MULT_", self.data.read_text().splitlines()[0])


if __name__ == "__main__":
    unittest.main()
