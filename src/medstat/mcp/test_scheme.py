#!/usr/bin/env python3
"""Tests for the analysis-scheme entry point (WP-I1).

Unit tests mock the per-step runner; the last class runs one real scheme
(baseline-table + assoc-workflow logistic on a simulated fixture) through the
container route. Set MEDSTAT_SCHEME_E2E=0 to skip the real run.
"""

import copy
import csv
import hashlib
import json
import os
import random
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

import file_lock
import publication
import server
from test_publication import valid_contract


def make_csv(path, n=400, seed=7):
    rng = random.Random(seed)
    rows = []
    for i in range(n):
        age = round(rng.gauss(55, 10), 1)
        sex = rng.choice(["F", "M"])
        smoke = rng.choice(["never", "former", "current"])
        bmi = round(rng.gauss(26, 4), 1)
        logit = -4.0 + 0.04 * (age - 55) + 0.08 * (bmi - 26) + (0.4 if sex == "M" else 0.0)
        y = 1 if rng.random() < 1 / (1 + 2.718281828 ** (-logit)) else 0
        rows.append({"id": i + 1, "age": age, "sex": sex, "smoke": smoke, "bmi": bmi, "case": y})
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    return path


def sha256(path):
    with open(path, "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()


def build_scheme(data_path, steps, **extra):
    scheme = {
        "schema_version": "medstat.analysis-scheme.v1",
        "scheme_id": "unit-scheme",
        "study_contract": valid_contract(),
        "data": {"path": data_path, "sha256": sha256(data_path)},
        "steps": steps,
    }
    scheme.update(extra)
    scheme["frozen_hash"] = server.scheme_frozen_hash(scheme)
    return scheme


def step(step_id, module="baseline-table", required=True, args=None, purpose="unit"):
    return {"step_id": step_id, "module": module, "args": args if args is not None else {},
            "required": required, "purpose": purpose}


HERE = os.path.dirname(os.path.abspath(__file__))
FAKE_HELP = "--data PATH\n--strata NAME\n--outdir DIR\n--exposure NAME\n--outcome NAME\n--model M\n"


class SchemeBase(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.root = os.path.realpath(self._tmp.name)
        self.runs = os.path.join(self.root, "runs")
        os.makedirs(self.runs)
        self.data = make_csv(os.path.join(self.root, "d.csv"))
        for patcher in (
            mock.patch.object(server, "RUNS_ROOT", self.runs),
            mock.patch.object(server, "RUN_REGISTRY", os.path.join(self.runs, "_registry")),
            mock.patch.object(server, "ALLOWED_ROOTS", list(server.ALLOWED_ROOTS) + [self.runs]),
        ):
            patcher.start()
            self.addCleanup(patcher.stop)


class SchemeUnitTests(SchemeBase):
    def setUp(self):
        super().setUp()
        for patcher in (
            mock.patch.object(server, "_help_text", lambda module: FAKE_HELP),
            mock.patch.object(server, "_build_cmd", lambda *a, **k: ["x"]),
        ):
            patcher.start()
            self.addCleanup(patcher.stop)
        self.calls = []

        def fake_execute(module, args, engine, contract):
            self.calls.append((module, dict(args)))
            leaf = os.path.join(args["outdir"], "11111111-1111-4111-8111-%012d" % len(self.calls))
            os.makedirs(os.path.join(leaf, "provenance"))
            with open(os.path.join(leaf, "provenance", "publication_manifest.json"), "w") as fh:
                fh.write("{}")
            plan = self.plan.get(args["outdir"].replace("\\", "/").rsplit("/", 1)[-1], {})
            if plan.get("tamper_snapshot"):
                os.chmod(args["data"], 0o644)
                with open(args["data"], "ab") as fh:
                    fh.write(b"tampered\n")
            inputs = []
            if "data" in args and not plan.get("no_input_record"):
                sha = plan.get("input_sha") or publication.sha256_file(args["data"])
                inputs = [{"path": args["data"], "bytes": 1, "sha256": sha}]
            return {"run_id": "r%d" % len(self.calls), "outdir": leaf,
                    "exit_code": plan.get("exit_code", 0), "status": "review_required",
                    "timed_out": False, "engine_warnings": plan.get("warnings", []),
                    "results_summary": plan.get("summary", {}), "inputs": inputs}

        self.plan = {}
        patcher = mock.patch.object(server, "_execute_run", fake_execute)
        patcher.start()
        self.addCleanup(patcher.stop)

    # -- schema -----------------------------------------------------------
    def test_schema_is_valid_draft_202012_and_accepts_a_good_scheme(self):
        publication.jsonschema.Draft202012Validator.check_schema(publication.load_schema("analysis_scheme"))
        scheme = build_scheme(self.data, [step("t1")], provenance={"source": "unit", "plan_ref": "p1"})
        self.assertEqual([], publication.validate_instance(scheme, "analysis_scheme"))

    def test_schema_rejects_missing_and_malformed_members(self):
        good = build_scheme(self.data, [step("t1")])
        for mutate in (
            lambda s: s.pop("steps"),
            lambda s: s.update(steps=[]),
            lambda s: s["steps"][0].pop("required"),
            lambda s: s["steps"][0].update(step_id="bad id!"),
            lambda s: s["data"].update(sha256="xyz"),
            lambda s: s.update(frozen_hash="ABC"),
            lambda s: s.update(unexpected=1),
        ):
            bad = copy.deepcopy(good)
            mutate(bad)
            with self.subTest(mutation=mutate):
                self.assertTrue(publication.validate_instance(bad, "analysis_scheme"))
                with self.assertRaises(server.SchemeRefusal) as ctx:
                    server.run_scheme(bad, engine="native")
                self.assertEqual("MS_SCHEME_INVALID", ctx.exception.code)
        self.assertEqual([], self.calls)

    # -- hashes -----------------------------------------------------------
    def test_frozen_hash_ignores_its_own_member_and_key_order(self):
        scheme = build_scheme(self.data, [step("t1")])
        shuffled = dict(reversed(list(scheme.items())))
        self.assertEqual(scheme["frozen_hash"], server.scheme_frozen_hash(shuffled))
        self.assertEqual(scheme["frozen_hash"], server.scheme_frozen_hash({**scheme, "frozen_hash": "0" * 64}))

    def test_hash_mismatch_is_refused_before_anything_runs(self):
        scheme = build_scheme(self.data, [step("t1")])
        scheme["steps"][0]["purpose"] = "edited after freezing"
        with self.assertRaises(server.SchemeRefusal) as ctx:
            server.run_scheme(scheme, engine="native")
        self.assertEqual("MS_SCHEME_HASH_MISMATCH", ctx.exception.code)
        self.assertTrue(str(ctx.exception).startswith("MS_SCHEME_HASH_MISMATCH"))
        self.assertEqual([], self.calls)
        self.assertFalse(os.path.exists(os.path.join(self.runs, "schemes")))

    def test_data_sha_mismatch_is_refused_before_anything_runs(self):
        scheme = build_scheme(self.data, [step("t1")])
        with open(self.data, "a", encoding="utf-8") as fh:
            fh.write("999,1,F,never,1,0\n")
        with self.assertRaises(server.SchemeRefusal) as ctx:
            server.run_scheme(scheme, engine="native")
        self.assertEqual("MS_SCHEME_DATA_MISMATCH", ctx.exception.code)
        self.assertEqual([], self.calls)

    def test_missing_data_and_out_of_root_data_are_typed_refusals(self):
        scheme = build_scheme(self.data, [step("t1")])
        os.remove(self.data)
        with self.assertRaises(server.SchemeRefusal) as ctx:
            server.run_scheme(scheme, engine="native")
        self.assertEqual("MS_SCHEME_DATA_MISSING", ctx.exception.code)
        outside = copy.deepcopy(scheme)
        outside["data"]["path"] = os.path.join(os.path.abspath(os.sep), "definitely", "outside", "d.csv")
        outside["frozen_hash"] = server.scheme_frozen_hash(outside)
        if server._under_allowed_root(outside["data"]["path"]):
            self.skipTest("filesystem root is an allowed root on this host")
        with self.assertRaises(server.SchemeRefusal) as ctx:
            server.run_scheme(outside, engine="native")
        self.assertEqual("MS_SCHEME_DATA_REFUSED", ctx.exception.code)

    def test_structural_step_errors_are_refused_up_front(self):
        for steps, code in (
            ([step("a"), step("a")], "MS_SCHEME_INVALID"),
            ([step("a", module="no-such-module")], "MS_SCHEME_INVALID"),
            ([step("a", args={"outdir": "x"})], "MS_SCHEME_INVALID"),
            ([step("a", args={"data": os.path.join(self.root, "other.csv")})], "MS_SCHEME_INVALID"),
            ([step("a", args={"not_a_flag": 1})], "MS_SCHEME_INVALID"),
        ):
            with self.subTest(steps=steps):
                with self.assertRaises(server.SchemeRefusal) as ctx:
                    server.run_scheme(build_scheme(self.data, steps), engine="native")
                self.assertEqual(code, ctx.exception.code)
        self.assertEqual([], self.calls)

    def test_invalid_study_contract_is_refused(self):
        scheme = build_scheme(self.data, [step("a")])
        scheme["study_contract"] = {"schema_version": "medstat.study-contract.v1"}
        scheme["frozen_hash"] = server.scheme_frozen_hash(scheme)
        with self.assertRaises(server.SchemeRefusal) as ctx:
            server.run_scheme(scheme, engine="native")
        self.assertEqual("MS_CONTRACT_INVALID", ctx.exception.code)

    # -- running ----------------------------------------------------------
    def test_steps_run_in_order_with_data_default_and_scheme_owned_outdir(self):
        scheme = build_scheme(self.data, [step("s1", args={"strata": "sex"}), step("s2", module="assoc-workflow")])
        manifest = server.run_scheme(scheme, engine="native")
        self.assertEqual(["baseline-table", "assoc-workflow"], [c[0] for c in self.calls])
        snapshot = manifest["data"]["snapshot_path"]
        for module, args in self.calls:
            self.assertEqual(os.path.abspath(snapshot), os.path.abspath(args["data"]))      # steps read the snapshot
            self.assertIn(os.path.join("schemes", manifest["execution_hash"][:16], "steps"), args["outdir"])
        self.assertEqual("completed", manifest["status"])
        for record in manifest["steps"]:
            self.assertEqual("completed", record["status"])
            self.assertTrue(record["input_verified"])
            self.assertTrue(record["manifest_path"] and len(record["manifest_sha256"]) == 64)
        path = os.path.join(server._scheme_dir(scheme["frozen_hash"]), "scheme_manifest.json")
        with open(path, encoding="utf-8") as fh:
            self.assertEqual(manifest["frozen_hash"], json.load(fh)["frozen_hash"])

    def test_second_call_is_idempotent_and_force_reruns(self):
        scheme = build_scheme(self.data, [step("s1")])
        first = server.run_scheme(scheme, engine="native")
        self.assertEqual(1, len(self.calls))
        second = server.run_scheme(scheme, engine="native")
        self.assertEqual(1, len(self.calls))
        self.assertTrue(second["idempotent_return"])
        self.assertEqual(first["steps"][0]["run_id"], second["steps"][0]["run_id"])
        third = server.run_scheme(scheme, engine="native", force=True)
        self.assertEqual(2, len(self.calls))
        self.assertTrue(third["forced"])
        self.assertTrue([n for n in os.listdir(server._scheme_dir(scheme["frozen_hash"]))
                         if n.startswith("scheme_manifest.superseded-")])

    def test_aggregate_status_logic(self):
        agg = server.aggregate_scheme_status
        done = {"status": "completed", "required": True}
        self.assertEqual("completed", agg([done, dict(done, required=False)]))
        self.assertEqual("completed_with_failures", agg([done, {"status": "failed", "required": False}]))
        self.assertEqual("completed_with_failures", agg([done, {"status": "non_estimable", "required": False}]))
        self.assertEqual("failed", agg([done, {"status": "failed", "required": True}]))
        self.assertEqual("non_estimable", agg([done, {"status": "non_estimable", "required": True}]))
        self.assertEqual("failed", agg([{"status": "non_estimable", "required": True},
                                        {"status": "failed", "required": True}]))
        self.assertEqual("completed", agg([done, {"status": "skipped", "required": False}]))

    def test_non_required_failure_continues_and_required_failure_skips_the_rest(self):
        self.plan = {"s1": {"exit_code": 1}}
        scheme = build_scheme(self.data, [step("s1", required=False), step("s2")])
        manifest = server.run_scheme(scheme, engine="native")
        self.assertEqual("completed_with_failures", manifest["status"])
        self.assertEqual(2, len(self.calls))
        self.plan = {"s1": {"exit_code": 2}}
        self.calls.clear()
        scheme2 = build_scheme(self.data, [step("s1"), step("s2")], scheme_id="other")
        manifest2 = server.run_scheme(scheme2, engine="native")
        self.assertEqual("failed", manifest2["status"])
        self.assertEqual(1, len(self.calls))
        self.assertEqual(["failed", "skipped"], [s["status"] for s in manifest2["steps"]])

    def test_non_estimable_step_is_passed_through(self):
        self.plan = {"s1": {"warnings": ["MS_NON_ESTIMABLE: OR11 cannot be estimated"]}}
        manifest = server.run_scheme(build_scheme(self.data, [step("s1")]), engine="native")
        self.assertEqual("non_estimable", manifest["steps"][0]["status"])
        self.assertEqual("non_estimable", manifest["status"])

    def test_step_exception_is_recorded_as_failed_step(self):
        def boom(*a, **k):
            raise RuntimeError("engine route unavailable")
        with mock.patch.object(server, "_execute_run", boom):
            manifest = server.run_scheme(build_scheme(self.data, [step("s1")]), engine="native")
        self.assertEqual("failed", manifest["status"])
        self.assertIn("engine route unavailable", manifest["steps"][0]["error"])

    # -- review fix R3: the frozen bytes are the analysed bytes ----------------
    def test_snapshot_is_copied_under_the_scheme_directory_and_is_what_every_step_reads(self):
        scheme = build_scheme(self.data, [step("s1"), step("s2")])
        manifest = server.run_scheme(scheme, engine="native")
        scheme_dir = server._scheme_dir(scheme["frozen_hash"])
        snap = manifest["data"]["snapshot_path"]
        self.assertTrue(os.path.realpath(snap).startswith(os.path.realpath(scheme_dir) + os.sep))
        self.assertNotEqual(os.path.realpath(snap), os.path.realpath(self.data))
        self.assertEqual(scheme["data"]["sha256"], publication.sha256_file(snap))
        self.assertEqual(os.path.abspath(self.data), os.path.abspath(manifest["data"]["source_path"]))
        self.assertTrue(manifest["data"]["snapshot_verified"])
        self.assertEqual({os.path.abspath(snap)}, {os.path.abspath(a["data"]) for _m, a in self.calls})
        # a later edit of the source file cannot change what the scheme analysed
        with open(self.data, "a", encoding="utf-8") as fh:
            fh.write("1,1,F,never,1,0\n")
        self.assertEqual(scheme["data"]["sha256"], publication.sha256_file(snap))

    def test_a_source_that_changes_while_it_is_being_snapshotted_is_refused(self):
        scheme = build_scheme(self.data, [step("s1")])
        real_copy = shutil.copyfile

        def corrupting_copy(src, dst, *a, **k):
            out = real_copy(src, dst, *a, **k)
            with open(dst, "ab") as fh:
                fh.write(b"changed under us\n")
            return out
        with mock.patch.object(shutil, "copyfile", corrupting_copy):
            with self.assertRaises(server.SchemeRefusal) as ctx:
                server.run_scheme(scheme, engine="native")
        self.assertEqual("MS_SCHEME_DATA_MISMATCH", ctx.exception.code)
        self.assertEqual([], self.calls)

    def test_args_data_may_name_the_source_or_the_snapshot_but_nothing_else(self):
        scheme = build_scheme(self.data, [step("s1", args={"data": self.data})])
        manifest = server.run_scheme(scheme, engine="native")
        self.assertEqual(os.path.abspath(manifest["data"]["snapshot_path"]), os.path.abspath(self.calls[0][1]["data"]))

    def test_a_step_that_modifies_the_snapshot_fails_the_scheme_even_when_not_required(self):
        self.plan = {"s1": {"tamper_snapshot": True}}
        scheme = build_scheme(self.data, [step("s1", required=False), step("s2")])
        manifest = server.run_scheme(scheme, engine="native")
        self.assertEqual("failed", manifest["status"])
        self.assertTrue(manifest["integrity_failure"])
        self.assertEqual(["failed", "skipped"], [s["status"] for s in manifest["steps"]])
        self.assertIn("snapshot", manifest["steps"][0]["integrity_error"])
        self.assertEqual(1, len(self.calls))

    def test_a_step_manifest_with_a_different_input_hash_fails_the_scheme(self):
        self.plan = {"s1": {"input_sha": "0" * 64}}
        manifest = server.run_scheme(build_scheme(self.data, [step("s1", required=False)]), engine="native")
        self.assertEqual("failed", manifest["status"])
        self.assertFalse(manifest["steps"][0]["input_verified"])
        self.assertIn("differs from the frozen", manifest["steps"][0]["integrity_error"])

    def test_a_step_manifest_without_an_input_record_fails_the_scheme(self):
        self.plan = {"s1": {"no_input_record": True}}
        manifest = server.run_scheme(build_scheme(self.data, [step("s1")]), engine="native")
        self.assertEqual("failed", manifest["status"])
        self.assertIn("no input hash", manifest["steps"][0]["integrity_error"])

    def test_a_module_without_a_data_flag_is_not_given_one_and_is_not_input_checked(self):
        no_data_help = "--alpha A\n--outdir DIR\n"
        with mock.patch.object(server, "_help_text", lambda module: no_data_help):
            manifest = server.run_scheme(build_scheme(self.data, [step("s1", args={"alpha": 0.05})]), engine="native")
        self.assertNotIn("data", self.calls[0][1])
        self.assertEqual("completed", manifest["status"])
        self.assertIsNone(manifest["steps"][0]["input_verified"])

    # -- review fix: cross-process lock shared by the runner and the review attachment --
    def test_the_scheme_runner_waits_on_the_cross_process_lock(self):
        scheme = build_scheme(self.data, [step("s1")])
        lock_path = server._scheme_lock_path(server._scheme_dir(scheme["frozen_hash"]))
        holder = subprocess.Popen([sys.executable, "-c", (
            "import sys, time, file_lock\n"
            "with file_lock.file_lock(sys.argv[1], timeout=30):\n"
            "    print('locked', flush=True)\n"
            "    time.sleep(4)\n"), lock_path], cwd=HERE, stdout=subprocess.PIPE, text=True)
        try:
            self.assertEqual("locked", holder.stdout.readline().strip())
            with mock.patch.object(server, "SCHEME_LOCK_TIMEOUT_S", 1.0):
                with self.assertRaises(file_lock.LockTimeout):
                    server.run_scheme(scheme, engine="native")
            self.assertEqual([], self.calls)
        finally:
            holder.wait(timeout=30)
            holder.stdout.close()
        # after the other process releases, the same call proceeds
        self.assertEqual("completed", server.run_scheme(scheme, engine="native")["status"])

    def test_a_second_process_waits_then_gets_the_first_runs_manifest(self):
        scheme = build_scheme(self.data, [step("s1")])
        first = server.run_scheme(scheme, engine="native")
        self.assertEqual(1, len(self.calls))
        lock_path = server._scheme_lock_path(server._scheme_dir(scheme["frozen_hash"]))
        with file_lock.file_lock(lock_path, timeout=5):
            with mock.patch.object(server, "SCHEME_LOCK_TIMEOUT_S", 0.5):
                with self.assertRaises(file_lock.LockTimeout):
                    server.run_scheme(scheme, engine="native")
        again = server.run_scheme(scheme, engine="native")
        self.assertTrue(again["idempotent_return"])
        self.assertEqual(first["steps"][0]["run_id"], again["steps"][0]["run_id"])
        self.assertEqual(1, len(self.calls))

    def test_file_lock_excludes_another_process_and_releases_cleanly(self):
        path = os.path.join(self.root, "x.lock")
        holder = subprocess.Popen([sys.executable, "-c", (
            "import sys, time, file_lock\n"
            "with file_lock.file_lock(sys.argv[1], timeout=30):\n"
            "    print('locked', flush=True)\n"
            "    time.sleep(3)\n"), path], cwd=HERE, stdout=subprocess.PIPE, text=True)
        try:
            self.assertEqual("locked", holder.stdout.readline().strip())
            with self.assertRaises(file_lock.LockTimeout):
                with file_lock.file_lock(path, timeout=0.5):
                    pass
        finally:
            holder.wait(timeout=30)
            holder.stdout.close()
        with file_lock.file_lock(path, timeout=5):
            pass

    def test_tool_returns_json_text(self):
        scheme = build_scheme(self.data, [step("s1")])
        text = server.medstat_run_scheme(scheme, engine="native")
        self.assertEqual("completed", json.loads(text)["status"])


@unittest.skipUnless(os.environ.get("MEDSTAT_SCHEME_E2E", "1") != "0", "real scheme run disabled")
class SchemeEndToEndTests(SchemeBase):
    """One real scheme: Table 1 + logistic association workflow, container route."""

    def test_baseline_table_and_assoc_logistic_through_the_container_route(self):
        engine = os.environ.get("MEDSTAT_SCHEME_E2E_ENGINE", "container")
        if os.name != "nt":
            # POSIX container route: the runner must share this test's runs root and read root.
            env = mock.patch.dict(os.environ, {"MEDSTAT_RUNS_ROOT": self.runs,
                                               "MEDSTAT_LINUX_READ_ROOTS": self.root})
            env.start()
            self.addCleanup(env.stop)
        steps = [
            step("table1", "baseline-table", True,
                 {"strata": "sex", "vars": "age,bmi,smoke",
                  "factor-vars": "smoke", "prefix": "t1"}, "Baseline characteristics"),
            step("assoc", "assoc-workflow", True,
                 {"exposure": "bmi", "outcome": "case", "model": "logistic",
                  "model2": "age,sex", "model3": "age,sex,smoke", "prefix": "aw"},
                 "Exposure-outcome association"),
        ]
        scheme = build_scheme(self.data, steps)
        manifest = server.run_scheme(scheme, engine=engine)
        self.assertEqual("completed", manifest["status"], json.dumps(manifest["steps"], indent=1)[:3000])
        for record in manifest["steps"]:
            self.assertEqual(0, record["exit_code"])
            self.assertTrue(os.path.isfile(record["manifest_path"]))
            self.assertEqual(record["manifest_sha256"], publication.sha256_file(record["manifest_path"]))
        # Same path as medstat_run: the publication manifest records the shared contract.
        with open(manifest["steps"][1]["manifest_path"], encoding="utf-8") as fh:
            pm = json.load(fh)
        self.assertEqual("assoc-workflow", pm["module"])
        self.assertTrue(pm["request"]["study_contract"])
        again = server.run_scheme(scheme, engine=engine)
        self.assertTrue(again["idempotent_return"])

    def test_assoc_subgroups_fdr_are_not_publication_blocked_by_header_rows(self):
        """Regression: the subgroup header rows (effect fields empty by design)
        used to fail the effect-table schema validator and block the run with
        PUB-U-002. The module now marks them row_role=subgroup_header."""
        engine = os.environ.get("MEDSTAT_SCHEME_E2E_ENGINE", "container")
        if os.name != "nt":
            env = mock.patch.dict(os.environ, {"MEDSTAT_RUNS_ROOT": self.runs,
                                               "MEDSTAT_LINUX_READ_ROOTS": self.root})
            env.start()
            self.addCleanup(env.stop)
        steps = [step("assoc", "assoc-workflow", True,
                      {"exposure": "bmi", "outcome": "case", "model": "logistic",
                       "model2": "age,sex", "model3": "age,sex,smoke",
                       "subgroups": "sex,smoke", "sensitivity": "fdr", "prefix": "aw"},
                      "Association with subgroups and FDR")]
        # M09 requires explicit caller labels/units before reader artifacts can pass.
        # Keep the original no-header-effect-schema-failure assertion below intact.
        meta = {key: {"label": label, "unit": unit, "scale": 1}
                for key, label, unit in [("bmi", "Body mass index", "kg/m2"),
                    ("age", "Age", "years"), ("sex", "Sex", ""),
                    ("smoke", "Smoking status", ""), ("case", "Outcome event", "")]}
        meta_path = os.path.join(self.root, "var-meta.json")
        with open(meta_path, "w", encoding="utf-8") as fh:
            json.dump(meta, fh)
        steps[0]["args"].update({"labels": ";".join(k+"="+v["label"] for k,v in meta.items()),
                                 "var-meta": meta_path})
        manifest = server.run_scheme(build_scheme(self.data, steps), engine=engine)
        record = manifest["steps"][0]
        self.assertEqual(0, record["exit_code"], json.dumps(record)[:2000])
        outdir = record["outdir"]
        detail = os.path.join(outdir, "tables", "aw_subgroup_detail.csv")
        with open(detail, encoding="utf-8", newline="") as fh:
            rows = list(csv.DictReader(fh))
        headers = [r for r in rows if r["row_role"] == "subgroup_header"]
        self.assertEqual({"sex", "smoke"}, {r["term"] for r in headers})
        for r in headers:  # structural rows carry no effect value
            self.assertTrue(all(r[c] in ("", "NA") for c in ("effect_type", "estimate", "ci_low", "ci_high", "p_value")))
        for r in rows:  # every non-header row is a real effect row with an estimate
            if r["row_role"] != "subgroup_header":
                self.assertNotIn(r["estimate"], ("", "NA"), r)
        with open(os.path.join(outdir, *publication.REVIEW_REL.split("/")), encoding="utf-8") as fh:
            review = json.load(fh)
        u002 = [f for f in review["findings"]
                if f["rule_id"] == "PUB-U-002" and (f["blocking"] or f["check_status"] == "fail")]
        self.assertEqual([], u002, u002)
        self.assertNotEqual("blocked", record["publication_status"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
