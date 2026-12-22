"""Kernel (omicstat_core) behaviour behind the MCP facade: one test per fixed defect."""
import contextvars
import hashlib
import json
import os
import pathlib
import sqlite3
import stat
import subprocess
import sys
import tempfile
import threading
import time
import unittest
from unittest import mock

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import publication  # noqa: E402  (puts the suite root on sys.path)
import server  # noqa: E402
from module_seal import verify_module_seal  # noqa: E402
from omicstat_core import lifecycle, runner, spec  # noqa: E402
from omicstat_core.store import RunStore  # noqa: E402

SUITE = HERE.parent


def unknown(flag):
    return ValueError("unknown flag --" + flag)


class PathGuard(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = os.path.realpath(self.tmp.name)
        self.addCleanup(self.tmp.cleanup)

    def argv(self, args, path_typed=("input",)):
        return runner.build_argv(args, ["input", "label", "n"], set(path_typed), self.root, [self.root], unknown)

    def test_extensionless_relative_traversal_is_refused(self):
        for value in ("data/../../secret", "../secret", "a/b/../../../etc/passwd"):
            with self.subTest(value=value), self.assertRaisesRegex(ValueError, "explicit '..'"):
                self.argv({"input": value})
        with self.assertRaisesRegex(ValueError, "explicit '..'"):
            self.argv({"label": "data/../../secret"})

    def test_every_path_flag_value_is_guarded_and_rendered_absolute(self):
        self.assertEqual(["--input", os.path.join(self.root, "data", "counts")], self.argv({"input": "data/counts"}))
        with self.assertRaisesRegex(ValueError, "outside the allowed roots"):
            self.argv({"input": "/etc/hostname"})
        self.assertEqual(["--label", "mg/dL"], self.argv({"label": "mg/dL"}))

    def test_home_expansion_is_resolved_before_the_root_check(self):
        with mock.patch.dict(os.environ, {"HOME": self.root}):
            self.assertEqual(["--input", os.path.join(self.root, "x.csv")], self.argv({"input": "~/x.csv"}))
        with mock.patch.dict(os.environ, {"HOME": "/"}):
            with self.assertRaisesRegex(ValueError, "outside the allowed roots"):
                self.argv({"input": "~/etc/passwd"})

    def test_path_flags_come_from_the_help_contract(self):
        text = "  --counts <path>  required  counts\n  --label <string>  none  x\n  --from-run <path>  none  up\n"
        self.assertEqual({"counts", "from-run"}, runner.path_flags(text))


class AllocationReceipt(unittest.TestCase):
    def test_receipt_temporary_name_is_unique_per_run(self):
        with tempfile.TemporaryDirectory() as root:
            receipt = pathlib.Path(root) / "receipt.json"
            renames = []
            real_replace = os.replace

            def record(src, dst):
                renames.append(src)
                return real_replace(src, dst)

            for run_id in ("11111111-aaaa", "22222222-bbbb"):
                with mock.patch.dict(os.environ, {"OMICSTAT_RUN_STATE_PATH": str(receipt)}), \
                        mock.patch.object(server, "_entry_path", return_value="entry"), \
                        mock.patch.object(server, "_to_argv", return_value=[]), \
                        mock.patch.object(server, "_build_cmd", return_value=["engine"]), \
                        mock.patch.object(server, "_allocate_run_directory", return_value=(run_id, root, root)), \
                        mock.patch.object(server.os, "replace", side_effect=record), \
                        mock.patch.object(server, "_exec", side_effect=RuntimeError("engine starts")):
                    with self.assertRaisesRegex(RuntimeError, "engine starts"):
                        server.omicstat_run("x", {})
            self.assertEqual([str(receipt) + ".11111111-aaaa.tmp", str(receipt) + ".22222222-bbbb.tmp"], renames)


class Execution(unittest.TestCase):
    def test_cancellation_stops_the_engine(self):
        cancel = threading.Event()
        threading.Timer(0.3, cancel.set).start()
        started = time.monotonic()
        with self.assertRaises(runner.Cancelled):
            runner.run_process([sys.executable, "-c", "import time; time.sleep(30)"], str(HERE), 60,
                               dict(os.environ), cancel=cancel)
        self.assertLess(time.monotonic() - started, 5)
        self.assertEqual(0, runner.active_count())

    def test_cancellation_reaches_a_worker_thread_through_the_context(self):
        cancel = threading.Event()
        token = runner.CANCEL.set(cancel)
        try:
            context = contextvars.copy_context()
        finally:
            runner.CANCEL.reset(token)
        threading.Timer(0.3, cancel.set).start()
        with self.assertRaises(runner.Cancelled):
            context.run(runner.run_process, [sys.executable, "-c", "import time; time.sleep(30)"],
                        str(HERE), 60, dict(os.environ))

    def test_host_only_variables_never_reach_the_engine(self):
        env = dict(os.environ, OMICSTAT_RUN_STATE_PATH="/tmp/receipt.json")
        rc, out, _err, _dur, _to = runner.run_process(
            [sys.executable, "-c", "import os; print(sorted(k for k in os.environ if k.startswith(\"OMICSTAT_\")))"],
            str(HERE), 30, env)
        self.assertEqual(0, rc)
        self.assertNotIn("OMICSTAT_RUN_STATE_PATH", out)
        self.assertIn("OMICSTAT_CIDFILE", out)

    def test_direct_docker_run_gets_init_and_a_cidfile(self):
        fake = [sys.executable, "-c", "import sys; print(sys.argv[1:])"]
        with mock.patch.object(runner, "docker_cmd", return_value=fake):
            _rc, out, _err, _dur, _to = runner.run_process(fake + ["run", "--rm", "image"], str(HERE), 30,
                                                           dict(os.environ))
        self.assertIn("'run', '--init', '--cidfile'", out)

    def test_budget_bounds_post_run_probes(self):
        budget = runner.Budget(0.2)
        self.assertLessEqual(budget.cap(60), 1)
        time.sleep(0.25)
        self.assertTrue(budget.exhausted())
        self.assertEqual(1, budget.cap(60))


@unittest.skipIf(os.name == "nt", "POSIX router")
class ContainerRouter(unittest.TestCase):
    def test_router_mounts_read_only_and_keeps_host_variables(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = os.path.realpath(tmp)
            fake_bin, work, runs = (os.path.join(tmp, d) for d in ("bin", "work", "runs"))
            for d in (fake_bin, work, runs):
                os.makedirs(d)
            record = os.path.join(tmp, "argv.txt")
            docker = os.path.join(fake_bin, "docker")
            with open(docker, "w", encoding="utf-8") as fh:
                fh.write("#!/bin/sh\nfor a in \"$@\"; do printf \"%s\\n\" \"$a\"; done > " + record + "\n")
            os.chmod(docker, os.stat(docker).st_mode | stat.S_IEXEC)
            env = dict(os.environ, PATH=fake_bin + os.pathsep + os.environ["PATH"],
                       OMICSTAT_RUN_STATE_PATH="/x/receipt.json", OMICSTAT_CIDFILE=os.path.join(tmp, "cid"),
                       OMICSTAT_RO_MOUNTS=runs, OMICSTAT_RUN_ID="abc", TMPDIR=work)
            env.pop("OMICSTAT_R_NATIVE", None)
            subprocess.run(["bash", str(SUITE / "bin/omicstat-r-route.sh"), "Rscript", "x.R"], cwd=work, env=env,
                           check=True, stdin=subprocess.DEVNULL)
            with open(record, encoding="utf-8") as fh:
                argv = fh.read().split("\n")
        self.assertIn("--init", argv)
        self.assertEqual(os.path.join(tmp, "cid"), argv[argv.index("--cidfile") + 1])
        self.assertIn("%s:/omicstat:ro" % os.path.realpath(SUITE), argv)
        self.assertIn("%s:%s:ro" % (runs, runs), argv)
        self.assertIn("OMICSTAT_RUN_ID", argv)
        for host_only in ("OMICSTAT_RUN_STATE_PATH", "OMICSTAT_CIDFILE", "OMICSTAT_RO_MOUNTS"):
            self.assertNotIn(host_only, argv)


class BoundedReads(unittest.TestCase):
    def test_read_never_loads_a_whole_large_text_file(self):
        with tempfile.TemporaryDirectory() as outdir:
            path = os.path.join(outdir, "big.csv")
            with open(path, "w", encoding="utf-8") as fh:
                fh.write("a,b\n" + "1,2\n" * 200000)
            with mock.patch.object(server.io, "open", wraps=server.io.open) as opened:
                text = server.omicstat_read(path)
            self.assertIn("[TRUNCATED at %d characters" % server.READ_LIMIT, text)
            self.assertLess(len(text), server.READ_LIMIT + 200)
            self.assertEqual(1, opened.call_count)

    def test_effect_scan_reads_headers_and_a_bounded_sample(self):
        with tempfile.TemporaryDirectory() as outdir:
            os.makedirs(os.path.join(outdir, "tables"))
            with open(os.path.join(outdir, "tables", "ft.csv"), "w", encoding="utf-8") as fh:
                fh.write("feature_id,contrast,log2fc,pvalue,padj\n")
                for i in range(50000):
                    fh.write("G%d,a,0.1,0.5,NA\n" % i)
            rows, sources, kind = server._scan_effect_tables(outdir)
            self.assertEqual(("feature-table", ["tables/ft.csv"]), (kind, sources))
            self.assertEqual(20, len(rows))
            flags = server._degenerate_features(outdir, sources)
            self.assertIn("padj is NA for all 50000 features", flags[0]["issue"])


class Store(unittest.TestCase):
    def test_wal_store_and_legacy_json_import(self):
        with tempfile.TemporaryDirectory() as root:
            store = RunStore(root)
            with store.transaction() as conn:
                self.assertEqual("wal", conn.execute("PRAGMA journal_mode").fetchone()[0])
            legacy = {"schema_version": "omicstat.run-registry.v1", "run_id": "r1", "module": "m",
                      "outdir": "/x/r1", "manifest_path": "/x/r1/provenance/publication_manifest.json",
                      "status": "needs_input", "manifest_digest": "a" * 64, "engine_anchor_digest": "b" * 64,
                      "updated_at": "2026-12-07T00:00:00Z"}
            with open(os.path.join(root, "r1.json"), "w", encoding="utf-8") as fh:
                json.dump(legacy, fh)
            record = store.get("r1")
            self.assertEqual("a" * 64, record["manifest_digest"])
            self.assertEqual("a" * 64, record["initial_manifest_digest"])
            with sqlite3.connect(store.path) as conn:
                self.assertEqual(1, conn.execute("SELECT COUNT(*) FROM runs").fetchone()[0])
            manifest = {"run_id": "r1", "engine_anchor_digest": "c" * 64}
            with store.transaction() as conn, self.assertRaisesRegex(ValueError, "baseline conflict"):
                store.check_cas(conn, manifest, "a" * 64)
            manifest["engine_anchor_digest"] = "b" * 64
            with store.transaction() as conn, self.assertRaisesRegex(ValueError, "verified previous manifest digest"):
                store.check_cas(conn, manifest, "0" * 64)


    def test_legacy_writer_confirmed_by_disk_reimports(self):
        with tempfile.TemporaryDirectory() as root:
            store = RunStore(root)
            outdir = os.path.join(root, "r2")
            mpath = os.path.join(outdir, "provenance", "publication_manifest.json")
            os.makedirs(os.path.dirname(mpath))
            write = lambda doc: pathlib.Path(mpath).write_text(json.dumps(doc), encoding="utf-8")
            sha = lambda: hashlib.sha256(pathlib.Path(mpath).read_bytes()).hexdigest()
            base = {"schema_version": "omicstat.run-registry.v1", "run_id": "r2", "module": "m", "outdir": outdir,
                    "manifest_path": mpath, "status": "needs_input", "engine_anchor_digest": "b" * 64,
                    "updated_at": "2026-12-07T00:00:00Z"}
            write({"run_id": "r2", "status": "needs_input", "outputs": []})
            first = sha()
            with store.transaction() as conn:
                store.save(conn, dict(base, manifest_digest=first, initial_manifest_digest=first), {"outputs": []})
            legacy = os.path.join(root, "r2.json")
            # a v1 writer commits a new manifest and only its JSON record
            write({"run_id": "r2", "status": "ready_for_manuscript_integration",
                   "outputs": [{"path": "tables/t.csv", "sha256": "d" * 64, "bytes": 3, "category": "table"}]})
            second = sha()
            pathlib.Path(legacy).write_text(json.dumps(dict(base, manifest_digest=second, status="ready_for_manuscript_integration")))
            record = store.get("r2")
            self.assertEqual((second, first, "ready_for_manuscript_integration"),
                             (record["manifest_digest"], record["initial_manifest_digest"], record["status"]))
            with sqlite3.connect(store.path) as conn:
                self.assertEqual([("tables/t.csv",)], conn.execute("SELECT path FROM run_artifacts WHERE run_id = 'r2'").fetchall())
            with store.transaction() as conn:  # the CAS now accepts the disk-verified digest
                self.assertEqual(second, store.check_cas(conn, {"run_id": "r2", "engine_anchor_digest": "b" * 64}, second)["manifest_digest"])
            # a JSON digest the disk does not confirm, or a changed anchor, is ignored
            pathlib.Path(legacy).write_text(json.dumps(dict(base, manifest_digest="e" * 64)))
            self.assertEqual(second, store.get("r2")["manifest_digest"])
            write({"run_id": "r2", "status": "needs_input", "outputs": []})
            pathlib.Path(legacy).write_text(json.dumps(dict(base, manifest_digest=sha(), engine_anchor_digest="c" * 64)))
            self.assertEqual(second, store.get("r2")["manifest_digest"])


class Seal(unittest.TestCase):
    def fixture(self, root):
        files = {"skills/x-test/scripts/run_x_test.R": "cat(1)\n",
                 "skills/x-test/scripts/calls_registry.json": "{}\n",
                 "skills/x-test/tests/golden_manifest.csv": "# fixture\n",
                 "skills/x-test/SKILL.md": "---\nname: x-test\n---\n",
                 "skills/_shared/scripts/kit.R": "x <- 1\n"}
        for rel, text in files.items():
            (root / rel).parent.mkdir(parents=True, exist_ok=True)
            (root / rel).write_text(text)
        digest = {rel: hashlib.sha256((root / rel).read_bytes()).hexdigest() for rel in files}
        from module_seal import shared_runtime_fingerprint
        lock = {"schema": "omicstat.module_lock.v2", "module": "x-test", "image_digest": "sha256:" + "1" * 64,
                "code_hashes": {k: v for k, v in digest.items() if "SKILL" not in k and "_shared" not in k},
                "doc_hashes": {"skills/x-test/SKILL.md": digest["skills/x-test/SKILL.md"]},
                "shared_runtime": shared_runtime_fingerprint(root, "R"), "environment": {"r": "4.6.1"}}
        (root / "skills/x-test/module_lock.json").write_text(json.dumps(lock))

    def test_prose_drift_is_advisory_and_code_drift_blocks(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            self.fixture(root)
            self.assertTrue(verify_module_seal(root, "x-test")["ok"])
            (root / "skills/x-test/SKILL.md").write_text("rewritten calling card\n")
            result = verify_module_seal(root, "x-test")
            self.assertTrue(result["ok"])
            self.assertEqual(["changed bound file: skills/x-test/SKILL.md"], result["doc_drift"])
            (root / "skills/_shared/scripts/kit.R").write_text("x <- 2\n")
            result = verify_module_seal(root, "x-test")
            self.assertFalse(result["ok"])
            self.assertIn("shared runtime changed", result["problems"][0])

    def test_runtime_identity_is_checked_when_supplied(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            self.fixture(root)
            sealed = {"engine": "container", "image_id": "sha256:" + "1" * 64}
            self.assertTrue(verify_module_seal(root, "x-test", runtime=sealed)["ok"])
            other = dict(sealed, image_id="sha256:" + "2" * 64)
            self.assertFalse(verify_module_seal(root, "x-test", runtime=other)["ok"])
            native = {"engine": "native", "r": "R version 4.5.0 (2025-04-11)"}
            self.assertFalse(verify_module_seal(root, "x-test", runtime=native)["ok"])

    def test_repository_locks_are_v2_and_verify(self):
        for path in sorted((SUITE / "skills").glob("*/module_lock.json")):
            with self.subTest(module=path.parent.name):
                self.assertEqual("omicstat.module_lock.v2", json.loads(path.read_text())["schema"])
                self.assertTrue(verify_module_seal(SUITE, path.parent.name)["ok"])


class OmicsContract(unittest.TestCase):
    CONTRACT = {"schema_version": "omicstat.study-contract.v1", "design_formula": "~ batch + condition",
                "biological_unit": "mouse", "covariates": ["batch"],
                "contrast": {"variable": "condition", "target": "treated", "reference": "control",
                             "measure": "log2 fold change"},
                "multiple_testing": {"method": "Benjamini-Hochberg", "threshold": "padj < 0.05"},
                "outcomes": [{"name": "Mus musculus genes, GENCODE vM33"}],
                "missing_data": "genes with fewer than 10 counts removed", "analysis_sets": ["all libraries"]}

    def test_omics_profile_needs_no_clinical_timepoint(self):
        normalized, errors = publication.normalize_study_contract(self.CONTRACT)
        self.assertEqual([], errors)
        self.assertEqual("condition: treated vs control", normalized["estimand"]["target"])
        self.assertEqual([{"identity": "Mus musculus genes, GENCODE vM33"}],
                         normalized["semantic_declarations"]["outcomes"])

    def test_contrast_and_covariates_must_be_formula_terms(self):
        bad = dict(self.CONTRACT, covariates=["sex"],
                   contrast=dict(self.CONTRACT["contrast"], variable="genotype"))
        errors = publication.normalize_study_contract(bad)[1]
        self.assertTrue(any("/contrast/variable" in e for e in errors), errors)
        self.assertTrue(any("/covariates/0" in e for e in errors), errors)


class Lifecycle(unittest.TestCase):
    def test_idle_exit_only_without_requests_or_engines(self):
        busy = [0]
        life = lifecycle.Lifecycle(lambda: 0, lambda: busy[0], idle_timeout=1)
        time.sleep(1.05)
        self.assertIn("idle", life.check())
        with life.request():
            self.assertIsNone(life.check())
        life.touch()
        busy[0] = 1
        time.sleep(1.05)
        self.assertIsNone(life.check())

    def test_idle_timeout_setting(self):
        self.assertEqual(lifecycle.DEFAULT_IDLE_TIMEOUT_S, lifecycle.idle_timeout_s(None) if
                         "OMICSTAT_MCP_IDLE_TIMEOUT_S" not in os.environ else lifecycle.DEFAULT_IDLE_TIMEOUT_S)
        self.assertEqual(0, lifecycle.idle_timeout_s("0"))
        with self.assertRaises(ValueError):
            lifecycle.idle_timeout_s("-1")

    def test_server_exits_when_stdin_closes(self):
        with tempfile.TemporaryDirectory() as runs:
            env = dict(os.environ, OMICSTAT_RUNS_ROOT=runs)
            started = time.monotonic()
            proc = subprocess.run([sys.executable, str(HERE / "server.py")], stdin=subprocess.DEVNULL,
                                  capture_output=True, text=True, timeout=60, env=env)
        self.assertEqual(0, proc.returncode, proc.stderr[-500:])
        self.assertIn("stdio protocol loop ended", proc.stderr)
        self.assertLess(time.monotonic() - started, 30)


class Registry(unittest.TestCase):
    def test_registry_is_compiled_from_module_json(self):
        built = spec.build_registry(spec.module_records(SUITE), SUITE)
        self.assertEqual(built, spec.load_registry(SUITE / spec.REGISTRY_REL))
        self.assertEqual(spec.module_entries(built), server._modules())

    def test_pipelines_reference_installed_modules(self):
        registry = spec.load_registry(SUITE / spec.REGISTRY_REL)
        errors, _warnings = spec.validate_pipelines(spec.load_pipelines(SUITE / spec.PIPELINES_REL), registry)
        self.assertEqual([], errors)

    def test_pipeline_candidates_are_declared_and_not_installed(self):
        registry = {"modules": [{"name": "a-b", "handoff": {"inputs": [], "outputs": []}}]}
        doc = {"candidate_modules": {"c-d": {"status": "candidate"}},
               "pipelines": [{"id": "P", "steps": [{"stage": "s", "candidates": ["c-d"]}], "edges": []}]}
        self.assertEqual(([], []), spec.validate_pipelines(doc, registry))
        doc["pipelines"][0]["steps"][0]["candidates"] = ["x-y"]
        self.assertIn("not declared in candidate_modules", spec.validate_pipelines(doc, registry)[0][0])
        doc["candidate_modules"] = {"a-b": {}}
        self.assertIn("candidate module a-b is installed; list it under alternatives",
                      spec.validate_pipelines(doc, registry)[0])

    def test_default_lane_image_is_never_redeclared(self):
        defaults = spec.default_images(SUITE)
        for record in spec.module_records(SUITE):
            self.assertNotEqual(defaults.get(record["lane"]), record.get("lane_image"), record["name"])


if __name__ == "__main__":
    unittest.main()
