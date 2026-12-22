#!/usr/bin/env python3
"""Argument-construction tests for mcp/linux_runner.py (Docker is never started)."""

import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import linux_runner


class LinuxRunnerBuildTests(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        base = Path(self._tmp.name).resolve()
        self.suite = base / "suite"
        self.read_a = base / "data_a"
        self.read_b = base / "data_b"
        self.runs = base / "runs"
        self.elsewhere = base / "elsewhere"
        for path in (self.suite / "skills", self.read_a, self.read_b, self.runs, self.elsewhere):
            path.mkdir(parents=True)
        (self.suite / "skills" / "run_x.R").write_text("# stub\n")
        self.leaf = self.runs / "leaf-1"
        self.leaf.mkdir()
        env = {
            "MEDSTAT_SUITE_ROOT": str(self.suite),
            "MEDSTAT_LINUX_READ_ROOTS": os.pathsep.join([str(self.read_a), str(self.read_b)]),
            "MEDSTAT_RUNS_ROOT": str(self.runs),
            "MEDSTAT_LINUX_IMAGE": "sha256:" + "ab" * 32,
            "MEDSTAT_LINUX_LABEL_PREFIX": "unit.test",
        }
        patcher = mock.patch.dict(os.environ, env)
        patcher.start()
        self.addCleanup(patcher.stop)
        self.script = str(self.suite / "skills" / "run_x.R")

    def argv(self, **extra):
        out = ["--data", str(self.read_a / "d.csv"), "--outdir", str(self.leaf)]
        return out + [item for pair in extra.items() for item in pair]

    def test_security_flags_and_mounts(self):
        cmd = linux_runner.build(self.script, self.argv(), "c1")
        joined = " ".join(cmd)
        for token in ("--network none", "--read-only", "--cap-drop ALL",
                      "no-new-privileges", "--pids-limit 256", "--memory 4g",
                      "--cpus 2", "--tmpfs /tmp:rw,nosuid,nodev"):
            self.assertIn(token, joined)
        self.assertIn("--rm", cmd)
        self.assertIn("unit.test=medstat", cmd)
        mounts = [cmd[i + 1] for i, item in enumerate(cmd) if item == "-v"]
        self.assertIn("%s:%s:ro" % (self.suite, self.suite), mounts)
        self.assertIn("%s:%s:ro" % (self.read_a, self.read_a), mounts)
        self.assertIn("%s:%s:ro" % (self.read_b, self.read_b), mounts)
        # Exactly one read-write mount: the pre-existing output leaf.
        rw = [m for m in mounts if m.endswith(":rw")]
        self.assertEqual(["%s:%s:rw" % (self.leaf, self.leaf)], rw)
        # The runs root is outside the read roots here, so it is mounted read-only.
        self.assertIn("%s:%s:ro" % (self.runs, self.runs), mounts)
        self.assertEqual(str(self.leaf), cmd[cmd.index("-w") + 1])
        tail = cmd[cmd.index("sha256:" + "ab" * 32):]
        self.assertEqual(["sha256:" + "ab" * 32, "Rscript", self.script], tail[:3])

    def test_defaults_without_environment(self):
        for key in ("MEDSTAT_LINUX_READ_ROOTS", "MEDSTAT_RUNS_ROOT", "MEDSTAT_LINUX_IMAGE",
                    "MEDSTAT_SUITE_ROOT"):
            os.environ.pop(key, None)
        self.assertEqual(linux_runner.DEFAULT_IMAGE, linux_runner.image())
        self.assertEqual([Path(linux_runner.DEFAULT_READ_ROOT).absolute()], linux_runner.read_roots())
        self.assertEqual(Path(linux_runner.DEFAULT_READ_ROOT).absolute() / "medstat_runs",
                         linux_runner.runs_root())
        self.assertEqual(Path(linux_runner.__file__).resolve().parents[1], linux_runner.suite_root())

    def test_eval_mode_has_no_output_mount(self):
        cmd = linux_runner.build("-e", ["cat('x')"], "c2")
        mounts = [cmd[i + 1] for i, item in enumerate(cmd) if item == "-v"]
        self.assertFalse([m for m in mounts if m.endswith(":rw")])
        self.assertNotIn("-w", cmd)
        self.assertEqual(["Rscript", "-e", "cat('x')"], cmd[-3:])

    def test_script_outside_suite_is_refused(self):
        outside = self.elsewhere / "run.R"
        outside.write_text("# stub\n")
        with self.assertRaises(ValueError):
            linux_runner.build(str(outside), self.argv(), "c3")

    def test_outdir_must_be_an_existing_leaf_under_the_runs_root(self):
        with self.assertRaises(ValueError):
            linux_runner.build(self.script, ["--outdir", str(self.elsewhere)], "c4")
        with self.assertRaises(ValueError):
            linux_runner.build(self.script, ["--outdir", str(self.runs / "does-not-exist")], "c5")
        with self.assertRaises(ValueError):
            linux_runner.build(self.script, ["--outdir", str(self.runs / ".." / "elsewhere")], "c6")

    def test_absolute_input_outside_roots_is_refused_including_list_items(self):
        with self.assertRaises(ValueError):
            linux_runner.build(self.script, self.argv() + ["--other", "/etc/passwd"], "c7")
        with self.assertRaises(ValueError):
            linux_runner.build(self.script, self.argv() + ["--files", str(self.read_a / "a.csv") + ",/etc/shadow"], "c8")
        # A value that merely contains a slash but is not absolute is not a path here.
        cmd = linux_runner.build(self.script, self.argv() + ["--label", "mg/dL"], "c9")
        self.assertIn("mg/dL", cmd)
        # Inputs under either read root, the suite, or the runs root are accepted.
        ok = [str(self.read_b / "b.csv"), str(self.suite / "skills" / "x.yml"), str(self.leaf / "t.csv")]
        for value in ok:
            linux_runner.build(self.script, self.argv() + ["--in", value], "c10")

    @unittest.skipUnless(hasattr(os, "symlink"), "symlink not available")
    def test_symlinked_outdir_is_refused(self):
        link = self.runs / "link-leaf"
        try:
            os.symlink(str(self.leaf), str(link), target_is_directory=True)
        except (OSError, NotImplementedError):
            self.skipTest("symlink creation not permitted")
        with self.assertRaises(ValueError):
            linux_runner.build(self.script, ["--outdir", str(link)], "c11")


class ServerRouteTests(unittest.TestCase):
    """server._build_cmd sends the container engine to the Linux adapter on a POSIX host only."""

    def setUp(self):
        try:
            import server
        except ImportError:                       # the MCP SDK is not installed on this interpreter
            self.skipTest("server.py cannot be imported here")
        self.server = server

    def test_posix_container_route_uses_the_adapter(self):
        class PosixOs:
            name = "posix"
            path = os.path
        with mock.patch.object(self.server, "os", PosixOs()):
            cmd = self.server._build_cmd("/suite/skills/m/scripts/run_m.R", ["--data", "/d/x.csv"], "container")
        self.assertEqual([sys.executable, os.path.join(self.server.SUITE, "mcp", "linux_runner.py"),
                          "/suite/skills/m/scripts/run_m.R", "--data", "/d/x.csv"], cmd)

    @unittest.skipUnless(os.name == "nt", "Windows routes")
    def test_windows_routes_are_unchanged(self):
        container = self.server._build_cmd("x.R", ["--a"], "container")
        self.assertIn("-File", container)
        self.assertTrue(container[-2:] == ["x.R", "--a"])
        self.assertNotIn("linux_runner.py", " ".join(container))


class PosixOs:
    """os shim: server.py consults os.name; paths and environ stay real."""
    name = "posix"
    path = os.path
    environ = os.environ


class SharedRootTests(unittest.TestCase):
    """Review fix R6: one POSIX root configuration for allocation, argument guards and mounts."""

    def setUp(self):
        try:
            import server
        except ImportError:
            self.skipTest("server.py cannot be imported here")
        self.server = server
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        base = Path(self._tmp.name).resolve()
        self.suite = Path(linux_runner.__file__).resolve().parents[1]
        self.read_root = base / "custom_read"
        self.read_root.mkdir()
        self.default_runs = self.read_root / "medstat_runs"
        self.default_runs.mkdir()
        env = {"MEDSTAT_LINUX_READ_ROOTS": str(self.read_root), "MEDSTAT_LINUX_IMAGE": "sha256:" + "cd" * 32}
        patcher = mock.patch.dict(os.environ, env)
        patcher.start()
        self.addCleanup(patcher.stop)
        for key in ("MEDSTAT_RUNS_ROOT", "MEDSTAT_SUITE_ROOT"):
            os.environ.pop(key, None)

    def test_unset_runs_root_defaults_under_the_first_read_root_for_runner_and_server(self):
        self.assertEqual(self.default_runs, linux_runner.runs_root())
        with mock.patch.object(self.server, "os", PosixOs()):
            self.assertEqual(str(self.default_runs), self.server._default_runs_root())

    def test_command_is_built_for_the_servers_default_outdir_with_runs_root_unset(self):
        leaf = self.default_runs / "sample-size" / "uuid-1"
        leaf.mkdir(parents=True)
        script = str(self.suite / "skills" / "sample-size" / "scripts" / "run_samplesize.R")
        cmd = linux_runner.build(script, ["--data", str(self.read_root / "d.csv"), "--outdir", str(leaf)], "c1")
        mounts = [cmd[i + 1] for i, item in enumerate(cmd) if item == "-v"]
        self.assertIn("%s:%s:ro" % (self.read_root, self.read_root), mounts)
        self.assertIn("%s:%s:rw" % (leaf, leaf), mounts)
        self.assertEqual("sha256:" + "cd" * 32, cmd[cmd.index("sha256:" + "cd" * 32)])

    def test_allowed_roots_include_every_linux_read_root_on_posix_only(self):
        with mock.patch.object(self.server, "os", PosixOs()):
            roots = self.server._build_allowed_roots()
        self.assertIn(str(self.read_root), roots)
        if os.name == "nt":
            self.assertNotIn(str(self.read_root), self.server._build_allowed_roots())

    def test_preflight_accepts_a_consistent_configuration(self):
        with mock.patch.object(self.server, "os", PosixOs()), \
                mock.patch.object(self.server, "RUNS_ROOT", str(self.default_runs)), \
                mock.patch.object(self.server, "SUITE", str(self.suite)):
            self.server._linux_preflight("container", str(self.default_runs / "m"),
                                         ["--data", str(self.read_root / "d.csv")])
            self.server._linux_preflight("native")                         # not the container route: ignored

    def test_preflight_refuses_inconsistent_roots_parents_and_inputs(self):
        other = Path(self._tmp.name).resolve() / "elsewhere"
        other.mkdir()
        with mock.patch.object(self.server, "os", PosixOs()), \
                mock.patch.object(self.server, "SUITE", str(self.suite)):
            with mock.patch.object(self.server, "RUNS_ROOT", str(other)):          # server and runner disagree
                with self.assertRaises(ValueError) as ctx:
                    self.server._linux_preflight("container", str(other / "m"))
                self.assertIn("MS_LINUX_CONFIG", str(ctx.exception))
            with mock.patch.object(self.server, "RUNS_ROOT", str(self.default_runs)):
                with self.assertRaises(ValueError):                                # parent outside the runs root
                    self.server._linux_preflight("container", str(other / "m"))
                with self.assertRaises(ValueError):                                # input outside suite/read roots/runs
                    self.server._linux_preflight("container", str(self.default_runs / "m"), ["--data", "/etc/passwd"])
        os.environ["MEDSTAT_LINUX_READ_ROOTS"] = str(other / "missing")
        with mock.patch.object(self.server, "os", PosixOs()):
            self.assertTrue(any("not a directory" in e for e in linux_runner.config_errors(
                str(linux_runner.runs_root()), str(self.suite))))

    def test_an_inconsistent_configuration_is_refused_before_a_run_leaf_is_allocated(self):
        other = Path(self._tmp.name).resolve() / "elsewhere2"
        other.mkdir()
        allocated = []

        def allocate(*args, **kwargs):
            allocated.append(args)
            raise AssertionError("a run leaf must not be allocated")
        with mock.patch.object(self.server, "os", PosixOs()), \
                mock.patch.object(self.server, "RUNS_ROOT", str(other)), \
                mock.patch.object(self.server, "SUITE", str(self.suite)), \
                mock.patch.object(self.server, "_to_argv", lambda *a, **k: []), \
                mock.patch.object(self.server, "_allocate_run_directory", allocate):
            with self.assertRaises(ValueError) as ctx:
                self.server._execute_run("sample-size", {"design": "prop_2sample"}, "container", None)
        self.assertIn("MS_LINUX_CONFIG", str(ctx.exception))
        self.assertEqual([], allocated)


if __name__ == "__main__":
    unittest.main(verbosity=2)
