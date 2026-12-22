#!/usr/bin/env python3
"""Focused tests for medstat publication contracts and MCP envelope logic."""

import csv
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from contextlib import contextmanager
from unittest import mock

import publication
import server


NATIVE_RSCRIPT = r"C:\Program Files\R\R-4.6.0\bin\Rscript.exe"


def valid_contract():
    return {
        "schema_version": publication.STUDY_CONTRACT_VERSION,
        "study_design": "parallel randomized trial",
        "analysis_population": {"description": "All randomized participants"},
        "estimand": {"summary_measure": "risk ratio", "timepoint": "30 days"},
        "exposure_or_intervention": {"name": "Treatment"},
        "comparator": {"name": "Control"},
        "outcomes": [{"name": "Primary outcome", "timepoint": "30 days"}],
        "covariates": [],
        "missing_data": {"strategy": "complete outcome ascertainment"},
        "multiplicity": {"strategy": "single primary outcome"},
        "analysis_sets": [{"name": "intention-to-treat"}],
        "semantic_declarations": {
            "study_design": {"design_type": "parallel randomized trial"},
            "population": {"definition": "all randomized participants"},
            "estimand": {"measure": "risk ratio", "target": "30-day primary outcome"},
            "exposure": {"variable_or_intervention": "Treatment"},
            "comparator": {"definition": "Control"},
            "outcomes": [{"identity": "Primary outcome", "timing": "30 days"}],
            "missing_data": {"strategy": "complete outcome ascertainment"},
            "multiplicity": {"strategy": "single primary outcome"},
        },
    }


def base_manifest(outdir, run_id="11111111-1111-4111-8111-111111111111"):
    return {
        "run_id": run_id,
        "module": "sample-size",
        "engine": "native",
        "exit_code": 0,
        "duration_s": 0.1,
        "outdir": outdir,
        "requested_outdir": None,
        "command": "Rscript run_samplesize.R",
        "command_argv": ["Rscript", "run_samplesize.R"],
        "artifact_count": 1,
        "engine_artifact_count": 1,
        "artifacts": {},
        "qc_triggered": [],
        "engine_warnings": [],
        "effect_table": [],
        "effect_table_sources": [],
        "effect_table_schema": "none",
        "degenerate_estimates": [],
        "results_summary": {},
        "stderr_tail": "",
        "stdout_tail": "",
        "timed_out": False,
        "request": {
            "module": "sample-size", "engine": "native", "args": {},
            "study_contract": valid_contract(),
        },
    }


def complete_versions(repository):
    entry = server._entry_path("sample-size")
    return {
        "python": "test", "mcp": "test", "r": "test",
        "execution_engine": "native",
        "python_packages": {"mcp": "test"},
        "r_session_info": "R version test",
        "r_packages": {"base": "test"},
        "repository": repository,
        "module_entry_script": {
            "path": os.path.relpath(entry, server.SUITE).replace("\\", "/"),
            "sha256": publication.sha256_file(entry),
        },
        "container_image_id": None,
        "effect_validator_sha256": publication.sha256_file(server.EFFECT_VALIDATOR),
        "publication_module_rules_sha256": publication.sha256_file(
            os.path.join(server.SKILLS_DIR, "_shared", "publication", "module_rules_v1.json")),
        "publication_universal_rules_sha256": publication.sha256_file(
            os.path.join(server.SKILLS_DIR, "_shared", "publication", "universal_rules_v1.json")),
        "publication_finalizer_sha256": publication.sha256_file(publication.__file__),
    }


def seed_reader_content(outdir):
    """Synthetic reader artifact for tests whose target is the ready transaction."""
    from pathlib import Path
    import content_gate, content_producer
    root=Path(outdir);(root/'tables').mkdir(exist_ok=True);(root/'qc').mkdir(exist_ok=True)
    source=root/'tables/content_fixture.csv'
    source.write_text('n,power\n1200,0.8\n')
    (root/'tables/content_fixture.md').write_text('placeholder\n')
    capture={'module':'sample-size','prefix':'content_fixture','labels_supplied':True,
      'var_meta':{'outcome':{'label':'Outcome','unit':'','scale':1}},'required_variables':['outcome'],
      'model_description':'Sample-size calculation','model_levels_verified':True,'model_levels':{},
      'table_description':'Required sample size','confidence_level':.95,'plots':[]}
    evidence=content_producer.produce(root,capture)
    assert content_gate.evaluate_run(root,'sample-size')['status']=='pass'


class SharedRecordTests(unittest.TestCase):
    def _write_csv(self, root, rel, fields, rows):
        path = os.path.join(root, *rel.split("/"))
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)

    def test_pub_u_001_case_flow_match(self):
        with tempfile.TemporaryDirectory() as out:
            self._write_csv(out, "tables/x_case_flow.csv",
                            ["analysis_id", "stage", "n_remaining"],
                            [{"analysis_id": "a", "stage": "analysed", "n_remaining": 8}])
            self._write_csv(out, "tables/x_effect_table.csv", ["analysis_id", "term", "n"],
                            [{"analysis_id": "a", "term": "x", "n": 8}])
            result = publication._case_flow_check(out, ["tables/x_effect_table.csv"])
            self.assertEqual(result, {"status": "checked", "mismatches": []})

    def test_pub_u_001_case_flow_mismatch(self):
        with tempfile.TemporaryDirectory() as out:
            self._write_csv(out, "tables/x_case_flow.csv",
                            ["analysis_id", "stage", "n_remaining"],
                            [{"analysis_id": "a", "stage": "analysed", "n_remaining": 8}])
            self._write_csv(out, "tables/x_effect_table.csv", ["analysis_id", "term", "n_total"],
                            [{"analysis_id": "a", "term": "x", "n_total": 9}])
            self.assertEqual(len(publication._case_flow_check(out, ["tables/x_effect_table.csv"])["mismatches"]), 1)

    def test_pub_u_001_case_flow_absent(self):
        with tempfile.TemporaryDirectory() as out:
            self.assertEqual(publication._case_flow_check(out, [])["status"], "not_checked")

    def test_text_coverage_checked(self):
        with tempfile.TemporaryDirectory() as out:
            self._write_csv(out, "tables/x_effect_table.csv",
                            ["analysis_id", "term", "estimate", "p_value"],
                            [{"analysis_id": "a", "term": "x", "estimate": 1.5, "p_value": .02}])
            sources = [{"template_id": "x", "slot": name, "rendered": value,
                        "analysis_id": "a", "term": "x", "level": "", "stratum": "",
                        "field": field, "table": "tables/x_effect_table.csv"}
                       for name, value, field in [("one", "1.5", "estimate"),
                                                  ("two", "P = 0.020", "p_value"),
                                                  ("three", "wrong", "estimate")]]
            self._write_csv(out, "report/x_text_provenance.csv", list(sources[0]), sources)
            coverage = publication._text_coverage(out, ["tables/x_effect_table.csv"])
            self.assertEqual(coverage["coverage_share"], .667)
            self.assertEqual(len(coverage["mismatches"]), 1)

    def test_engine_conditions_file_preferred(self):
        with tempfile.TemporaryDirectory() as out:
            self._write_csv(out, "qc/x_conditions.csv",
                            ["seq", "time_utc", "module", "step_id", "analysis_id",
                             "condition_class", "ms_code", "message", "call"],
                            [{"seq": 1, "time_utc": "", "module": "x", "step_id": "fit",
                              "analysis_id": "a", "condition_class": "warning", "ms_code": "MS_X",
                              "message": "MS_X: warning", "call": "fit()"}])
            self.assertEqual(server._engine_conditions(out)[0]["ms_code"], "MS_X")


def observed_repository_versions():
    """Build a release-ready fixture from the current trust-boundary state."""
    entry = os.path.relpath(server._entry_path("sample-size"), server.SUITE).replace("\\", "/")
    commit, dirty, identity = publication._observed_repository_state(entry)
    if commit is None or dirty is None:
        raise RuntimeError("test repository state is unavailable")
    return {
        "commit": commit,
        "dirty": dirty,
        "worktree_identity": identity if dirty else None,
    }


@contextmanager
def temporary_directory_with_windows_cleanup():
    """Remove a deep test directory through the native filesystem boundary."""
    parent = tempfile.mkdtemp()
    directory = os.path.join(parent, "publication-native-boundary-" + "x" * 96)
    os.makedirs(publication._native_path(directory), exist_ok=True)
    try:
        yield directory
    finally:
        shutil.rmtree(publication._native_path(directory))
        os.rmdir(publication._native_path(parent))


class PublicationContractTests(unittest.TestCase):
    def test_native_path_uses_extended_windows_prefix_at_filesystem_boundary(self):
        probe = os.path.join(tempfile.gettempdir(), "x" * 240, "artifact.json")
        native = publication._native_path(probe)
        if os.name == "nt":
            self.assertTrue(native.startswith("\\\\?\\"))
        else:
            self.assertEqual(probe, native)

    def test_json_schemas_are_valid_draft_202012(self):
        if publication.jsonschema is None:
            self.skipTest("jsonschema is unavailable")
        for name in (
            "study_contract", "literature_evidence", "publication_review",
            "publication_manifest",
        ):
            publication.jsonschema.Draft202012Validator.check_schema(
                publication.load_schema(name)
            )

    def test_review_schema_allows_pass_check_status_and_new_schemas_are_valid(self):
        # WP-I0: the finalizer emits check_status "pass"; the schema must accept it.
        if publication.jsonschema is None:
            self.skipTest("jsonschema is unavailable")
        schema = publication.load_schema("publication_review")
        found = []

        def walk(node):
            if isinstance(node, dict):
                if "check_status" in node and isinstance(node["check_status"], dict):
                    found.append(node["check_status"].get("enum"))
                for value in node.values():
                    walk(value)
            elif isinstance(node, list):
                for value in node:
                    walk(value)
        walk(schema)
        self.assertTrue(found and all("pass" in enum for enum in found), found)
        for name in ("analysis_scheme", "llm_review"):
            publication.jsonschema.Draft202012Validator.check_schema(publication.load_schema(name))

    def test_study_contract_default_version_and_validation(self):
        contract = valid_contract()
        del contract["schema_version"]
        normalized, errors = publication.normalize_study_contract(contract)
        self.assertEqual([], errors)
        self.assertEqual(publication.STUDY_CONTRACT_VERSION, normalized["schema_version"])
        del contract["estimand"]
        _normalized, errors = publication.normalize_study_contract(contract)
        self.assertTrue(any("estimand" in item for item in errors))

    def test_study_contract_rejects_arbitrary_null_or_blank_object_values(self):
        for bad in (
            {"x": None}, {"foo": ""}, {"": "meaningful"}, {"x": False},
            {"x": []}, {"x": {}}, {"x": "   "},
        ):
            contract = valid_contract()
            contract["estimand"] = bad
            _normalized, errors = publication.normalize_study_contract(contract)
            self.assertTrue(errors, bad)

    def test_study_contract_rejects_deep_numeric_and_placeholder_escape_but_keeps_semantic_declarations(self):
        for placeholder in ({"x": {"y": [0]}}, {"x": {"y": [True]}},
                            {"x": {"y": [None]}}, {"description": "TBD"}):
            contract = valid_contract()
            for field in ("analysis_population", "estimand", "exposure_or_intervention",
                          "comparator", "missing_data", "multiplicity"):
                contract[field] = placeholder
            contract["outcomes"] = [{"name": placeholder, "timepoint": placeholder}]
            _normalized, errors = publication.normalize_study_contract(contract)
            self.assertTrue(errors, placeholder)
        contract = valid_contract()
        contract.update({
            "analysis_population": {"cohort_id": "UKB-2026-001", "minimum_age": 40},
            "estimand": {"definition": "intention-to-treat risk ratio", "horizon_days": 90},
            "exposure_or_intervention": {"variable": "trt_arm", "definition": "randomized treatment"},
            "comparator": {"variable": "control_arm", "definition": "usual care"},
            "covariates": [{"variable": "baseline_age", "definition": "age at randomization", "unit": "years"}],
            "outcomes": [{"name": "MACE", "definition": "cardiovascular death, MI, or stroke", "time_horizon": "90 days"}],
        })
        _normalized, errors = publication.normalize_study_contract(contract)
        self.assertEqual([], errors)

    def test_study_contract_requires_typed_semantics_and_rejects_additional_placeholder_variants(self):
        contract = valid_contract()
        contract.pop("semantic_declarations")
        contract["estimand"] = {"free_text": "a prose-only declaration"}
        _normalized, errors = publication.normalize_study_contract(contract)
        self.assertTrue(any("semantic_declarations" in item for item in errors), errors)
        # Probe each new whole-declaration phrase through nested, punctuation,
        # and case-normalized values.  A real sentence remains legitimate.
        for phrase in ("not stated", "not disclosed", "not documented", "not defined",
                       "to be decided", "T.B.A.", "pending", "not yet specified"):
            contract = valid_contract()
            contract["estimand"] = {"nested": {"description": phrase.upper() + "!!!"}}
            contract["semantic_declarations"]["estimand"] = {
                "measure": phrase, "target": "Risk at 30 days"}
            _normalized, errors = publication.normalize_study_contract(contract)
            self.assertTrue(errors, phrase)
        contract = valid_contract()
        contract["estimand"] = {"definition": "The protocol did not state one covariate, but estimates the 30-day risk ratio."}
        _normalized, errors = publication.normalize_study_contract(contract)
        self.assertEqual([], errors)

    def test_study_contract_rejects_whitespace_and_meaningless_outcome_identity_or_time(self):
        probes = [
            {"study_design": "   "},
            {"outcomes": [{"name": "   ", "timepoint": "30 days"}]},
            {"outcomes": [{"name": "Primary", "timepoint": "   "}]},
            {"outcomes": [{"name": {"x": False}, "timepoint": {"x": []}}]},
        ]
        for changes in probes:
            contract = valid_contract()
            contract.update(changes)
            _normalized, errors = publication.normalize_study_contract(contract)
            self.assertTrue(errors, changes)
        contract = valid_contract()
        contract["study_design"] = "  parallel randomized trial  "
        normalized, errors = publication.normalize_study_contract(contract)
        self.assertEqual([], errors)
        self.assertEqual("parallel randomized trial", normalized["study_design"])

    def test_study_contract_rejects_common_placeholder_phrase_variants_only_as_whole_declarations(self):
        for phrase in ("Not specified", " not-available ", "NOT PROVIDED", "Not applicable",
                       "T.B.C.", "tbd", "UNKNOWN", "N / A"):
            contract = valid_contract()
            placeholder = {"nested": {"description": phrase}}
            for field in ("analysis_population", "estimand", "exposure_or_intervention",
                          "comparator", "missing_data", "multiplicity"):
                contract[field] = placeholder
            contract["outcomes"] = [{"name": placeholder, "timepoint": placeholder}]
            _normalized, errors = publication.normalize_study_contract(contract)
            self.assertTrue(errors, phrase)
        contract = valid_contract()
        contract["estimand"] = {"definition": "Risk ratio when an outcome is not applicable to a participant"}
        contract["missing_data"] = {"strategy": "Record why data are not available, then use complete cases"}
        _normalized, errors = publication.normalize_study_contract(contract)
        self.assertEqual([], errors)

    def test_study_contract_requires_outcome_timepoint_or_horizon(self):
        contract = valid_contract()
        contract["outcomes"] = [{"name": "Primary outcome"}]
        _normalized, errors = publication.normalize_study_contract(contract)
        self.assertTrue(any("outcomes" in item for item in errors), errors)
        contract["outcomes"] = [{"name": "Primary outcome", "time_horizon": "90 days"}]
        _normalized, errors = publication.normalize_study_contract(contract)
        self.assertEqual([], errors)
        contract["outcomes"] = [{"timepoint": "30 days"}]
        _normalized, errors = publication.normalize_study_contract(contract)
        self.assertTrue(any("outcomes" in item for item in errors), errors)

    def test_budget_never_slices_json(self):
        payload = {
            "run_id": "22222222-2222-4222-8222-222222222222",
            "status": "review_required",
            "module": "x" * 20000,
            "outdir": "y" * 20000,
            "stderr_tail": "bad\udcff" * 10000,
            "artifacts": {"tables": [{"name": "z" * 1000, "bytes": 1}] * 100},
        }
        rendered = server._fit_budget(payload)
        parsed = json.loads(rendered)
        self.assertLessEqual(len(rendered), server.MANIFEST_BUDGET)
        self.assertEqual("review_required", parsed["status"])

    def test_nonfinite_numbers_are_standard_json_with_structured_warning(self):
        warnings = []
        safe = publication.json_safe(
            {"nan": float("nan"), "nested": [float("inf")]}, warnings
        )
        rendered = json.dumps(safe, allow_nan=False)
        self.assertEqual({"nan": None, "nested": [None]}, json.loads(rendered))
        self.assertEqual(2, len(warnings))
        self.assertEqual({"$/nan", "$/nested/0"}, {item["path"] for item in warnings})
        self.assertEqual({"nan": None}, json.loads(server._dumps({"nan": float("nan")})))
        budgeted = json.loads(server._fit_budget({"status": "review_required", "nan": float("nan")}))
        self.assertIsNone(budgeted["nan"])
        self.assertEqual("MS_JSON_NONFINITE", budgeted["serialization_warnings"][0]["code"])

    def test_json_safe_normalizes_keys_and_reports_collisions(self):
        warnings = []
        value = publication.json_safe({"bad\udcff": 1, "bad\ufffd": 2}, warnings)
        self.assertEqual({"bad\ufffd": 2}, value)
        self.assertTrue(any(x["code"] == "MS_JSON_KEY_COLLISION" for x in warnings))

    def test_safe_join_rejects_escapes_and_links(self):
        with tempfile.TemporaryDirectory() as root, tempfile.TemporaryDirectory() as outside:
            with self.assertRaises(ValueError):
                publication.safe_join_under(root, "../outside.txt")
            with self.assertRaises(ValueError):
                publication.safe_join_under(root, os.path.join(outside, "x"))
            link = os.path.join(root, "escape")
            try:
                os.symlink(outside, link, target_is_directory=True)
            except (OSError, NotImplementedError):
                self.skipTest("symlink/junction creation unavailable")
            with self.assertRaises(ValueError):
                publication.safe_join_under(root, "escape/x.txt")

    @unittest.skipUnless(os.name == "nt", "Windows junction test")
    def test_safe_join_and_finalizer_reject_windows_junction(self):
        with tempfile.TemporaryDirectory() as root, tempfile.TemporaryDirectory() as outside:
            junction = os.path.join(root, "junction")
            made = subprocess.run(["cmd", "/c", "mklink", "/J", junction, outside],
                                  stdin=subprocess.DEVNULL, capture_output=True, text=True)
            if made.returncode:
                self.skipTest("junction creation unavailable: " + made.stderr)
            try:
                with self.assertRaises(ValueError):
                    publication.safe_join_under(root, "junction/escaped.csv")
                outside_file = os.path.join(outside, "escaped.csv")
                with open(outside_file, "w", encoding="utf-8") as fh:
                    fh.write("x\n")
                records, errors = publication.collect_input_records(
                    {"data": os.path.join(junction, "escaped.csv")}, root, [root]
                )
                self.assertEqual([], records)
                self.assertTrue(errors)
                with self.assertRaises(ValueError):
                    publication.finalize_run(base_manifest(junction), study_contract=valid_contract(),
                                             effect_validation={"ok": True, "canonical": [], "invalid_named": [], "local": [], "files": [], "errors": []},
                                             software_versions={}, input_base=junction)
            finally:
                # This removes only the exact junction created above, never its target.
                if os.path.lexists(junction):
                    os.rmdir(junction)

    @unittest.skipUnless(os.name == "nt", "Windows junction test")
    def test_unsafe_walker_evidence_becomes_blocking_review_finding(self):
        with tempfile.TemporaryDirectory() as outdir, tempfile.TemporaryDirectory() as outside:
            os.makedirs(os.path.join(outdir, "tables"))
            with open(os.path.join(outdir, "tables", "x.csv"), "w", encoding="utf-8") as fh:
                fh.write("x\n1\n")
            junction = os.path.join(outdir, "escaped")
            made = subprocess.run(["cmd", "/c", "mklink", "/J", junction, outside],
                                  stdin=subprocess.DEVNULL, capture_output=True, text=True)
            if made.returncode:
                self.skipTest("junction creation unavailable: " + made.stderr)
            try:
                effect = {"ok": True, "canonical": [], "invalid_named": [], "local": [], "files": [], "errors": []}
                manifest = publication.finalize_run(base_manifest(outdir), study_contract=valid_contract(), effect_validation=effect, software_versions={}, input_base=outdir)
                review = publication._read_json(os.path.join(outdir, *publication.REVIEW_REL.split("/")))
                integrity = next(item for item in review["findings"] if item["rule_id"] == "PUB-INTEGRITY-002")
                self.assertEqual("blocked", manifest["status"])
                self.assertTrue(integrity["blocking"])
                self.assertIn("unsafe link/reparse artifact", integrity["message"])
            finally:
                if os.path.lexists(junction):
                    os.rmdir(junction)

    def test_artifact_aliases_preserve_draft_contract(self):
        aliases = {"report": "draft", "*_machine.json": "other"}
        self.assertEqual("draft", publication.classify_artifact("report/results.md", aliases))
        self.assertEqual("draft", publication.classify_artifact("draft/results.md"))
        self.assertEqual("other", publication.classify_artifact("x_machine.json", aliases))
        self.assertEqual("draft", server._classify("report/results.md"))

    def test_legacy_artifact_shape_omits_empty_groups_and_remains_engine_only(self):
        with tempfile.TemporaryDirectory() as outdir:
            os.makedirs(os.path.join(outdir, "tables"))
            with open(os.path.join(outdir, "tables", "engine.csv"), "w", encoding="utf-8") as fh:
                fh.write("x\n1\n")
            manifest = {"outdir": outdir, "engine_outputs": [{"path": "tables/engine.csv"}]}
            server._refresh_legacy_artifacts(manifest)
            self.assertEqual({"tables"}, set(manifest["artifacts"]))
            self.assertEqual(1, manifest["artifact_count"])
            self.assertNotIn(publication.MANIFEST_REL, {
                row["name"] for rows in manifest["all_artifacts"].values() for row in rows
            })

    def test_oversized_json_read_returns_valid_summary(self):
        with tempfile.TemporaryDirectory() as outdir:
            path = os.path.join(outdir, "large.json")
            publication.write_json(path, {"rows": ["x" * 1000] * 100})
            response = server.medstat_read(path)
            parsed = json.loads(response)
            self.assertTrue(parsed["truncated"])
            self.assertEqual("object", parsed["summary"]["type"])

    def test_uuid_leaf_allocation_and_realpath_guard(self):
        with tempfile.TemporaryDirectory() as parent:
            run_id, outdir, requested = server._allocate_run_directory(
                "sample-size", parent
            )
            self.assertEqual(parent, requested)
            self.assertEqual(run_id, os.path.basename(outdir))
            self.assertTrue(os.path.isdir(outdir))
            self.assertTrue(server._under_allowed_root(outdir))
        # E15a: platform-aware. A Windows-style absolute path is outside every
        # allowed root on Windows; on POSIX it is a *relative* string that
        # abspath() glues onto the CWD (here: the suite itself, an allowed
        # root), so it must be rejected explicitly as a foreign-style path.
        old_cwd = os.getcwd()
        os.chdir(server.SUITE)
        try:
            self.assertFalse(server._under_allowed_root(r"C:\Windows\win.ini"))
            self.assertFalse(server._under_allowed_root("C:/Windows/win.ini"))
            self.assertFalse(server._under_allowed_root("\\\\host\\share\\x.csv"))
        finally:
            os.chdir(old_cwd)

    def test_explicit_parent_components_are_refused_before_normalization(self):
        with self.assertRaises(ValueError):
            server._guard_path(r"D:\research\x\..\medstat-runs", "outdir", server.WORKSPACE)

    def test_qc_dialects_are_normalized(self):
        with tempfile.TemporaryDirectory() as outdir:
            qc_dir = os.path.join(outdir, "qc")
            os.makedirs(qc_dir)
            with open(os.path.join(qc_dir, "classic_qc.csv"), "w", newline="", encoding="utf-8") as fh:
                writer = csv.writer(fh)
                writer.writerow(["id", "severity", "triggered", "blocking", "message"])
                writer.writerow(["A-1", "high", "TRUE", "TRUE", "classic warning"])
            with open(os.path.join(qc_dir, "qc_results.csv"), "w", newline="", encoding="utf-8") as fh:
                writer = csv.writer(fh)
                writer.writerow(["qc_id", "severity", "status", "message", "evidence_artifact"])
                writer.writerow(["B-1", "WARN", "WARN", "status warning", "tables/x.csv"])
                writer.writerow(["B-2", "FAIL", "PASS", "not triggered", "tables/y.csv"])
            with open(os.path.join(qc_dir, "warnings.csv"), "w", newline="", encoding="utf-8") as fh:
                writer = csv.writer(fh)
                writer.writerow(["code", "severity", "message", "action"])
                writer.writerow(["C-1", "warning", "warning-only dialect", "inspect"])
            normalized = publication.scan_qc(outdir)
            self.assertEqual(3, normalized["triggered"])
            self.assertEqual(1, normalized["blocking"])
            self.assertEqual({"A-1", "B-1", "C-1"}, {x["id"] for x in normalized["findings"]})

    def test_semantic_value_map_tolerates_rounding_but_records_real_conflicts(self):
        with tempfile.TemporaryDirectory() as outdir:
            header = list(publication.CORE_EFFECT_COLUMNS)
            os.makedirs(os.path.join(outdir, "tables"))
            for name, estimate in (("tables/a.csv", "1"), ("tables/b.csv", "1.0")):
                row = {key: "" for key in header}
                row.update({"analysis_id": "a", "term": "x", "effect_type": "RR", "estimate": estimate,
                            "ci_low": "0.9", "ci_high": "1.1", "p_value": "0.1", "n_unweighted": "10"})
                with open(os.path.join(outdir, *name.split("/")), "w", newline="", encoding="utf-8") as fh:
                    writer = csv.DictWriter(fh, fieldnames=header); writer.writeheader(); writer.writerow(row)
            compatible = publication.semantic_value_map(outdir, ["tables/a.csv", "tables/b.csv"])
            self.assertEqual([], compatible["conflicts"])
            row = {key: "" for key in header}
            row.update({"analysis_id": "a", "term": "x", "effect_type": "RR", "estimate": "1.6",
                        "ci_low": "0.9", "ci_high": "1.1", "p_value": "0.1", "n_unweighted": "10"})
            with open(os.path.join(outdir, "tables", "c.csv"), "w", newline="", encoding="utf-8") as fh:
                writer = csv.DictWriter(fh, fieldnames=header); writer.writeheader(); writer.writerow(row)
            conflicted = publication.semantic_value_map(outdir, ["tables/a.csv", "tables/c.csv"])
            self.assertEqual("estimate", conflicted["conflicts"][0]["differences"][0]["field"])

    def test_value_map_keeps_two_subgroup_variables_with_same_level_labels_distinct(self):
        # assoc-workflow subgroup detail: two binary subgroup variables whose levels are
        # both "0"/"1" must not collapse onto one key (false PUB-U-003). The real table
        # carries the variable in `group` and `stratum_var` and the level in `term` and
        # `stratum`; `level` is empty.
        header = ["term", "group", "level", "analysis_id", "effect_type", "estimate", "ci_low",
                  "ci_high", "p_value", "n_unweighted", "stratum_var", "stratum", "row_role"]
        rows = [
            ["Overall", "", "", "model3", "beta", "0.50", "0.4", "0.6", "0.001", "400", "", "", ""],
            ["flag_a", "flag_a", "", "model3", "", "", "", "", "", "", "flag_a", "", "subgroup_header"],
            ["0", "flag_a", "", "model3", "beta", "0.40", "0.3", "0.5", "0.01", "200", "flag_a", "0", ""],
            ["1", "flag_a", "", "model3", "beta", "0.60", "0.5", "0.7", "0.01", "200", "flag_a", "1", ""],
            ["flag_b", "flag_b", "", "model3", "", "", "", "", "", "", "flag_b", "", "subgroup_header"],
            ["0", "flag_b", "", "model3", "beta", "0.20", "0.1", "0.3", "0.02", "190", "flag_b", "0", ""],
            ["1", "flag_b", "", "model3", "beta", "0.80", "0.7", "0.9", "0.02", "210", "flag_b", "1", ""],
        ]
        with tempfile.TemporaryDirectory() as outdir:
            os.makedirs(os.path.join(outdir, "tables"))
            with open(os.path.join(outdir, "tables", "x_subgroup_detail.csv"), "w", newline="", encoding="utf-8") as fh:
                writer = csv.writer(fh)
                writer.writerow(header)
                writer.writerows(rows)
            result = publication.semantic_value_map(outdir, ["tables/x_subgroup_detail.csv"])
            self.assertEqual([], result["conflicts"])
            # Overall + four strata (header rows have no estimate and are not values)
            self.assertEqual(5, len(result["values"]))
            keyed = {(v.get("stratum_var"), v.get("stratum")): v["estimate"]
                     for v in result["values"].values()}
            self.assertEqual("0.40", keyed[("flag_a", "0")])
            self.assertEqual("0.20", keyed[("flag_b", "0")])
            self.assertEqual("0.80", keyed[("flag_b", "1")])
        # a column-less (no stratum_var) table keeps the old key, so existing tables still compare
        key_old, _ = publication._semantic_row(
            {"analysis_id": "model3", "term": "x", "stratum": "0", "effect_type": "beta", "estimate": "1"})
        self.assertNotIn("stratum_var", key_old)
        key_new, _ = publication._semantic_row(
            {"analysis_id": "model3", "term": "x", "stratum": "0", "stratum_var": "flag_a",
             "effect_type": "beta", "estimate": "1"})
        self.assertIn("stratum_var=flag_a", key_new)

    def test_value_map_still_flags_a_real_conflict_inside_one_stratum_variable(self):
        header = ["term", "group", "analysis_id", "effect_type", "estimate", "stratum_var", "stratum"]
        with tempfile.TemporaryDirectory() as outdir:
            os.makedirs(os.path.join(outdir, "tables"))
            for name, est in (("a.csv", "0.40"), ("b.csv", "0.90")):
                with open(os.path.join(outdir, "tables", name), "w", newline="", encoding="utf-8") as fh:
                    writer = csv.writer(fh)
                    writer.writerow(header)
                    writer.writerow(["0", "flag_a", "model3", "beta", est, "flag_a", "0"])
            result = publication.semantic_value_map(outdir, ["tables/a.csv", "tables/b.csv"])
            self.assertTrue(result["conflicts"])
            self.assertEqual("estimate", result["conflicts"][0]["differences"][0]["field"])

    def test_value_map_keeps_statistic_and_grid_distinct_for_grid_tables(self):
        # descriptive-distribution writes one row per group x statistic x grid point;
        # these are different estimates, not a conflict on one key.
        with tempfile.TemporaryDirectory() as outdir:
            os.makedirs(os.path.join(outdir, "tables"))
            rows = [("reference", "", "mean", "", "51.0"), ("reference", "", "quantile", "0.1", "39.8"),
                    ("reference", "", "quantile", "0.5", "51.4"), ("reference", "", "cdf", "0.5", "0.5"),
                    ("comparison", "reference", "quantile_difference", "0.1", "3.1"),
                    ("comparison", "reference", "quantile_difference", "0.5", "2.9")]
            with open(os.path.join(outdir, "tables", "est.csv"), "w", newline="", encoding="utf-8") as fh:
                writer = csv.writer(fh)
                writer.writerow(["group", "reference_group", "statistic", "grid", "estimate", "n"])
                for group, ref, stat, grid, est in rows:
                    writer.writerow([group, ref, stat, grid, est, "200"])
            result = publication.semantic_value_map(outdir, [])
            self.assertEqual([], result["conflicts"])
            self.assertEqual(len(rows), len(result["values"]))

    def test_value_conflict_finding_names_key_field_values_and_sources(self):
        with tempfile.TemporaryDirectory() as outdir:
            os.makedirs(os.path.join(outdir, "tables"))
            for name, est in (("a.csv", "1.2"), ("b.csv", "1.9")):
                with open(os.path.join(outdir, "tables", name), "w", newline="", encoding="utf-8") as fh:
                    writer = csv.writer(fh)
                    writer.writerow(["analysis_id", "term", "effect_type", "estimate"])
                    writer.writerow(["m1", "age", "RR", est])
            value_map = publication.semantic_value_map(outdir, ["tables/a.csv", "tables/b.csv"])
            self.assertTrue(value_map["conflicts"])
            text = publication._describe_value_conflicts(value_map["conflicts"])
            for needle in ("m1/age/RR", "estimate", "1.2", "1.9", "tables/a.csv:2", "tables/b.csv:2"):
                self.assertIn(needle, text)
            seed_reader_content(outdir)
            review = publication.build_review(
                outdir=outdir, run_id="11111111-1111-4111-8111-111111111111", module="sample-size",
                exit_code=0, timed_out=False, artifact_count=2, study_contract=valid_contract(),
                contract_errors=[], effect_validation={}, qc={"blocking": 0, "findings": []},
                integrity_findings=[], output_records=publication.collect_file_records(outdir,module="sample-size")[0], value_map=value_map)
            self.assertEqual("blocked", review["status"])
            blocking = [f for f in review["findings"] if f["blocking"]]
            self.assertTrue(blocking)
            self.assertIn("m1/age/RR", blocking[0]["message"])
            self.assertIn("estimate", blocking[0]["message"])
            self.assertIn("tables/a.csv", blocking[0]["affected_artifacts"])

    def test_semantic_value_map_nonfinite_is_a_structured_conflict(self):
        with tempfile.TemporaryDirectory() as outdir:
            os.makedirs(os.path.join(outdir, "tables"))
            header = list(publication.CORE_EFFECT_COLUMNS)
            for name, value in (("a.csv", "NaN"), ("b.csv", "1")):
                row = {field: "" for field in header}
                row.update({"analysis_id": "a", "term": "x", "effect_type": "RR", "estimate": value})
                with open(os.path.join(outdir, "tables", name), "w", newline="", encoding="utf-8") as fh:
                    writer = csv.DictWriter(fh, fieldnames=header); writer.writeheader(); writer.writerow(row)
            result = publication.semantic_value_map(outdir, ["tables/a.csv", "tables/b.csv"])
            self.assertTrue(result["conflicts"])
            self.assertEqual("MS_VALUE_NONFINITE", result["conflicts"][0]["code"])

    def test_semantic_key_separates_rows_that_differ_only_by_timepoint(self):
        # Absolute-risk style rows: same analysis/term/level/effect, one row per horizon.
        # Before the timepoint key part these collapsed into one key and a real
        # difference between horizons was reported as a value conflict.
        with tempfile.TemporaryDirectory() as outdir:
            os.makedirs(os.path.join(outdir, "tables"))
            header = ["analysis_id", "term", "level", "strata", "effect_type", "timepoint",
                      "estimate", "ci_low", "ci_high"]
            rows = [
                {"analysis_id": "a", "term": "x", "level": "hi", "strata": "s1", "effect_type": "CIF",
                 "timepoint": "12", "estimate": "0.10", "ci_low": "0.05", "ci_high": "0.15"},
                {"analysis_id": "a", "term": "x", "level": "hi", "strata": "s1", "effect_type": "CIF",
                 "timepoint": "24", "estimate": "0.25", "ci_low": "0.20", "ci_high": "0.30"},
            ]
            with open(os.path.join(outdir, "tables", "abs.csv"), "w", newline="", encoding="utf-8") as fh:
                writer = csv.DictWriter(fh, fieldnames=header); writer.writeheader(); writer.writerows(rows)
            result = publication.semantic_value_map(outdir, ["tables/abs.csv"])
            self.assertEqual([], result["conflicts"])
            self.assertEqual({"a|x|hi|s1|CIF|time=12", "a|x|hi|s1|CIF|time=24"}, set(result["values"]))
            # The same timepoint with a different estimate is still a real conflict.
            rows[1]["timepoint"] = "12"
            with open(os.path.join(outdir, "tables", "abs.csv"), "w", newline="", encoding="utf-8") as fh:
                writer = csv.DictWriter(fh, fieldnames=header); writer.writeheader(); writer.writerows(rows)
            again = publication.semantic_value_map(outdir, ["tables/abs.csv"])
            self.assertEqual("estimate", again["conflicts"][0]["differences"][0]["field"])

    def test_semantic_value_map_includes_mappable_json_and_records_coverage(self):
        with tempfile.TemporaryDirectory() as outdir:
            os.makedirs(os.path.join(outdir, "tables"))
            header = list(publication.CORE_EFFECT_COLUMNS)
            row = {field: "" for field in header}
            row.update({"analysis_id": "a", "term": "x", "effect_type": "RR", "estimate": "1.0"})
            with open(os.path.join(outdir, "tables", "canonical.csv"), "w", newline="", encoding="utf-8") as fh:
                writer = csv.DictWriter(fh, fieldnames=header); writer.writeheader(); writer.writerow(row)
            with open(os.path.join(outdir, "tables", "mapped.json"), "w", encoding="utf-8") as fh:
                json.dump({"rows": [{"analysis": "a", "variable": "x", "measure": "RR", "effect": "1.6"}]}, fh)
            with open(os.path.join(outdir, "tables", "unmappable.json"), "w", encoding="utf-8") as fh:
                json.dump({"note": "not an estimate"}, fh)
            result = publication.semantic_value_map(outdir, ["tables/canonical.csv"])
            self.assertIn("tables/mapped.json", result["included_sources"])
            self.assertIn("tables/unmappable.json", result["unmappable_sources"])
            self.assertTrue(result["conflicts"])

    def test_semantic_value_map_treats_one_sided_missing_as_coverage_not_conflict(self):
        with tempfile.TemporaryDirectory() as outdir:
            os.makedirs(os.path.join(outdir, "tables"))
            header = list(publication.CORE_EFFECT_COLUMNS)
            for name, p_value, analysis_id in (
                ("canonical.csv", "", "  a  "), ("reported.csv", "0.05", "a"),
            ):
                row = {field: "" for field in header}
                row.update({"analysis_id": analysis_id, "term": " x ", "effect_type": " RR ",
                            "estimate": "1.2", "ci_low": "", "ci_high": "" if p_value == "" else "1.4",
                            "p_value": p_value})
                with open(os.path.join(outdir, "tables", name), "w", newline="", encoding="utf-8") as fh:
                    writer = csv.DictWriter(fh, fieldnames=header); writer.writeheader(); writer.writerow(row)
            result = publication.semantic_value_map(outdir, ["tables/canonical.csv"])
            self.assertEqual([], result["conflicts"])
            self.assertEqual("0.05", result["values"]["a|x|||RR"]["p_value"])
            self.assertEqual({"ci_high", "p_value"}, {item["field"] for item in result["coverage_gaps"]})

    def test_release_gate_tracks_every_applicable_rule_and_pending_is_not_ready(self):
        with tempfile.TemporaryDirectory() as outdir:
            os.makedirs(os.path.join(outdir, "tables"))
            with open(os.path.join(outdir, "tables", "x.csv"), "w", encoding="utf-8") as fh:
                fh.write("x\n1\n")
            effect = {"ok": True, "canonical": [], "invalid_named": [], "local": [], "files": [], "errors": []}
            manifest = publication.finalize_run(base_manifest(outdir), study_contract=valid_contract(), effect_validation=effect, software_versions={}, input_base=outdir)
            review = publication._read_json(os.path.join(outdir, *publication.REVIEW_REL.split("/")))
            catalog = publication.load_rule_catalogs("sample-size")
            expected = {rule["rule_id"] for rule in catalog["universal"]}
            expected.add(catalog["module"]["rule_id"])
            self.assertEqual(expected, {item["rule_id"] for item in review["rule_execution"]})
            self.assertGreater(review["summary"]["pending"], 0)
            self.assertNotEqual("ready_for_manuscript_integration", manifest["status"])
            self.assertTrue(all(item["status"] in {"pass", "fail", "warning", "needs_input", "not_checked", "decision"}
                                for item in review["rule_execution"]))
            pending_ids = {item["rule_id"] for item in review["human_review_pending"]}
            self.assertTrue({"PUB-U-001", "PUB-U-002", "PUB-U-003", "PUB-U-005"} <= pending_ids)
            execution = {item["rule_id"]: item for item in review["rule_execution"]}
            self.assertFalse(execution["PUB-U-004"]["applicable"])
            self.assertFalse(execution["PUB-U-006"]["applicable"])

    def test_file_record_paths_reject_windows_and_posix_parent_forms(self):
        with tempfile.TemporaryDirectory() as outdir:
            os.makedirs(os.path.join(outdir, "tables"))
            with open(os.path.join(outdir, "tables", "x.csv"), "w", encoding="utf-8") as fh:
                fh.write("x\n1\n")
            effect = {"ok": True, "canonical": [], "invalid_named": [], "local": [], "files": [], "errors": []}
            manifest = publication.finalize_run(base_manifest(outdir), study_contract=valid_contract(), effect_validation=effect, software_versions={}, input_base=outdir)
            for unsafe in (r"C:\x.csv", r"\\host\share\x.csv", "/x.csv", r"a\..\x.csv", "a/../x.csv"):
                changed = json.loads(json.dumps(manifest))
                changed["outputs"][0]["path"] = unsafe
                self.assertTrue(publication.validate_instance(changed, "publication_manifest"), unsafe)

    def test_registry_digest_tamper_is_rejected_before_any_update(self):
        with tempfile.TemporaryDirectory() as outdir, tempfile.TemporaryDirectory() as registry:
            os.makedirs(os.path.join(outdir, "tables"))
            with open(os.path.join(outdir, "tables", "x.csv"), "w", encoding="utf-8") as fh:
                fh.write("x\n1\n")
            effect = {"ok": True, "canonical": [], "invalid_named": [], "local": [], "files": [], "errors": []}
            manifest = publication.finalize_run(base_manifest(outdir), study_contract=valid_contract(), effect_validation=effect, software_versions={}, input_base=outdir)
            publication.write_registry(registry, manifest)
            manifest_path = os.path.join(outdir, *publication.MANIFEST_REL.split("/"))
            with open(manifest_path, "a", encoding="utf-8") as fh:
                fh.write("\n")
            with self.assertRaises(ValueError):
                publication.lookup_registry(registry, manifest["run_id"], verify_current=True)

    def test_registry_lock_waits_for_another_process(self):
        # Two runs that finish together: the second queues instead of dying with EACCES.
        here = os.path.dirname(os.path.abspath(__file__))
        with tempfile.TemporaryDirectory() as registry:
            holder = subprocess.Popen(
                [sys.executable, "-B", "-c",
                 "import sys, time; sys.path.insert(0, %r); import publication\n"
                 "with publication._registry_lock(%r):\n"
                 "    print('held', flush=True); time.sleep(2)\n" % (here, registry)],
                stdout=subprocess.PIPE, text=True)
            try:
                self.assertEqual("held", holder.stdout.readline().strip())
                with publication._registry_lock(registry):
                    pass
            finally:
                holder.wait(timeout=60)
                holder.stdout.close()

    def test_registry_stale_second_validator_leaves_manifest_and_registry_consistent(self):
        with tempfile.TemporaryDirectory() as parent, tempfile.TemporaryDirectory() as registry:
            run_id = "33333333-3333-4333-8333-333333333333"
            outdir = os.path.join(parent, run_id)
            os.makedirs(os.path.join(outdir, "tables"))
            with open(os.path.join(outdir, "tables", "x.csv"), "w", encoding="utf-8") as fh:
                fh.write("x\n1\n")
            effect = {"ok": True, "canonical": [], "invalid_named": [], "local": [], "files": [], "errors": []}
            first = publication.finalize_run(base_manifest(outdir, run_id), study_contract=valid_contract(), effect_validation=effect, software_versions={}, input_base=outdir)
            publication.write_registry(registry, first)
            original = publication.lookup_registry(registry, first["run_id"])["manifest_digest"]
            candidate_a = publication.finalize_run(first, study_contract=valid_contract(), effect_validation=effect, software_versions={}, input_base=outdir, write_manifest=False)
            candidate_b = publication.finalize_run(first, study_contract=valid_contract(), effect_validation=effect, software_versions={}, input_base=outdir, write_manifest=False)
            publication.commit_manifest_and_registry(registry, candidate_a, expected_previous_digest=original)
            committed = publication.lookup_registry(registry, first["run_id"])["manifest_digest"]
            with self.assertRaises(ValueError):
                publication.commit_manifest_and_registry(registry, candidate_b, expected_previous_digest=original)
            self.assertEqual(committed, publication.sha256_file(os.path.join(outdir, *publication.MANIFEST_REL.split("/"))))

    def test_registry_write_failure_rolls_back_manifest_and_registry_bytes(self):
        with tempfile.TemporaryDirectory() as parent, tempfile.TemporaryDirectory() as registry:
            run_id = "44444444-4444-4444-8444-444444444444"
            outdir = os.path.join(parent, run_id)
            os.makedirs(os.path.join(outdir, "tables"))
            with open(os.path.join(outdir, "tables", "x.csv"), "w", encoding="utf-8") as fh:
                fh.write("x\n1\n")
            effect = {"ok": True, "canonical": [], "invalid_named": [], "local": [], "files": [], "errors": []}
            first = publication.finalize_run(base_manifest(outdir, run_id), study_contract=valid_contract(), effect_validation=effect, software_versions={}, input_base=outdir)
            publication.write_registry(registry, first)
            digest = publication.lookup_registry(registry, run_id)["manifest_digest"]
            candidate = publication.finalize_run(first, study_contract=valid_contract(), effect_validation=effect, software_versions={}, input_base=outdir, write_manifest=False)
            manifest_path = os.path.join(outdir, *publication.MANIFEST_REL.split("/"))
            registry_path = os.path.join(registry, run_id + ".json")
            with open(manifest_path, "rb") as fh:
                before_manifest = fh.read()
            with open(registry_path, "rb") as fh:
                before_registry = fh.read()
            before_artifacts = {}
            for rel in publication.PUBLICATION_DYNAMIC:
                with open(os.path.join(outdir, *rel.split("/")), "rb") as fh:
                    before_artifacts[rel] = fh.read()
            original_write = publication.write_json
            def fail_registry(path, value):
                if os.path.normcase(path) == os.path.normcase(registry_path):
                    raise OSError("injected registry write failure")
                return original_write(path, value)
            with mock.patch.object(publication, "write_json", side_effect=fail_registry):
                with self.assertRaises(OSError):
                    publication.commit_manifest_and_registry(registry, candidate, expected_previous_digest=digest)
            with open(manifest_path, "rb") as fh:
                self.assertEqual(before_manifest, fh.read())
            with open(registry_path, "rb") as fh:
                self.assertEqual(before_registry, fh.read())
            for rel, expected in before_artifacts.items():
                with open(os.path.join(outdir, *rel.split("/")), "rb") as fh:
                    self.assertEqual(expected, fh.read(), rel)

    def test_transaction_rolls_back_every_artifact_on_late_evidence_race(self):
        with temporary_directory_with_windows_cleanup() as parent, tempfile.TemporaryDirectory() as registry:
            run_id = "66666666-6666-4666-8666-666666666666"
            outdir = os.path.join(parent, run_id)
            os.makedirs(os.path.join(outdir, "tables"))
            evidence = os.path.join(outdir, "tables", "x.csv")
            with open(evidence, "w", encoding="utf-8") as fh:
                fh.write("x\n1\n")
            seed_reader_content(outdir)
            versions = complete_versions(observed_repository_versions())
            effect = {"ok": True, "canonical": [], "invalid_named": [], "local": [], "files": [], "errors": []}
            first = publication.finalize_run(base_manifest(outdir, run_id), study_contract=valid_contract(),
                                             effect_validation=effect, software_versions=versions, input_base=outdir)
            review = publication._read_json(os.path.join(outdir, *publication.REVIEW_REL.split("/")))
            decisions = {}
            for item in review["human_review_pending"]:
                decisions[item["rule_id"]] = {
                    "decision": "accepted", "decided_at": "2026-09-04T00:00:00Z", "reviewer": "r1",
                    "evidence_locations": ["tables/x.csv"],
                    "evidence_sha256": {"tables/x.csv": publication.sha256_file(evidence)},
                }
            first["reviewer_decisions"] = decisions
            candidate = publication.finalize_run(first, study_contract=valid_contract(), effect_validation=effect,
                                                 software_versions=versions, input_base=outdir, write_manifest=False)
            self.assertEqual("ready_for_manuscript_integration", candidate["status"])
            before = {}
            for rel in publication.PUBLICATION_DYNAMIC:
                with open(os.path.join(outdir, *rel.split("/")), "rb") as fh:
                    before[rel] = fh.read()
            manifest_path = os.path.join(outdir, *publication.MANIFEST_REL.split("/"))
            original_write = publication.write_json
            def mutate_after_manifest(path, value):
                result = original_write(path, value)
                if os.path.normcase(path) == os.path.normcase(manifest_path):
                    with open(evidence, "a", encoding="utf-8") as fh:
                        fh.write("mutated\n")
                return result
            with mock.patch.object(publication, "write_json", side_effect=mutate_after_manifest):
                publication.commit_manifest_and_registry(registry, candidate)
            # The source changed after the final source-path check, but the
            # committed decision is bound to a content-addressed copy ingested
            # before the transaction; it cannot claim the changed bytes.
            snapshot = publication._evidence_snapshot_path(
                outdir, decisions["PUB-U-001"]["evidence_sha256"]["tables/x.csv"])
            with open(publication._native_path(snapshot), encoding="utf-8") as fh:
                self.assertEqual("x\n1\n", fh.read())
            persisted = publication.read_publication_manifest(outdir)
            self.assertEqual("ready_for_manuscript_integration", persisted["status"])
            publication.validate_reviewer_decisions(outdir, persisted["reviewer_decisions"], use_snapshots=True)
            with self.assertRaisesRegex(ValueError, "SHA-256 mismatch"):
                publication.validate_reviewer_decisions(outdir, persisted["reviewer_decisions"])
            marker = os.path.join(outdir, *publication.COMMIT_MARKER_REL.split("/"))
            self.assertTrue(os.path.isfile(marker))
            os.remove(marker)
            with self.assertRaisesRegex(ValueError, "atomic commit marker"):
                publication.read_publication_manifest(outdir)

    def test_late_input_blocker_persists_blocked_review_outline_and_manifest(self):
        with tempfile.TemporaryDirectory() as outdir:
            os.makedirs(os.path.join(outdir, "tables"))
            with open(os.path.join(outdir, "tables", "x.csv"), "w", encoding="utf-8") as fh:
                fh.write("x\n1\n")
            manifest = base_manifest(outdir)
            manifest["request"]["args"] = {"data": r"C:\Windows\win.ini"}
            result = publication.finalize_run(
                manifest, study_contract=valid_contract(),
                effect_validation={"ok": True, "canonical": [], "invalid_named": [], "local": [], "files": [], "errors": []},
                software_versions={}, input_base=outdir, allowed_input_roots=[outdir],
            )
            review = publication._read_json(os.path.join(outdir, *publication.REVIEW_REL.split("/")))
            with open(os.path.join(outdir, *publication.OUTLINE_REL.split("/")), encoding="utf-8") as fh:
                outline = fh.read()
            self.assertEqual("blocked", result["status"])
            self.assertEqual("blocked", review["status"])
            self.assertIn("Publication status: `blocked`.", outline)

    def test_ready_commit_refuses_repository_change_at_the_final_boundary(self):
        with temporary_directory_with_windows_cleanup() as parent, tempfile.TemporaryDirectory() as registry:
            run_id = "77777777-7777-4777-8777-777777777777"
            outdir = os.path.join(parent, run_id)
            os.makedirs(os.path.join(outdir, "tables"))
            evidence = os.path.join(outdir, "tables", "x.csv")
            with open(evidence, "w", encoding="utf-8") as fh:
                fh.write("x\n1\n")
            seed_reader_content(outdir)
            versions = complete_versions(observed_repository_versions())
            effect = {"ok": True, "canonical": [], "invalid_named": [], "local": [], "files": [], "errors": []}
            first = publication.finalize_run(base_manifest(outdir, run_id), study_contract=valid_contract(),
                                             effect_validation=effect, software_versions=versions, input_base=outdir)
            review = publication._read_json(os.path.join(outdir, *publication.REVIEW_REL.split("/")))
            first["reviewer_decisions"] = {
                item["rule_id"]: {"decision": "accepted", "decided_at": "2026-09-04T00:00:00Z", "reviewer": "r1",
                                  "evidence_locations": ["tables/x.csv"],
                                  "evidence_sha256": {"tables/x.csv": publication.sha256_file(evidence)}}
                for item in review["human_review_pending"]
            }
            candidate = publication.finalize_run(first, study_contract=valid_contract(), effect_validation=effect,
                                                 software_versions=versions, input_base=outdir, write_manifest=False)
            self.assertEqual("ready_for_manuscript_integration", candidate["status"])
            with mock.patch.object(publication, "_current_manifest_provenance_is_bound", side_effect=[True, False]):
                with self.assertRaisesRegex(ValueError, "provenance changed"):
                    publication.commit_manifest_and_registry(registry, candidate)
            self.assertFalse(os.path.exists(os.path.join(registry, run_id + ".json")))
            self.assertNotEqual("ready_for_manuscript_integration", publication._read_json(
                os.path.join(outdir, *publication.REVIEW_REL.split("/")))["status"])

    def test_rollback_write_failure_is_fault_isolated(self):
        with tempfile.TemporaryDirectory() as outdir:
            os.makedirs(os.path.join(outdir, "tables"))
            with open(os.path.join(outdir, "tables", "x.csv"), "w", encoding="utf-8") as fh:
                fh.write("x\n1\n")
            effect = {"ok": True, "canonical": [], "invalid_named": [], "local": [], "files": [], "errors": []}
            first = publication.finalize_run(base_manifest(outdir), study_contract=valid_contract(),
                                             effect_validation=effect, software_versions={}, input_base=outdir)
            candidate = publication.finalize_run(first, study_contract=valid_contract(), effect_validation=effect,
                                                 software_versions={}, input_base=outdir, write_manifest=False)
            original_write = publication.write_json
            manifest_path = os.path.join(outdir, *publication.MANIFEST_REL.split("/"))
            def fail_manifest(path, value):
                if os.path.normcase(path) == os.path.normcase(manifest_path):
                    raise OSError("injected manifest write failure")
                return original_write(path, value)
            original_restore = publication._restore_snapshot
            def fail_review_restore(path, prior):
                normalized = os.path.normcase(path).replace("\\", "/")
                if normalized.endswith(os.path.normcase(publication.REVIEW_REL)):
                    raise OSError("injected rollback failure")
                return original_restore(path, prior)
            with mock.patch.object(publication, "write_json", side_effect=fail_manifest), \
                    mock.patch.object(publication, "_restore_snapshot", side_effect=fail_review_restore):
                with self.assertRaisesRegex(RuntimeError, "rollback could not restore"):
                    publication._commit_publication_group(candidate)
            marker = publication._read_json(os.path.join(outdir, *publication.COMMIT_FAILURE_REL.split("/")))
            self.assertEqual("blocked", marker["status"])

    def test_manifest_provenance_rejects_empty_versions_or_validator_hash(self):
        with tempfile.TemporaryDirectory() as outdir:
            os.makedirs(os.path.join(outdir, "tables"))
            with open(os.path.join(outdir, "tables", "x.csv"), "w", encoding="utf-8") as fh:
                fh.write("x\n1\n")
            effect = {"ok": True, "canonical": [], "invalid_named": [], "local": [], "files": [], "errors": []}
            manifest = publication.finalize_run(base_manifest(outdir), study_contract=valid_contract(), effect_validation=effect, software_versions={}, input_base=outdir)
            bad_versions = json.loads(json.dumps(manifest)); bad_versions["software_versions"] = {}
            self.assertTrue(publication.validate_instance(bad_versions, "publication_manifest"))
            bad_hash = json.loads(json.dumps(manifest)); bad_hash["validator"]["sha256"] = "unknown"
            self.assertTrue(publication.validate_instance(bad_hash, "publication_manifest"))
            bad_finalizer = json.loads(json.dumps(manifest)); bad_finalizer["finalizer"] = {"path": 0, "sha256": []}
            self.assertTrue(publication.validate_instance(bad_finalizer, "publication_manifest"))
            bad_rule_hash = json.loads(json.dumps(manifest)); bad_rule_hash["rule_catalog_hashes"]["module"] = []
            self.assertTrue(publication.validate_instance(bad_rule_hash, "publication_manifest"))
            bad_container = json.loads(json.dumps(manifest))
            bad_container["engine"] = "container"
            bad_container["software_versions"]["execution_engine"] = "container"
            bad_container["software_versions"]["container_image_id"] = "unknown"
            bad_container["runtime"]["execution_engine"] = "container"
            bad_container["runtime"]["container_image_id"] = "unknown"
            self.assertTrue(publication.validate_instance(bad_container, "publication_manifest"))

    def test_unknown_required_provenance_blocks_readiness(self):
        with tempfile.TemporaryDirectory() as outdir:
            os.makedirs(os.path.join(outdir, "tables"))
            with open(os.path.join(outdir, "tables", "x.csv"), "w", encoding="utf-8") as fh:
                fh.write("x\n1\n")
            effect = {"ok": True, "canonical": [], "invalid_named": [], "local": [], "files": [], "errors": []}
            manifest = publication.finalize_run(base_manifest(outdir), study_contract=valid_contract(),
                                                effect_validation=effect, software_versions={}, input_base=outdir)
            self.assertEqual("blocked", manifest["status"])
            review = publication._read_json(os.path.join(outdir, *publication.REVIEW_REL.split("/")))
            finding = next(item for item in review["findings"] if item["rule_id"] == "PUB-PROVENANCE-001")
            self.assertTrue(finding["blocking"])

    def test_dirty_provenance_is_derived_not_trusted_from_the_caller(self):
        observed = {"status_sha256": "1" * 64, "diff_sha256": "2" * 64,
                    "untracked_sha256": "3" * 64, "code_inventory_sha256": "4" * 64,
                    "worktree_sha256": "5" * 64, "code_inventory": [{"path": "mcp/server.py", "sha256": "6" * 64}]}
        with mock.patch.object(publication, "_observed_repository_state", return_value=("b" * 40, True, observed)):
            clean, clean_gaps = publication.normalize_provenance(
                complete_versions({"commit": "a" * 40, "dirty": False}), "native")
        self.assertTrue(clean["repository"]["dirty"])
        self.assertIn("repository.dirty", clean_gaps)
        self.assertIn("repository.worktree_identity", clean_gaps)

        with mock.patch.object(publication, "_observed_repository_state", return_value=("b" * 40, True, observed)):
            dirty, dirty_gaps = publication.normalize_provenance(
                complete_versions({"commit": "a" * 40, "dirty": True}), "native")
        self.assertIn("repository.worktree_identity", dirty_gaps)
        self.assertIsNone(dirty["repository"]["worktree_identity"])

        identity = server._dirty_worktree_identity("sample-size")
        self.assertIsNotNone(identity)
        actual_commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=server.SUITE,
                                       capture_output=True, text=True, check=True).stdout.strip()
        replayable, replayable_gaps = publication.normalize_provenance(
            complete_versions({"commit": actual_commit, "dirty": True,
                               "worktree_identity": identity}), "native")
        self.assertNotIn("repository.worktree_identity", replayable_gaps)
        self.assertEqual(identity["worktree_sha256"],
                         replayable["repository"]["worktree_identity"]["worktree_sha256"])

        with tempfile.TemporaryDirectory() as outdir:
            os.makedirs(os.path.join(outdir, "tables"))
            with open(os.path.join(outdir, "tables", "x.csv"), "w", encoding="utf-8") as fh:
                fh.write("x\n1\n")
            manifest = publication.finalize_run(
                base_manifest(outdir), study_contract=valid_contract(),
                effect_validation={"ok": True, "canonical": [], "invalid_named": [], "local": [], "files": [], "errors": []},
                software_versions=complete_versions({"commit": "a" * 40, "dirty": True}),
                input_base=outdir,
            )
            self.assertEqual("blocked", manifest["status"])
            self.assertEqual("not_applicable", manifest["validator"]["status"])

    def test_unknown_engine_is_refused_before_uuid_leaf_allocation(self):
        with tempfile.TemporaryDirectory() as parent:
            with self.assertRaises(ValueError):
                server.medstat_run("sample-size", {"design": "prop_2sample", "p1": .3, "p2": .2,
                                                   "outdir": parent}, engine="unknown")
            self.assertEqual([], os.listdir(parent))

    def test_dirty_provenance_recomputes_and_rejects_forged_inventory_or_aggregates(self):
        actual_commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=server.SUITE,
                                       capture_output=True, text=True, check=True).stdout.strip()
        identity = server._dirty_worktree_identity("sample-size")
        self.assertIsNotNone(identity)
        for mutate in (
            lambda item: item.update({"worktree_sha256": "0" * 64}),
            lambda item: item.update({"code_inventory_sha256": "0" * 64}),
            lambda item: item["code_inventory"].__setitem__(0, {
                **item["code_inventory"][0], "sha256": "0" * 64}),
            lambda item: item["code_inventory"].pop(),
            lambda item: item["code_inventory"].append({"path": "mcp/extra.py", "sha256": "0" * 64}),
        ):
            forged = json.loads(json.dumps(identity))
            mutate(forged)
            with mock.patch.object(publication, "_observed_repository_state",
                                   return_value=(actual_commit, True, identity)):
                _normalized, gaps = publication.normalize_provenance(
                    complete_versions({"commit": actual_commit, "dirty": True,
                                       "worktree_identity": forged}), "native")
            self.assertIn("repository.worktree_identity", gaps)

    def test_finalizer_writes_standard_artifacts_and_detects_tamper(self):
        with tempfile.TemporaryDirectory() as outdir:
            tables = os.path.join(outdir, "tables")
            os.makedirs(tables)
            result_path = os.path.join(tables, "sample_size.csv")
            with open(result_path, "w", encoding="utf-8", newline="") as fh:
                fh.write("design,n_total\nparallel,100\n")
            effect_validation = {
                "schema_version": "medstat.effect-table-validation.v1",
                "ok": True, "canonical": [], "invalid_named": [], "local": [],
                "files": [], "errors": [],
            }
            starting_manifest = base_manifest(outdir)
            starting_manifest["request"]["args"] = {
                "label": "正常中文",
                "invalid": "bad\udcffvalue",
            }
            first = publication.finalize_run(
                starting_manifest,
                study_contract=valid_contract(),
                effect_validation=effect_validation,
                software_versions={"python": "test", "r": "test", "execution_engine": "native"},
                input_base=outdir,
            )
            for rel in (
                publication.MANIFEST_REL, publication.REVIEW_REL,
                publication.INDEX_REL, publication.OUTLINE_REL,
                publication.VALUE_MAP_REL,
            ):
                self.assertTrue(os.path.isfile(os.path.join(outdir, *rel.split("/"))), rel)
            self.assertEqual([], publication.validate_instance(first, "publication_manifest"))
            self.assertEqual("正常中文", first["request"]["args"]["label"])
            self.assertEqual("bad\ufffdvalue", first["request"]["args"]["invalid"])
            self.assertTrue(any(
                item["code"] == "MS_JSON_INVALID_UNICODE"
                for item in first["serialization_warnings"]
            ))
            with open(
                os.path.join(outdir, *publication.MANIFEST_REL.split("/")),
                encoding="utf-8",
            ) as fh:
                json.load(fh)
            with open(result_path, "a", encoding="utf-8") as fh:
                fh.write("tampered,999\n")
            second = publication.finalize_run(
                first,
                study_contract=valid_contract(),
                effect_validation=effect_validation,
                software_versions={"python": "test", "r": "test", "execution_engine": "native"},
                input_base=outdir,
            )
            self.assertEqual("blocked", second["status"])
            review = publication._read_json(
                os.path.join(outdir, *publication.REVIEW_REL.split("/"))
            )
            self.assertTrue(any(x["rule_id"] == "PUB-INTEGRITY-001" for x in review["findings"]))
            self.assertIn("automated_checks", review)
            self.assertIn("human_review_pending", review)
            self.assertEqual(
                "not_present", review["automated_checks"]["effect_table_schema"]["status"]
            )
            ids = [item["rule_id"] for item in review["findings"]]
            self.assertEqual(len(ids), len(set(ids)))

    def test_engine_anchor_is_immutable_across_repeated_tamper_validation(self):
        with tempfile.TemporaryDirectory() as outdir:
            os.makedirs(os.path.join(outdir, "tables"))
            artifact = os.path.join(outdir, "tables", "result.csv")
            with open(artifact, "w", encoding="utf-8") as fh:
                fh.write("x\n1\n")
            effect_validation = {"ok": True, "canonical": [], "invalid_named": [], "local": [], "files": [], "errors": []}
            first = publication.finalize_run(base_manifest(outdir), study_contract=valid_contract(), effect_validation=effect_validation, software_versions={}, input_base=outdir)
            anchor = first["engine_anchor_digest"]
            with open(artifact, "a", encoding="utf-8") as fh:
                fh.write("2\n")
            for _ in range(3):
                first = publication.finalize_run(first, study_contract=valid_contract(), effect_validation=effect_validation, software_versions={}, input_base=outdir)
                self.assertEqual("blocked", first["status"])
                self.assertEqual(anchor, first["engine_anchor_digest"])
            os.remove(artifact)
            deleted = publication.finalize_run(first, study_contract=valid_contract(), effect_validation=effect_validation, software_versions={}, input_base=outdir)
            self.assertEqual("blocked", deleted["status"])

    def test_reviewer_decision_cannot_clear_automated_failure(self):
        findings = [publication.finding("PUB-X", "universal_hard", "critical", "bad", "fix", blocking=True, check_status="fail")]
        decision = {"decision": "accepted", "reviewer": "reviewer-1",
                    "evidence_locations": ["tables/x.csv"],
                    "evidence_sha256": {"tables/x.csv": "0" * 64}}
        self.assertEqual("blocked", publication._status(findings, {"PUB-X": decision}))
        pending = [publication.finding("PUB-H", "advisory", "warning", "human", "review", human_review=True, check_status="not_checked")]
        self.assertEqual("ready_for_manuscript_integration", publication._status(pending, {"PUB-H": decision}))
        self.assertEqual("review_required", publication._status(pending, {"PUB-H": {"decision": "accepted"}}))
        dynamic = json.loads(json.dumps(decision))
        dynamic["evidence_locations"] = [publication.REVIEW_REL]
        dynamic["evidence_sha256"] = {publication.REVIEW_REL: "0" * 64}
        self.assertEqual("review_required", publication._status(pending, {"PUB-H": dynamic}))

    def test_reviewer_decisions_require_fixed_exactly_hashed_evidence_in_core(self):
        with tempfile.TemporaryDirectory() as outdir:
            os.makedirs(os.path.join(outdir, "tables"))
            evidence = os.path.join(outdir, "tables", "x.csv")
            with open(evidence, "w", encoding="utf-8") as fh:
                fh.write("x\n1\n")
            decision = {
                "decision": "accepted", "decided_at": "2026-09-04T00:00:00Z",
                "reviewer": "reviewer-1", "evidence_locations": ["tables/x.csv"],
                "evidence_sha256": {"tables/x.csv": publication.sha256_file(evidence)},
            }
            valid = base_manifest(outdir)
            valid["reviewer_decisions"] = {"PUB-U-001": decision}
            effect = {"ok": True, "canonical": [], "invalid_named": [], "local": [], "files": [], "errors": []}
            publication.finalize_run(valid, study_contract=valid_contract(), effect_validation=effect,
                                     software_versions={}, input_base=outdir)
            persisted_manifest = publication.read_publication_manifest(outdir)
            self.assertEqual(publication.sha256_file(evidence),
                             persisted_manifest["reviewer_decisions"]["PUB-U-001"]["evidence_sha256"]["tables/x.csv"])
            self.assertEqual(persisted_manifest["reviewer_decisions"], publication.validate_reviewer_decisions(
                outdir, persisted_manifest["reviewer_decisions"]))
            valid_review = publication._read_json(os.path.join(outdir, *publication.REVIEW_REL.split("/")))
            schema_invalid_review = json.loads(json.dumps(valid_review))
            schema_invalid_review["reviewer_decisions"]["PUB-U-001"].pop("evidence_sha256")
            self.assertTrue(publication.validate_instance(schema_invalid_review, "publication_review"))
            rejected = base_manifest(outdir)
            rejected_decision = json.loads(json.dumps(decision))
            rejected_decision["decision"] = "rejected"
            rejected["reviewer_decisions"] = {"PUB-U-001": rejected_decision}
            publication.finalize_run(rejected, study_contract=valid_contract(), effect_validation=effect,
                                     software_versions={}, input_base=outdir)
            for mutate in (
                lambda item: item.pop("evidence_sha256"),
                lambda item: item["evidence_sha256"].update({"extra.txt": "0" * 64}),
                lambda item: item["evidence_sha256"].update({"tables/x.csv": "0" * 64}),
                lambda item: (item.update({"evidence_locations": [publication.REVIEW_REL]}),
                              item.update({"evidence_sha256": {publication.REVIEW_REL: "0" * 64}})),
            ):
                bad = base_manifest(outdir)
                bad_decision = json.loads(json.dumps(decision))
                mutate(bad_decision)
                bad["reviewer_decisions"] = {"PUB-U-001": bad_decision}
                with self.assertRaises(ValueError):
                    publication.finalize_run(bad, study_contract=valid_contract(), effect_validation=effect,
                                             software_versions={}, input_base=outdir)

    def test_dynamic_evidence_rejects_all_case_slash_and_dot_aliases(self):
        with tempfile.TemporaryDirectory() as outdir:
            os.makedirs(os.path.join(outdir, "tables"))
            with open(os.path.join(outdir, "tables", "x.csv"), "w", encoding="utf-8") as fh:
                fh.write("x\n1\n")
            effect = {"ok": True, "canonical": [], "invalid_named": [], "local": [], "files": [], "errors": []}
            publication.finalize_run(base_manifest(outdir), study_contract=valid_contract(),
                                     effect_validation=effect, software_versions={}, input_base=outdir)
            for dynamic in publication.PUBLICATION_DYNAMIC:
                aliases = (dynamic.upper(), dynamic.replace("/", "\\"),
                           dynamic.replace("/", "/./", 1), dynamic + " ")
                for alias in aliases:
                    decision = {
                        "decision": "accepted", "decided_at": "2026-09-04T00:00:00Z",
                        "reviewer": "reviewer-1", "evidence_locations": [alias],
                        "evidence_sha256": {alias: "0" * 64},
                    }
                    with self.assertRaisesRegex(ValueError, "dynamic publication artifacts"):
                        publication.validate_reviewer_decisions(outdir, {"PUB-U-001": decision})
                    self.assertFalse(publication._accepted_human_decision(decision), alias)

    def test_outline_omits_missing_clauses_and_pipe_keys(self):
        review = {"status": "review_required", "findings": []}
        value_map = {"values": {" a | x ||| RR ": {
            "analysis_id": "a", "term": "x", "effect_type": "RR", "estimate": "1.2",
            "ci_low": None, "ci_high": None, "p_value": None,
            "sources": ["tables/effect.csv:2"],
        }}}
        outline = publication._outline(review, [], valid_contract(), value_map)
        self.assertNotIn("None", outline)
        self.assertNotIn("a | x ||| RR", outline)
        self.assertIn("a - x - RR", outline)
        self.assertIn("source: `tables/effect.csv:2`", outline)

    def test_imported_preseeded_unhashed_decisions_are_rejected(self):
        with tempfile.TemporaryDirectory() as source, tempfile.TemporaryDirectory() as target_parent:
            os.makedirs(os.path.join(source, "tables"))
            with open(os.path.join(source, "tables", "x.csv"), "w", encoding="utf-8") as fh:
                fh.write("x\n1\n")
            effect = {"ok": True, "canonical": [], "invalid_named": [], "local": [], "files": [], "errors": []}
            manifest = publication.finalize_run(base_manifest(source), study_contract=valid_contract(),
                                                effect_validation=effect, software_versions={}, input_base=source)
            manifest["reviewer_decisions"] = {"PUB-U-001": {
                "decision": "accepted", "decided_at": "2026-09-04T00:00:00Z",
                "reviewer": "seeded", "evidence_locations": ["tables/x.csv"],
            }}
            publication.write_json(os.path.join(source, *publication.MANIFEST_REL.split("/")), manifest)
            imported_run_id = "55555555-5555-4555-8555-555555555555"
            imported_target = os.path.join(target_parent, imported_run_id)
            def allocate(_module, _requested):
                os.makedirs(imported_target)
                return imported_run_id, imported_target, None
            with tempfile.TemporaryDirectory() as registry, \
                    mock.patch.object(server, "_allocate_run_directory", side_effect=allocate), \
                    mock.patch.object(server, "RUN_REGISTRY", registry), \
                    mock.patch.object(server, "_software_versions", return_value={}):
                with self.assertRaisesRegex(ValueError, "evidence_sha256"):
                    server.medstat_validate_publication(outdir=source)

    def test_public_status_vocabulary_is_reachable(self):
        self.assertEqual("blocked", publication._status([publication.finding("x", "universal_hard", "critical", "x", "x", blocking=True, check_status="fail")]))
        self.assertEqual("needs_input", publication._status([publication.finding("x", "design_conditional", "warning", "x", "x", check_status="needs_input")]))
        self.assertEqual("review_required", publication._status([publication.finding("x", "advisory", "warning", "x", "x", human_review=True, check_status="not_checked")]))
        self.assertEqual("ready_for_manuscript_integration", publication._status([]))


HELP_AGREEMENT = """\
  --rater-cols A,B,C           the rater columns (complete balanced matrix)
  --icc-unit WORD              single | average
  --rater-population WORD      random | fixed
  --same-raters BOOL           true | false
  --adequacy-threshold X       user acceptability threshold; takes precedence over any band
  --case-level VALUE           --noncase-level VALUE
  --mode WORD                  deterministic | grid | probabilistic
  --differential BOOL          true | false
  --se-exposed X   --se-unexposed X   --sp-exposed X   --sp-unexposed X
"""

HELP_LATENT_CLASS = """\
Complex survey design (all three or none; route A, sec 8.3 -- fitting is
always unweighted, only the outcome step and the third prevalence column use it)
  --weights NAME --svy-strata NAME --svy-psu NAME --nest true|false
"""

HELP_NETWORK_META = """\
Output
  --prefix TEXT              filename prefix (default 'nma')
  --lang en                  English only (project convention); flag accepted for CLI-shape consistency
  --force                    proceed past an NM-02/NM-09/NM-16/NM-19/NM-20/NM-21 block; recorded in provenance/
"""


class WrapperFixTests(unittest.TestCase):
    """Defects E8 (boolean flags) and E15 a-d (robustness)."""

    def _argv(self, help_text, args):
        with mock.patch.object(server, "_help_text", return_value=help_text):
            return server._to_argv("any", args, cwd=server.WORKSPACE)

    # --- E8 ---------------------------------------------------------------
    def test_e8_explicit_bool_flag_gets_true_false_value(self):
        # old code: true -> bare `--same-raters` (R: "given without a value")
        self.assertEqual(["--same-raters", "true"],
                         self._argv(HELP_AGREEMENT, {"same-raters": True}))
        self.assertEqual(["--same-raters", "false"],
                         self._argv(HELP_AGREEMENT, {"same-raters": False}))
        self.assertEqual(["--differential", "false"],
                         self._argv(HELP_AGREEMENT, {"differential": False}))

    def test_e8_true_false_literal_form_and_false_not_dropped(self):
        # old code: false was dropped, so the engine default TRUE stayed on
        self.assertEqual(["--nest", "false"],
                         self._argv(HELP_LATENT_CLASS, {"nest": False}))
        self.assertEqual(["--nest", "true"],
                         self._argv(HELP_LATENT_CLASS, {"nest": True}))

    def test_e8_genuine_switch_stays_bare(self):
        self.assertEqual(["--force"], self._argv(HELP_NETWORK_META, {"force": True}))
        self.assertEqual([], self._argv(HELP_NETWORK_META, {"force": False}))

    def test_e8_value_flags_are_not_misread_as_bool(self):
        self.assertEqual({"same-raters", "differential"},
                         server._parse_bool_flags(HELP_AGREEMENT))
        self.assertEqual({"nest"}, server._parse_bool_flags(HELP_LATENT_CLASS))
        self.assertEqual(set(), server._parse_bool_flags(HELP_NETWORK_META))
        self.assertEqual({"a", "b", "c"}, server._parse_bool_flags(
            "  --a TRUE|FALSE  x\n  --b false|true\n  --c [true|false] y\n"
            "  --d WORD  true story\n"))

    # --- E15a -------------------------------------------------------------
    def test_e15a_foreign_windows_path_rejected_on_any_host(self):
        old_cwd = os.getcwd()
        os.chdir(server.SUITE)
        try:
            self.assertFalse(server._under_allowed_root(r"C:\Windows\win.ini"))
        finally:
            os.chdir(old_cwd)

    # --- E15b -------------------------------------------------------------
    def test_e15b_missing_interpreter_gives_typed_error(self):
        with mock.patch.dict(server._HELP_CACHE, {}, clear=True), \
                mock.patch.object(server, "_build_cmd", return_value=["no-such-interpreter"]), \
                mock.patch.object(server, "_exec", side_effect=FileNotFoundError("no such file")):
            with self.assertRaisesRegex(RuntimeError, "MS_HELP_UNAVAILABLE.*FileNotFoundError"):
                server._help_text("sample-size")

    # --- E15c -------------------------------------------------------------
    def test_e15c_engine_is_validated_before_help_is_spawned(self):
        with mock.patch.object(server, "_help_text",
                               side_effect=AssertionError("R was spawned before engine validation")) as spy:
            with self.assertRaises(ValueError):
                server.medstat_run("sample-size", {"design": "prop_2sample"}, engine="bogus")
            spy.assert_not_called()

    # --- E15d -------------------------------------------------------------
    def _plant_table(self, outdir, rows):
        os.makedirs(os.path.join(outdir, "tables"))
        with open(os.path.join(outdir, "tables", "et.csv"), "w", encoding="utf-8", newline="") as fh:
            fh.write("term,estimate,ci_low,ci_high,p_value\n")
            for row in rows:
                fh.write(",".join(row) + "\n")

    def test_e15d_degenerate_scan_covers_rows_past_the_response_slice(self):
        rows = [["t%d" % i, "1.5", "1.1", "2.0", "0.01"] for i in range(24)]
        rows.append(["zero_width", "3.1", "3.1", "3.1", "0.9"])        # row 25
        rows.append(["na_ci", "2.2", "NA", "NA", "0.5"])               # row 26
        rows.append(["ref_level (reference)", "1", "NA", "NA", "NA"])  # reference row: exempt
        rows.append(["outside", "9.9", "1.1", "1.8", "0.02"])          # row 28
        with tempfile.TemporaryDirectory() as outdir:
            self._plant_table(outdir, rows)
            slim, _src, _kind = server._scan_effect_tables(outdir)
            self.assertEqual(server._ET_MAX_ROWS, len(slim))
            # the old behaviour: scanning the truncated slice finds nothing
            self.assertEqual([], server._degenerate_estimates(slim))
            flagged = server._degenerate_estimates(server._all_effect_rows(outdir))
        issues = " | ".join("%s: %s" % (f["row"], f["issue"]) for f in flagged)
        self.assertEqual(3, len(flagged), issues)
        self.assertIn("zero-width", issues)
        self.assertIn("NA CI", issues)
        self.assertIn("outside its CI", issues)

    def test_e15d_converged_false_is_surfaced(self):
        self.assertEqual([{"row": "results.json", "issue": "converged: false"}],
                         server._degenerate_estimates([], {"converged": False}))
        nested = server._degenerate_estimates([], {"fit": {"converged": False}})
        self.assertEqual("results.json/fit", nested[0]["row"])
        self.assertEqual([], server._degenerate_estimates([], {"converged": True}))
        with tempfile.TemporaryDirectory() as outdir:
            with open(os.path.join(outdir, "x_results.json"), "w", encoding="utf-8") as fh:
                json.dump({"converged": False, "n": 10}, fh)
            self.assertEqual({"converged": False, "n": 10}, server._load_results(outdir))

    def test_e15d_flag_list_is_capped_with_a_count(self):
        rows = [{"term": "t%d" % i, "estimate": "2", "ci_low": "2", "ci_high": "2"}
                for i in range(15)]
        flagged = server._degenerate_estimates(rows)
        self.assertEqual(11, len(flagged))
        self.assertIn("5 further", flagged[-1]["issue"])

    def test_test_statistic_rows_are_not_degenerate_but_missing_cis_still_are(self):
        # rcs-analysis writes its joint chi-square tests as effect_type "other"
        # with a P value and no interval; that is by design, not a defect.
        tests = [
            {"analysis_id": "rcs_overall", "term": "x", "level": "overall", "effect_type": "other",
             "estimate": "12.4", "p_value": "0.002", "test_name": "Wald chi-square test"},
            {"analysis_id": "rcs_nonlinearity", "term": "x", "level": "nonlinearity", "effect_type": "other",
             "estimate": "3.1", "ci_low": "", "ci_high": "NA", "p_value": "0.21",
             "test_name": "log-likelihood ratio test"},
        ]
        self.assertEqual([], server._degenerate_estimates(tests))
        # Still flagged: a ratio row with no CI, an "other" row without a P value,
        # and an "other" row that has one interval bound but not the other.
        still = [
            {"analysis_id": "m", "term": "t1", "effect_type": "HR", "estimate": "1.5", "p_value": "0.01"},
            {"analysis_id": "m", "term": "t2", "effect_type": "other", "estimate": "2.0"},
            {"analysis_id": "m", "term": "t3", "effect_type": "other", "estimate": "2.0",
             "ci_low": "1.0", "p_value": "0.05", "test_name": "Wald chi-square test"},
        ]
        flagged = server._degenerate_estimates(still)
        self.assertEqual(["m / t1", "m / t2", "m / t3"], [item["row"] for item in flagged])
        # A test row never hides a genuine zero-width interval on another row.
        mixed = server._degenerate_estimates(tests + [
            {"analysis_id": "m", "term": "t4", "effect_type": "OR", "estimate": "2", "ci_low": "2", "ci_high": "2"}])
        self.assertEqual(["m / t4"], [item["row"] for item in mixed])

    def test_plain_other_effects_are_not_exempt_and_nonfinite_intervals_are_defects(self):
        # Review fix R4: effect_type "other" also carries ordinary effects (relative risk
        # ratio, delta AUC, kappa). Only a row that names a hypothesis test may lack an interval.
        kappa = {"analysis_id": "agree", "term": "kappa", "effect_type": "other", "estimate": "0.61",
                 "p_value": "0.001", "test_name": "vcd::Kappa"}            # engine name, not a test
        delta_auc = {"analysis_id": "roc", "term": "delta_auc", "effect_type": "other", "estimate": "0.04",
                     "p_value": "0.03"}                                     # no test_name at all
        self.assertEqual(["agree / kappa", "roc / delta_auc"],
                         [i["row"] for i in server._degenerate_estimates([kappa, delta_auc])])
        named = {"analysis_id": "t", "term": "x", "effect_type": "other", "estimate": "3.1",
                 "p_value": "0.2", "test_name": "Wald chi-square test"}
        self.assertEqual([], server._degenerate_estimates([named]))
        # A present-but-non-finite or malformed interval on a named test row is a defect, not an absence.
        for low, high in (("Inf", "Inf"), ("-Inf", "3"), ("1", "Inf"), ("abc", ""), ("", "x"), ("0.5", "")):
            with self.subTest(low=low, high=high):
                flagged = server._degenerate_estimates([dict(named, ci_low=low, ci_high=high)])
                self.assertEqual(["t / x"], [i["row"] for i in flagged])
        for token in ("", "NA", "na", "NaN", "null", "None"):
            self.assertEqual([], server._degenerate_estimates([dict(named, ci_low=token, ci_high=token)]), token)
        # ordinary ratio rows with missing / Inf intervals stay flagged as before
        self.assertEqual(1, len(server._degenerate_estimates(
            [{"analysis_id": "m", "term": "t", "effect_type": "RR", "estimate": "2", "ci_low": "1", "ci_high": "Inf"}])))


class EffectTableCliTests(unittest.TestCase):
    @unittest.skipUnless(os.path.isfile(NATIVE_RSCRIPT), "native R 4.6.0 is unavailable")
    def test_persisted_types_are_restored_and_fake_schema_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            valid = os.path.join(tmp, "effect_table.csv")
            header = [
                "term", "level", "analysis_id", "effect_type", "estimate", "ci_low",
                "ci_high", "ci_level", "p_value", "p_adjusted", "p_adj_method",
                "n_unweighted", "n_events", "design_df", "weighted", "stratum_var",
                "stratum", "test_name", "model_spec_hash", "notes",
            ]
            with open(valid, "w", newline="", encoding="utf-8") as fh:
                writer = csv.writer(fh)
                writer.writerow(header)
                writer.writerow([
                    "treatment", "", "primary", "RR", "0.8", "0.7", "0.9",
                    "0.95", "0.01", "", "", "100", "10", "", "FALSE",
                    "", "", "glm", "abc", "",
                ])
            fake = os.path.join(tmp, "fake.csv")
            with open(fake, "w", newline="", encoding="utf-8") as fh:
                writer = csv.writer(fh)
                writer.writerow(["term", "analysis_id", "effect_type", "estimate", "ci_low", "ci_high", "p_value"])
                writer.writerow(["x", "m1", "RR", "1.2", "1.0", "1.4", "0.05"])
            proc = subprocess.run(
                [NATIVE_RSCRIPT, server.EFFECT_VALIDATOR, valid, fake],
                stdin=subprocess.DEVNULL, capture_output=True, check=True, timeout=60,
            )
            payload = json.loads(proc.stdout.decode("utf-8"))
            self.assertFalse(payload["ok"])
            files = payload["files"]
            self.assertTrue(files[0]["ok"], files[0])
            self.assertFalse(files[1]["ok"], files[1])
            self.assertIn("missing required column", json.dumps(files[1]["errors"]))

    @unittest.skipUnless(os.path.isfile(NATIVE_RSCRIPT), "native R 4.6.0 is unavailable")
    def test_structural_subgroup_header_is_accepted_but_real_effect_gaps_are_not(self):
        header = [
            "term", "level", "analysis_id", "effect_type", "estimate", "ci_low",
            "ci_high", "ci_level", "p_value", "p_adjusted", "p_adj_method",
            "n_unweighted", "n_events", "design_df", "weighted", "stratum_var",
            "stratum", "test_name", "model_spec_hash", "notes", "row_role",
        ]
        overall = ["Overall", "", "model3", "OR", "1.04", "0.99", "1.08", "0.95", "0.1",
                   "", "", "600", "", "", "FALSE", "", "", "", "abc", "per unit", ""]
        sub_header = ["sex", "", "model3", "", "", "", "", "", "", "", "", "", "", "",
                      "FALSE", "", "", "", "", "", "subgroup_header"]
        level = ["Female", "", "model3", "OR", "1.03", "0.97", "1.10", "0.95", "0.27",
                 "", "", "288", "", "", "FALSE", "", "", "", "def", "", ""]
        # a REAL effect row whose estimate is missing and unexplained
        gap = ["Male", "", "model3", "OR", "", "", "", "0.95", "", "", "", "312", "", "",
               "FALSE", "", "", "", "ghi", "", ""]
        unmarked_header = list(sub_header)
        unmarked_header[-1] = ""  # same empty row WITHOUT the explicit marker
        fake_header = list(sub_header)
        fake_header[4] = "1.2"  # marker present but the row carries an estimate

        def write(tmp, name, rows):
            path = os.path.join(tmp, name)
            with open(path, "w", newline="", encoding="utf-8") as fh:
                writer = csv.writer(fh)
                writer.writerow(header)
                writer.writerows(rows)
            return path

        with tempfile.TemporaryDirectory() as tmp:
            paths = [
                write(tmp, "ok.csv", [overall, sub_header, level]),
                write(tmp, "gap.csv", [overall, sub_header, level, gap]),
                write(tmp, "unmarked.csv", [overall, unmarked_header, level]),
                write(tmp, "fake.csv", [overall, fake_header, level]),
            ]
            proc = subprocess.run(
                [NATIVE_RSCRIPT, server.EFFECT_VALIDATOR] + paths,
                stdin=subprocess.DEVNULL, capture_output=True, check=True, timeout=60,
            )
        files = json.loads(proc.stdout.decode("utf-8"))["files"]
        self.assertTrue(files[0]["ok"], files[0])
        self.assertFalse(files[1]["ok"], files[1])
        self.assertIn("'estimate' is NA/empty in row(s) 4", json.dumps(files[1]["errors"]))
        self.assertFalse(files[2]["ok"], files[2])
        self.assertIn("row(s) 2", json.dumps(files[2]["errors"]))
        self.assertFalse(files[3]["ok"], files[3])
        self.assertIn("structural row", json.dumps(files[3]["errors"]))


if __name__ == "__main__":
    unittest.main(verbosity=2)
