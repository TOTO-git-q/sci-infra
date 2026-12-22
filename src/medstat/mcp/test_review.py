#!/usr/bin/env python3
"""Tests for the advisory LLM review slot (WP-I3). No real LLM is ever called.

Backends are faked with a local Python script ("command" backend). The codex
backend is tested by argument construction only. The last class runs real
sample-size runs on the native engine (skipped when native R is absent).
"""

import copy
import json
import os
import socket
import sys
import tempfile
import textwrap
import unittest
from unittest import mock

import file_lock
import publication
import review_slot
import server
from test_publication import valid_contract

HERE = os.path.dirname(os.path.abspath(__file__))
NATIVE_RSCRIPT = os.environ.get("MEDSTAT_TEST_RSCRIPT", r"C:\Program Files\R\R-4.6.0\bin\Rscript.exe")

GOOD_ANSWER = {
    "overall": "revise",
    "summary": "One wording issue.",
    "findings": [{
        "id": "F1", "severity": "major", "category": "claim_strength",
        "location": "results.md, paragraph 1", "issue": "The text says 'caused' for an association.",
        "suggestion": "Say 'was associated with'.", "evidence_refs": ["runs[0].drafts"],
    }],
    "wording_flags": [{"location": "results.md", "text": "caused", "issue": "causal verb", "suggestion": "was associated with"}],
    "unsupported_claims": [],
}


def read_text(path):
    with open(path, encoding="utf-8") as fh:
        return fh.read()


def read_json(path):
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def write_script(directory, name, body):
    path = os.path.join(directory, name)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(textwrap.dedent(body))
    return path


def section(**overrides):
    base = {
        "label": None, "run_id": "11111111-1111-4111-8111-111111111111", "module": "assoc-workflow",
        "engine": "native", "exit_code": 0, "publication_status": "review_required",
        "effect_row_sources": ["tables/x.csv"],
        "effect_rows": [{"analysis_id": "model3", "term": "bmi", "effect_type": "OR", "estimate": "1.2",
                         "ci_low": "1.1", "ci_high": "1.3", "p_value": "0.001", "n_unweighted": "1200",
                         "n_events": "150"}],
        "qc_findings": [{"id": "AW-45", "severity": "error", "message": "check", "blocking": False,
                         "action": "", "source": "qc/x.csv"}],
        "publication_findings": [], "degenerate_estimates": [], "model_diagnostics": [],
        "drafts": {"draft/results.md": "BMI was associated with the outcome (OR 1.2, 95% CI 1.1-1.3)."},
    }
    base.update(overrides)
    return base


class ReviewBase(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.root = os.path.realpath(self._tmp.name)
        self.config_path = os.path.join(self.root, "backends.json")
        env = mock.patch.dict(os.environ, {review_slot.BACKENDS_ENV: self.config_path})
        env.start()
        self.addCleanup(env.stop)

    def write_config(self, backends, default=None):
        cfg = {"backends": backends}
        if default:
            cfg["default"] = default
        with open(self.config_path, "w", encoding="utf-8") as fh:
            json.dump(cfg, fh)

    def fake(self, body, name=None, **extra):
        self._fake_count = getattr(self, "_fake_count", 0) + 1
        script = write_script(self.root, name or "fake%d.py" % self._fake_count, body)
        entry = {"type": "command", "argv": [sys.executable, script], "timeout_s": 60}
        entry.update(extra)
        return entry

    def canned(self, answer_text):
        return self.fake("import sys\nsys.stdin.read()\nprint(%r)\n" % answer_text)


class BackendConfigTests(ReviewBase):
    def test_example_file_is_loadable(self):
        config = review_slot.load_backends(os.path.join(HERE, "review_backends.example.json"))
        self.assertEqual({"codex_exec", "command", "none"}, {b["type"] for b in config["backends"].values()})
        name, cfg = review_slot.select_backend(config, "off")
        self.assertEqual("none", cfg["type"])

    def test_no_config_means_no_backend(self):
        os.environ.pop(review_slot.BACKENDS_ENV)
        self.assertEqual((None, None), review_slot.select_backend(review_slot.load_backends(), None))

    def test_bad_configs_are_refused(self):
        for backends in ({"a": {"type": "telepathy"}}, {"a": {"type": "command"}}, {"a": {"type": "codex_exec"}}):
            self.write_config(backends)
            with self.assertRaises(review_slot.ReviewRefusal) as ctx:
                review_slot.load_backends()
            self.assertEqual("MS_REVIEW_CONFIG", ctx.exception.code)
        self.write_config({"a": {"type": "none"}}, default="missing")
        with self.assertRaises(review_slot.ReviewRefusal):
            review_slot.load_backends()
        with self.assertRaises(review_slot.ReviewRefusal):
            review_slot.load_backends(os.path.join(self.root, "absent.json"))

    def test_unknown_backend_name_is_refused(self):
        self.write_config({"a": {"type": "none"}})
        with self.assertRaises(review_slot.ReviewRefusal) as ctx:
            review_slot.select_backend(review_slot.load_backends(), "b")
        self.assertEqual("MS_REVIEW_BACKEND_UNKNOWN", ctx.exception.code)

    def test_codex_argv_mirrors_the_reviewed_invocation(self):
        argv = review_slot.codex_argv({"type": "codex_exec", "model": "gpt-x", "reasoning_effort": "high"},
                                      "/tmp/w", "/tmp/w/answer.txt")
        self.assertEqual(["codex", "exec"], argv[:2])
        for flag in ("--ignore-user-config", "--ephemeral", "--skip-git-repo-check", "--ignore-rules"):
            self.assertIn(flag, argv)
        pairs = [(argv[i], argv[i + 1]) for i in range(len(argv) - 1)]
        for pair in (("-m", "gpt-x"), ("-c", "model_reasoning_effort=high"), ("-c", "approval_policy=never"),
                     ("-c", "web_search=disabled"), ("-s", "read-only"), ("--color", "never"),
                     ("-C", "/tmp/w"), ("-o", "/tmp/w/answer.txt")):
            self.assertIn(pair, pairs)
        disabled = [argv[i + 1] for i, item in enumerate(argv) if item == "--disable"]
        self.assertEqual(set(review_slot.CODEX_DISABLES), set(disabled))
        self.assertEqual("-", argv[-1])  # prompt on stdin


class PrivacyAndPacketTests(ReviewBase):
    def test_row_level_keys_are_refused_anywhere_in_the_packet(self):
        for bad in ({"rows": [{"a": 1}]}, {"model_diagnostics": [{"subject_id": 5}]},
                    {"drafts": {"x": "t"}, "hadm_id": 3}, {"effect_rows": [{"Stay-ID": 1}]}):
            run = section(**bad)
            with self.subTest(bad=bad):
                with self.assertRaises(review_slot.ReviewRefusal) as ctx:
                    review_slot.build_packet([run], kind="run", study_contract=valid_contract())
                self.assertEqual("MS_REVIEW_PRIVACY", ctx.exception.code)

    def test_prose_outcome_verbs_survivors_and_fractions_are_suppressed(self):
        # Main-session acceptance probe: forms the first sanitiser let through.
        counter = [0, 0]
        cases = {
            "Of 1,234 patients, 3 died.": "Of 1,234 patients, <10 died.",
            "There were 5 deaths and 2 survivors": "There were <10 deaths and <10 survivors",
            "2/15 (13.3%) died": "<10/15 (13.3%) died",
            "3/1,234 died": "<10/1,234 died",
        }
        for raw, expected in cases.items():
            with self.subTest(raw=raw):
                self.assertEqual(expected, review_slot.sanitize_text(raw, counter))
        # Not counts: model numbers, knots, decimals, CIs, dates, large fractions.
        for keep in ("Model 2 adjusted for 3 knots", "OR 1.52 (1.10-2.03)", "January 1/2026", "12/150 died"):
            with self.subTest(keep=keep):
                self.assertEqual(keep, review_slot.sanitize_text(keep, counter))

    def test_small_counts_are_suppressed_in_structured_fields_and_prose(self):
        run = section(
            effect_rows=[{"term": "x", "n_unweighted": "1200", "n_events": "4", "estimate": "1.5"},
                         {"term": "y", "n_unweighted": 7, "n_events": 0}],
            drafts={"draft/results.md": "Among n = 6 women, 3 events occurred; 12 events elsewhere; P = 0.04."})
        packet = review_slot.build_packet([run], kind="run", study_contract=valid_contract())
        rows = packet["runs"][0]["effect_rows"]
        self.assertEqual("<10", rows[0]["n_events"])
        self.assertEqual("1200", rows[0]["n_unweighted"])
        self.assertEqual("<10", rows[1]["n_unweighted"])
        self.assertEqual(0, rows[1]["n_events"])         # zero is not a small positive count
        self.assertEqual("1.5", rows[0]["estimate"])       # non-count fields untouched
        text = packet["runs"][0]["drafts"]["draft/results.md"]
        self.assertIn("n = <10", text)
        self.assertIn("<10 events occurred", text)
        self.assertIn("12 events elsewhere", text)
        self.assertIn("P = 0.04", text)
        self.assertGreaterEqual(packet["privacy"]["suppressed_values"], 4)

    def test_oversize_packet_is_truncated_then_refused(self):
        big = section(drafts={"draft/a.md": "word " * 20000},
                      effect_rows=[{"term": "t%d" % i, "estimate": "1"} for i in range(200)])
        packet = review_slot.build_packet([big], kind="run", study_contract=None, max_chars=30000)
        self.assertLessEqual(len(json.dumps(packet, ensure_ascii=False, sort_keys=True)), 30000)
        self.assertTrue(packet["truncation_notes"])
        with self.assertRaises(review_slot.ReviewRefusal) as ctx:
            review_slot.build_packet([big], kind="run", study_contract=valid_contract(), max_chars=500)
        self.assertEqual("MS_REVIEW_PACKET_TOO_LARGE", ctx.exception.code)

    def test_cap_is_configurable_from_the_environment(self):
        with mock.patch.dict(os.environ, {review_slot.MAX_CHARS_ENV: "777"}):
            with self.assertRaises(review_slot.ReviewRefusal):
                review_slot.build_packet([section()], kind="run", study_contract=valid_contract())
        self.assertEqual(120000, review_slot.DEFAULT_MAX_CHARS)


class ReviewRunTests(ReviewBase):
    def run_review(self, **kwargs):
        out = os.path.join(self.root, "target")
        os.makedirs(out, exist_ok=True)
        kwargs.setdefault("kind", "run")
        kwargs.setdefault("study_contract", valid_contract())
        result = review_slot.run_review(out, [section()], **kwargs)
        return out, result

    def test_no_backend_configured_is_a_dry_run_that_writes_packet_and_prompt_only(self):
        os.environ.pop(review_slot.BACKENDS_ENV)
        out, result = self.run_review()
        self.assertEqual("dry_run", result["status"])
        self.assertIsNone(result["reference"])
        self.assertEqual({"review_packet.json", "review_prompt.md"}, set(os.listdir(os.path.join(out, "review"))))
        prompt = read_text(os.path.join(out, "review", "review_prompt.md"))
        self.assertNotIn("{{", prompt)
        self.assertIn("RESULT LOGIC and WORDING", prompt)
        self.assertIn('"overall"', prompt)                      # the answer schema is embedded
        self.assertIn("BMI was associated", prompt)             # the packet is embedded
        self.assertNotIn("journal", prompt.split("## What not to do")[0].lower())
        self.assertEqual(review_slot.sha256_text(prompt), result["prompt_sha256"])

    def test_explicit_dry_run_skips_a_configured_backend(self):
        marker = os.path.join(self.root, "called.txt")
        self.write_config({"fake": self.fake("open(%r, 'w').write('x')\nprint('{}')\n" % marker)}, default="fake")
        out, result = self.run_review(dry_run=True)
        self.assertEqual("dry_run", result["status"])
        self.assertFalse(os.path.exists(marker))
        self.assertFalse(os.path.exists(os.path.join(out, "review", "llm_review.json")))

    def test_valid_answer_from_a_command_backend_is_persisted_with_a_receipt(self):
        canned = json.dumps(GOOD_ANSWER)
        self.write_config({"fake": self.canned(canned)}, default="fake")
        out, result = self.run_review()
        self.assertEqual("completed", result["status"])
        self.assertEqual("revise", result["overall"])
        review = read_json(os.path.join(out, "review", "llm_review.json"))
        self.assertEqual("automated_llm", review["reviewer_type"])
        self.assertTrue(review["advisory_only"])
        self.assertEqual(GOOD_ANSWER, review["answer"])
        receipt = read_json(os.path.join(out, "review", "llm_review_receipt.json"))
        self.assertEqual("fake", receipt["backend"])
        self.assertEqual(0, receipt["return_code"])
        self.assertEqual(review_slot.sha256_text(read_text(os.path.join(out, "review", "review_prompt.md"))),
                         receipt["prompt_sha256"])
        self.assertIn(receipt["answer_sha256"], {review_slot.sha256_text(canned + "\n"),
                                                 review_slot.sha256_text(canned + "\r\n")})
        self.assertTrue(receipt["started_utc"] <= receipt["finished_utc"])
        ref = result["reference"]
        self.assertEqual("automated_llm", ref["reviewer_type"])
        self.assertEqual(result["review_sha256"], publication.sha256_file(os.path.join(out, "review", "llm_review.json")))

    def test_the_prompt_reaches_the_backend_on_stdin(self):
        dump = os.path.join(self.root, "stdin.txt")
        body = ("import sys\ndata = sys.stdin.buffer.read()\nopen(%r, 'wb').write(data)\n"
                "print(%r)\n" % (dump, json.dumps(GOOD_ANSWER)))
        self.write_config({"fake": self.fake(body)}, default="fake")
        out, result = self.run_review()
        self.assertEqual("completed", result["status"])
        with open(dump, "rb") as fh:
            sent = fh.read().decode("utf-8")
        self.assertEqual(read_text(os.path.join(out, "review", "review_prompt.md")), sent)

    def test_fenced_json_is_accepted_but_nothing_else_is_repaired(self):
        self.write_config({"fenced": self.canned("```json\n" + json.dumps(GOOD_ANSWER) + "\n```"),
                           "chatty": self.canned("Here is my review: " + json.dumps(GOOD_ANSWER))})
        _out, ok = self.run_review(backend="fenced")
        self.assertEqual("completed", ok["status"])
        _out, bad = self.run_review(backend="chatty")
        self.assertEqual("failed", bad["status"])

    def test_malformed_answers_are_failed_reviews_never_coerced(self):
        broken = copy.deepcopy(GOOD_ANSWER)
        del broken["unsupported_claims"]
        wrong_enum = dict(GOOD_ANSWER, overall="approve")
        extra_key = dict(GOOD_ANSWER, verdict="fine")
        bad_sev = copy.deepcopy(GOOD_ANSWER)
        bad_sev["findings"][0]["severity"] = "critical"
        inconsistent = copy.deepcopy(GOOD_ANSWER)
        inconsistent["overall"] = "accept"
        inconsistent["findings"][0]["severity"] = "blocker"
        for label, text in (("not json", "I could not review this."), ("missing member", json.dumps(broken)),
                            ("bad overall", json.dumps(wrong_enum)), ("extra key", json.dumps(extra_key)),
                            ("bad severity", json.dumps(bad_sev)), ("accept with blocker", json.dumps(inconsistent)),
                            ("array", "[1, 2]"), ("empty", "")):
            with self.subTest(label):
                self.write_config({"fake": self.canned(text)}, default="fake")
                out, result = self.run_review()
                self.assertEqual("failed", result["status"])
                self.assertTrue(result["errors"])
                review = read_json(os.path.join(out, "review", "llm_review.json"))
                self.assertEqual("failed", review["status"])
                self.assertIsNone(review["answer"])
                self.assertEqual("failed", result["reference"]["status"])
                self.assertIsNone(result["reference"]["overall"])

    def test_transport_failures_are_failed_reviews(self):
        self.write_config({
            "nonzero": self.fake("import sys\nsys.exit(3)\n", name="nz.py"),
            "slow": self.fake("import time\ntime.sleep(30)\n", name="slow.py", timeout_s=1),
            "missing": {"type": "command", "argv": ["definitely-not-a-program-medstat"], "timeout_s": 5},
        })
        for name, fragment in (("nonzero", "code 3"), ("slow", "timed out"), ("missing", "not found")):
            with self.subTest(name):
                _out, result = self.run_review(backend=name)
                self.assertEqual("failed", result["status"])
                self.assertIn(fragment, " ".join(result["errors"]))

    def test_privacy_refusal_happens_before_any_file_is_written(self):
        self.write_config({"fake": self.canned(json.dumps(GOOD_ANSWER))}, default="fake")
        out = os.path.join(self.root, "target2")
        os.makedirs(out)
        with self.assertRaises(review_slot.ReviewRefusal):
            review_slot.run_review(out, [section(rows=[{"x": 1}])], kind="run", study_contract=valid_contract())
        self.assertFalse(os.path.exists(os.path.join(out, "review")))

    def test_answer_schema_and_prompt_are_valid_and_journal_free(self):
        publication.jsonschema.Draft202012Validator.check_schema(publication.load_schema("llm_review"))
        self.assertEqual([], publication.validate_instance(GOOD_ANSWER, "llm_review"))
        template = read_text(review_slot.PROMPT_PATH)
        self.assertIn("Do not comment on journal style", template)
        for token in ("{{ANSWER_SCHEMA}}", "{{PACKET_JSON}}", "{{REVIEW_ID}}"):
            self.assertIn(token, template)


class PrivacyHardeningTests(ReviewBase):
    """Review fix R1: free text cannot smuggle small counts or identifiers into the prompt."""

    def packet_text(self, **overrides):
        packet = review_slot.build_packet([section(**overrides)], kind="run", study_contract=valid_contract())
        return packet, json.dumps(packet, ensure_ascii=False)

    def test_punctuation_and_label_first_variants_are_suppressed(self):
        cases = {
            "n = 4.": "n = <10.", "N = 7,": "N = <10,", "n=4)": "n=<10)", "(n = 3)": "(n = <10)",
            "Events: 3": "Events: <10", "Deaths 4": "Deaths <10", "events = 2;": "events = <10;",
            "Cases (3)": "Cases (<10)", "4 events.": "<10 events.", "7 participants,": "<10 participants,",
            "four deaths": "<10 deaths", "n_events: 5": "n_events: <10",
        }
        for raw, expected in cases.items():
            with self.subTest(raw):
                packet, _ = self.packet_text(drafts={"draft/results.md": "Result " + raw + " end"})
                self.assertIn(expected, packet["runs"][0]["drafts"]["draft/results.md"])
        # things that must stay
        keep = "P = 0.04; n = 4.5; 12 events; Events: 12; Model 3; 3.5 events; 40% of 5 groups"
        packet, _ = self.packet_text(drafts={"draft/results.md": keep})
        self.assertEqual(keep, packet["runs"][0]["drafts"]["draft/results.md"])

    def test_markdown_table_cells_are_suppressed_by_column_and_by_row_label(self):
        table = ("| Group | N | Events | Mean age |\n|---|---|---|---|\n"
                 "| A | 4 | 12 | 5 |\n| B | 120 | 3 (2.5%) | 61 |\n\n"
                 "| Statistic | A | B |\n|---|---|---|\n| Events | 3 | 14 |\n| N | 8 | 120 |\n| Mean age | 5 | 61 |\n")
        packet, text = self.packet_text(drafts={"draft/results.md": table})
        out = packet["runs"][0]["drafts"]["draft/results.md"]
        self.assertIn("| A | <10 | 12 | 5 |", out)           # N column small, Events 12 kept, Mean age 5 kept
        self.assertIn("| B | 120 | <10 (2.5%) | 61 |", out)
        self.assertIn("| Events | <10 | 14 |", out)
        self.assertIn("| N | <10 | 120 |", out)
        self.assertIn("| Mean age | 5 | 61 |", out)           # not a count row

    def test_embedded_identifiers_are_redacted_everywhere_a_string_can_reach_the_prompt(self):
        leaks = ["subject_id: 12345; age: 67", "hadm_id=20012345", "stay id 30077", "patient id: P-8841",
                 "MRN 77123456", "SSN: 123-45-6789", "ids 1234567890 listed"]
        run = section(
            drafts={"draft/results.md": "Row 1 (" + leaks[0] + ") and " + leaks[1]},
            effect_rows=[{"term": "x", "estimate": "1.2", "notes": leaks[2], "stratum": leaks[3]}],
            qc_findings=[{"id": "Q1", "severity": "error", "message": leaks[4], "blocking": False}],
            publication_findings=[{"rule_id": "R", "message": leaks[5], "recommendation": leaks[6]}])
        contract = valid_contract()
        contract["study_design"] = "cohort; " + leaks[0]
        packet = review_slot.build_packet([run], kind="run", study_contract=contract)
        text = json.dumps(packet, ensure_ascii=False)
        for needle in ("12345", "20012345", "30077", "8841", "77123456", "123-45-6789", "1234567890"):
            self.assertNotIn(needle, text, needle)
        self.assertIn("age: 67", text)                           # ordinary content is untouched
        self.assertGreaterEqual(packet["privacy"]["redacted_identifiers"], 7)

    def test_qc_findings_are_allowlisted_to_id_severity_message(self):
        out = os.path.join(self.root, "qcrun")
        os.makedirs(os.path.join(out, "qc"))
        with open(os.path.join(out, "qc", "x_qc.csv"), "w", encoding="utf-8", newline="") as fh:
            fh.write("id,severity,triggered,blocking,message,action,evidence,source\n"
                     "AW-1,high,TRUE,FALSE,subject_id: 99887 flagged,do x,qc/secret.csv,elsewhere\n")
        sec = review_slot.build_run_section(out)
        self.assertEqual([{"id", "severity", "message", "blocking"}], [set(f) for f in sec["qc_findings"]])
        packet = review_slot.build_packet([sec], kind="run", study_contract=None)
        self.assertNotIn("99887", json.dumps(packet))
        self.assertNotIn("secret.csv", json.dumps(packet))

    def test_plural_group_words_are_refused_only_as_containers(self):
        contract = valid_contract()
        contract["analysis_population"] = {"description": "adults", "participants": "all enrolled adults"}
        review_slot.build_packet([section()], kind="run", study_contract=contract)       # scalar: fine
        for bad in ({"participants": [{"a": 1}]}, {"patients": {"p1": 1}}):
            with self.assertRaises(review_slot.ReviewRefusal):
                review_slot.build_packet([section(**bad)], kind="run", study_contract=None)

    def test_degenerate_estimates_in_the_real_wrapper_shape_do_not_block_review(self):
        # Review fix R5: the wrapper emits {row, issue}; `row` is on the privacy denylist.
        flagged = server._degenerate_estimates([
            {"analysis_id": "m3", "term": "bmi", "effect_type": "OR", "estimate": "2", "ci_low": "2", "ci_high": "2"}],
            {"converged": False})
        self.assertTrue(flagged and "row" in flagged[0])
        safe = review_slot._safe_degenerate(flagged)
        self.assertTrue(all(set(item) == {"effect_row_label", "issue"} for item in safe))
        packet = review_slot.build_packet([section(degenerate_estimates=safe)], kind="run", study_contract=valid_contract())
        self.assertEqual("m3 / bmi", packet["runs"][0]["degenerate_estimates"][0]["effect_row_label"])
        # the raw shape is still refused, which is why it must be translated
        with self.assertRaises(review_slot.ReviewRefusal):
            review_slot.build_packet([section(degenerate_estimates=flagged)], kind="run", study_contract=None)

    def test_build_run_section_translates_degenerate_entries_from_a_real_manifest(self):
        out = os.path.join(self.root, "run")
        os.makedirs(os.path.join(out, "provenance"))
        flagged = server._degenerate_estimates([
            {"analysis_id": "m", "term": "t", "effect_type": "OR", "estimate": "1", "ci_low": "1", "ci_high": "1"}])
        with open(os.path.join(out, "provenance", "publication_manifest.json"), "w", encoding="utf-8") as fh:
            json.dump({"run_id": "r", "module": "x", "status": "review_required", "degenerate_estimates": flagged}, fh)
        sec = review_slot.build_run_section(out)
        packet = review_slot.build_packet([sec], kind="run", study_contract=valid_contract())
        self.assertEqual("m / t", packet["runs"][0]["degenerate_estimates"][0]["effect_row_label"])


class StaleSchemeReviewTests(ReviewBase):
    """Review fix R2: a slow review cannot overwrite a newer forced rerun."""

    def setUp(self):
        super().setUp()
        self.runs = os.path.join(self.root, "runs")
        os.makedirs(self.runs)
        for patcher in (
            mock.patch.object(server, "RUNS_ROOT", self.runs),
            mock.patch.object(server, "RUN_REGISTRY", os.path.join(self.runs, "_registry")),
            mock.patch.object(server, "ALLOWED_ROOTS", list(server.ALLOWED_ROOTS) + [self.runs]),
        ):
            patcher.start()
            self.addCleanup(patcher.stop)
        self.hash = "ab" * 32
        self.dir = os.path.join(self.runs, "schemes", self.hash)
        step_out = os.path.join(self.dir, "steps", "s1", "run1")
        os.makedirs(step_out)
        self.manifest_path = os.path.join(self.dir, "scheme_manifest.json")
        self.manifest = {"schema_version": "medstat.scheme-manifest.v1", "scheme_id": "stale-test",
                         "frozen_hash": self.hash, "status": "completed", "started_utc": "gen1",
                         "steps": [{"step_id": "s1", "module": "x", "required": True, "purpose": "p",
                                    "status": "completed", "outdir": step_out}]}
        publication.write_json(self.manifest_path, self.manifest)
        publication.write_json(os.path.join(self.dir, "scheme.json"), {"study_contract": valid_contract()})

    def rewrite_during_review(self, marker):
        """A fake backend that behaves like a forced rerun finishing while the review runs."""
        body = ("import json, sys\nsys.stdin.read()\nm = json.load(open(%r))\nm['started_utc'] = %r\n"
                "json.dump(m, open(%r, 'w'))\nprint(%r)\n"
                % (self.manifest_path, marker, self.manifest_path, json.dumps(GOOD_ANSWER)))
        return self.fake(body)

    def test_a_current_generation_review_is_attached_by_merging_only_llm_review(self):
        self.write_config({"fake": self.canned(json.dumps(GOOD_ANSWER))}, default="fake")
        before = read_json(self.manifest_path)
        result = server.review_scheme("stale-test")
        self.assertEqual("completed", result["status"])
        after = read_json(self.manifest_path)
        self.assertEqual("automated_llm", after["llm_review"]["reviewer_type"])
        self.assertEqual(result["scheme_generation_sha256"], after["llm_review"]["scheme_generation_sha256"])
        self.assertEqual({k: v for k, v in after.items() if k != "llm_review"}, before)
        self.assertTrue(os.path.isfile(os.path.join(self.dir, "review", "llm_review.json")))

    def test_a_review_that_outlives_a_forced_rerun_is_archived_not_attached(self):
        self.write_config({"slow": self.rewrite_during_review("gen2-forced-rerun")}, default="slow")
        result = server.review_scheme("stale-test")
        self.assertEqual("stale", result["status"])
        self.assertEqual("completed", result["status_before_archive"])
        self.assertFalse(result["manifest_update"]["ok"])
        live = read_json(self.manifest_path)
        self.assertEqual("gen2-forced-rerun", live["started_utc"])          # the newer generation survived
        self.assertNotIn("llm_review", live)
        self.assertFalse(os.path.exists(os.path.join(self.dir, "review")))   # live review dir untouched
        archived = os.path.join(self.dir, "stale_reviews", result["review_id"], "llm_review.json")
        self.assertTrue(os.path.isfile(archived))

    def test_the_review_attachment_waits_for_the_scheme_lock(self):
        self.write_config({"fake": self.canned(json.dumps(GOOD_ANSWER))}, default="fake")
        with mock.patch.object(server, "REVIEW_LOCK_TIMEOUT_S", 1.0):
            with file_lock.file_lock(server._scheme_lock_path(self.dir), timeout=5):
                with self.assertRaises(file_lock.LockTimeout):
                    server.review_scheme("stale-test")
        self.assertNotIn("llm_review", read_json(self.manifest_path))


class NetworkFreeRunPathTests(unittest.TestCase):
    """medstat_run / medstat_run_scheme never reach the reviewer and never open a socket."""

    def test_run_paths_do_not_reference_the_review_slot(self):
        import inspect
        for fn in (server._execute_run, server.medstat_run, server.run_scheme, server.medstat_run_scheme):
            source = inspect.getsource(fn)
            self.assertNotIn("review_slot", source, fn.__name__)
            self.assertNotIn("run_review", source, fn.__name__)
            self.assertNotIn("medstat_review", source, fn.__name__)

    @unittest.skipUnless(os.path.isfile(NATIVE_RSCRIPT), "native R 4.6.0 is unavailable")
    def test_a_real_run_and_a_real_scheme_make_no_review_or_network_call(self):
        def refuse(*args, **kwargs):
            raise AssertionError("network or reviewer call during a run")
        with tempfile.TemporaryDirectory() as tmp:
            runs = os.path.realpath(os.path.join(tmp, "runs"))
            os.makedirs(runs)
            data = os.path.join(tmp, "d.csv")
            with open(data, "w") as fh:
                fh.write("a,b\n1,2\n")
            with mock.patch.object(server, "RUNS_ROOT", runs), \
                    mock.patch.object(server, "RUN_REGISTRY", os.path.join(runs, "_registry")), \
                    mock.patch.object(server, "ALLOWED_ROOTS", list(server.ALLOWED_ROOTS) + [runs]), \
                    mock.patch.object(socket.socket, "connect", refuse), \
                    mock.patch.object(socket, "create_connection", refuse), \
                    mock.patch.object(socket, "getaddrinfo", refuse), \
                    mock.patch.object(review_slot, "run_review", refuse), \
                    mock.patch.object(review_slot, "call_backend", refuse), \
                    mock.patch.object(server, "review_run", refuse), \
                    mock.patch.object(server, "review_scheme", refuse):
                text = server.medstat_run("sample-size", {"design": "prop_2sample", "p1": 0.3, "p2": 0.2,
                                                          "alpha": 0.05, "power": 0.8, "outdir": runs},
                                          engine="native", study_contract=valid_contract())
                self.assertEqual(0, json.loads(text)["exit_code"])
                scheme = {
                    "schema_version": "medstat.analysis-scheme.v1", "scheme_id": "nofree",
                    "study_contract": valid_contract(),
                    "data": {"path": data, "sha256": publication.sha256_file(data)},
                    "steps": [{"step_id": "ss", "module": "sample-size", "required": True, "purpose": "n",
                               "args": {"design": "prop_2sample", "p1": 0.3, "p2": 0.2, "alpha": 0.05, "power": 0.8}}],
                }
                scheme["frozen_hash"] = server.scheme_frozen_hash(scheme)
                manifest = server.run_scheme(scheme, engine="native")
                self.assertEqual("completed", manifest["status"])
                self.assertNotIn("llm_review", manifest)


@unittest.skipUnless(os.path.isfile(NATIVE_RSCRIPT), "native R 4.6.0 is unavailable")
class ReviewEndToEndTests(ReviewBase):
    """Real sample-size runs (native engine) reviewed through a fake command backend."""

    def setUp(self):
        super().setUp()
        self.runs = os.path.join(self.root, "runs")
        os.makedirs(self.runs)
        for patcher in (
            mock.patch.object(server, "RUNS_ROOT", self.runs),
            mock.patch.object(server, "RUN_REGISTRY", os.path.join(self.runs, "_registry")),
            mock.patch.object(server, "ALLOWED_ROOTS", list(server.ALLOWED_ROOTS) + [self.runs]),
        ):
            patcher.start()
            self.addCleanup(patcher.stop)
        self.write_config({"fake": self.canned(json.dumps(GOOD_ANSWER))}, default="fake")

    def make_run(self):
        text = server.medstat_run("sample-size", {"design": "prop_2sample", "p1": 0.3, "p2": 0.2,
                                                  "alpha": 0.05, "power": 0.8, "outdir": self.runs},
                                  engine="native", study_contract=valid_contract())
        man = json.loads(text)
        self.assertEqual(0, man["exit_code"])
        return man

    def test_run_review_attaches_an_advisory_reference_without_touching_anything_else(self):
        man = self.make_run()
        outdir = man["outdir"]
        before = publication.read_publication_manifest(outdir)
        before_findings = read_json(os.path.join(outdir, "publication", "review.json"))
        # a recorded human decision must survive untouched
        result = json.loads(server.medstat_review(run_id=man["run_id"], backend="fake"))
        self.assertEqual("completed", result["status"], result)
        self.assertTrue(result["manifest_update"]["ok"], result["manifest_update"])
        after = publication.read_publication_manifest(outdir)
        ref = after["llm_review"]
        self.assertEqual("automated_llm", ref["reviewer_type"])
        self.assertTrue(ref["advisory_only"])
        self.assertEqual(result["review_sha256"], ref["review_sha256"])
        for key in ("status", "effect_table_validation", "reviewer_decisions", "engine_anchor_digest", "engine_outputs"):
            self.assertEqual(before.get(key), after.get(key), key)
        after_findings = read_json(os.path.join(outdir, "publication", "review.json"))
        self.assertEqual([f["rule_id"] for f in before_findings["findings"]],
                         [f["rule_id"] for f in after_findings["findings"]])
        self.assertFalse([f for f in after_findings["findings"] if f["rule_id"].startswith("PUB-INTEGRITY")])
        for rel in publication.LLM_REVIEW_DYNAMIC[:1] + publication.LLM_REVIEW_DYNAMIC[2:]:
            self.assertTrue(os.path.isfile(os.path.join(outdir, *rel.split("/"))), rel)
        # the review files are not part of the immutable engine anchor
        self.assertFalse([r for r in after["outputs"] if r["path"].startswith("review/")])
        # a later ordinary validation keeps the reference and stays clean
        again = json.loads(server.medstat_validate_publication(run_id=man["run_id"]))
        self.assertEqual(before["status"], again["status"])
        self.assertIn("llm_review", publication.read_publication_manifest(outdir))
        # the packet carries the aggregates the spec lists
        packet = read_json(os.path.join(outdir, "review", "review_packet.json"))
        run = packet["runs"][0]
        self.assertEqual("sample-size", run["module"])
        self.assertTrue(packet["study_contract"])
        self.assertTrue(run["drafts"])
        for key in ("effect_rows", "qc_findings", "publication_findings", "model_diagnostics"):
            self.assertIn(key, run)

    def test_review_cannot_be_cited_as_human_decision_evidence(self):
        man = self.make_run()
        server.medstat_review(run_id=man["run_id"], backend="fake")
        for rel in publication.LLM_REVIEW_DYNAMIC:
            self.assertTrue(publication._is_dynamic_evidence_path(man["outdir"], rel), rel)

    def test_dry_run_on_a_run_leaves_the_manifest_alone(self):
        man = self.make_run()
        before = publication.sha256_file(os.path.join(man["outdir"], "provenance", "publication_manifest.json"))
        result = json.loads(server.medstat_review(run_id=man["run_id"], dry_run=True))
        self.assertEqual("dry_run", result["status"])
        self.assertEqual(before, publication.sha256_file(os.path.join(man["outdir"], "provenance", "publication_manifest.json")))
        self.assertNotIn("llm_review", publication.read_publication_manifest(man["outdir"]))

    def test_failed_review_is_recorded_and_never_changes_the_publication_status(self):
        man = self.make_run()
        self.write_config({"bad": self.canned("not json at all")}, default="bad")
        before = publication.read_publication_manifest(man["outdir"])["status"]
        result = json.loads(server.medstat_review(run_id=man["run_id"]))
        self.assertEqual("failed", result["status"])
        after = publication.read_publication_manifest(man["outdir"])
        self.assertEqual("failed", after["llm_review"]["status"])
        self.assertEqual(before, after["status"])

    def test_scheme_review_covers_every_step_and_marks_the_scheme_manifest(self):
        data = os.path.join(self.root, "d.csv")
        with open(data, "w") as fh:
            fh.write("a,b\n1,2\n")
        step_args = {"design": "prop_2sample", "p1": 0.3, "p2": 0.2, "alpha": 0.05, "power": 0.8}
        scheme = {
            "schema_version": "medstat.analysis-scheme.v1", "scheme_id": "rev-scheme",
            "study_contract": valid_contract(),
            "data": {"path": data, "sha256": publication.sha256_file(data)},
            "steps": [{"step_id": "s1", "module": "sample-size", "required": True, "purpose": "n1", "args": step_args},
                      {"step_id": "s2", "module": "sample-size", "required": False, "purpose": "n2",
                       "args": dict(step_args, power=0.9)}],
        }
        scheme["frozen_hash"] = server.scheme_frozen_hash(scheme)
        manifest = server.run_scheme(scheme, engine="native")
        self.assertEqual("completed", manifest["status"])
        for key in ("rev-scheme", scheme["frozen_hash"]):
            result = json.loads(server.medstat_review(scheme_id=key, backend="fake"))
            self.assertEqual("completed", result["status"], result)
        review_dir = os.path.join(manifest["scheme_dir"], "review")
        packet = read_json(os.path.join(review_dir, "review_packet.json"))
        self.assertEqual("scheme", packet["kind"])
        self.assertEqual(["s1", "s2"], [r["label"] for r in packet["runs"]])
        self.assertEqual(["s1", "s2"], [s["step_id"] for s in packet["scheme"]["steps"]])
        stored = read_json(os.path.join(manifest["scheme_dir"], "scheme_manifest.json"))
        self.assertEqual("automated_llm", stored["llm_review"]["reviewer_type"])
        self.assertEqual("completed", stored["status"])        # aggregate status untouched
        # idempotent scheme return still shows the reference
        self.assertIn("llm_review", server.run_scheme(scheme, engine="native"))

    def test_exactly_one_target_is_required(self):
        with self.assertRaises(ValueError):
            server.medstat_review()
        with self.assertRaises(ValueError):
            server.medstat_review(run_id="x", scheme_id="y")


if __name__ == "__main__":
    unittest.main(verbosity=2)
