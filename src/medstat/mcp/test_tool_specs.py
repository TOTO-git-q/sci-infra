import json
from pathlib import Path
import subprocess
import sys

from contextlib import contextmanager
import shutil
import tempfile
import uuid

import pytest
import server


@contextmanager
def scratch():
    # Inherit the parent ACL: a private mode-0700 directory excludes the Windows sandbox.
    root = Path(tempfile.gettempdir()) / ("medstat-" + uuid.uuid4().hex)
    root.mkdir()
    try:
        yield root
    finally:
        shutil.rmtree(root)


@pytest.fixture
def tmp_path():
    with scratch() as root:
        yield root


def reference():
    data = json.loads((Path(__file__).parent / "testdata/tools_reference.json").read_bytes())
    for tool in data["tools"]:
        tool.pop("outputSchema", None)
    return data


def test_specs():
    data = reference()
    assert server.tool_specs() == data["tools"]
    assert server.resource_specs() == (data["resources"], data["resourceTemplates"])


def test_light_import():
    subprocess.run([sys.executable, "-B", "-c",
                    "import sys, server; assert 'mcp' not in sys.modules"],
                   cwd=Path(__file__).parent, check=True)


def test_compact_says_why(tmp_path):
    """A compact response keeps the failure line, the status reason and a short effect preview."""
    rows = [{"analysis_id": "model%d" % i, "term": "x", "estimate": "1.519", "ci_low": "1.178",
             "ci_high": "1.958", "p_value": "0.001259", "n_unweighted": "2500", "extra": "y" * 50}
            for i in range(30)]
    bulk = "m" * 9000  # an unshrinkable field forces the compact envelope
    failed = json.loads(server._fit_budget({
        "run_id": "r1", "status": "blocked", "exit_code": 1, "outdir": str(tmp_path), "module": bulk,
        "stderr_tail": "Loading\nError: MS_RANK_DEFICIENT: model3 is rank deficient; dependent column(s): dx\nExecution halted",
        "effect_table": rows}))
    assert failed["error"] == "Error: MS_RANK_DEFICIENT: model3 is rank deficient; dependent column(s): dx"
    assert "status_reason" not in failed
    assert failed["truncation"]["applied"] and len(failed["module"]) == 160
    assert len(failed["effect_preview"]) == 8 and "extra" not in failed["effect_preview"][0]

    (tmp_path / "publication").mkdir()
    (tmp_path / "publication" / "review.json").write_text(json.dumps({"findings": [
        {"rule_id": "FT-T02", "blocking": True, "message": "raw variable in reader table",
         "recommendation": "Supply complete labels and original-unit metadata."},
        {"rule_id": "FT-T03", "blocking": True, "message": "missing original-unit metadata: dose",
         "recommendation": "Supply complete labels and original-unit metadata."},
        {"rule_id": "PUB-CONTRACT-001", "check_status": "needs_input", "message": "No StudyContract v1 was supplied.",
         "recommendation": "Supply study_contract."}]}), encoding="utf-8")
    blocked = json.loads(server._fit_budget({"run_id": "r2", "status": "blocked", "exit_code": 0,
                                             "outdir": str(tmp_path), "module": bulk, "effect_table": rows}))
    assert blocked["truncation"]["applied"] and blocked["status_reason"] == ("blocked by FT-T02, FT-T03: Supply complete labels and original-unit "
                                        "metadata. FT-T02 raw variable in reader table; FT-T03 missing "
                                        "original-unit metadata: dose")
    needs = json.loads(server._fit_budget({"run_id": "r3", "status": "needs_input", "exit_code": 0,
                                           "outdir": str(tmp_path)}))
    assert needs["status_reason"].startswith("needs_input by PUB-CONTRACT-001: Supply study_contract.")
    ready = json.loads(server._fit_budget({"run_id": "r4", "status": "review_required", "exit_code": 0,
                                           "outdir": str(tmp_path)}))
    assert "status_reason" not in ready and "error" not in ready

def test_snake_case_keys_reach_hyphenated_flags(monkeypatch):
    """`exposure_type` means `--exposure-type`; an unknown or doubled flag is still refused."""
    monkeypatch.setattr(server, "_flags", lambda module: ["data", "exposure-type", "no-sensitivity", "seed", "nest"])
    monkeypatch.setattr(server, "_bool_flags", lambda module: {"nest"})
    argv = server._to_argv("m", {"exposure_type": "binary", "no_sensitivity": True, "nest": False, "seed": 7}, cwd=".")
    assert argv == ["--exposure-type", "binary", "--no-sensitivity", "--nest", "false", "--seed", "7"]
    with pytest.raises(ValueError, match="given twice"):
        server._to_argv("m", {"exposure_type": "binary", "exposure-type": "categorical"}, cwd=".")
    with pytest.raises(ValueError, match="unknown flag '--exposure_typo'"):
        server._to_argv("m", {"exposure_typo": "binary"}, cwd=".")
