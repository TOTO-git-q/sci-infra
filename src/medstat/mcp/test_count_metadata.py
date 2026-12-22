"""Count-only fixes must preserve every scientific CSV cell and machine value.

MEDSTAT_COUNT_REPLAYS points to an external synthetic/public replay directory
with cases.json and <case>/{before,after}/{receipt.json,artifacts/}. No private
or real participant data are needed or stored in this test. Optional baseline
replays use a frozen source tree before the two count fixes, identical CLI args,
inputs, runtime and seeds. Run the ordinary full module smokes separately.
"""
from __future__ import annotations

import csv
import json
import os
import subprocess
from pathlib import Path

import pytest
import publication
from test_output_contract import validate_inventory


REPLAYS = os.environ.get("MEDSTAT_COUNT_REPLAYS")
CASES = json.loads((Path(REPLAYS) / "cases.json").read_text()) if REPLAYS else []


def rows(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def assert_same_cells(before, after, mutable=()):
    """Compare literal persisted cells; no tolerance, rounding, or reordering."""
    assert len(before) == len(after), "row count changed"
    for index, (left, right) in enumerate(zip(before, after)):
        assert {k: v for k, v in left.items() if k not in mutable} == {
            k: v for k, v in right.items() if k not in mutable
        }, f"persisted cells changed in row {index + 1}"


def numeric_leaves(value, path=()):
    if isinstance(value, dict):
        return {k: v for key, item in value.items()
                for k, v in numeric_leaves(item, path + (key,)).items()}
    if isinstance(value, list):
        return {k: v for index, item in enumerate(value)
                for k, v in numeric_leaves(item, path + (index,)).items()}
    return {path: value} if isinstance(value, (int, float)) and not isinstance(value, bool) else {}


def test_comparison_cannot_hide_an_estimate_change():
    before = [{"estimate": "1.0", "n_events": "100", "notes": "old"}]
    after = [{"estimate": "1.0", "n_events": "NA", "notes": "new", "n_pairs": "100"}]
    assert_same_cells(before, after, {"n_events", "notes", "n_pairs"})
    after[0]["estimate"] = "1.00000000001"
    with pytest.raises(AssertionError, match="persisted cells"):
        assert_same_cells(before, after, {"n_events", "notes", "n_pairs"})
    with pytest.raises(AssertionError, match="row count"):
        assert_same_cells(before, [], {"n_events", "notes", "n_pairs"})


@pytest.mark.skipif(not REPLAYS, reason="external same-input count regression replays required")
@pytest.mark.parametrize("case", CASES, ids=[c["name"] for c in CASES])
def test_persisted_count_semantics_and_frozen_science(case):
    root = Path(REPLAYS) / case["name"]
    expected = case.get("expected_returncode", 0)
    for version in ("before", "after"):
        receipt = json.loads((root / version / "receipt.json").read_text())
        assert receipt["returncode"] == expected
    if expected:
        # The original two-timepoint random-slope fixture is a deliberate
        # identifiability refusal. Both versions must preserve that boundary.
        for version in ("before", "after"):
            assert case["expected_error"] in (root / version / "run.log").read_text()
        return

    before, after = root / "before/artifacts", root / "after/artifacts"
    old_csv = {p.relative_to(before): p for p in before.rglob("*.csv")}
    new_csv = {p.relative_to(after): p for p in after.rglob("*.csv")}
    assert old_csv and old_csv.keys() == new_csv.keys()
    for rel, old in old_csv.items():
        left, right = rows(old), rows(new_csv[rel])
        allowed = set()
        if rel.parts[0] == "provenance" and rel.name.endswith("_manifest.csv"):
            # Re-rendered explanatory text/PDF clocks update file hashes only.
            allowed = {"bytes", "sha256"}
        elif rel.name.endswith("_effects.csv") and case["module"] == "hierarchical-endpoints":
            allowed = {"n_events", "n_pairs", "notes"}
        elif rel.name.endswith("_slopes_by_group_effect_table.csv"):
            allowed = {"n_unweighted", "notes"}
        elif rel.name.endswith("case_flow.csv"):
            if case["module"] == "hierarchical-endpoints":
                allowed = {"n_events"}
            else:
                # Newly known slope counts add the two corresponding flows.
                right = [r for r in right if r["analysis_id"] not in
                         {"slope_by_group", "slope_difference"}]
        assert_same_cells(left, right, allowed)

    # HCE's scientific machine JSON must retain every numeric leaf exactly,
    # including all estimates, limits, P values, rank counts and sample sizes.
    for old in (before / "machine").glob("*_results.json"):
        new = after / "machine" / old.name
        assert numeric_leaves(json.loads(old.read_text())) == numeric_leaves(json.loads(new.read_text()))

    if case["module"] == "hierarchical-endpoints":
        machine = json.loads(next((after / "machine").glob("*_results.json")).read_text())
        effect = next(rows(p) for p in (after / "tables").glob("*_effects.csv")
                      if {"analysis_id", "estimate", "n_unweighted"} <= set(rows(p)[0]))
        for row in effect:
            assert float(row["n_unweighted"]) == machine["input"]["participants_analysed"]
            assert row["n_events"] in ("", "NA")
            if machine["analysis_family"] in ("win-ratio", "door"):
                assert float(row["n_pairs"]) == machine["input"]["pairwise_comparisons"]
                assert "pairwise comparisons" in row["notes"]
            else:
                assert "n_pairs" not in row
    else:
        args = case["args"]
        data = rows(args[args.index("--data") + 1])
        required = [args[args.index(flag) + 1] for flag in
                    ("--outcome", "--subject", "--time", "--group")]
        subject = args[args.index("--subject") + 1]
        used = [r for r in data if all(r[k] not in ("", "NA", "NaN") for k in required)]
        n_subjects = len({r[subject] for r in used})
        effect = rows(next((after / "tables").glob("*_slopes_by_group_effect_table.csv")))
        assert {r["analysis_id"] for r in effect} == {"slope_by_group", "slope_difference"}
        assert all(float(r["n_unweighted"]) == n_subjects for r in effect)
        assert n_subjects < len(used), "fixture must distinguish subjects from visits"
        assert all("joint fitted model" in r["notes"] for r in effect)
        if case["name"] == "long_missing_subject":
            assert n_subjects < len({r[subject] for r in data})
        flow = rows(next((after / "tables").glob("*case_flow.csv")))
        for aid in ("slope_by_group", "slope_difference"):
            terminal = [r for r in flow if r["analysis_id"] == aid and r["stage"] == "analysed"]
            assert len(terminal) == 1 and float(terminal[0]["n_remaining"]) == n_subjects

    # Validate the actual canonical tables directly. The separately named
    # whole-inventory test below also enforces every declared output rule.
    if case["module"] == "hierarchical-endpoints":
        canonical = [p.relative_to(after).as_posix() for p in (after / "tables").glob("*_effects.csv")
                     if {"analysis_id", "estimate", "n_unweighted"} <= set(rows(p)[0])]
    else:
        canonical = [p.relative_to(after).as_posix() for p in (after / "tables").glob("*effect_table.csv")]
    assert canonical
    validator = Path(__file__).resolve().parents[1] / "skills/_shared/scripts/validate_effect_table_cli.R"
    proc = subprocess.run([os.environ["MEDSTAT_TEST_RSCRIPT"], str(validator)] +
                          [str(after / p) for p in canonical], capture_output=True, text=True)
    assert proc.returncode == 0 and json.loads(proc.stdout)["ok"], proc.stdout + proc.stderr
    expected_status = "not_checked" if case["module"] == "hierarchical-endpoints" and machine["input"]["format"] == "counts" else "checked"
    # Counts-only summaries do not expose participant inclusion rows. Existing
    # flow code honestly withholds that check rather than equating levels with N.
    assert publication._case_flow_check(str(after), canonical) == {"status": expected_status, "mismatches": []}


@pytest.mark.skipif(not REPLAYS, reason="external same-input count regression replays required")
@pytest.mark.parametrize("case", [c for c in CASES if not c.get("expected_returncode")],
                         ids=[c["name"] for c in CASES if not c.get("expected_returncode")])
def test_expanded_whole_output_inventory(case):
    # Scientific before/after replay evidence may predate a deliberate reader
    # filename migration. Validate current inventories against fresh real CLI
    # outputs when supplied; never reclassify the old ambiguous filename.
    fresh = os.environ.get("MEDSTAT_COUNT_INVENTORY_ROOT")
    after = Path(fresh) / case["name"] / "artifacts" if fresh else Path(REPLAYS) / case["name"] / "after/artifacts"
    if fresh:
        receipt=json.loads((Path(fresh)/case["name"]/"receipt.json").read_text())
        assert receipt["returncode"] == 0
    assert validate_inventory(case["module"], after, os.environ.get("MEDSTAT_TEST_RSCRIPT")) > 0


def test_hce_formatted_component_table_is_not_canonical():
    import module_output
    formatted = module_output.declared_metadata("tables/example_component_summary.csv", "hierarchical-endpoints")
    canonical = module_output.declared_metadata("tables/example_effects.csv", "hierarchical-endpoints")
    assert (formatted["kind"], formatted["role"], formatted["schema"]) == ("table", "formatted_effects", None)
    assert (canonical["kind"], canonical["role"], canonical["schema"]) == ("table", "effect_table", "effect_table.v1")


def test_hce_component_suffix_prefix_cannot_skip_canonical_validation():
    import module_output
    for prefix in ('trial_component','trial_component_summary','component'):
        canonical=module_output.declared_metadata('tables/'+prefix+'_effects.csv','hierarchical-endpoints')
        formatted=module_output.declared_metadata('tables/'+prefix+'_component_summary.csv','hierarchical-endpoints')
        assert canonical['schema']=='effect_table.v1' and canonical['role']=='effect_table'
        assert formatted['schema'] is None and formatted['role']=='formatted_effects'
