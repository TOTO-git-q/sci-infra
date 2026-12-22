"""Publication review: composable, pure check functions (standard library only).

Each check_* function maps already-collected evidence to zero or more review
findings and performs no I/O.  assemble_review() composes them in the fixed
historical order, merges repeated rule ids, builds the rule-execution ledger
and reduces everything to one status.  mcp/publication.py gathers the
evidence (files, rule catalogs, module seal) and validates the result against
the PublicationReview v1 schema.
"""
from __future__ import annotations

import os
import re
import struct
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

from omicstat_core.artifacts import (OUTLINE_REL, VALUE_MAP_REL, _is_dynamic_relative_path, _iter_files, _native_path,
                                     _severity, utc_now)

Finding = Dict[str, Any]

REVIEW_VERSION = "omicstat.publication-review.v1"


def _png_dimensions(path: str) -> Optional[Tuple[int, int]]:
    try:
        with open(_native_path(path), "rb") as fh:
            header = fh.read(24)
    except OSError:
        return None
    if (len(header) != 24 or header[:8] != b"\x89PNG\r\n\x1a\n"
            or header[12:16] != b"IHDR"):
        return None
    return int.from_bytes(header[16:20], "big"), int.from_bytes(header[20:24], "big")


def _caption_evidence(outdir: str, figure_path: str) -> List[str]:
    stem = os.path.splitext(os.path.basename(figure_path))[0].lower()
    evidence: List[str] = []
    for rel, full in _iter_files(outdir):
        lower = rel.lower()
        if lower == os.path.splitext(figure_path)[0].lower() + ".figure_spec.json":
            evidence.append(rel)
            continue
        if not lower.endswith((".md", ".txt")) or rel in {OUTLINE_REL}:
            continue
        sidecar_stem = os.path.splitext(os.path.basename(lower))[0]
        explicit_sidecar = (
            sidecar_stem in {stem, stem + "_caption", stem + "-caption",
                             stem + "_legend", stem + "-legend"}
            or (stem in sidecar_stem and any(x in sidecar_stem for x in ("caption", "legend")))
        )
        mentions_figure = False
        try:
            if os.path.getsize(_native_path(full)) <= 2 * 1024 * 1024:
                with open(_native_path(full), encoding="utf-8", errors="replace") as fh:
                    body = fh.read().lower()
                mentions_figure = os.path.basename(figure_path).lower() in body
        except OSError:
            pass
        if explicit_sidecar or mentions_figure:
            evidence.append(rel)
    return sorted(set(evidence))


def _expectation_matches(
    expectation: str, records: Sequence[Dict[str, Any]]
) -> List[str]:
    """Conservative filename/category evidence, not a semantic content check."""
    phrase = expectation.lower()
    category = None
    if any(x in phrase for x in ("figure", "plot", "curve", "forest", "funnel")):
        category = "figures"
    elif "table" in phrase:
        category = "tables"
    elif any(x in phrase for x in ("qc", "warning")):
        category = "qc"
    elif "provenance" in phrase:
        category = "provenance"
    elif any(x in phrase for x in ("draft", "narrative", "methods", "results text")):
        category = "draft"
    if category:
        return [r["path"] for r in records if r.get("category") == category]

    stop = {
        "and", "or", "when", "used", "requested", "output", "outputs",
        "analysis", "model", "primary", "plot", "table", "figure", "log",
    }
    tokens = [
        token for token in re.findall(r"[a-z0-9]+", phrase)
        if len(token) >= 4 and token not in stop
    ]
    if not tokens:
        return []
    return [
        r["path"] for r in records
        if any(token in r["path"].lower() for token in tokens)
    ]


def automated_publication_checks(
    outdir: str,
    records: Sequence[Dict[str, Any]],
    module_rule: Dict[str, Any],
    effect_validation: Dict[str, Any], value_map: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    expectations = []
    for expected in module_rule.get("artifact_expectations", []) or []:
        matches = _expectation_matches(str(expected), records)
        expectations.append({
            "expectation": str(expected),
            "check_type": "artifact_name_or_category",
            "status": "present" if matches else "not_found",
            "matched_artifacts": matches[:20],
        })

    figures = []
    for record in records:
        if record.get("category") != "figures":
            continue
        rel = str(record["path"])
        full = os.path.join(outdir, *rel.split("/"))
        ext = os.path.splitext(rel)[1].lower()
        dimensions = _png_dimensions(full) if ext == ".png" else None
        captions = _caption_evidence(outdir, rel)
        figures.append({
            "path": rel,
            "caption_sidecar_status": "present" if captions else "not_found",
            "caption_evidence": captions,
            "pixel_dimensions": (
                {"width": dimensions[0], "height": dimensions[1]}
                if dimensions else None
            ),
            "dimension_check": (
                "read" if dimensions else ("invalid_png" if ext == ".png" else "not_applicable")
            ),
        })
    canonical = effect_validation.get("canonical", []) or []
    effect_failures = (
        effect_validation.get("invalid_named", [])
        or effect_validation.get("errors", [])
        or any(not item.get("ok") for item in effect_validation.get("files", []) or [])
    )
    if effect_failures:
        effect_status = "fail"
    elif canonical:
        effect_status = "pass"
    else:
        effect_status = "not_present"
    return {
        "effect_table_schema": {
            "status": effect_status,
            "validator": "skills/_shared/scripts/validate_effect_table_cli.R",
            "validated_files": sum(
                1 for item in effect_validation.get("files", []) or [] if item.get("ok")
            ),
        },
        "artifact_expectations": expectations,
        "figures": figures,
        "cross_artifact_numeric_consistency": {
            "status": "fail" if (value_map or {}).get("conflicts") else "warning",
            "reason": "Canonical effect-table rows were keyed and compared; other CSV/JSON and readable narrative/caption checks remain pending.",
            "conflicts": (value_map or {}).get("conflicts", []),
        },
    }


def finding(
    rule_id: str,
    category: str,
    severity: str,
    message: str,
    recommendation: str,
    *,
    evidence: Sequence[str] = (),
    artifacts: Sequence[str] = (),
    blocking: bool = False,
    human_review: bool = False,
    check_status: str = "warning",
) -> Dict[str, Any]:
    return {
        "rule_id": rule_id,
        "category": category,
        "severity": severity,
        "message": message,
        "evidence_locations": list(evidence),
        "affected_artifacts": list(artifacts),
        "recommendation": recommendation,
        "blocking": bool(blocking),
        "human_review": bool(human_review),
        "check_status": check_status,
    }


def _accepted_human_decision(decision: Any) -> bool:
    if not (isinstance(decision, dict) and decision.get("decision") == "accepted"
            and bool(str(decision.get("reviewer", "")).strip())):
        return False
    locations = decision.get("evidence_locations")
    hashes = decision.get("evidence_sha256")
    if (not isinstance(locations, list) or not locations
            or not all(isinstance(location, str) for location in locations)):
        return False
    return (len(set(locations)) == len(locations)
            and all(not re.match(r"^https?://", location, re.I)
                    and not _is_dynamic_relative_path(location)
                    for location in locations)
            and isinstance(hashes, dict) and set(hashes) == set(locations)
            and all(isinstance(value, str) and re.fullmatch(r"[a-fA-F0-9]{64}", value)
                    for value in hashes.values()))


def _status(findings: Sequence[Dict[str, Any]], reviewer_decisions: Optional[Dict[str, Any]] = None,
            rule_execution: Optional[Sequence[Dict[str, Any]]] = None) -> str:
    reviewer_decisions = reviewer_decisions or {}
    if any(item.get("blocking") for item in findings):
        return "blocked"
    if any(item.get("check_status") == "needs_input" for item in findings):
        return "needs_input"
    def unresolved(item: Dict[str, Any]) -> bool:
        decision = reviewer_decisions.get(item.get("rule_id"), {})
        accepted = _accepted_human_decision(decision)
        # Only a genuine human item can be resolved; warnings from automated
        # checks remain review-required unless explicitly human-reviewable.
        return not (accepted and item.get("human_review"))
    if any((item.get("human_review") or item.get("check_status") in {"warning", "not_checked"})
           and unresolved(item) for item in findings):
        return "review_required"
    # Findings are not a complete execution ledger: an otherwise clean run
    # must not become ready merely because no finding happened to be emitted.
    # Journal preferences are intentionally excluded from this release gate.
    if rule_execution and any(
            item.get("applicable", True) and item.get("category") != "journal_specific"
            and item.get("status") not in {"pass", "decision"}
            for item in rule_execution):
        return "review_required"
    return "ready_for_manuscript_integration"


# ---------------------------------------------------------------------------
# Pure checks.  Each returns a list of findings; none performs I/O.
# ---------------------------------------------------------------------------

def check_case_flow(value_map: Optional[Dict[str, Any]]) -> List[Finding]:
    case_flow = (value_map or {}).get("case_flow", {})
    if case_flow.get("status") != "checked":
        return []
    mismatches = case_flow.get("mismatches", [])
    return [finding(
        "PUB-U-001", "universal_hard", "warning",
        "Denominator ledger checked; %d mismatch(es)." % len(mismatches),
        "Review feature filtering, cell retention and biological sample denominators.",
        evidence=[VALUE_MAP_REL], human_review=True, blocking=False,
        check_status="fail" if mismatches else "pass")]


def check_seal(seal: Dict[str, Any], module: str) -> List[Finding]:
    """Only executable-code / baseline / runtime drift blocks; prose drift is advisory."""
    if seal.get("ok"):
        return []
    return [finding(
        "PUB-LOCK-001", "universal_hard", "critical",
        "The analysis module is unsealed or its bound source/baseline changed: "
        + "; ".join(seal.get("problems", [])[:5]),
        "Complete the pinned-container acceptance and regenerate the real module lock before manuscript use.",
        evidence=["skills/" + module + "/module_lock.json"], blocking=True, check_status="fail")]


def check_execution(exit_code: Optional[int], timed_out: bool, artifact_count: int) -> List[Finding]:
    out: List[Finding] = []
    if timed_out or exit_code not in (0, None):
        out.append(finding(
            "PUB-EXEC-001", "universal_hard", "critical",
            "The analysis timed out or returned a non-zero exit code.",
            "Resolve the engine failure before using any output in a manuscript.",
            evidence=["MCP execution envelope"], blocking=True, check_status="fail"))
    if artifact_count == 0:
        out.append(finding(
            "PUB-ARTIFACT-001", "universal_hard", "critical",
            "No analysis artifact was produced.",
            "Run the module successfully before publication review.",
            blocking=True, check_status="fail"))
    return out


def check_study_contract(study_contract: Optional[Dict[str, Any]],
                         contract_errors: Sequence[str]) -> List[Finding]:
    if contract_errors:
        return [finding(
            "PUB-CONTRACT-001", "design_conditional", "error",
            "StudyContract v1 is invalid: " + "; ".join(list(contract_errors)[:5]),
            "Correct the contract fields and re-run publication validation.",
            blocking=True, check_status="fail")]
    if study_contract is None:
        return [finding(
            "PUB-CONTRACT-001", "design_conditional", "warning",
            "No StudyContract v1 was supplied, so design-dependent reporting cannot be completed.",
            "Supply study_contract: the omics-native profile (design_formula, biological_unit, contrast, "
            "covariates, multiple_testing, outcomes, missing_data, analysis_sets) or the clinical profile "
            "(population, estimand, exposure/intervention, comparator, outcomes, covariates, missing-data, "
            "multiplicity, analysis sets).",
            check_status="needs_input")]
    return []


def check_effect_table(effect_validation: Dict[str, Any]) -> List[Finding]:
    invalid_named = effect_validation.get("invalid_named", [])
    validator_files = effect_validation.get("files", []) or []
    invalid_files = [item for item in validator_files if not item.get("ok")]
    validator_errors = effect_validation.get("errors", []) or []
    if isinstance(validator_errors, str):
        validator_errors = [validator_errors]
    if not (invalid_named or invalid_files or validator_errors):
        return []
    affected = list(invalid_named) + [str(item.get("path", "")) for item in invalid_files]
    details = [str(x) for x in validator_errors]
    for item in invalid_files:
        errors = item.get("errors", [])
        if isinstance(errors, str):
            errors = [errors]
        details.extend(str(x) for x in errors)
    return [finding(
        "PUB-U-002", "universal_hard", "critical",
        "A canonical effect-table artifact failed the shared R schema validator. " + "; ".join(details[:4]),
        "Repair the producing module or withhold the affected estimate table.",
        evidence=affected, artifacts=affected, blocking=True, check_status="fail")]


def check_value_conflicts(value_map: Optional[Dict[str, Any]]) -> List[Finding]:
    if not (value_map or {}).get("conflicts"):
        return []
    return [finding(
        "PUB-U-003", "universal_hard", "critical",
        "Canonical semantic value-map conflict(s) were found for the same estimate key.",
        "Repair conflicting output before publication.", evidence=[VALUE_MAP_REL],
        blocking=True, check_status="fail")]


def check_qc(qc: Dict[str, Any]) -> List[Finding]:
    if not qc.get("blocking", 0):
        return []
    affected = [item.get("source", "") for item in qc.get("findings", []) if item.get("blocking")]
    return [finding(
        "PUB-QC-001", "universal_hard", "critical",
        "%d blocking engine QC finding(s) were triggered." % qc["blocking"],
        "Resolve the blocking module QC findings before using results.",
        evidence=affected, artifacts=affected, blocking=True, check_status="fail")]


def check_module_rule(catalogs: Dict[str, Any], study_contract: Optional[Dict[str, Any]],
                      effect_validation: Dict[str, Any], automated_checks: Dict[str, Any]) -> List[Finding]:
    module_rule = catalogs.get("module") or {}
    policy = module_rule.get("effect_table_policy") or {}
    canonical_ok = any(item.get("ok") for item in effect_validation.get("files", []) or [])
    messages: List[str] = []
    blocking = False
    # v0 callers deliberately have no design contract.  They retain the
    # documented needs_input review state instead of being promoted to a
    # contract-shaped hard failure solely because a design-dependent rule
    # cannot yet be evaluated.  Calls that provide a contract remain strict.
    if (study_contract is not None and policy
            and not policy.get("allow_no_effect_table", False) and not canonical_ok):
        messages.append("The module publication rule requires a validated canonical effect table, but none was found.")
        blocking = True
    missing = [item["expectation"] for item in automated_checks["artifact_expectations"]
               if item["status"] == "not_found"]
    if missing:
        messages.append("Filename/category inventory did not locate expected artifact(s): " + "; ".join(missing)
                        + ". This is a conservative presence check, not a semantic content check.")
    if not catalogs.get("ok"):
        return [finding(
            "PUB-RULES-001", "advisory", "warning",
            "; ".join(catalogs.get("errors", [])) or "Publication rules could not be loaded.",
            "Restore and validate the shared rule catalogs, then repeat review.",
            human_review=True, check_status="not_checked")]
    if not module_rule:
        return []
    if not messages:
        messages.append("Module-specific narrative and diagnostic requirements require reviewer confirmation: "
                        + "; ".join(module_rule.get("required_diagnostics", [])[:4]))
    return [finding(
        str(module_rule.get("rule_id", "PUB-MODULE-001")),
        str(module_rule.get("category", "design_conditional")),
        "error" if blocking else "warning",
        " ".join(messages),
        "Confirm the module rule against the declared design and listed artifacts.",
        evidence=["skills/_shared/publication/module_rules_v1.json"],
        artifacts=list(effect_validation.get("local", [])),
        blocking=blocking, human_review=not blocking,
        check_status="fail" if blocking else "not_checked")]


def check_figures(figure_paths: Sequence[str], automated_checks: Dict[str, Any]) -> List[Finding]:
    if not figure_paths:
        return []
    problems = [item["path"] for item in automated_checks["figures"]
                if item["caption_sidecar_status"] != "present" or item["dimension_check"] == "invalid_png"]
    return [finding(
        "PUB-U-004", "universal_hard", "warning",
        "Automated figure inventory checked PNG dimensions and caption-sidecar evidence; "
        "%d figure(s) lacked caption evidence or had an unreadable PNG header. "
        "Accessibility, font size, and clipping remain human-review items." % len(problems),
        "Inspect every figure at manuscript size and record the human decision.",
        artifacts=problems or list(figure_paths), human_review=True,
        check_status="warning" if problems else "not_checked")]


def check_text_coverage(value_map: Optional[Dict[str, Any]]) -> List[Finding]:
    value_map = value_map or {}
    if value_map.get("conflicts"):
        return []
    coverage = value_map.get("text_coverage", {})
    if coverage.get("status") == "checked":
        mismatches = coverage.get("mismatches", [])
        return [finding(
            "PUB-U-003", "universal_hard", "warning",
            "Numeric text coverage was %.3f; %d uncovered number(s)." % (coverage.get("coverage_share", 0), len(mismatches)),
            "Review uncovered sentences, caption direction, rounding and declared number sources.",
            evidence=[VALUE_MAP_REL], human_review=True, blocking=False,
            check_status="fail" if mismatches or coverage.get("errors") else "pass")]
    return [finding(
        "PUB-U-003", "universal_hard", "warning",
        "Canonical tables were automatically checked through semantic_value_map; readable narrative, DOCX, "
        "caption direction and rounding remain human review.",
        "Compare narrative, tables, captions, and manifest before integration.",
        evidence=[VALUE_MAP_REL], human_review=True, check_status="not_checked")]


def merge_findings(findings: Sequence[Finding]) -> List[Finding]:
    """One review record per rule id; repeated reports are folded into the first."""
    unique: Dict[str, Finding] = {}
    for item in findings:
        rule_id = item["rule_id"]
        if rule_id not in unique:
            unique[rule_id] = item
            continue
        prior = unique[rule_id]
        prior["message"] += " " + item["message"]
        prior["evidence_locations"] = sorted(set(prior["evidence_locations"] + item["evidence_locations"]))
        prior["affected_artifacts"] = sorted(set(prior["affected_artifacts"] + item["affected_artifacts"]))
        prior["blocking"] = prior["blocking"] or item["blocking"]
        prior["human_review"] = prior["human_review"] or item["human_review"]
        if item["check_status"] == "fail":
            prior["check_status"] = "fail"
    return list(unique.values())


def compose_findings(*, integrity_findings: Sequence[Finding], value_map: Optional[Dict[str, Any]],
                     seal: Dict[str, Any], module: str, exit_code: Optional[int], timed_out: bool,
                     artifact_count: int, study_contract: Optional[Dict[str, Any]],
                     contract_errors: Sequence[str], effect_validation: Dict[str, Any],
                     qc: Dict[str, Any], catalogs: Dict[str, Any], automated_checks: Dict[str, Any],
                     figure_paths: Sequence[str]) -> List[Finding]:
    """Run every check in the fixed historical order and merge repeated rule ids."""
    findings: List[Finding] = list(integrity_findings)
    findings += check_case_flow(value_map)
    findings += check_seal(seal, module)
    findings += check_execution(exit_code, timed_out, artifact_count)
    findings += check_study_contract(study_contract, contract_errors)
    findings += check_effect_table(effect_validation)
    findings += check_value_conflicts(value_map)
    findings += check_qc(qc)
    findings += check_module_rule(catalogs, study_contract, effect_validation, automated_checks)
    findings += check_figures(figure_paths, automated_checks)
    findings += check_text_coverage(value_map)
    return merge_findings(findings)


def _rule_id(rule: Dict[str, Any]) -> str:
    return str(rule.get("rule_id", rule.get("id", "unknown")))


def assemble_review(*, run_id: str, module: str, catalogs: Dict[str, Any], automated_checks: Dict[str, Any],
                    findings: List[Finding], output_records: Sequence[Dict[str, Any]],
                    figure_paths: Sequence[str], seal: Dict[str, Any],
                    reviewer_decisions: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
    """Add the rule-execution ledger and pending human items; reduce to one status."""
    module_rule = catalogs.get("module") or {}
    reviewer_decisions = reviewer_decisions or {}
    unique = {item["rule_id"]: item for item in findings}
    # Every applicable release-gating rule receives an execution record and a
    # reviewable finding when it was not actually checked, so an empty findings
    # list can never impersonate an all-pass review.
    execution_rules = list(catalogs.get("universal", [])) + ([module_rule] if module_rule else [])

    def applicable(rule: Dict[str, Any]) -> bool:
        # A figure-readability/caption rule has no subject without figures.
        return not (_rule_id(rule) in {"PUB-U-004", "PUB-U-006"} and not figure_paths)

    for rule in execution_rules:
        rule_id, category = _rule_id(rule), str(rule.get("category", "advisory"))
        if category == "journal_specific" or not applicable(rule) or rule_id in unique:
            continue
        findings.append(finding(
            rule_id, category, _severity(rule.get("severity")),
            "This applicable publication rule was not automatically checked.",
            "Record a reviewer decision with fixed evidence before manuscript integration.",
            evidence=["skills/_shared/publication/universal_rules_v1.json"],
            human_review=True, check_status="not_checked"))
    unique = {item["rule_id"]: item for item in findings}
    findings = list(unique.values())
    pending = [{"rule_id": "PUB-U-003", "scope": "cross_artifact_consistency",
                "reason": automated_checks["cross_artifact_numeric_consistency"]["reason"],
                "artifacts": [r["path"] for r in output_records]}]
    if figure_paths:
        pending.append({"rule_id": "PUB-U-004", "scope": "figure_visual_quality",
                        "reason": "Font readability, clipping, axis meaning, and colour accessibility require visual inspection.",
                        "artifacts": list(figure_paths)})
    if module_rule:
        pending.append({"rule_id": str(module_rule.get("rule_id", "PUB-MODULE-001")),
                        "scope": "module_narrative_and_diagnostics",
                        "reason": "Required diagnostics and narrative points require design-aware confirmation.",
                        "artifacts": []})
    already = {item["rule_id"] for item in pending}
    for rule in execution_rules:
        rule_id = _rule_id(rule)
        item = unique.get(rule_id)
        if (not applicable(rule) or str(rule.get("category", "")) == "journal_specific"
                or not item or not item.get("human_review") or rule_id in already):
            continue
        pending.append({"rule_id": rule_id, "scope": "publication_rule", "reason": item["message"],
                        "artifacts": list(item.get("affected_artifacts", []))})
    pending = [item for item in pending if not _accepted_human_decision(reviewer_decisions.get(item["rule_id"]))]

    def execution_status(rule: Dict[str, Any]) -> str:
        rule_id = _rule_id(rule)
        if not applicable(rule):
            return "not_checked"
        if _accepted_human_decision(reviewer_decisions.get(rule_id)):
            return "decision"
        if str(rule.get("category", "")) == "journal_specific":
            return "warning"
        return unique[rule_id]["check_status"] if rule_id in unique else "not_checked"

    rule_execution = [{"rule_id": _rule_id(rule), "category": str(rule.get("category", "advisory")),
                       "applicable": applicable(rule), "status": execution_status(rule),
                       "evidence": unique[_rule_id(rule)]["evidence_locations"] if _rule_id(rule) in unique else []}
                      for rule in execution_rules]
    automated = dict(automated_checks)
    # Prose/documentation drift is advisory evidence only; it never gates status.
    automated["module_seal"] = {"status": seal.get("status", "unknown"),
                                "doc_drift": list(seal.get("doc_drift", []))}
    return {
        "schema_version": REVIEW_VERSION,
        "run_id": run_id,
        "module": module,
        "status": _status(findings, reviewer_decisions, rule_execution),
        "reviewed_at": utc_now(),
        "rules_version": catalogs.get("version", "builtin-minimum-v1"),
        "summary": {
            "applicable": sum(1 for x in rule_execution if x["applicable"]),
            "checked": sum(1 for x in rule_execution if x["applicable"] and x["status"] != "not_checked"),
            "pending": sum(1 for x in rule_execution
                           if x["applicable"] and x["status"] in {"not_checked", "needs_input", "warning"}),
            "triggered": len(findings),
            "blocking": sum(1 for x in findings if x["blocking"]),
            "human_review": sum(1 for x in findings if x["human_review"])},
        "automated_checks": automated,
        "rule_execution": rule_execution,
        "human_review_pending": pending,
        "reviewer_decisions": reviewer_decisions,
        "findings": findings}
