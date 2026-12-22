"""StudyContract v1 normalization and semantic checks (standard library only).

Two declaration profiles share schema_version omicstat.study-contract.v1:

  clinical (legacy)  study_design / analysis_population / estimand /
                     exposure_or_intervention / comparator / outcomes with a
                     timepoint or time_horizon / missing_data / multiplicity.
  omics-native       design_formula ("~ batch + condition"), biological_unit,
                     contrast {variable, target, reference, measure},
                     covariates, multiple_testing, outcomes = feature space.
                     No clinical timepoint is required: a cross-sectional
                     RNA-seq or scRNA-seq experiment does not have one.

An omics-native contract is completed with the legacy descriptive fields and
semantic_declarations derived only from what the user declared; nothing is
inferred.  Mechanical consistency checks bind the contrast variable and every
covariate to a term of the design formula.
"""
from __future__ import annotations

import copy
import re
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

STUDY_CONTRACT_VERSION = "omicstat.study-contract.v1"
OMICS_FIELDS = ("design_formula", "biological_unit", "contrast", "multiple_testing")
CONTRAST_KEYS = ("variable", "target", "reference", "measure")

_CONTRACT_PLACEHOLDERS = {
    "", "-", "_", "n/a", "na", "none", "null", "unknown", "unavailable",
    "unspecified", "tbd", "todo", "default", "placeholder", "not applicable",
}


def _meaningful_contract_value(value: Any) -> bool:
    """Whether a declaration contains a semantic, non-placeholder string.

    Numbers, booleans, nulls, and containers made solely from those values do
    not identify a study construct.  Rich real-world declarations remain
    supported: identifier strings, definitions, estimands, and variable
    descriptions may be nested with numeric metadata.
    """
    if isinstance(value, str):
        text = value.strip()
        # Compare whole phrases after folding case, whitespace, and benign
        # punctuation.  This rejects ``Not specified``, ``N/A``, ``T.B.C.``,
        # etc., without rejecting a real sentence that merely contains one of
        # those words in meaningful context.
        phrase = re.sub(r"[^a-z0-9]+", " ", text.casefold()).strip()
        phrase_placeholders = {
            "not specified", "not available", "not provided", "not applicable",
            "not known", "not determined", "not reported", "not collected",
            "to be confirmed", "to be determined", "tbc", "t b c", "tbd", "t b d", "unknown",
            "na", "n a", "available", "provided", "applicable", "specified",
            "not stated", "not disclosed", "not documented", "not defined",
            "to be decided", "tba", "t b a", "pending", "not yet specified",
        }
        if (not text or text.casefold() in _CONTRACT_PLACEHOLDERS
                or phrase in phrase_placeholders):
            return False
        return re.fullmatch(r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?", text) is None
    if isinstance(value, dict):
        return bool(value) and any(
            isinstance(key, str) and key.strip() and _meaningful_contract_value(child)
            for key, child in value.items()
        )
    if isinstance(value, (list, tuple)):
        return bool(value) and any(_meaningful_contract_value(child) for child in value)
    return False


def _semantic_declaration_errors(contract: Dict[str, Any]) -> List[str]:
    """Require typed study semantics for a contract that may become ready.

    The historical free-form contract is deliberately still schema-compatible:
    callers need not break merely to obtain a ``needs_input`` review.  It is
    not, however, a sufficient ready boundary.  These explicit fields prevent
    arbitrary nested prose from impersonating population, estimand, timing, or
    analytical-policy declarations.
    """
    declarations = contract.get("semantic_declarations")
    if not isinstance(declarations, dict):
        return ["/semantic_declarations: field-specific declarations are required before ready status"]
    expected = {
        "study_design": ("design_type",),
        "population": ("definition",),
        "estimand": ("measure", "target"),
        "exposure": ("variable_or_intervention",),
        "comparator": ("definition",),
        "missing_data": ("strategy",),
        "multiplicity": ("strategy",),
    }
    errors: List[str] = []
    for section, keys in expected.items():
        value = declarations.get(section)
        if not isinstance(value, dict):
            errors.append("/semantic_declarations/%s: typed declaration is required" % section)
            continue
        for key in keys:
            if not _meaningful_contract_value(value.get(key)):
                errors.append("/semantic_declarations/%s/%s: requires a non-placeholder value" % (section, key))
    outcomes = declarations.get("outcomes")
    if not isinstance(outcomes, list) or not outcomes:
        errors.append("/semantic_declarations/outcomes: at least one typed outcome is required")
    else:
        for index, outcome in enumerate(outcomes):
            if not isinstance(outcome, dict):
                errors.append("/semantic_declarations/outcomes/%d: typed outcome is required" % index)
                continue
            for key in (("identity",) if is_omics_profile(contract) else ("identity", "timing")):
                if not _meaningful_contract_value(outcome.get(key)):
                    errors.append("/semantic_declarations/outcomes/%d/%s: requires a non-placeholder value" % (index, key))
    return errors


def _study_contract_semantic_errors(contract: Dict[str, Any]) -> List[str]:
    """Enforce semantic content beyond JSON-schema shape validation."""
    errors: List[str] = []
    declared = (
        "study_design", "analysis_population", "estimand", "exposure_or_intervention",
        "comparator", "missing_data", "multiplicity",
    )
    for field in declared:
        if field in contract and not _meaningful_contract_value(contract[field]):
            errors.append("/%s: requires a non-placeholder semantic declaration" % field)
    for field in ("covariates", "analysis_sets"):
        values = contract.get(field)
        if isinstance(values, list):
            for index, value in enumerate(values):
                if not _meaningful_contract_value(value):
                    errors.append("/%s/%d: requires a non-placeholder semantic declaration" % (field, index))
    outcomes = contract.get("outcomes")
    if isinstance(outcomes, list):
        for index, outcome in enumerate(outcomes):
            if not isinstance(outcome, dict):
                continue
            identity = [outcome.get(key) for key in ("name", "definition") if key in outcome]
            timing = [outcome.get(key) for key in ("timepoint", "time_horizon") if key in outcome]
            if identity and not any(_meaningful_contract_value(value) for value in identity):
                errors.append("/outcomes/%d: name or definition must be semantically meaningful" % index)
            if timing and not any(_meaningful_contract_value(value) for value in timing):
                errors.append("/outcomes/%d: timepoint or time_horizon must be semantically meaningful" % index)
    return errors + _semantic_declaration_errors(contract)


def _legacy_semantic_declarations(contract: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    """Adapt established descriptive v1 calls only when their named fields suffice."""
    def pick(value: Any, keys: Sequence[str]) -> Optional[str]:
        values = [value] if isinstance(value, str) else [value.get(key) for key in keys] if isinstance(value, dict) else []
        return next((str(item).strip() for item in values if _meaningful_contract_value(item)), None)
    population = pick(contract.get("analysis_population"), ("population", "definition", "description", "cohort_id", "eligibility"))
    measure = pick(contract.get("estimand"), ("measure", "summary_measure", "effect_measure"))
    target = pick(contract.get("estimand"), ("target", "definition", "timepoint", "time_horizon"))
    exposure = pick(contract.get("exposure_or_intervention"), ("variable_or_intervention", "variable", "name", "definition"))
    comparator = pick(contract.get("comparator"), ("definition", "variable", "name"))
    missing = pick(contract.get("missing_data"), ("strategy", "method", "definition"))
    multiplicity = pick(contract.get("multiplicity"), ("strategy", "method", "definition"))
    design = pick(contract.get("study_design"), ("design_type", "type", "definition"))
    outcomes = []
    for outcome in contract.get("outcomes", []) if isinstance(contract.get("outcomes"), list) else []:
        identity = pick(outcome, ("identity", "name", "definition"))
        timing = pick(outcome, ("timing", "timepoint", "time_horizon"))
        if identity and timing:
            outcomes.append({"identity": identity, "timing": timing})
        elif identity and is_omics_profile(contract):
            outcomes.append({"identity": identity})
    if not all((design, population, measure, target, exposure, comparator, missing, multiplicity, outcomes)):
        return None
    return {
        "study_design": {"design_type": design}, "population": {"definition": population},
        "estimand": {"measure": measure, "target": target},
        "exposure": {"variable_or_intervention": exposure}, "comparator": {"definition": comparator},
        "outcomes": outcomes, "missing_data": {"strategy": missing},
        "multiplicity": {"strategy": multiplicity},
    }

def normalize_study_contract(contract: Optional[Dict[str, Any]],
                             validate: Optional[Callable[[Any], List[str]]] = None,
                             ) -> Tuple[Optional[Dict[str, Any]], List[str]]:
    """Return (normalized contract, errors).  ``validate`` is the JSON-schema check."""
    if contract is None:
        return None, []
    if not isinstance(contract, dict):
        return None, ["$: study_contract must be an object"]
    def normalize_strings(value: Any) -> Any:
        if isinstance(value, str):
            return value.strip()
        if isinstance(value, list):
            return [normalize_strings(item) for item in value]
        if isinstance(value, dict):
            return {key: normalize_strings(item) for key, item in value.items()}
        return copy.deepcopy(value)

    normalized = normalize_strings(contract)
    normalized.setdefault("schema_version", STUDY_CONTRACT_VERSION)
    omics_errors: List[str] = []
    if is_omics_profile(normalized):
        omics_errors = omics_profile_errors(normalized)
        if not omics_errors:
            complete_omics_contract(normalized)
    if "semantic_declarations" not in normalized:
        adapted = _legacy_semantic_declarations(normalized)
        if adapted is not None:
            normalized["semantic_declarations"] = adapted
    schema_errors = list(validate(normalized)) if validate else []
    return normalized, schema_errors + omics_errors + _study_contract_semantic_errors(normalized)


# ---------------------------------------------------------------------------
# omics-native profile
# ---------------------------------------------------------------------------

def is_omics_profile(contract: Dict[str, Any]) -> bool:
    """A contract that declares design_formula uses the omics-native profile."""
    return isinstance(contract, dict) and "design_formula" in contract


def formula_terms(formula: str) -> List[str]:
    """Variables named on the right-hand side of a model formula ("~ a + b:c + (1|d)")."""
    rhs = formula.split("~", 1)[1] if "~" in formula else formula
    words = re.findall(r"[A-Za-z.][A-Za-z0-9._]*", rhs)
    return [w for w in words if w not in ("0", "1")]


def _text(value: Any) -> Optional[str]:
    return value.strip() if isinstance(value, str) and _meaningful_contract_value(value) else None


def omics_profile_errors(contract: Dict[str, Any]) -> List[str]:
    """Mechanical checks that make the omics declarations self-consistent."""
    errors: List[str] = []
    formula = contract.get("design_formula")
    if not _text(formula) or not str(formula).strip().startswith("~"):
        errors.append("/design_formula: a model formula starting with ~ is required (e.g. ~ batch + condition)")
        formula = ""
    if not _text(contract.get("biological_unit")):
        errors.append("/biological_unit: name the independent experimental unit (e.g. mouse, donor, culture well)")
    contrast = contract.get("contrast")
    if not isinstance(contrast, dict):
        errors.append("/contrast: an object with variable, target, reference and measure is required")
        contrast = {}
    for key in CONTRAST_KEYS:
        if not _text(contrast.get(key)):
            errors.append("/contrast/%s: requires a non-placeholder value" % key)
    terms = set(formula_terms(str(formula))) if formula else set()
    variable = _text(contrast.get("variable"))
    if formula and variable and variable not in terms:
        errors.append("/contrast/variable: %r is not a term of design_formula %r" % (variable, formula))
    if _text(contrast.get("target")) and contrast.get("target") == contrast.get("reference"):
        errors.append("/contrast: target and reference must differ")
    covariates = contract.get("covariates", [])
    if not isinstance(covariates, list):
        errors.append("/covariates: a list of design-formula terms is required (may be empty)")
        covariates = []
    for index, covariate in enumerate(covariates):
        name = _text(covariate) or (_text(covariate.get("name")) if isinstance(covariate, dict) else None)
        if not name:
            errors.append("/covariates/%d: requires a term name" % index)
        elif formula and name not in terms:
            errors.append("/covariates/%d: %r is not a term of design_formula %r" % (index, name, formula))
    testing = contract.get("multiple_testing")
    if not (_text(testing) or (isinstance(testing, dict) and _text(testing.get("method")))):
        errors.append("/multiple_testing: declare the correction (e.g. Benjamini-Hochberg, padj < 0.05)")
    return errors


def _testing_text(testing: Any) -> str:
    if isinstance(testing, dict):
        parts = [str(testing.get("method", "")).strip(), str(testing.get("threshold", "")).strip()]
        return ", ".join(p for p in parts if p)
    return str(testing).strip()


def complete_omics_contract(contract: Dict[str, Any]) -> None:
    """Fill absent legacy fields from the omics declarations (in place).

    Only restatements of declared values are written; fields the user already
    supplied are never overwritten.
    """
    contrast = contract["contrast"]
    formula = contract["design_formula"].strip()
    unit = contract["biological_unit"].strip()
    target = "%s: %s vs %s" % (contrast["variable"], contrast["target"], contrast["reference"])
    testing = _testing_text(contract["multiple_testing"])
    population = _text(contract.get("population"))
    contract.setdefault("study_design", "design formula %s" % formula)
    contract.setdefault("analysis_population", (
        {"definition": population, "biological_unit": unit} if population
        else {"biological_unit": unit}))
    contract.setdefault("estimand", {"target": target, "measure": contrast["measure"]})
    contract.setdefault("exposure_or_intervention", {"variable": contrast["variable"], "level": contrast["target"]})
    contract.setdefault("comparator", {"variable": contrast["variable"], "level": contrast["reference"]})
    contract.setdefault("multiplicity", testing)
    contract.setdefault("covariates", [])
    if "semantic_declarations" not in contract:
        outcomes = []
        for outcome in contract.get("outcomes", []) if isinstance(contract.get("outcomes"), list) else []:
            if not isinstance(outcome, dict):
                continue
            identity = next((_text(outcome.get(k)) for k in ("identity", "name", "definition")
                             if _text(outcome.get(k))), None)
            timing = next((_text(outcome.get(k)) for k in ("timing", "timepoint", "time_horizon")
                           if _text(outcome.get(k))), None)
            if identity:
                outcomes.append(dict(identity=identity, **({"timing": timing} if timing else {})))
        missing = contract.get("missing_data")
        missing_text = _text(missing) or (_text(missing.get("strategy")) if isinstance(missing, dict) else None)
        declarations = {
            "study_design": {"design_type": "design formula %s" % formula},
            "population": {"definition": "%sbiological unit: %s" % ((population + "; ") if population else "", unit)},
            "estimand": {"measure": contrast["measure"], "target": target},
            "exposure": {"variable_or_intervention": "%s = %s" % (contrast["variable"], contrast["target"])},
            "comparator": {"definition": "%s = %s" % (contrast["variable"], contrast["reference"])},
            "outcomes": outcomes,
            "multiplicity": {"strategy": testing}}
        if missing_text:
            declarations["missing_data"] = {"strategy": missing_text}
        contract["semantic_declarations"] = declarations
