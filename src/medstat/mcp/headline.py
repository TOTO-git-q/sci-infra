"""Extract one declared primary estimate without fitting or guessing a model."""
from __future__ import annotations

import csv
import fnmatch
import json
import math
from pathlib import Path
from typing import Any

from module_output import load_contract

FIELDS = ("analysis_id", "term", "level", "effect_type", "estimate", "ci_low",
          "ci_high", "ci_level", "p_value", "n_unweighted", "n_events",
          "contrast", "shape", "source_table", "basis")
NUMBERS = {"estimate", "ci_low", "ci_high", "ci_level", "p_value"}
COUNTS = {"n_unweighted", "n_events"}
MISSING = {"", "NA", "NaN", "null", "NULL"}


def _value(value: Any, field: str) -> Any:
    if value is None or (isinstance(value, str) and value.strip() in MISSING):
        return None
    if field not in NUMBERS | COUNTS:
        return str(value)
    if field in COUNTS and isinstance(value, str) and value.startswith("<"):
        # Preserve a downstream suppression marker; never convert it to zero.
        if value[1:].isdigit():
            return value
    number = float(value)
    if not math.isfinite(number):
        raise ValueError("nonfinite " + field)
    if field in COUNTS:
        if number < 0 or not number.is_integer():
            raise ValueError("invalid count " + field)
        return int(number)
    return number


def _matches(row: dict, selector: dict) -> bool:
    for key, expected in selector.get("where", {}).items():
        actual = _value(row.get(key), key)
        if actual not in (expected if isinstance(expected, list) else [expected]):
            return False
    for key, excluded in selector.get("where_not", {}).items():
        if _value(row.get(key), key) in excluded:
            return False
    return True


def _shape(outdir: Path, selector: dict, records: list[dict]) -> str | None:
    glob = selector.get("shape_glob")
    if not glob:
        return None
    values = set()
    for record in records:
        rel = record["path"]
        if not fnmatch.fnmatchcase(rel, glob):
            continue
        path = (outdir / rel).resolve()
        if not path.is_relative_to(outdir):
            continue
        try:
            raw = json.loads(path.read_text(encoding="utf-8-sig")).get("shape")
        except (OSError, ValueError, AttributeError):
            continue
        if isinstance(raw, str):
            values.add(raw)
    return next(iter(values)) if len(values) == 1 else None


def extract_headline(module: str, outdir: str | Path, records: list[dict],
                     manifest: dict | None = None) -> dict:
    """Return headline plus an explicit withholding reason on every path.

    Selectors are ordered, declared alternatives, not a best-P search. A
    selector matching multiple distinct rows is withheld rather than taking
    whichever CSV row happens to sort first. Only declared effect-table
    artifacts are read. Existing engine files are never modified.
    """
    def withheld(reason: str) -> dict:
        return {"headline": None, "headline_withheld": reason}

    manifest = manifest or {}
    if manifest.get("timed_out") or manifest.get("exit_code") not in (None, 0):
        return withheld("engine_failed")
    contract = load_contract(module)
    rule = contract.get("headline_rule") if contract else None
    if not rule:
        return withheld("headline_rule_unavailable")
    if rule.get("withheld"):
        return withheld(rule["withheld"])
    outdir = Path(outdir).resolve()
    declaration = None
    provenance_glob = rule.get("contrast_provenance_glob")
    if provenance_glob:
        declarations = []
        for path in outdir.glob(provenance_glob):
            if not path.resolve().is_relative_to(outdir):
                continue
            try:
                value = json.loads(path.read_text(encoding="utf-8-sig"))
                if not all(isinstance(value.get(k), str) and value[k] for k in ("level", "reference")):
                    raise ValueError("invalid contrast")
                declarations.append(value)
            except (OSError, ValueError, AttributeError):
                return withheld("declared_headline_level_not_estimable")
        if declarations:
            if any(d != declarations[0] for d in declarations):
                return withheld("declared_headline_level_not_estimable")
            declaration = declarations[0]
    if manifest.get("degenerate_estimates"):
        return withheld("declared_headline_level_not_estimable" if declaration else "degenerate_estimate")
    candidates = []
    for record in records:
        if record.get("role") != "effect_table":
            continue
        rel = record["path"]
        path = (outdir / rel).resolve()
        if not path.is_relative_to(outdir) or not path.is_file():
            return withheld("source_table_unavailable")
        try:
            with path.open(encoding="utf-8-sig", newline="") as stream:
                for row in csv.DictReader(stream):
                    candidates.append((rel, row))
        except (OSError, UnicodeError, csv.Error):
            return withheld("source_table_unreadable")
    if not candidates:
        return withheld("declared_headline_level_not_estimable" if declaration else "effect_table_unavailable")
    for selector in rule["selectors"]:
        rows = []
        for rel, row in candidates:
            if not any(fnmatch.fnmatchcase(rel, glob) for glob in selector["source_globs"]):
                continue
            try:
                if declaration:
                    if row.get("level") != declaration["level"]:
                        # Legacy binary estimates have no level column value.
                        if not (declaration["level"] == "1" and declaration["reference"] == "0"
                                and row.get("contrast") == "per_unit" and _value(row.get("level"), "level") is None):
                            continue
                    if declaration.get("exposure") and row.get("term") != declaration["exposure"]:
                        continue
                if not _matches(row, selector):
                    continue
                if row.get("row_role") == "subgroup_header" or row.get("contrast") == "reference":
                    continue
                headline = {key: _value(row.get(key), key) for key in FIELDS}
                if headline["estimate"] is None:
                    continue
                if not all(headline[key] is not None for key in ("analysis_id", "term", "effect_type")):
                    continue
                if headline["ci_low"] is not None and headline["ci_high"] is not None:
                    if headline["ci_low"] > headline["ci_high"]:
                        return withheld("declared_headline_level_not_estimable" if declaration else "invalid_confidence_interval")
                if headline["p_value"] is not None and not 0 <= headline["p_value"] <= 1:
                    return withheld("invalid_p_value")
                headline.update(source_table=rel, basis=selector["basis"],
                                shape=_shape(outdir, selector, records))
                if "contrast" in selector:
                    headline["contrast"] = selector["contrast"]
                if declaration:
                    headline.update(level=declaration["level"], reference=declaration["reference"])
                rows.append(headline)
            except (ValueError, TypeError):
                return withheld("declared_headline_level_not_estimable" if declaration else "nonfinite_or_invalid_estimate")
        if len(rows) > 1:
            return withheld("headline_ambiguous:multiple_declared_primary_rows")
        if len(rows) == 1:
            return {"headline": rows[0], "headline_withheld": None}
    return withheld("declared_headline_level_not_estimable" if declaration else "declared_primary_not_estimable")
