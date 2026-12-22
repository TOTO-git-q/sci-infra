"""Declarative, non-statistical metadata for module-owned output files."""
from __future__ import annotations

import fnmatch
import json
import re
from pathlib import Path
from typing import Any

SKILLS = Path(__file__).resolve().parents[1] / "skills"
KINDS = frozenset(("table", "figure", "qc", "draft", "provenance", "machine", "object", "other"))
LEGACY_GROUP = {"table": "tables", "figure": "figures"}


def load_contract(module: str | None) -> dict[str, Any] | None:
    """Read only a suite-owned declaration; unknown modules retain path fallback."""
    if not module or not re.fullmatch(r"[a-z][a-z0-9-]*", module):
        return None
    path = SKILLS / module / "outputs.json"
    if not path.is_file():
        return None
    with path.open(encoding="utf-8") as stream:
        contract = json.load(stream)
    if (not isinstance(contract, dict)
            or contract.get("schema_version") != "medstat.module-output.v1"
            or contract.get("module") != module
            or not isinstance(contract.get("artifacts"), list)):
        raise ValueError("MS_OUTPUT_CONTRACT_INVALID: " + module)
    return contract


def declared_metadata(relpath: str, module: str | None) -> dict[str, Any] | None:
    """First matching glob wins. Globs apply to normalized relative paths only."""
    contract = load_contract(module)
    if contract is None:
        return None
    relpath = relpath.replace("\\", "/")
    for rule in contract["artifacts"]:
        if fnmatch.fnmatchcase(relpath, rule["glob"]):
            if rule.get("kind") not in KINDS:
                raise ValueError("MS_OUTPUT_CONTRACT_INVALID: unknown artifact kind")
            result = {key: value for key, value in rule.items() if key != "glob"}
            result["metadata_source"] = "outputs.json"
            result["matched_glob"] = rule["glob"]
            # Serialized fitted objects can contain row-level data. This is a
            # classification boundary, not an inference from a file's content.
            result["exportable"] = result["kind"] != "object" and result.get("submission_scope") not in ("diagnostic_only", "non_submission")
            return result
    return None


def legacy_group(kind: str) -> str:
    return LEGACY_GROUP.get(kind, kind)


# Keep the policy allowlist distinct from the complete descriptive vocabulary.
D4_ALLOWED_TYPES = frozenset((
    'rcs_curve_ci', 'gam_curve_ci', 'km_curve', 'cumulative_incidence',
    'forest', 'calibration_binned', 'grouped_bar', 'trend', 'histogram',
    'meta', 'quantile_grid_curve', 'roc_curve', 'dca_curve',
    'nomogram', 'flow_diagram', 'distribution', 'scatter', 'box', 'heatmap',
    'network', 'balance', 'funnel', 'composite'))
FIGURE_TYPES = D4_ALLOWED_TYPES | frozenset((
    'scatter', 'rug', 'individual_trajectory', 'box_outliers', 'heatmap',
    'network', 'flow_diagram', 'density', 'diagnostic', 'model_selection',
    'curve_without_ci', 'curve_with_histogram', 'unsupported'))


def resolve_figure_metadata(relpath: str, metadata: dict[str, Any],
                            sidecars: list[tuple[str, str]] = ()) -> dict[str, Any]:
    """Resolve optional producer evidence; unknown counts never become zero/N.

    Callers must supply only ordinary, confined paths from safe_walk_under.
    Declarations describe plot families, not permission to export any figure.
    Ambiguous, malformed or conflicting producer records fail closed.
    """
    if metadata.get('kind') != 'figure':
        return metadata
    result = dict(metadata)
    kind = result.get('figure_type', 'unsupported')
    if kind not in FIGURE_TYPES:
        raise ValueError('MS_FIGURE_TYPE_INVALID: ' + str(kind))
    result.update(figure_type=kind, min_mark_n=None)
    matches = []
    for source, full in sidecars:
        if not re.fullmatch(r'qc/[^/]+_figure_metadata\.json', source):
            continue
        try:
            if Path(full).stat().st_size > 1024 * 1024:
                raise ValueError('oversized figure metadata')
            document = json.loads(Path(full).read_text(encoding='utf-8'))
            if document.get('schema_version') != 'medstat.figure-metadata.v1':
                raise ValueError('unknown figure metadata schema')
            for row in document['figures']:
                if row.get('path') == relpath:
                    matches.append((source, row))
        except (OSError, ValueError, TypeError, KeyError, AttributeError):
            result['figure_metadata_warning'] = 'invalid producer metadata'
    if result.get('figure_metadata_warning'):
        result['figure_type'] = 'unsupported'
        return result
    if len(matches) > 1:
        result.update(figure_type='unsupported', figure_metadata_warning='ambiguous producer metadata')
        return result
    if matches:
        source, row = matches[0]
        count = row.get('min_mark_n')
        if (row.get('figure_type') not in FIGURE_TYPES
                or (count is not None and (type(count) is not int or count < 0))
                or not isinstance(row.get('evidence'), str) or not row['evidence'].strip()):
            result.update(figure_type='unsupported', figure_metadata_warning='invalid producer record')
            return result
        result.update(figure_type=row['figure_type'], min_mark_n=count,
                      min_mark_n_source={'path': source, 'evidence': row['evidence']})
    return result
