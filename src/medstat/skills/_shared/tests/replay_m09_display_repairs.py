#!/usr/bin/env python3
"""Audit caller-owned synthetic runs of the M09 display-only repair batch.

The gate is not weakened: this audit separately requires repaired engineering
checks to pass and outstanding scientific/family rules to remain blocked.
No fixture data or real result values are embedded in this script.
"""
from __future__ import annotations
import argparse
import fnmatch
import json
from pathlib import Path

ENGINEERING = {'FT-F01', 'FT-F02', 'FT-F03', 'FT-F05', 'FT-F07'}
CASES = [
    ('longitudinal-change', '*emm_trajectory.*', set(), {'FT-F04'}),
    ('dose-response-meta', '*knot_sensitivity_curves.*', set(), {'FT-F04'}),
    ('network-meta', '*model_comparison_forest.*', set(), {'FT-F04', 'FT-F06'}),
    ('network-meta', '*network_graph.*', {'FT-F04', 'FT-F06'}, set()),
    ('network-meta', '*net_heat.*', {'FT-F04', 'FT-F06'}, set()),
    ('network-meta', '*funnel_comparison_adjusted.*', {'FT-F04', 'FT-F06'}, set()),
    ('network-meta', '*transitivity_boxplots.*', {'FT-F04', 'FT-F06'}, set()),
    ('its-analysis', '*residual_diagnostics.*', {'FT-F04', 'FT-F06'}, set()),
    ('meta-engine', '*bubble_*.*', {'FT-F04'}, set()),
    ('meta-engine', '*funnel_contour.*', {'FT-F04'}, set()),
    ('meta-engine', '*funnel_trimfill.*', {'FT-F04'}, set()),
    ('missing-data', '*mi_convergence.*', {'FT-F04', 'FT-F06'}, set()),
    ('recurrent-events', '*annualized_rate.*', {'FT-F04'}, set()),
    ('target-trial', '*weights_by_time.*', {'FT-F04', 'FT-F06'}, set()),
]


def audit(root: Path, validate_rendered: bool = False) -> dict:
    results = []
    for module, pattern, blocked, additional_pass in CASES:
        report = json.loads((root/module/'artifacts/qc/content_gate.json').read_text())
        rows = [a for a in report['artifacts'] if fnmatch.fnmatch(a['path'], pattern)
                and Path(a['path']).suffix in ('.png', '.pdf')]
        failures = []
        if not rows or {Path(a['path']).suffix for a in rows} != {'.png', '.pdf'}:
            failures.append('actual PNG and vector PDF are both required')
        for row in rows:
            checks = row['checks']
            for rule in ENGINEERING | additional_pass:
                if checks.get(rule, {}).get('status') != 'pass':
                    failures.append(row['path'] + ': ' + rule + ' did not pass')
            for rule in blocked:
                if checks.get(rule, {}).get('status') != 'blocked':
                    failures.append(row['path'] + ': unresolved ' + rule + ' was waived')
            if blocked and row.get('submission_eligible'):
                failures.append(row['path'] + ': unresolved artifact in submission list')
        if validate_rendered and module == 'missing-data':
            import fitz
            for row in rows:
                if row['path'].endswith('.pdf'):
                    with fitz.open(root/module/'artifacts'/row['path']) as doc:
                        if len(doc) != 1:
                            failures.append('convergence PNG preview must cover the same single PDF page')
        results.append({'module': module, 'pattern': pattern,
                        'artifacts_checked': len(rows), 'pass': not failures,
                        'failures': failures})
    return {'schema_version': 'medstat.m09-display-repair-replay.v1',
            'cases': results, 'pass': all(r['pass'] for r in results),
            'artifact_checks': sum(r['artifacts_checked'] for r in results)}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--candidate-root', type=Path, required=True)
    parser.add_argument('--report', type=Path, required=True)
    args = parser.parse_args()
    result = audit(args.candidate_root, validate_rendered=True)
    args.report.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result))
    return 0 if result['pass'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
