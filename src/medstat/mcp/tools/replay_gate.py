#!/usr/bin/env python3
"""Read-only source replay of frozen and regenerated aggregate publication artifacts.

Run with the host MCP venv Python. All writes stay in --destination/--report.
No R, Docker, input data directories, symlinks or serialized models are used.
"""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile


def copy_aggregates(source, target):
    def ignored(directory, names):
        return [name for name in names if name == 'data' or
                (Path(directory)/name).is_symlink() or
                Path(name).suffix.lower() in {'.rds', '.rdata', '.rda', '.pkl', '.pickle'}]
    shutil.copytree(source, target, ignore=ignored)


def worker(engine, inventory, mode):
    sys.path.insert(0, str(Path(engine)/'mcp'))
    import content_gate
    import content_producer
    results = []
    for item in json.loads(Path(inventory).read_text()):
        root = Path(item['copy'])/mode/Path(engine).name
        copy_aggregates(Path(item['copy'])/'original', root)
        captures = list(root.glob('qc/*content_capture.json'))
        error = None
        if mode == 'regenerated':
            try:
                if len(captures) != 1:
                    raise ValueError(f'expected one R content capture, found {len(captures)}')
                content_producer.produce(root, json.loads(captures[0].read_text()))
            except Exception as exc:
                error = f'{type(exc).__name__}: {exc}'
        results.append(dict(item, mode=mode, regeneration_error=error,
                            result=content_gate.evaluate_run(root, item['module'])))
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--branch', type=Path, default=Path(__file__).resolve().parents[2])
    parser.add_argument('--production', type=Path, default=Path('/srv/research/medstat/medstat-55692f7'))
    parser.add_argument('--destination', type=Path, default=Path('/tmp/codex-lanes/MSFIX/replay'))
    parser.add_argument('--report', type=Path, default=Path('/tmp/codex-lanes/MSFIX/replay-report.md'))
    parser.add_argument('--production-count', type=int, default=40)
    parser.add_argument('--worker', nargs=3, metavar=('ENGINE', 'INVENTORY', 'MODE'))
    args = parser.parse_args()
    if args.worker:
        print(json.dumps(worker(*args.worker)))
        return
    if args.production_count < 40:
        parser.error('at least 40 production steps are required')
    args.destination.mkdir(parents=True, exist_ok=True)
    run = Path(tempfile.mkdtemp(prefix='run-', dir=args.destination))
    engines = {}
    for label, source in [('production', args.production), ('branch', args.branch)]:
        target = run/label
        for tree in ('mcp', 'skills'):
            shutil.copytree(source/tree, target/tree,
                            ignore=shutil.ignore_patterns('__pycache__', '.pytest_cache', '.git', 'data'))
        engines[label] = target
    canaries = sorted([p for p in Path('/srv/research/ops/canaries').iterdir() if p.is_dir()],
                      key=lambda p:p.stat().st_mtime, reverse=True)[:3]
    selected = [('canary', p) for c in canaries for p in sorted(c.glob('medstat_runs/schemes/*/steps/*/*')) if p.is_dir()]
    recent = sorted([p for p in Path('/srv/research/mimic/automation/medstat_runs/schemes').glob('*/steps/*/*') if p.is_dir()],
                    key=lambda p:p.stat().st_mtime, reverse=True)
    # Include the most recent example of every available module, then fill with
    # the most recent remaining steps. This prevents assoc volume hiding CPM.
    by_module = {}
    for path in recent:
        by_module.setdefault(re.sub(r'^\d+-', '', path.parent.name), path)
    production = list(by_module.values())
    production.extend(p for p in recent if p not in production)
    production = production[:max(args.production_count, len(by_module))]
    if len(production) < 40 or len(canaries) < 3:
        raise RuntimeError('insufficient required replay inputs')
    # Also obtain 40 production steps with saved captures, so failed/legacy
    # runs do not dilute the producer regression coverage.
    captured = [p for p in recent if list(p.glob('qc/*content_capture.json'))]
    for path in captured:
        if sum(bool(list(p.glob('qc/*content_capture.json'))) for p in production) >= 40:break
        if path not in production:production.append(path)
    selected.extend(('production', p) for p in production)
    inventory = []
    for index, (origin, source) in enumerate(selected):
        target = run/'steps'/f'{index:03d}'
        copy_aggregates(source, target/'original')
        inventory.append(dict(origin=origin, source=str(source), copy=str(target),
                              module=re.sub(r'^\d+-', '', source.parent.name)))
    engine_versions = {}
    for label, source in [('production', args.production), ('branch', args.branch)]:
        engine_versions[label] = subprocess.check_output(['git','-C',str(source),'rev-parse','HEAD'],text=True).strip()
    (run/'engine-versions.json').write_text(json.dumps(engine_versions,indent=2)+'\n')
    inventory_path = run/'inventory.json'
    inventory_path.write_text(json.dumps(inventory, indent=2)+'\n')
    differences = []; changes = []; errors = []
    counts = {}
    for mode in ('frozen', 'regenerated'):
        outputs = {}
        for label, engine in engines.items():
            print(f'Evaluating {len(inventory)} steps: {label} / {mode}', flush=True)
            output = subprocess.check_output([sys.executable, str(Path(__file__).resolve()), '--worker',
                                              str(engine), str(inventory_path), mode], text=True)
            (run/f'{label}-{mode}.json').write_text(output)
            outputs[label] = json.loads(output)
        artifacts = 0
        for old, new in zip(outputs['production'], outputs['branch']):
            for label, record in [('production', old), ('branch', new)]:
                if record['regeneration_error']:
                    errors.append(dict(source=record['source'], mode=mode, engine=label, error=record['regeneration_error']))
            before = {a['path']:a for a in old['result']['artifacts']}
            after = {a['path']:a for a in new['result']['artifacts']}
            for path in sorted(before.keys() | after.keys()):
                a, b = before.get(path, {}), after.get(path, {})
                artifacts += 1
                status_a, status_b = a.get('publication_status', 'missing'), b.get('publication_status', 'missing')
                rules = {r:dict(production=a.get('checks', {}).get(r), branch=b.get('checks', {}).get(r))
                         for r in a.get('checks', {}).keys() | b.get('checks', {}).keys()
                         if a.get('checks', {}).get(r) != b.get('checks', {}).get(r)}
                entry = dict(source=old['source'], mode=mode, path=path,
                             production=status_a, branch=status_b, rules=rules)
                if rules or status_a != status_b: differences.append(entry)
                if status_a != status_b: changes.append(entry)
        counts[mode] = artifacts
    (run/'differences.json').write_text(json.dumps(differences, indent=2)+'\n')
    worse = [c for c in changes if c['production'] in ('pass', 'warning') and c['branch'] in ('blocked', 'missing')]
    lines = ['# Content gate regression replay', '', f'Results: {run}', '', f'Engine revisions: {engine_versions}. Branch includes the working-tree fixes copied at replay start.', '',
             f'Inputs: latest 3 canary runs ({len(selected)-len(production)} steps), {len(production)} recent production steps.',
             'Production modules: '+', '.join(f'{k} ({v})' for k,v in sorted(Counter(x["module"] for x in inventory if x['origin']=='production').items())),
             f'Artifact comparisons: {counts}. Worse than production: **{len(worse)}**.', '',
             'Frozen mode evaluates identical original artifact/evidence bytes. Regenerated mode reruns each engine’s Python content producer from the existing R content capture before evaluation. No R content-capture step was run. Missing capture or regeneration failures are listed below; those steps require R capture to validate regenerated behavior.',
             'R capture cannot be reconstructed faithfully by the Python gate when absent. For the listed steps, a Docker-capable session must rerun the original module invocation with its original labels/options under this branch, so skills/_shared/scripts/content_gate.R records ms_content_init(), plot wrappers and ms_content_finish() into qc/<prefix>_content_capture.json. Run this in a fresh output directory; then replay its aggregate outputs. No Rscript or Docker was used on this host.',
             'Source trees were read only. All step copies exclude data/ directories, symlinks and serialized model files. Both engine code trees were imported from disposable copies. Full per-artifact statuses and FT checks are in the four result JSON files; all FT rule differences are in differences.json.', '',
             '## Every changed artifact status', '']
    for change in changes:
        lines.append(f'- `{change["mode"]}` `{change["source"]}` / `{change["path"]}`: {change["production"]} → {change["branch"]}. '+
                     '; '.join(f'{r}: {v["production"]} → {v["branch"]}' for r,v in change['rules'].items()))
    if not changes: lines.append('None.')
    lines.extend(['', '## Worse cases: cause and fix', ''])
    lines.extend([json.dumps(c) for c in worse] or ['None; zero artifacts worse than production.'])
    lines.extend(['', '## R capture / producer limitations', ''])
    lines.extend([json.dumps(e) for e in errors] or ['None: existing captures suffice for every selected step; R capture was not needed.'])
    args.report.write_text('\n'.join(lines)+'\n')
    print(f'Report: {args.report}; worse={len(worse)}; regeneration errors={len(errors)}')
    return bool(worse or errors)


if __name__ == '__main__':
    sys.exit(main())
