#!/usr/bin/env python3
"""Read-only M09 P1 replay audit over caller-owned synthetic/public run folders.

This repository ships no cross-repository result fixture. Each root contains
<module>/receipt.json and <module>/artifacts. Original aggregate CSVs are compared
with exact Decimal arithmetic, never a tolerance or rounded display values.
"""
from __future__ import annotations
import argparse
import csv
from decimal import Decimal, InvalidOperation
import json
from pathlib import Path

FIRST_SIX = {'baseline-table','assoc-workflow','rcs-analysis','cpm-pipeline',
             'descriptive-distribution','diagnostic-accuracy'}


def compare_aggregates(old: Path, new: Path) -> dict:
    result={'csv_files':0,'numeric_cells_exact':0,'byte_identical':0,'differences':[]}
    for source in sorted(old.rglob('*.csv')):
        rel=source.relative_to(old)
        if rel.parts[0] not in ('tables','machine'): continue
        target=new/rel
        if not target.is_file():
            result['differences'].append({'file':str(rel),'kind':'missing'});continue
        result['csv_files']+=1
        result['byte_identical']+=source.read_bytes()==target.read_bytes()
        with source.open(newline='',encoding='utf-8-sig') as f: left=list(csv.reader(f))
        with target.open(newline='',encoding='utf-8-sig') as f: right=list(csv.reader(f))
        if len(left)!=len(right) or any(len(a)!=len(b) for a,b in zip(left,right)):
            result['differences'].append({'file':str(rel),'kind':'shape'});continue
        for i,(a,b) in enumerate(zip(left,right)):
            for j,(x,y) in enumerate(zip(a,b)):
                try: value=Decimal(x)
                except InvalidOperation: value=None
                if value is not None and value.is_finite():
                    try: equal=value==Decimal(y)
                    except InvalidOperation: equal=False
                    result['numeric_cells_exact']+=equal
                else: equal=x==y
                if not equal: result['differences'].append({'file':str(rel),'row':i,'column':j,'kind':'value'})
    result['pass']=bool(result['csv_files']) and not result['differences']
    return result


def unlabeled_status(directory: Path) -> dict:
    receipt=json.loads((directory/'receipt.json').read_text())
    gate=directory/'artifacts/qc/content_gate.json'
    if gate.is_file():
        report=json.loads(gate.read_text())
        failures=[a for a in report['artifacts'] if any(rule in a['ft_rules'] for rule in ('FT-T02','FT-F02'))]
        # The pre-existing audit-only survey route has no submission artifacts.
        audit_only=report['status']=='not_applicable' and not report['artifacts']
        return {'pass':audit_only or report['status']=='blocked' and bool(failures),
                'kind':'audit_only' if audit_only else 'content_block','blocked_artifacts':len(failures)}
    text=(directory/'run.log').read_text(errors='replace')
    typed=any(code in text for code in ('MS_MISSING_LABEL','MS_INVALID_LABEL','MS_REQUIRED_LABEL','MS_LABEL_MISSING'))
    typed = typed or any(code in text for code in ('MS_INVALID_PARAMETER: --labels is required.',
        'MS_INVALID_PARAMETER: missing required argument(s): --labels\n'))
    return {'pass':receipt['returncode']!=0 and typed,'kind':'typed_label_refusal' if typed else 'unverified_refusal'}


def main() -> int:
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--baseline-root',type=Path,required=True)
    parser.add_argument('--candidate-root',type=Path,required=True)
    parser.add_argument('--unlabeled-root',type=Path)
    parser.add_argument('--serial-corr-baseline',type=Path,
        help='Separate old-source corr-structure artifact directory run with mc.cores=1; no estimator change.')
    parser.add_argument('--report',type=Path,required=True)
    args=parser.parse_args()
    suite=Path(__file__).resolve().parents[3]
    catalog=json.loads((suite/'skills/_shared/publication/content_rules_v1.json').read_text())
    modules=sorted(set(catalog['modules'])-FIRST_SIX)
    results=[]
    for module in modules:
        old=args.baseline_root/module/'artifacts'
        if module=='corr-structure' and args.serial_corr_baseline is not None:old=args.serial_corr_baseline
        new=args.candidate_root/module
        record={'module':module,**compare_aggregates(old,new/'artifacts')}
        receipt=json.loads((new/'receipt.json').read_text())
        record['cli_exit_zero']=receipt['returncode']==0
        record['pass'] &= record['cli_exit_zero']
        gate=json.loads((new/'artifacts/qc/content_gate.json').read_text())
        record['content_status']=gate['status']
        record['content_artifacts']=len(gate['artifacts'])
        if args.unlabeled_root:
            record['unlabeled']=unlabeled_status(args.unlabeled_root/module)
            record['pass'] &= record['unlabeled']['pass']
        results.append(record)
    report={'schema_version':'medstat.m09-p1-replay.v1','modules':results,
            'modules_checked':len(results),'pass':all(x['pass'] for x in results),
            'csv_files':sum(x['csv_files'] for x in results),
            'numeric_cells_exact':sum(x['numeric_cells_exact'] for x in results),
            'full_reader_acceptance':all(x['content_status']=='pass' for x in results),
            'serial_corr_baseline_used':args.serial_corr_baseline is not None}
    args.report.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k!='modules'}))
    return 0 if report['pass'] else 1

if __name__=='__main__':raise SystemExit(main())
