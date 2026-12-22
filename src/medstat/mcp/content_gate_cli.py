#!/usr/bin/env python3
"""Direct-R counterpart of validate_publication's same fail-closed M09 gate."""
import argparse
import json
from pathlib import Path
import content_gate
from content_producer import produce, write_json

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--outdir',required=True);parser.add_argument('--capture',required=True)
    args=parser.parse_args();root=Path(args.outdir).resolve()
    capture_path=Path(args.capture).resolve();capture_path.relative_to(root)
    capture=json.loads(capture_path.read_text());module=capture['module']
    try:produce(root,capture)
    except (ValueError,KeyError,TypeError,IndexError) as exc:
        # Incomplete adapters must never turn a finished analysis into a false pass.
        write_json(root/'qc'/'content_producer_error.json',{'status':'blocked','error_type':type(exc).__name__,'message':str(exc)})
    report=content_gate.evaluate_run(root,module)
    write_json(root/'qc'/'content_gate.json',report)
    indexed={r['path']:r for r in report['artifacts']}
    inventory=[indexed.get(p.relative_to(root).as_posix(),{'path':p.relative_to(root).as_posix(),'publication_status':'not_applicable','ft_rules':[]}) for p in sorted(root.rglob('*')) if p.is_file() and p.name!='outputs.json']
    write_json(root/'outputs.json',{'schema_version':'medstat.run-outputs.v1','module':module,
        'publication_status':report['status'],'artifacts':inventory,
        'submission_figures':report.get('submission_figures',[]),'diagnostic_attachments':report.get('diagnostic_attachments',[]), 'non_submission_figures':report.get('non_submission_figures',[])})
    lines=['# Results outline','']
    for row in report['artifacts']:
        if row.get('summary'):lines.append(row['summary'])
        if row.get('caption'):lines.append(' '.join(row['caption'].values()))
    (root/'publication').mkdir(exist_ok=True)
    (root/'publication'/'results_outline.md').write_text('\n\n'.join(lines)+'\n')
    print('M09 content gate: '+report['status'])
    return 0
if __name__=='__main__':raise SystemExit(main())
