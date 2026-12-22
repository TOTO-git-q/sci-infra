#!/usr/bin/env python3
"""Real six-module M09 acceptance: labeled, unlabeled, and optional old-source pairing.

Only invented data are generated. A nonzero status or unexpected gate result is
recorded and fails this script; declared legacy-family conflicts remain explicit.
"""
import argparse
import concurrent.futures
import csv
import json
import os
from pathlib import Path
import subprocess
import time

MODULES={'baseline-table':'run_table1.R','assoc-workflow':'run_assoc.R','rcs-analysis':'run_rcs.R',
 'cpm-pipeline':'run_cpm.R','descriptive-distribution':'run_descdist.R','diagnostic-accuracy':'run_diagacc.R'}

def main():
 p=argparse.ArgumentParser();p.add_argument('--rscript',required=True);p.add_argument('--python',required=True)
 p.add_argument('--scenario',choices=['standard','scaled','categorical'],default='standard');p.add_argument('--modules',default=','.join(MODULES));p.add_argument('--outdir',required=True);p.add_argument('--baseline-source');p.add_argument('--workers',type=int,default=2)
 args=p.parse_args();repo=Path(__file__).resolve().parents[3];out=Path(args.outdir).resolve();out.mkdir(parents=True,exist_ok=False)
 if not 1<=args.workers<=2:raise ValueError('at most two independent R processes')
 inputs=out/'inputs';subprocess.run([args.rscript,str(Path(__file__).parent/'fixtures/content_gate_synthetic.R'),str(inputs)],check=True)
 labels={'age':('Age','years'),'marker':('Exposure marker','mg/L'),'sex':('Sex',''),'event':('Outcome event',''),
         'positive':('Reference standard',''),'Positive':('Condition present',''),'Negative':('Condition absent',''),
         'score':('Score','points'),'group':('Study group',''),'Reference':('Reference group',''),'Comparison':('Comparison group','')}
 meta={k:{'label':v[0],'unit':v[1],'scale':1} for k,v in labels.items()}
 if args.scenario=='scaled':
  for filename,column in [('clinical.csv','marker'),('distribution.csv','score')]:
   path=inputs/filename
   with path.open() as stream:reader=csv.DictReader(stream);columns=reader.fieldnames;rows=list(reader)
   for row in rows:row[column]=str(float(row[column])/5)
   with path.open('w',newline='') as stream:writer=csv.DictWriter(stream,fieldnames=columns);writer.writeheader();writer.writerows(rows)
   meta[column]['scale']=5
 (inputs/'var-meta.json').write_text(json.dumps(meta))
 with (inputs/'labels.csv').open('w',newline='') as f:csv.writer(f).writerows([['key','label']]+[[k,v[0]] for k,v in labels.items()])
 common=['--seed','103']
 cfg={
 'baseline-table':['--vars','age,marker,sex'],
 'assoc-workflow':['--exposure','marker','--outcome','event','--model','logistic','--model2','age','--model3','age,sex'],
 'rcs-analysis':['--exposure','marker','--outcome','event','--model','logistic','--covars','age','--no-sensitivity'],
 'cpm-pipeline':['--task','diagnostic','--outcome','event','--predictors','age,marker','--sample-size-source','Synthetic engineering fixture only', '--dca-thresholds','0.05,0.50','--boot-B','200'],
 'descriptive-distribution':['--analysis','distribution_comparison','--outcome','score','--group','group','--reference-group','Reference','--group-levels','Reference,Comparison','--quantile-grid','0.25,0.5,0.75','--replicates','200'],
 'diagnostic-accuracy':['--score','marker','--reference','positive','--positive-class','Positive','--direction','higher-is-positive','--cutpoint','10','--cutpoint-source','prespecified','--boot-n','200']}
 if args.scenario=='categorical':cfg['cpm-pipeline'][cfg['cpm-pipeline'].index('--predictors')+1]='age,marker,sex'
 selected=args.modules.split(',')
 if any(m not in MODULES for m in selected):raise ValueError('unknown module')
 def run(task):
  mod,kind=task;base=out/mod/kind;base.mkdir(parents=True);target=base/'artifacts'
  source=Path(args.baseline_source).resolve() if kind=='baseline' else repo
  cmd=[args.rscript,str(source/'skills'/mod/'scripts'/MODULES[mod]),'--data',str(inputs/('distribution.csv' if mod=='descriptive-distribution' else 'clinical.csv')),*cfg[mod],*common,'--outdir',str(target)]
  if kind!='unlabeled':
   # Diagnostic's pre-M09 native label format is CSV; use the same on both versions.
   value=str(inputs/'labels.csv') if mod=='diagnostic-accuracy' else ';'.join(k+'='+v[0] for k,v in labels.items())
   cmd+=['--labels',value]
   if kind!='baseline':cmd+=['--var-meta',str(inputs/'var-meta.json')]
  env=os.environ.copy();env['MEDSTAT_PUBLICATION_PYTHON']=args.python;env['TMPDIR']=str(base);env['XDG_CACHE_HOME']=str(base/'cache')
  start=time.time()
  with (base/'run.log').open('wb') as log:
   try:result=subprocess.run(cmd,cwd=base,env=env,stdout=log,stderr=subprocess.STDOUT,timeout=1800);rc=result.returncode
   except subprocess.TimeoutExpired:rc='timeout'
  receipt={'module':mod,'case':kind,'returncode':rc,'seconds':round(time.time()-start,3),'command':cmd}
  gate=target/'qc/content_gate.json'
  if gate.exists():
   g=json.loads(gate.read_text());receipt['content_status']=g['status'];receipt['artifacts']=[{'path':a['path'],'status':a['publication_status'],'ft_rules':a['ft_rules']} for a in g['artifacts']]
  (base/'receipt.json').write_text(json.dumps(receipt,indent=2));print(mod,kind,rc,receipt.get('content_status'),flush=True)
  return receipt
 tasks=[(m,k) for m in selected for k in (['labeled','unlabeled','baseline'] if args.baseline_source else ['labeled','unlabeled'])]
 with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:receipts=list(pool.map(run,tasks))
 failures=[]
 for r in receipts:
  if r['returncode']!=0:failures.append(f"{r['module']}/{r['case']}: R did not complete")
  if r['case']=='unlabeled':
   if r.get('content_status')!='blocked' or not any('FT-T02' in a['ft_rules'] or 'FT-F02' in a['ft_rules'] for a in r.get('artifacts',[])):failures.append(f"{r['module']}: missing labels were not blocked")
  if r['case']=='labeled' and r.get('content_status')!='pass':failures.append(f"{r['module']}: labeled content did not pass")
 comparisons=[]
 if args.baseline_source:
  for mod in selected:
   old=out/mod/'baseline/artifacts';new=out/mod/'labeled/artifacts'
   for f in old.rglob('*.csv'):
    rel=f.relative_to(old);other=new/rel
    if 'qc' in rel.parts or rel.name.endswith(('_text_provenance.csv','_test_log.csv','_qc.csv')):continue
    if not other.is_file():failures.append(f'{mod}: missing existing source CSV {rel}');continue
    a=list(csv.DictReader(f.open()));b=list(csv.DictReader(other.open()))
    if len(a)!=len(b):failures.append(f'{mod}: changed row count {rel}');continue
    checked=0
    for i,(x,y) in enumerate(zip(a,b)):
     for key,value in x.items():
      try:float(value)
      except (ValueError,TypeError):continue
      checked+=1
      if y.get(key)!=value:failures.append(f'{mod}: changed numeric source cell {rel}:{i+1}:{key}')
    comparisons.append({'module':mod,'path':str(rel),'numeric_cells_exact':checked})
 summary={'scenario':args.scenario,'receipts':receipts,'numerical_comparisons':comparisons,'failures':failures,
   'boundary_decision':'20261016-0625Z',
   'full_M09_acceptance':not failures}
 (out/'summary.json').write_text(json.dumps(summary,indent=2));return 1 if failures else 0
if __name__=='__main__':raise SystemExit(main())
