#!/usr/bin/env python3
"""Replay count-fix regressions from retained synthetic/public module smokes.

No GitHub/network writes, source mutations or package installs. The caller
supplies both frozen source trees, an R runtime, and captured smoke fixtures.
See COUNT-METADATA-FIX-ACCEPTANCE-20261016.md for capture/replay commands.
"""
from pathlib import Path
import argparse, concurrent.futures, csv, json, os, re, subprocess, time

parser=argparse.ArgumentParser()
parser.add_argument('--before-root', type=Path, required=True)
parser.add_argument('--after-root', type=Path, required=True)
parser.add_argument('--rscript', type=Path, required=True)
parser.add_argument('--captured-root', type=Path, required=True)
parser.add_argument('--outdir', type=Path, required=True)
parser.add_argument('--only', action='append', default=[])
parser.add_argument('--prepare-only', action='store_true')
opt=parser.parse_args()
old=opt.before_root.resolve();new=opt.after_root.resolve();rscript=opt.rscript.resolve()
root=opt.outdir.resolve();root.mkdir(parents=True,exist_ok=True)
cases=[('hce_counts','hierarchical-endpoints','outA'),('hce_wins','hierarchical-endpoints','outB1'),('hce_door','hierarchical-endpoints','outDOOR'),('hce_days_free','hierarchical-endpoints','outDAFX'),('long_continuous','longitudinal-change','cohort_c'),('long_random_slope','longitudinal-change','k2_slope')]
records=[]
for name,mod,out_name in cases:
 cap=opt.captured_root.resolve()/mod/'captured'
 matches=[]
 for path in (cap/'commands').glob('*.json'):
  d=json.loads(path.read_text());a=d['argv']
  if '--args' not in a:continue
  args=a[a.index('--args')+1:]
  if '--outdir' in args and Path(args[args.index('--outdir')+1]).name==out_name:
   matches.append((a,args))
 if len(matches)!=1:raise ValueError(f'{name}: expected exactly one source command, got {len(matches)}')
 a,args=matches[0]
 def resolve(s):
  m=re.search(r'/Rtmp[^/]+/(.+)',s)
  return str(cap/m[1]) if m else s
 args=[resolve(s) for s in args]
 script=Path(next(s[7:] for s in a if s.startswith('--file='))).name
 records.append({'name':name,'module':mod,'script':script,'args':args})
r=dict(records[4]);r['name']='long_default_seed103';r['args']=r['args'].copy()+['--seed','103'];records.append(r)
r=dict(records[4]);r['name']='long_missing_subject';r['args']=r['args'].copy()
src=Path(r['args'][r['args'].index('--data')+1])
with src.open(newline='') as stream:rows=list(csv.DictReader(stream))
fields=list(rows[0]);ids=list(dict.fromkeys(x['id'] for x in rows));partial=False
for row in rows:
 if row['id']==ids[-1]:row['y']='NA'
 elif row['id']==ids[-2] and not partial:row['y']='NA';partial=True
f=root/'synthetic_cohort_missing.csv'
with f.open('w',newline='') as stream:
 w=csv.DictWriter(stream,fieldnames=fields);w.writeheader();w.writerows(rows)
r['args'][r['args'].index('--data')+1]=str(f);records.append(r)
records[5]['expected_returncode']=1;records[5]['expected_error']='MS_INVALID_RANDOM_EFFECTS'
r=dict(records[4]);r['name']='long_random_slope_valid';r['args']=r['args'].copy()+['--random-effects','intercept_slope'];records.append(r)
(root/'cases.json').write_text(json.dumps(records,indent=2))
if opt.prepare_only:raise SystemExit(0)
selected=[r for r in records if not opt.only or r['name'] in opt.only]
if not selected:raise ValueError('no selected replay cases')
def run(record):
 receipt=[]
 for version,suite in [('before',old),('after',new)]:
  out=root/record['name']/version;out.mkdir(parents=True,exist_ok=True);cwd=out/'cwd';cwd.mkdir(exist_ok=True);args=record['args'].copy();args[args.index('--outdir')+1]=str(out/'artifacts')
  cmd=[str(rscript),str(suite/'skills'/record['module']/'scripts'/record['script'])]+args
  env=dict(os.environ);env.pop('R_PROFILE_USER',None);env.pop('MEDSTAT_CAPTURE_PID',None);t=time.time()
  with (out/'run.log').open('wb') as log:p=subprocess.run(cmd,cwd=cwd,env=env,stdout=log,stderr=subprocess.STDOUT,timeout=900)
  row={'returncode':p.returncode,'command':cmd,'seconds':time.time()-t,'cwd':str(cwd)};(out/'receipt.json').write_text(json.dumps(row,indent=2));receipt.append(row);print(record['name'],version,p.returncode,flush=True)
 return record['name'],receipt
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:fresh=dict(pool.map(run,selected))
result=json.loads((root/'receipts.json').read_text()) if (root/'receipts.json').exists() else {}
result.update(fresh);(root/'receipts.json').write_text(json.dumps(result,indent=2))
expected={r['name']:r.get('expected_returncode',0) for r in records}
raise SystemExit(any(r['returncode']!=expected[name] for name,rs in result.items() for r in rs))
