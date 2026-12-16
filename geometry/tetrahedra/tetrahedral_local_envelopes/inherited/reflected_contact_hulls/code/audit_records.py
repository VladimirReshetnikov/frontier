#!/usr/bin/env python3
"""Validate all 125 completed exact primary runs, hashes and tree accounting.

This is a record audit, not a replacement for running the C++ proof engine.
Every root must have a successful, complete, correctly parameterized log.
"""
from pathlib import Path
import argparse,hashlib,json,re

ROOT=Path(__file__).resolve().parent.parent
PARAMETERS=['327','200','16922','8192','16922']
HEADER=(
 'gapdepth 16922/8192 kappa=16922/16922 defect=468627/1000000\n'
 'theta 327/200 D 16922/8192 R<=35343/10000 Q=2^20 Cover'
 ' (635000,509546)/1000000 (509546,635000)/1000000'
 ' (596200,557285)/1000000 (557285,596200)/1000000'
 ' (557400,557400)/1000000\n')
CASE=re.compile(r'^pattern (\d+) nodes=(\d+) total=(\d+) defectleaves=(\d+)$',re.M)
PASS=re.compile(r'^PASS cases\[(\d+),(\d+)\) nodes=(\d+) good=(\d+) empty=(\d+) '
 r'binary=(\d+) ternary=(\d+) quaternary=(\d+) defectleaves=(\d+) '
 r'maxdepth=(\d+) seconds=([0-9.]+)$',re.M)
NAMES=['start','end','nodes','good','empty','binary','ternary','quaternary','defectleaves','maxdepth']

def main():
 ap=argparse.ArgumentParser(description=__doc__)
 ap.add_argument('directory',nargs='?',type=Path,default=ROOT/'verification'/'primary')
 args=ap.parse_args(); logs=args.directory.resolve()
 manifest=json.loads((logs/'run_manifest.json').read_text())
 source_hash=hashlib.sha256((ROOT/'code'/'verify_contacts.cpp').read_bytes()).hexdigest()
 assert manifest['source_sha256']==source_hash=='2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b'
 assert manifest['parameters']==PARAMETERS and manifest['status']=='PASS'
 assert manifest['ranges']==[[i,i+1] for i in range(125)]
 records=sorted(manifest['results'],key=lambda r:r['start'])
 assert len(records)==125
 rows=[]
 for i,rec in enumerate(records):
  assert (rec['start'],rec['end'],rec['returncode'])==(i,i+1,0)
  assert rec['log']==f'case_{i:03}.log'
  path=logs/rec['log']; data=path.read_bytes();t=data.decode()
  digest=hashlib.sha256(data).hexdigest();assert digest==rec['sha256']
  assert t.startswith(HEADER)
  assert not any(s in t for s in ['FAIL','NODECAP','Assertion','Segmentation','UNRESOLVED'])
  cases=list(CASE.finditer(t));passes=list(PASS.finditer(t))
  assert len(cases)==len(passes)==1
  case,node_count,cumulative,defect_count=map(int,cases[0].groups())
  assert case==i and node_count==cumulative>0
  p=passes[0]; values=p.groups()
  row=dict(zip(NAMES,map(int,values[:10])))
  assert (row['start'],row['end'])==(i,i+1)
  assert t[p.end():].strip()==''
  assert row['nodes']==node_count and row['defectleaves']==defect_count
  assert row['nodes']==sum(row[k] for k in ['good','empty','binary','ternary','quaternary'])
  assert row['nodes']==1+2*row['binary']+3*row['ternary']+4*row['quaternary']
  assert 0<=row['defectleaves']<=row['good'] and row['maxdepth']<90
  row.update(seconds=float(values[10]),file=path.name,sha256=digest)
  rows.append(row)
 totals={k:sum(row[k] for row in rows) for k in NAMES[2:9]}
 totals['maxdepth']=max(row['maxdepth'] for row in rows)
 assert totals['nodes']==125+2*totals['binary']+3*totals['ternary']+4*totals['quaternary']
 assert totals['nodes']==sum(totals[k] for k in ['good','empty','binary','ternary','quaternary'])
 output={'status':'COMPLETE PRIMARY PASS','case_count':125,'covered_cases':[0,124],
  'unresolved_cases':0,'source_sha256':source_hash,'parameters':PARAMETERS,
  'totals':totals,'cases':rows,'wall_seconds':manifest['seconds'],
  'scope':'Fresh exhaustive exact verification at theta=327/200; not proof-assistant formalization.'}
 (logs/'summary.json').write_text(json.dumps(output,indent=2)+'\n')
 print('COMPLETE PRIMARY PASS: all 125 cases; zero unresolved leaves.')
 print(json.dumps(totals,indent=2))

if __name__=='__main__':main()
