#!/usr/bin/env python3
"""Recheck all analytic certificates, scalar transfer, and supplied finite records.

Uses Python's standard library. This does not rerun the full native finite
traversal. See finite/README.md for that separate, more expensive operation.
"""
from pathlib import Path
import hashlib
import json
import subprocess
import sys
import time

BASE=Path(__file__).resolve().parent
REPLAY=BASE/'verification/replay'
REPLAY.mkdir(exist_ok=True)
expected='767d09feaa6db3ed13e7b0b486e247b07a95a225c91ffaf7ef2b834c38e7e44c'
assert hashlib.sha256((BASE/'data/profiles.json').read_bytes()).hexdigest()==expected
jobs=[
 ('analytic_primary',BASE,['code/verify_profiles.py','data/profiles.json','--output',str(REPLAY/'analytic_primary.json')]),
 ('analytic_independent',BASE,['code/audit_profiles.py','data/profiles.json','--output',str(REPLAY/'analytic_independent.json')]),
 ('transfer_primary',BASE,['code/check_transfer.py','--output',str(REPLAY/'transfer_primary.json')]),
 ('transfer_independent',BASE,['code/audit_transfer_independent.py']),
 ('finite_source_independent',BASE,['code/audit_finite_source_independent.py']),
 ('finite_arithmetic',BASE/'finite',['code/audit_finite_parameters.py','41','25','16928','8192','--source','code/verify_contacts.cpp','--output',str(REPLAY/'finite_arithmetic.json')]),
 ('finite_records',BASE/'finite',['code/audit_records.py','verification/primary','--source','code/verify_contacts.cpp','--output',str(REPLAY/'finite_records.json')]),
 ('finite_recheck',BASE/'finite',['code/recheck_finite_1640.py','--source','code/verify_contacts.cpp','--records','verification/primary','--output',str(REPLAY/'finite_recheck.json')]),
]
results=[]
for name,cwd,args in jobs:
 start=time.monotonic()
 result=subprocess.run([sys.executable,*args],cwd=cwd,capture_output=True,text=True)
 (REPLAY/(name+'.log')).write_text(result.stdout+result.stderr)
 record={'check':name,'returncode':result.returncode,'elapsed_seconds':round(time.monotonic()-start,3)}
 results.append(record)
 print(name+(': PASS' if result.returncode==0 else ': FAIL'),flush=True)
 if result.returncode:
  print(result.stdout+result.stderr,file=sys.stderr)
  break
status='PASS' if len(results)==len(jobs) and all(r['returncode']==0 for r in results) else 'FAIL'
receipt={'status':status,'scope':'Complete exact analytic and scalar replay, finite source arithmetic and full supplied-record audits. The native finite search is inherited and is not rerun by this driver.','certificate_sha256':expected,'checks':results}
(REPLAY/'aggregate.json').write_text(json.dumps(receipt,indent=2)+'\n')
print(status+': '+receipt['scope'])
raise SystemExit(0 if status=='PASS' else 1)
