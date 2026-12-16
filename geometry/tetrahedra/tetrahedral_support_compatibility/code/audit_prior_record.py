#!/usr/bin/env python3
"""Check identity/coverage of the old supplied certificate used in the transfer.

These records were supplied in the attachment. This script does not claim
that the old full computation was executed anew during the present work.
"""
from pathlib import Path
import hashlib,json,re
ROOT=Path(__file__).resolve().parents[1]
prior=ROOT/'prior_certificate'
summary=json.loads((prior/'verification_162_summary.json').read_text())
source=prior/'verify_162.cpp'
assert hashlib.sha256(source.read_bytes()).hexdigest()==summary['frozen_source_sha256']
cases=[]
for p in summary['parts']:
    file=prior/p['log'];raw=file.read_bytes();text=raw.decode()
    assert hashlib.sha256(raw).hexdigest()==p['log_sha256']
    ids=[int(n) for n in re.findall(r'^pattern (\d+) nodes=',text,re.M)]
    assert ids==list(range(p['begin'],p['end']))
    assert f"PASS cases[{p['begin']},{p['end']})" in text
    assert p['nodes']==p['good']+p['empty']+p['binary']+p['ternary']
    assert p['nodes']==p['end']-p['begin']+2*p['binary']+3*p['ternary']
    cases+=ids
assert cases==list(range(125))
out={'status':'PASS: supplied old certificate source/log identity and coverage',
     'scope':'Original supplied records; not a new execution of the old theorem',
     'threshold':'81/50','source_sha256':summary['frozen_source_sha256'],
     'cases':125,'nodes':summary['totals']['nodes']}
(ROOT/'verification/prior_record_checked.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
