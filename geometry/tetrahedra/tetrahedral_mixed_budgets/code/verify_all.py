#!/usr/bin/env python3
"""Replay exact analytic/scalar checks and audit the completed finite records.

Python's standard library suffices. This short replay does not start a new
native finite traversal. To repeat that traversal, use finite/run_finite.py
with the complete parameter tuple documented in README.md.
"""
from pathlib import Path
from fractions import Fraction
import hashlib,json,subprocess,sys,time

ROOT=Path(__file__).resolve().parent.parent
OUT=ROOT/'verification'/'replay'


def require(condition,message):
    if not condition:raise RuntimeError(message)


def main():
    require(__debug__,'Run without Python -O: primary proof assertions must remain enabled.')
    OUT.mkdir(parents=True,exist_ok=True)
    cfg=json.loads((ROOT/'code'/'parameters.json').read_text())
    require(cfg['global']['theta']=='82121/50000','Unexpected target')
    require(Fraction(cfg['global']['e'])+2==Fraction(12929,6250),'Wrong depth authorization')
    require(Fraction(cfg['global']['finite_theta'])==Fraction(821,500),'Wrong finite threshold')
    require(Fraction(cfg['global']['finite_depth'])==Fraction(4235,2048),'Wrong retained depth')
    steps=[
        ('analytic_primary',['code/verify_piecewise.py','--params','code/parameters.json','--output','verification/replay/analytic']),
        ('analytic_independent',['code/audit_piecewise.py','--params','code/parameters.json','--certificates','verification/replay/analytic','--output','verification/replay/analytic_independent.json']),
        ('transfer_primary',['code/verify_refined_transfer.py','--theta','82121/50000','--gamma','12929/6250','--output','verification/replay/transfer_primary.json']),
        ('transfer_independent',['code/verify_transfer_independent.py','--output','verification/replay/transfer_independent.json']),
        ('native_arithmetic',['finite/audit_finite_parameters.py','821','500','16940','8192','--source','finite/verify_contacts.cpp','--output','verification/replay/native_arithmetic.json']),
        ('native_arithmetic_independent',['finite/audit_fixed_native_ranges.py','--source','finite/verify_contacts.cpp','--output','verification/replay/native_arithmetic_independent.json']),
        ('complete_finite_records',['finite/audit_records.py','finite/records','--source','finite/verify_contacts.cpp','--parameters','821','500','16940','8192','16940','--output','verification/replay/finite_records.json']),
    ]
    receipt={'status':'RUNNING','scope':'Exact analytic and scalar replay, two arithmetic audits, and complete new finite record audit; no new native traversal.','steps':[]}
    for name,args in steps:
        began=time.monotonic();log=OUT/(name+'.log')
        with log.open('w') as stream:
            completed=subprocess.run([sys.executable,*args],cwd=ROOT,stdout=stream,stderr=subprocess.STDOUT)
        entry={'name':name,'returncode':completed.returncode,'seconds':time.monotonic()-began,'log':log.name,'log_sha256':hashlib.sha256(log.read_bytes()).hexdigest()}
        receipt['steps'].append(entry)
        if completed.returncode:
            receipt['status']='FAIL';(OUT/'summary.json').write_text(json.dumps(receipt,indent=2)+'\n')
            raise RuntimeError(f'{name} failed; inspect {log}')
        print(f'PASS {name} ({entry["seconds"]:.2f} seconds)',flush=True)
    analytic=json.loads((OUT/'analytic'/'summary.json').read_text())
    audit=json.loads((OUT/'analytic_independent.json').read_text())
    primary=json.loads((OUT/'transfer_primary.json').read_text())
    independent=json.loads((OUT/'transfer_independent.json').read_text())
    native=json.loads((OUT/'finite_records.json').read_text())
    require(analytic['parameter_sha256']==audit['parameter_sha256'],'Analytic parameter hashes disagree')
    require(analytic['minimum_vertex_margin']==audit['minimum_vertex_margin'],'Analytic margins disagree')
    require(primary['upper_cubed']==independent['upper_cubed']=='36450000/82121','Endpoint cubes disagree')
    require(native['all_125_roots_verified'] and native['unresolved_cases']==0,'Incomplete finite forest')
    require(native['finite_alternative']['theta']==cfg['global']['finite_theta'],'Finite target mismatch')
    require(native['finite_alternative']['D']==cfg['global']['finite_depth'],'Finite depth mismatch')
    receipt.update(status='PASS',analytic_profile_count=analytic['bin_count'],analytic_grid_vertices=analytic['grid_vertices'],finite_totals=native['totals'],upper_cubed=primary['upper_cubed'],upper_decimal=independent['upper_decimal'])
    (OUT/'summary.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print('PASS complete packaged replay',flush=True)

if __name__=='__main__':main()
