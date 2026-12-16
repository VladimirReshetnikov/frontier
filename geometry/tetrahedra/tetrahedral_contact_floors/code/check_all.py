#!/usr/bin/env python3
"""Exact analytic replay and complete audits of the supplied finite premise.

This does not repeat the native finite traversal. Use finite/code/run_finite.py
for a new exhaustive computation. All acceptance checks require assertions.
"""
from pathlib import Path
from fractions import Fraction as F
import argparse,hashlib,json,subprocess,sys,time

if not __debug__:
    raise SystemExit('Run without -O: assertions are mathematical acceptance checks.')

from second_depth import verify as geometry_primary
from check_second_depth_independent import verify as geometry_independent
from branch_analytic import verify as analytic_primary
from branch_analytic_independent import verify as analytic_independent
from scalar_transfer import verify as scalar_primary
from scalar_independent import verify as scalar_independent
from audit_final_interfaces import verify as interface_independent
from verify_late_comparison import verify as late_comparison

ROOT=Path(__file__).resolve().parents[1]


def read(path):
    return json.loads(path.read_text())


def external_check(name,args,output_dir,expected_status='PASS'):
    target=output_dir/(name+'.json')
    result=subprocess.run([sys.executable,*args,'--output',str(target)],
                          cwd=ROOT,capture_output=True,text=True)
    (output_dir/(name+'.log')).write_text(result.stdout+result.stderr)
    if result.returncode:
        raise RuntimeError(name+' failed:\n'+result.stdout+result.stderr)
    report=read(target)
    assert report['status']==expected_status,name
    print('PASS: '+name,flush=True)
    return report


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=ROOT/'verification/check_all_completed.json')
    args=parser.parse_args()
    started=time.monotonic()
    geometry=read(ROOT/'verification/contact_certificate.json')
    analytic=read(ROOT/'verification/analytic_certificate.json')
    gp=geometry_primary(geometry);gi=geometry_independent(geometry)
    assert gp['bands']==gi['bands']==29
    assert gp['branches']==gi['branches']==51
    assert gp['distinct_duals']==gi['distinct_duals']==94
    assert F(gi['minimum_branch_dual_margin'])>F(3,10**7)
    for cell in geometry['cells']:
        for branch in cell['branches']:
            for name in ['common','special0','special1']:
                if name in branch:
                    assert F(branch[name]['monotonicity'])>F(16,25)
    print('PASS: 29 closed depth bands, 51 cases, 94 exact convex duals; independent geometry agrees.',flush=True)
    ap=analytic_primary(analytic,geometry)
    ai=analytic_independent(analytic,geometry)
    assert ap['branches']==ai['branches']==51
    assert ap['vertices']==ai['vertices']==816
    assert ap['envelope_cells']==ai['envelope_cells']==318
    assert ap['pair_cells']==ai['pair_cells']==373
    assert F(ap['minimum_vertex_margin'])==F(ai['minimum_vertex_margin'])>F(1,600)
    assert ai['unique_envelopes']==ai['unique_pairs']==32
    print('PASS: all polynomial envelopes, independent interpolation and 816 complete row-product vertices.',flush=True)
    sp=scalar_primary(geometry['e'],geometry['theta'])
    si=scalar_independent(geometry['e'],geometry['theta'])
    assert sp['margins']==si['margins']
    assert sp['certified_endpoint_interval']==si['certified_endpoint_interval']
    for name,value in si['parameters'].items():
        assert F(value)==F(sp['parameters'][name]),name
    assert F(geometry['theta'])==F(8139434,4959375)
    assert F(geometry['e'])==F(69,1000)
    assert F(geometry['beta'])==F(13,5)
    late=late_comparison(sp['parameters'])
    assert late['status']=='PASS'
    print('PASS: exact improvement over the late cubic attachment and its identical finite inventory.',flush=True)
    print('PASS: independently derived scalar transfer, endpoint equality strictness and exact decimal enclosure.',flush=True)
    logs=ROOT/'verification/finite_replay'
    logs.mkdir(exist_ok=True)
    arithmetic=external_check('arithmetic',[
        'finite/code/audit_finite_parameters.py','41','25','16928','8192',
        '--source','finite/code/verify_contacts.cpp'],logs)
    records=external_check('records',[
        'finite/code/audit_records.py','finite/verification/primary',
        '--source','finite/code/verify_contacts.cpp'],logs)
    recheck=external_check('independent_recheck',[
        'finite/code/recheck_finite_1640.py','--source','finite/code/verify_contacts.cpp',
        '--records','finite/verification/primary'],logs,
        expected_status='EXACT CONSTANTS AND NATIVE ARITHMETIC PASS')
    assert recheck['full_execution']['status']=='INHERITED COMPLETE PRIMARY RECORDS PASS'
    assert recheck['full_execution']['case_count']==125
    assert recheck['full_execution']['unresolved_cases']==0
    result=subprocess.run([sys.executable,'code/audit_finite_source_independent.py'],
                          cwd=ROOT,capture_output=True,text=True)
    (logs/'source_independent.log').write_text(result.stdout+result.stderr)
    assert result.returncode==0,result.stdout+result.stderr
    source_independent=read(ROOT/'verification/finite_source_independent.json')
    assert source_independent['status']=='PASS'
    expected_hash='5c93ff1ff9ad3c61b880094deb7a4962cedebe095cc0f48893b65809935d430c'
    for report in [arithmetic,records,recheck,source_independent]:
        assert report['source_sha256']==expected_hash
    for name in ['theta0','D0','R0','Rhat0','tau0','C0']:
        assert F(source_independent['thresholds'][name])==F(sp['parameters'][name]),name
    assert records['all_125_roots_verified'] and records['unresolved_cases']==0
    assert records['totals']['nodes']==19699686 and records['totals']['maxdepth']==35
    interfaces=interface_independent(geometry,analytic,sp,records)
    assert interfaces['status']=='PASS'
    print('PASS: complete 125-root supplied finite records, source identities and native integer ranges.',flush=True)
    report={
        'status':'PASS',
        'scope':'Complete new exact analytic replay with independent reconstruction, scalar checks, and complete supplied finite-record/source/arithmetic audits. No new full native finite traversal.',
        'geometry_primary':gp,'geometry_independent':gi,
        'analytic_primary':ap,'analytic_independent':ai,
        'scalar_primary':sp,'scalar_independent':si,
        'independent_interfaces':interfaces,
        'latest_input_comparison':late,
        'finite_totals':records['totals'],
        'finite_source_sha256':expected_hash,
        'finite_scope':records['scope'],
        'certificate_sha256':{name:hashlib.sha256((ROOT/'verification'/name).read_bytes()).hexdigest()
                              for name in ['contact_certificate.json','analytic_certificate.json']},
        'elapsed_seconds':time.monotonic()-started,
    }
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:report[k] for k in ['status','scope','elapsed_seconds']},indent=2))


if __name__=='__main__':
    main()
