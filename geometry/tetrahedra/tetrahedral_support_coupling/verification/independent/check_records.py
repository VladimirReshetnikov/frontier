#!/usr/bin/env python3
"""Check selected-case independent/GMP coverage and tree accounting.

An incomplete log is rejected. This checks execution records, not proof
predicates; rerunning the C++ checker reproduces those exact decisions.
"""
from pathlib import Path
import hashlib,json,re,sys
ROOT=Path(__file__).resolve().parent
CASE=re.compile(r'^case=(\d+) nodes=(\d+) proof=(\d+) empty=(\d+) depth_splits=(\d+) bin_splits=(\d+) chambers=(\d+) defect=(\d+) maxdepth=(\d+)$',re.M)
PASS=re.compile(r'^PARTIAL INDEPENDENT PASS range=\[(\d+),(\d+)\) nodes=(\d+) proof=(\d+) empty=(\d+) depth_splits=(\d+) bin_splits=(\d+) chambers=(\d+) defect=(\d+) maxdepth=(\d+) seconds=([0-9.]+)$',re.M)
FIELDS=['case','nodes','proof','empty','depth_splits','bin_splits','chambers','defect','maxdepth']

def read(name,code,arithmetic):
    path=ROOT/name;data=path.read_text()
    assert data.startswith('INDEPENDENT theta=163/100 D=16929/8192 gapD=16929/8192 R=35307/10000 Q=2^19\n')
    assert 'Arithmetic: '+arithmetic+'\n' in data
    cases=list(CASE.finditer(data));passes=list(PASS.finditer(data))
    assert len(cases)==len(passes)==1,(name,'incomplete or duplicate record')
    case=dict(zip(FIELDS,map(int,cases[0].groups())))
    assert case['case']==code
    assert case['nodes']==1+2*case['depth_splits']+4*case['bin_splits']+3*case['chambers']
    assert case['nodes']==case['proof']+case['empty']+case['depth_splits']+case['bin_splits']+case['chambers']
    assert 0<=case['defect']<=case['proof']
    groups=passes[0].groups();assert (int(groups[0]),int(groups[1]))==(code,code+1)
    assert list(map(int,groups[2:10]))==[case[k] for k in FIELDS[1:]]
    assert data[passes[0].end():].strip()==''
    return {'file':name,'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
            **case,'seconds':float(groups[10])}

def main():
    assert sys.argv[1:] in ([],['--native-only'])
    native_only=sys.argv[1:]==['--native-only']
    q=2**19
    arithmetic_bound=42372*10**6*200*q*(6*q)**3
    assert arithmetic_bound<2**127
    a=read('fast_case42_native.log',42,'signed 128-bit integers')
    b=read('fast_case124_native.log',124,'signed 128-bit integers')
    c=None if native_only else read('fast_case124_gmp.log',124,'GMP arbitrary precision')
    old_a=read('final_case42_native.log',42,'signed 128-bit integers')
    old_b=read('final_case124_native.log',124,'signed 128-bit integers')
    if c is not None:assert all(b[k]==c[k] for k in FIELDS)
    assert all(a[k]==old_a[k] and b[k]==old_b[k] for k in FIELDS)
    source=ROOT/'verify_budget_independent_fast.cpp'
    previous_source=ROOT/'verify_budget_independent.cpp'
    out={'status':('selected native records passed; no completed GMP run claimed' if native_only
                   else 'all selected native and GMP records passed'),
         'full_independent_domain':False,'selected_cases':[42,124],
         'arbitrary_precision_cases':[] if native_only else [124],
         'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
         'previous_source_sha256':hashlib.sha256(previous_source.read_bytes()).hexdigest(),
         'native_records':[a,b],'gmp_records':[] if native_only else [c],
         'previous_native_records':[old_a,old_b],
         'optimized_native_matches_previous':True,
         'native_total_nodes':a['nodes']+b['nodes'],
         'signed128_absolute_bound':arithmetic_bound,
         'gmp_matches_native_case124':None if native_only else True,
         'scope':'Selected cases only; full universal finite certificate is the separate primary forest.'}
    output='selected_native_summary.json' if native_only else 'selected_verification_summary.json'
    (ROOT/output).write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))

if __name__=='__main__':main()
