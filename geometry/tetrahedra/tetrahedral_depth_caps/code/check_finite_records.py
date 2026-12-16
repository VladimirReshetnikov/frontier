#!/usr/bin/env python3
"""Read-only independent audit of an inherited tetrahedral finite proof.

This checks scalar arithmetic, full record integrity and coverage, and selected
fresh replays. It does NOT execute or replace all leaves of the inherited
finite proof. It imports no implementation from that proof package.

Usage:
  python3 check_finite_records.py --base inherited/reflected_contact_hulls \
      --replay-dir verification/fresh_finite --output verification/finite_audit.json
"""
import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import re

PRIMARY_HASH = '2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b'
PARAMS = ['327', '200', '16922', '8192', '16922']
PRIMARY_PATTERN = re.compile(
    r'PASS cases\[(\d+),(\d+)\) nodes=(\d+) good=(\d+) empty=(\d+) '
    r'binary=(\d+) ternary=(\d+) quaternary=(\d+) defectleaves=(\d+) '
    r'maxdepth=(\d+) seconds=([0-9.]+)')
FIELDS = ['first', 'end', 'nodes', 'good', 'empty', 'binary', 'ternary',
          'quaternary', 'defectleaves', 'maxdepth']
RECTS = [(635000,509546),(509546,635000),(596200,557285),
         (557285,596200),(557400,557400)]
HEADER = ('gapdepth 16922/8192 kappa=16922/16922 defect=468627/1000000\n'
          'theta 327/200 D 16922/8192 R<=35343/10000 Q=2^20 Cover' +
          ''.join(f' ({a},{b})/1000000' for a,b in RECTS) + '\n')


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def primary_record(path):
    text = path.read_text()
    assert text.startswith(HEADER), path
    assert not re.search(r'FAIL|NODECAP|Assertion|runtime error|Segmentation', text), path
    matches = list(PRIMARY_PATTERN.finditer(text))
    assert len(matches) == 1 and not text[matches[0].end():].strip(), path
    row = dict(zip(FIELDS, map(int, matches[0].groups()[:10])))
    row['seconds'] = matches[0].group(11)
    assert row['first']+1 == row['end']
    count = re.search(r'pattern (\d+) nodes=(\d+) total=(\d+) defectleaves=(\d+)', text)
    assert count and tuple(map(int,count.groups())) == (
        row['first'],row['nodes'],row['nodes'],row['defectleaves'])
    assert row['nodes'] == row['good']+row['empty']+row['binary']+row['ternary']+row['quaternary']
    assert row['nodes'] == 1+2*row['binary']+3*row['ternary']+4*row['quaternary']
    assert 0 <= row['defectleaves'] <= row['good'] and row['maxdepth'] < 90
    return row


def scalar_audit():
    theta, D = F(327,200), F(8461,4096)
    Q, H, S = 2**20, 10**6, 6*2**20
    R, Rhat, C = F(35343,10000), F(3705983,Q), F(468627,H)
    tau = Rhat**3/27
    ceil = lambda x: -(-x.numerator//x.denominator)
    assert R**3 >= 27*theta > (R-F(1,10000))**3
    assert Rhat == F(ceil(R*Q),Q)
    assert C == F(ceil((R-1-D)*H),H)
    assert tau > theta and C > R-1-D
    assert F(635000,H) == theta-1
    assert (1+F(557400,2*H))**2 >= theta
    cap_checks=[]
    for lower, cap, t in [(557400,557285,F(1,2)),(596200,509546,F(643,1000))]:
        exact=(theta/(1+t*F(lower,H))-1)/(1-t)
        assert F(cap,H) >= exact
        cap_checks.append({'lower':lower,'cap':cap,'weight':str(t),
                           'outward_margin':str(F(cap,H)-exact)})
    # All possible row-plane normal determinants, independently enumerated.
    normals=[]
    for j in range(3):
        for sign in (-1,1):
            v=[0,0,0];v[j]=sign;normals.append(v)
    for j in range(3):
        for k in range(3):
            if j != k:
                v=[0,0,0];v[j]=1;v[k]=-1;normals.append(v)
    det=lambda a,b,c: (a[0]*(b[1]*c[2]-b[2]*c[1])-
                       a[1]*(b[0]*c[2]-b[2]*c[0])+
                       a[2]*(b[0]*c[1]-b[1]*c[0]))
    ds=sorted({det((1,1,1),u,v) for u,v in combinations(normals,2)})
    assert ds==[-3,-2,-1,0,1,2,3]
    assert all(6%abs(d)==0 for d in ds if d)
    # Absolute-value envelopes, requiring the manual source invariants.
    assert 2<D<F(21,10) and 1+D<F(31,10) and 0<C<1 and Rhat<4
    corner=4*F(21,10)*3*1700
    defect=16*27*47
    correction=F(63,10)*6440
    assert corner+defect+correction==103716 <105000
    bounds={'principal_partial_sum':105000*H*Q*S**3,
            'row_defect_partial_sum':67*H*Q*S**2,
            'direct_defect_partial_sum':18*H*Q**2,
            'cramer_integer_operations':336*Q}
    assert bounds['principal_partial_sum']<2**125
    assert bounds['row_defect_partial_sum']<2**92
    assert bounds['direct_defect_partial_sum']<2**65
    assert bounds['cramer_integer_operations']<2**29
    # The evaluated but inactive support-budget endpoint still needs a bound.
    DN=GN=16922; DD=8192; RN=35343; RD=10000; DQ=DN*(Q//DD)
    endpoints=[]
    for u,v in [(DN,GN),(DN*RD,DD*(RN-RD))]:
        assert v>=u>0
        num=(3*u*u*RN*Q*H+u*(v-u)*(2*H+3*635000)*RD*Q+
             2*DQ*(v-u)*v*RD*H)
        den=3*u*v*RD*H
        assert num+den<2**115
        endpoints.append({'u':u,'v':v,'numerator_bound':num,'denominator':den})
    return {'theta0':str(theta),'D0':str(D),'R0':str(R),
            'Rhat0':str(Rhat),'tau0':str(tau),'C0':str(C),
            'cap_checks':cap_checks,'row_determinants':ds,
            'absolute_arithmetic_envelopes':bounds,'support_endpoints':endpoints}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--base',type=Path,required=True)
    ap.add_argument('--replay-dir',type=Path)
    ap.add_argument('--output',type=Path)
    ap.add_argument('--include-gmp',action='store_true',help='Require a completed optional GMP replay')
    args=ap.parse_args();base=args.base
    primary=base/'verification/primary'
    assert digest(base/'code/verify_contacts.cpp')==PRIMARY_HASH
    manifest=json.loads((primary/'run_manifest.json').read_text())
    assert manifest['source_sha256']==PRIMARY_HASH
    assert manifest['parameters']==PARAMS and manifest['status']=='PASS'
    assert manifest['ranges']==[[i,i+1] for i in range(125)]
    records=sorted(manifest['results'],key=lambda r:r['start'])
    assert len(records)==125
    counts=[]
    for i,rec in enumerate(records):
        assert (rec['start'],rec['end'],rec['returncode'])==(i,i+1,0)
        assert rec['log']==f'case_{i:03d}.log'
        path=primary/rec['log'];assert digest(path)==rec['sha256']
        row=primary_record(path);assert (row['first'],row['end'])==(i,i+1)
        counts.append(row)
    totals={k:sum(r[k] for r in counts) for k in FIELDS[2:9]}
    totals['maxdepth']=max(r['maxdepth'] for r in counts)
    assert totals['nodes']==17679990
    assert totals['nodes']==125+2*totals['binary']+3*totals['ternary']+4*totals['quaternary']
    fresh=[]
    if args.replay_dir:
        for name,i,engine in [('case124_native.log',124,'primary native'),
                               ('case109_ubsan.log',109,'primary UBSan')]:
            path=args.replay_dir/name;row=primary_record(path)
            assert all(row[k]==counts[i][k] for k in FIELDS)
            fresh.append({'file':name,'engine':engine,'case':i,'sha256':digest(path),
                          'all_counters_match':True,'counts':row})
        if args.include_gmp:
            path=args.replay_dir/'case124_independent_gmp.log'
            current=path.read_text()
            reference=(base/'verification/independent/case124_gmp.log').read_text()
            assert current.split(' seconds=')[0]==reference.split(' seconds=')[0]
            assert 'Arithmetic: GMP arbitrary precision' in current
            assert 'PARTIAL INDEPENDENT PASS range=[124,125)' in current
            assert not re.search(r'FAIL|UNRESOLVED|runtime error',current)
            fresh.append({'file':path.name,'engine':'independent GMP','case':124,
                          'sha256':digest(path),'all_counters_match':True})
    result={'status':'PASS','scope':'Exact read-only scalar, record, and selected-replay audit; not a new full traversal.',
            'primary_source_sha256':PRIMARY_HASH,'parameters':PARAMS,
            'covered_inherited_cases':125,'unresolved_inherited_cases':0,
            'inherited_totals':totals,'scalars':scalar_audit(),'fresh_replays':fresh}
    text=json.dumps(result,indent=2)+'\n'
    if args.output:args.output.write_text(text)
    print(text,end='')

if __name__=='__main__':main()
