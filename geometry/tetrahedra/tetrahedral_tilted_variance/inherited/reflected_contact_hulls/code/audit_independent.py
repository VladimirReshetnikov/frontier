#!/usr/bin/env python3
"""Audit selected native/GMP replays and the analytic-startup-only source edit."""
from pathlib import Path
from fractions import Fraction as F
import argparse,hashlib,json,re

ROOT=Path(__file__).resolve().parent.parent
INHERITED_HASH='4077172311cd4370488be86c8b846ad99000bdbdcce850b29ed0f86668699016'
CASE=re.compile(r'^case=(\d+) nodes=(\d+) proof=(\d+) empty=(\d+) depth_splits=(\d+) '
 r'bin_splits=(\d+) chambers=(\d+) defect=(\d+) maxdepth=(\d+)$',re.M)
PASS=re.compile(r'^PARTIAL INDEPENDENT PASS range=\[(\d+),(\d+)\) nodes=(\d+) proof=(\d+) '
 r'empty=(\d+) depth_splits=(\d+) bin_splits=(\d+) chambers=(\d+) defect=(\d+) '
 r'maxdepth=(\d+) seconds=([0-9.]+)$',re.M)
NAMES=['case','nodes','proof','empty','depth_splits','bin_splits','chambers','defect','maxdepth']

def main():
 ap=argparse.ArgumentParser(description=__doc__)
 ap.add_argument('--native-only',action='store_true',help='Audit the two completed native cases without asserting a GMP replay.')
 args=ap.parse_args()
 src=ROOT/'code'/'verify_independent.cpp'; data=src.read_bytes();text=data.decode()
 inherited=text.replace('Big(tn)*2500>Big(4107)*td','Big(tn)*50>Big(83)*td')
 inherited=inherited.replace('// Capped-contact support gap: e=en/dd, d=e-2e^2/11.\n // Compatibility report, Uniform support-contact slack; common-shift proof.\n // Only this analytic startup check differs from the inherited finite engine.',
  '// Rational contact-variance gap: e=en/dd, d=e-3e^2/20.')
 inherited=inherited.replace('const Big den=Big(11)*dd*dd;','const Big den=Big(20)*dd*dd;')
 inherited=inherited.replace('const Big diag=Big(11)*en*dd-Big(2)*en*en;','const Big diag=Big(20)*en*dd-Big(3)*en*en;')
 inherited=inherited.replace('const Big h=Big(2)*en*en;','const Big h=Big(3)*en*en;')
 assert hashlib.sha256(inherited.encode()).hexdigest()==INHERITED_HASH
 # Inherited native proof bound applies at td=200,q=2^19,D<=2.07.
 q=2**19;S=6*q
 envelope=42372*10**6*200*q*S**3
 assert envelope<2**127
 assert 616*19*F(207,100)+32*27*21<42372
 # The revised startup denominator is smaller than the old audit's bound.
 den=11*8192**2;en=538;diag=11*en*8192-2*en*en;h=2*en*en
 ss=3*den+h
 raw_terms=[3*den**3,diag*ss*ss,3*diag*diag*ss,3*diag**3]
 startup_envelope=2*200*sum(raw_terms)+3*327*den**3
 assert startup_envelope<2**108
 a_num=raw_terms[0]-raw_terms[1]+raw_terms[2]-raw_terms[3]
 assert 2*a_num*200>=3*327*den**3
 logs=ROOT/'verification'/'independent';results=[]
 selected=[(42,'native'),(124,'native')]
 if not args.native_only:selected.append((124,'gmp'))
 for case,mode in selected:
  p=logs/f'case{case:03}_{mode}.log';b=p.read_bytes();t=b.decode()
  assert t.startswith('INDEPENDENT theta=327/200 D=16922/8192 gapD=16922/8192 R=35343/10000 Q=2^19\n')
  assert 'Arithmetic: '+('GMP arbitrary precision' if mode=='gmp' else 'signed 128-bit integers') in t
  assert not any(s in t for s in ['FAIL','UNRESOLVED','Assertion'])
  c=list(CASE.finditer(t));ps=list(PASS.finditer(t));assert len(c)==len(ps)==1
  row=dict(zip(NAMES,map(int,c[0].groups())));assert row['case']==case
  assert row['nodes']==1+2*row['depth_splits']+4*row['bin_splits']+3*row['chambers']
  assert row['nodes']==sum(row[k] for k in ['proof','empty','depth_splits','bin_splits','chambers'])
  pvalues=ps[0].groups();assert tuple(map(int,pvalues[:2]))==(case,case+1)
  assert list(map(int,pvalues[2:10]))==[row[k] for k in NAMES[1:]]
  assert t[ps[0].end():].strip()==''
  row.update(mode=mode,file=p.name,sha256=hashlib.sha256(b).hexdigest(),seconds=float(pvalues[10]))
  results.append(row)
 if not args.native_only:
  for k in NAMES:assert results[1][k]==results[2][k]
 output={'status':'SELECTED INDEPENDENT PASS','cases':results,
   'source_sha256':hashlib.sha256(data).hexdigest(),'inherited_source_sha256':INHERITED_HASH,
   'startup_only_edit_verified':True,'native_envelope':envelope,
   'startup_arithmetic_envelope':startup_envelope,
   'gmp_completed':not args.native_only,
   'scope':('Native cases 42 and 124. No completed GMP run is claimed.' if args.native_only
    else 'Native cases 42 and 124; GMP case 124.')+' These are selected-case cross-checks, not full coverage.'}
 (logs/'summary.json').write_text(json.dumps(output,indent=2)+'\n')
 print(json.dumps(output,indent=2))

if __name__=='__main__':main()
