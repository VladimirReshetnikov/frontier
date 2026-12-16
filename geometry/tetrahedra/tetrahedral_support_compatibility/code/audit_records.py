#!/usr/bin/env python3
"""Check exact constants, frozen source identity, and a complete 125-case record.

This audit does not replace running the C++ verifier. Its role is to check
parameter arithmetic and recorded exhaustive coverage/counting identities.
"""
from __future__ import annotations
import argparse
import hashlib
import json
import re
from decimal import Decimal, localcontext
from fractions import Fraction as F
from pathlib import Path

EXPECTED_SOURCE_SHA256 = 'e36864bb8d6d9d97ccd861724fb3307eb894b32679f1534b1738e61d90079057'
EXPECTED_RANGES = [(0,16),(16,32),(32,48),(48,64),(64,80),(80,96),(96,112),(112,125)]
RECTANGLES = [(621000,500380),(500380,621000),(583700,546340),(546340,583700),(546400,546400)]


def fract(q):
    return {'numerator':str(q.numerator),'denominator':str(q.denominator)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory',type=Path,default=Path(__file__).resolve().parents[1]/'verification')
    parser.add_argument('--source',type=Path)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args();root=args.directory
    source=args.source or Path(__file__).resolve().parent/'primary_executed.cpp'
    sha=hashlib.sha256(source.read_bytes()).hexdigest()
    assert sha==EXPECTED_SOURCE_SHA256,(sha,'unrecognized verifier source')
    theta,e,D,R=F(1621,1000),F(4455,65536),F(135527,65536),F(3525,1000)
    assert D==2+e
    A=(1-e)**3;b=2*e-F(2,3)*e**2;c=(F(7,10)-e)**2
    psi=2*(A+(3*c-b)*F(2,11)*e**2)
    margins={'depth_gap':psi-theta,'volume_ceiling':R**3-27*theta,
             'e_cap':F(7,100)-e,'theta_cap':F(4107,2500)-theta}
    t0,t1=F(546400,10**6),F(583700,10**6)
    margins['square_cover']=(1+t0/2)**2-theta
    for name,low,weight,cap in [('middle',t0,F(1,2),F(546340,10**6)),
                              ('outer',t1,F(642,1000),F(500380,10**6))]:
        margins[name+'_cover']=cap-(theta/(1+weight*low)-1)/(1-weight)
    assert all(v>0 for v in margins.values())
    assert 0<t0<t1<theta-1
    case_re=re.compile(r'^pattern (\d+) nodes=(\d+) total=(\d+) defectleaves=(\d+)$',re.M)
    pass_re=re.compile(r'^PASS cases\[(\d+),(\d+)\) nodes=(\d+) good=(\d+) empty=(\d+) binary=(\d+) ternary=(\d+) defectleaves=(\d+) maxdepth=(\d+) seconds=([0-9.]+)$',re.M)
    totals=dict(nodes=0,good=0,empty=0,binary=0,ternary=0,defectleaves=0)
    cases=[];parts=[];maxdepth=0
    for begin,end in EXPECTED_RANGES:
        p=root/f'cert1621_{begin}_{end}.log';s=p.read_text()
        assert 'FAIL' not in s,p
        assert s.startswith('theta 1621/1000 D 135527/65536 R<=3525/1000 Q=2^20 Cover'),p
        rects=[tuple(map(int,t)) for t in re.findall(r'\((\d+),(\d+)\)/1000000',s.splitlines()[0])]
        assert rects==RECTANGLES,p
        entries=case_re.findall(s);indices=[int(t[0]) for t in entries]
        assert indices==list(range(begin,end)),(p,indices,'incomplete range')
        cumulative=0;lastdef=0
        for idx,n,total,defect in entries:
            cumulative+=int(n);assert cumulative==int(total),(p,idx)
            assert int(defect)>=lastdef;lastdef=int(defect)
        matches=pass_re.findall(s);assert len(matches)==1,(p,'missing unique PASS')
        a,b,n,g,emp,bi,tri,df,depth,secs=matches[0]
        a,b,n,g,emp,bi,tri,df,depth=map(int,(a,b,n,g,emp,bi,tri,df,depth))
        assert (a,b)==(begin,end) and n==cumulative and df==lastdef
        assert n==g+emp+bi+tri and n==(end-begin)+2*bi+3*tri
        assert 0<=df<=g and depth<=90
        assert 'CAP REFINEMENT nodes=0 children=0' in s
        vals=dict(nodes=n,good=g,empty=emp,binary=bi,ternary=tri,defectleaves=df)
        for key,value in vals.items():totals[key]+=value
        maxdepth=max(maxdepth,depth);cases.extend(indices)
        parts.append(dict(begin=begin,end=end,**vals,maxdepth=depth,seconds=secs,
                          log=p.name,sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
    assert sorted(cases)==list(range(125)) and len(cases)==125
    assert totals['nodes']==125+2*totals['binary']+3*totals['ternary']
    with localcontext() as ctx:
        ctx.prec=65
        old=Decimal(450)**(Decimal(1)/3)
        new=9/(Decimal(1621)/1000)**(Decimal(1)/3)
        decimals=dict(old_endpoint=str(old),new_endpoint=str(new),decrease=str(old-new),
                      width_reduction_percent=str(100*(old-new)/(old-Decimal(9)/2)))
    result=dict(status='FULL 125-CASE EXACT CERTIFICATE RECORDED',
        source_sha256=sha,theta='1621/1000',e='4455/65536',D='135527/65536',R='3525/1000',
        endpoint_scale='2^20',row_scale='6*2^20',rectangles_numerators=RECTANGLES,cap_denominator=10**6,
        positive_parameter_margins={k:fract(v) for k,v in margins.items()},
        cases=cases,parts=parts,totals={**totals,'maxdepth':maxdepth,'unresolved_leaves':0},
        decimals_not_proof_tests=decimals,
        proof_scope='C++ source supplies continuous-domain interval proof; audit verifies constants, source identity, and complete execution records.')
    text=json.dumps(result,indent=2)+'\n'
    if args.output:args.output.write_text(text)
    else:print(text,end='')


if __name__=='__main__':main()
