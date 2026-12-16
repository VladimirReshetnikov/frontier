#!/usr/bin/env python3
"""Exact sharp envelopes and complete row expansions for depth branches.

Only Python's standard library is required. Frozen rational parameters,
not numerical optimization, decide proof acceptance.
"""
from fractions import Fraction as F
from itertools import product,combinations
from pathlib import Path
import json,sys
from certify_sharp_envelope import certify_envelope,certify_pair

def require(condition,message):
    if not condition:raise ValueError(message)

def full_vertices(theta,A,b,C,k,d,lower,ell):
    theta,A,b,C,k,d,ell=map(F,[theta,A,b,C,k,d,ell]);lower=list(map(F,lower))
    require(len(lower)==4 and all(0<=a<=d for a in lower),'deficit box')
    require(theta>0 and b>=0 and k>=0 and 0<d<ell,'vertex parameter signs')
    require(C-k*d>0 and A-b*d>0,'positive affine factors')
    records=[]
    for v in product(*[(a,d) for a in lower]):
        U=[]
        for i in range(4):
            others=[v[j] for j in range(4) if j!=i]
            quadratic=sum(x*y for x,y in combinations(others,2))
            cubic=others[0]*others[1]*others[2]
            U.append(A-b*v[i]+(C-k*v[i])*sum(others)+(ell-d)*quadratic+cubic)
        require(all(u>0 for u in U),'positive vertex factors')
        margin=16*U[0]*U[1]*U[2]*U[3]-theta**4
        require(margin>0,'strict vertex contradiction')
        records.append(dict(vertex=list(map(str,v)),U=list(map(str,U)),margin=str(margin)))
    return dict(status='PASS',params={name:str(value) for name,value in dict(theta=theta,A=A,b=b,C=C,k=k,d=d,ell=ell).items()},lower=list(map(str,lower)),vertices=records,vertex_count=16,minimum_margin=str(min(F(r['margin']) for r in records)))

def certify_branch(parameters,lower):
    p={k:F(v) for k,v in parameters.items()}
    envelope=certify_envelope(*[p[x] for x in ['beta','E','e','d','A','b']],ell=p['ell'],u=p['upper'])
    pair=certify_pair(*[p[x] for x in ['beta','e','d','A','b','C','k']])
    vertices=full_vertices(*[p[x] for x in ['theta','A','b','C','k','d']],lower,p['ell'])
    return dict(parameters={k:str(v) for k,v in p.items()},envelope=envelope,pair=pair,vertices=vertices)

def verify(data,geometry):
    if not __debug__:raise RuntimeError('Run without -O: assertions are proof acceptance checks.')
    cases=data['cases'];expected=[(i,c,b) for i,c in enumerate(geometry['cells']) for b in c['branches']]
    require(len(cases)==len(expected),'complete analytic branch coverage')
    reports=[]
    for record,(i,cell,branch) in zip(cases,expected):
        require(record['band']==i and record['kind']==branch['kind'],'branch order and identity')
        require(record['interval']==[cell['lo'],cell['hi']],'band interval identity')
        p=record['certificate']['parameters']
        for name in ['theta','beta','e']:require(F(p[name])==F(geometry[name]),'global parameter '+name)
        require(F(p['d'])==F(branch['common']['d']),'common diagonal link')
        lower=branch['deficit_lower']
        fresh=certify_branch(p,lower)
        require(fresh==record['certificate'],'stored rational analytic reconstruction')
        reports.append(dict(band=i,kind=branch['kind'],envelope_cells=sum(x['leaf_count'] for x in fresh['envelope']['pieces']),pair_cells=fresh['pair']['leaf_count'],vertices=16,minimum_margin=fresh['vertices']['minimum_margin']))
    return dict(status='PASS',scope='Primary exact branch envelopes, pair barriers, and full row expansion',bands=len(geometry['cells']),branches=len(cases),vertices=16*len(cases),envelope_cells=sum(x['envelope_cells'] for x in reports),pair_cells=sum(x['pair_cells'] for x in reports),minimum_vertex_margin=str(min(F(x['minimum_margin']) for x in reports)),records=reports)

if __name__=='__main__':
    import argparse
    pa=argparse.ArgumentParser();pa.add_argument('certificate');pa.add_argument('geometry');pa.add_argument('--output');args=pa.parse_args()
    result=verify(json.loads(Path(args.certificate).read_text()),json.loads(Path(args.geometry).read_text()))
    if args.output:Path(args.output).write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='records'},indent=2))
