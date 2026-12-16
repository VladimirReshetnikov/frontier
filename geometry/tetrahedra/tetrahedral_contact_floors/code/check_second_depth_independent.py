#!/usr/bin/env python3
"""Independent rational audit of the two-depth moving-floor certificate.

Imports only the independently implemented single-dual checker, not the
primary proof verifier or numerical discovery modules.
"""
from fractions import Fraction as F
from pathlib import Path
import json,argparse
from check_partition_independent import verify as verify_base,inspect_dual,require


def independent_bounds(beta,e,theta,mg,A,B,s):
    D=2+e;L=3+e
    t=lambda x: min(F(1),theta/(1+x))
    mc=min(1+B,mg);rc=max(F(0),L-2*B-theta)
    endpoints=[A,B]
    if A<=D/2<=B:endpoints.append(D/2)
    ms=max(min(a,D-a)+t(a) for a in endpoints)
    endpoints=[A,B]
    if A<=D/3<=B:endpoints.append(D/3)
    rs=max(F(0),min(max(a,D-2*a)+1-theta for a in endpoints),
           1+A-2*t(A)+max(F(0),D-3*B))
    rl=max(rc,L-B-s-theta)
    ml=min(ms,s+t(A))
    min_other=max(F(0),D-B-2*s)
    rls=max(rs,rl,1+A-theta+min_other,1+A-2*t(A)+min_other)
    m2=min(mc,B+t(s))
    min_other=max(F(0),D-3*B)
    r2=max(rc,F(0),1+s-theta+min_other,1+s-2*t(s)+min_other)
    return {'base':[(mc,rc),(ms,rs)],'low':[(mc,rl),(ml,rls)],'high':[(mc,rc),(ms,rs),(m2,r2)]}


def verify(data):
    verify_base(data)
    beta,e,theta=map(F,(data['beta'],data['e'],data['theta']))
    mg=F(data['global_diagonal']['M'])
    require(data['floor_mode']=='nondecreasing 1-Lipschitz floors evaluated at Lstar','moving-floor semantics')
    distinct={json.dumps(data['global_diagonal'],sort_keys=True)}
    records=[];margins=[]
    for i,cell in enumerate(data['cells']):
        A,B=map(F,(cell['lo'],cell['hi']))
        s=None if cell['threshold'] is None else F(cell['threshold'])
        require(s is None or s>=0,'second depth threshold')
        cases=['base'] if s is None else ['low']+(['high'] if s<B else [])
        require([b['kind'] for b in cell['branches']]==cases,'two-depth cases cover the band')
        bound=independent_bounds(beta,e,theta,mg,A,B,F(0) if s is None else s)
        for branch in cell['branches']:
            kind=branch['kind'];names=['common','special0']+(['special1'] if kind=='high' else [])
            if kind!='high':require('special1' not in branch,'no implicit extra base/low-branch hypothesis')
            ds=[]
            for name,(M,rho) in zip(names,bound[kind]):
                c=branch[name];d,margin=inspect_dual(c,beta,e)
                require(F(c['M'])>=M,'valid '+kind+' '+name+' upper cap')
                require(0<=F(c['rho'])<=rho,'valid '+kind+' '+name+' endpoint floor')
                ds.append(d);margins.append(margin);distinct.add(json.dumps(c,sort_keys=True))
            d=ds[0];lower=[max(F(0),d-ds[1]),max(F(0),d-ds[2]) if kind=='high' else F(0),F(0),F(0)]
            require(list(map(F,branch['deficit_lower']))==lower,'rectangular deficit domain')
            records.append(dict(band=i,kind=kind,lo=str(A),hi=str(B),threshold=None if s is None else str(s),
                                d=str(d),deficit_lower=list(map(str,lower))))
    return dict(status='PASS',scope='Independent caps, moving-floor endpoints, duals and two-depth coverage',
                bands=len(data['cells']),branches=len(records),distinct_duals=len(distinct),
                minimum_branch_dual_margin=str(min(margins)),records=records)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('certificate');p.add_argument('--output');a=p.parse_args()
    result=verify(json.loads(Path(a.certificate).read_text()))
    if a.output:Path(a.output).write_text(json.dumps(result,indent=2)+'\n')
    print({k:v for k,v in result.items() if k not in ['records','minimum_branch_dual_margin']})
    print('minimum dual margin',float(F(result['minimum_branch_dual_margin'])))
