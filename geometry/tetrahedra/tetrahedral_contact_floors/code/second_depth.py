#!/usr/bin/env python3
"""Exact verification of largest/second-largest supporting-depth certificates."""
from fractions import Fraction as F
from pathlib import Path
import json,sys
from contact_partition import verify_package,replay_dual,special_caps,need


def branch_geometric_bounds(theta,e,global_cap,lo,hi,s):
    tc=lambda x:min(F(1),theta/(1+x))
    mc=min(1+hi,global_cap)
    rc=max(F(0),3+e-2*hi-theta)
    ms,rs=special_caps(theta,e,lo,hi)
    rlow=max(rc,3+e-hi-s-theta)
    ml=min(ms,s+tc(lo))
    other_lower=max(F(0),2+e-hi-2*s)
    rl=max(rs,rlow,1+lo-theta+other_lower,1+lo-2*tc(lo)+other_lower)
    m2=min(mc,hi+tc(s))
    amin=max(F(0),2+e-3*hi)
    r2=max(rc,1+s+amin-theta,1+s+amin-2*tc(s),F(0))
    return dict(common=(mc,rc),special=(ms,rs),low_common=(mc,rlow),
                low_special=(ml,rl),high_second=(m2,r2))


def verify(data):
    need(data.get("floor_mode")=="nondecreasing 1-Lipschitz floors evaluated at Lstar",
         "moving-floor semantics")
    basic=verify_package(data)
    beta,e,theta=map(F,[data['beta'],data['e'],data['theta']])
    mg=F(data['global_diagonal']['M'])
    distinct={json.dumps(data['global_diagonal'],sort_keys=True)}
    nbranches=0;records=[]
    for k,cell in enumerate(data['cells']):
        lo,hi=map(F,[cell['lo'],cell['hi']])
        s=None if cell['threshold'] is None else F(cell['threshold'])
        need(s is None or s>=0,'nonnegative second-depth threshold')
        bd=branch_geometric_bounds(theta,e,mg,lo,hi,F(0) if s is None else s)
        expected=['base'] if s is None else ['low']+(['high'] if s<hi else [])
        need([x['kind'] for x in cell['branches']]==expected,'complete two-depth split')
        for branch in cell['branches']:
            nbranches+=1;kind=branch['kind']
            c=replay_dual(branch['common']);sp0=replay_dual(branch['special0'])
            expectedcommon=bd['low_common' if kind=='low' else 'common']
            expectedsp=bd['low_special' if kind=='low' else 'special']
            for name,cc,(m,r) in [('common',c,expectedcommon),('special0',sp0,expectedsp)]:
                need(cc['beta']==beta and cc['e']==e,'branch dual parameters')
                need(cc['M']>=m and 0<=cc['rho']<=r,kind+' '+name+' contact bounds')
                distinct.add(json.dumps(branch[name],sort_keys=True))
            d=c['d'];delta0=max(F(0),d-sp0['d']);delta1=F(0)
            if kind=='high':
                sp1=replay_dual(branch['special1']);m,r=bd['high_second']
                need(sp1['beta']==beta and sp1['e']==e,'second-row parameters')
                need(sp1['M']>=m and 0<=sp1['rho']<=r,'high second contact bounds')
                distinct.add(json.dumps(branch['special1'],sort_keys=True))
                delta1=max(F(0),d-sp1['d'])
            else:need('special1' not in branch,'base or low branch needs no second special row')
            need(list(map(F,branch['deficit_lower']))==[delta0,delta1,F(0),F(0)],'branch deficit domain')
            need(max(delta0,delta1)<=d,'nonempty deficit box')
            records.append(dict(band=k,kind=kind,d=str(d),deficit_lower=branch['deficit_lower']))
    return dict(status='PASS',bands=len(data['cells']),branches=nbranches,
                distinct_duals=len(distinct),theta=str(theta),e=str(e),records=records)

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('certificate');p.add_argument('--output');a=p.parse_args()
    r=verify(json.loads(Path(a.certificate).read_text()))
    if a.output:Path(a.output).write_text(json.dumps(r,indent=2)+'\n')
    print({k:v for k,v in r.items() if k!='records'})
