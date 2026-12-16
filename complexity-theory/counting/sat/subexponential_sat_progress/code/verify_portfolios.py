#!/usr/bin/env python3
"""Exact exhaustive menu certificates; Python standard library + C++17.

No floating-point computation, numerical optimizer or search is used here.
The C++ checker generates all operation supports independently from each seed.
"""
from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory
from itertools import combinations
import json
import subprocess

ROOT=Path(__file__).resolve().parent.parent

def operations(plan,r):
    ans=[]
    def build(b):
        if len(b)<2:return
        m=len(b)//2;a,c=b[:m],b[m:]
        build(a);build(c)
        ans.append([a,c,[v for v in range(r) if v not in b]])
    for b in plan:build(b)
    return ans+[plan]

def witness_vector(plan,r,coeff,index):
    op=operations(plan,r)[index//len(coeff)]
    c=coeff[index%len(coeff)]
    group={v:i for i,b in enumerate(op) for v in b}
    cls={(0,1):0,(0,2):1,(1,2):2}
    return [0 if group[a]==group[b] else c[cls[tuple(sorted((group[a],group[b])))]]
            for a,b in combinations(range(r),2)]

def main():
    hull=json.loads((ROOT/'data/rectangular_hull.json').read_text())
    scale=hull['scale'];coeff=[[x+1 for x in c] for c in hull['supports']]
    plans=json.loads((ROOT/'data/plans.json').read_text())
    out={'status':'passed','scale':scale,'positive_slack':str(F(1,scale)),
         'coefficient_triples':len(coeff),'certificates':{}}
    limits={16:F(2689,10000),10:F(729,2500)}
    small={7:F(24,49),6:F(4,9),5:F(12,25),4:F(1,2)}
    with TemporaryDirectory(prefix='sat_cert_') as temp:
        binary=Path(temp)/'check_portfolio'
        subprocess.run(['g++','-O3','-std=c++17',str(ROOT/'code/check_portfolio.cpp'),'-o',str(binary)],check=True)
        for name,plan in plans.items():
            r=sum(map(len,plan));cyclic=r in (16,10)
            lines=[f'{r} {int(cyclic)} {scale} {len(coeff)}']
            lines+=[' '.join(map(str,c)) for c in coeff]
            lines+=[' '.join(map(str,[len(b)]+b)) for b in plan]
            result=subprocess.run([str(binary)],input='\n'.join(lines)+'\n',text=True,capture_output=True,check=True)
            d=json.loads(result.stdout)
            if cyclic:
                vals={p['shift']:p['maximum'] for p in d['pairs']}
                total=sum(vals[min(t,r-t)] for t in range(1,r))
                beta=F(total,(r-1)*r**3*scale**2)
                assert beta<limits[r]
                edges=list(combinations(range(r),2)); ix={e:i for i,e in enumerate(edges)}
                for p in d['pairs']:
                    v=witness_vector(plan,r,coeff,p['left'])
                    w=witness_vector(plan,r,coeff,p['right']);shift=p['shift']
                    rotated=[w[ix[tuple(sorted(((a-shift)%r,(b-shift)%r)))]] for a,b in edges]
                    val=sum(x*x for x in v)+sum(x*x for x in rotated)+2*(r-1)*sum(x*y for x,y in zip(v,rotated))
                    assert val==p['maximum']
                d['beta_squared_upper']=str(limits[r])
                d['evaluated_support_pairs']=(r//2)*d['support_count']**2
                d['all_unordered_plan_pairs']=r*(r-1)//2*d['support_count']**2
            else:
                beta=F(2*d['maximum_squared_norm'],r*r*scale**2)
                upper=small[r]*F(100001,100000)**2
                assert beta<upper
                d['beta_squared_upper']=str(upper)
            d['beta_squared_exact']=str(beta)
            d['overflow_bound']=2*r*d['edge_count']*d['max_coordinate']**2
            assert d['overflow_bound']<2**63
            out['certificates'][name]=d
            print(name,'passed; beta squared =',beta,flush=True)
    (ROOT/'results/portfolio_checks.json').write_text(json.dumps(out,indent=2)+'\n')

if __name__=='__main__':main()
