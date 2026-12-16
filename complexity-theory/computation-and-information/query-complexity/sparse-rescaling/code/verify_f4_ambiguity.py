#!/usr/bin/env python3
"""Exact F4 ambiguity checks; run from any directory.

Usage: python3 verify_f4_ambiguity.py --out ../evidence/f4_ambiguity_checks.json
Exhaustive evaluations are confined to n<=5. These finite checks verify the
implemented algebraic identities; they do not establish the asymptotic theorem.
"""
import argparse,itertools,json
from pathlib import Path
from f4 import mul,power,trace,exponents,sigma,monomial,rank,trace_row

def check(n,d):
    exps=exponents(n,d);A=set(exps)
    w_orbit=sum(sigma(a) in A for a in A)
    rows=(trace_row(x,1,exps) for x in itertools.product(range(4),repeat=n))
    w_eval=2*len(exps)-rank(rows)
    assert w_eval==w_orbit,(n,d,w_eval,w_orbit)
    if d==2:assert w_eval==1+2*n
    if d==3:assert w_eval==(n+1)**2
    return dict(n=n,d=d,D=len(exps),invisible_bits=w_eval,identifiable_bits=2*len(exps)-w_eval,
                evaluation_points=4**n,agreement=True)

def check_basis(n):
    forms=[lambda x:1]
    for i in range(n):
        for a in (1,2):forms.append(lambda x,i=i,a=a:trace(mul(a,x[i])))
        forms.append(lambda x,i=i:power(x[i],3))
    for i in range(n):
        for j in range(i+1,n):
            for a in (1,2):forms.append(lambda x,i=i,j=j,a=a:trace(mul(a,mul(power(x[i],2),x[j]))))
    rows=[]
    for x in itertools.product(range(4),repeat=n):
        vals=[f(x) for f in forms]
        assert all(v in (0,1) for v in vals)
        rows.append(sum(v<<i for i,v in enumerate(vals)))
    r=rank(rows)
    assert r==len(forms)==(n+1)**2
    return dict(n=n,basis_size=len(forms),evaluation_rank=r)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path,default=Path(__file__).resolve().parents[1]/'evidence/f4_ambiguity_checks.json')
    args=ap.parse_args()
    checks=[check(n,d) for n in range(1,6) for d in range(1,6)]
    basis_checks=[check_basis(n) for n in range(1,5)]
    result=dict(field='F2[w]/(w^2+w+1)',method='Independent exhaustive evaluation rank versus reduced-monomial Frobenius-orbit count',dimension_checks=checks,basis_checks=basis_checks,passed=len(checks)+len(basis_checks))
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(dict(passed=result['passed'],path=str(args.out)),indent=2))
if __name__=='__main__':main()
