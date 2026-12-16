#!/usr/bin/env python3
"""Direct integer differentiation, independent of the translation-operator recurrence."""
from math import ceil, factorial
import json
from fractions import Fraction

def valuation(x, p):
    if x == 0:
        return float('inf')
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v

def direct_rows(p,h,N):
    """rows[n][k] = (D^n T^k)(0), obtained from D = (log'_H)^(-1) d/dT."""
    q, L = p**h, p**h - 1
    inv = [1]
    terms = []
    power = q
    i = 1
    while power-1 <= N:
        terms.append(((power-1)//L, power//p**i))
        power *= q
        i += 1
    for j in range(1, N//L + 1):
        inv.append(-sum(c*inv[j-d] for d,c in terms if d<=j))
    rows = [{0:1}]
    for n in range(1,N+1):
        r = (n-1)%L+1
        prev = rows[-1]
        row = {}
        for k in range(r,n+1,L):
            row[k] = k * sum(inv[j]*prev.get(k-1+j*L,0) for j in range((n-k)//L+1))
        rows.append(row)
    return rows

def trial(p,h,N):
    q, L = p**h, p**h-1
    K = (q-p)//(p-1)
    d = h-1
    c = Fraction(K,L)
    u = -factorial(q)//p**(K+1)
    assert u % p
    rows=direct_rows(p,h,N)
    first_digit = []
    sample_rows = []
    for n in range(1,N+1):
        ell,r=divmod(n-1,L)
        r+=1
        if h==2:
            A=ell*p+r//p
            val = min(valuation(a,p) for a in rows[n].values())
            assert val==A, (p,n,val,A)
            w=rows[n][r]
            target = (pow(u,ell,p)*(factorial(r)//p**(r//p)))%p
            assert valuation(w,p)==A
            assert (w//p**A)%p==target, (p,n,r,w,A,target)
            if n <= min(N,20):
                sample_rows.append([n,r,A,target])
        if n%L==0:
            m=n//L
            B=m*K-d
            first=(factorial(L)//p**(K-d))%p
            for k,w in rows[n].items():
                target=(pow(u,m-1,p)*first)%p if k==L else 0
                assert w%p**B==0 and (w//p**B)%p==target, (p,h,n,k)
            first_digit.append(rows[n][L]//p**B%p)
    # Higher differences of the full normalized row on the exceptional progression.
    maxm=N//L
    normalized=[{}]
    for m in range(1,maxm+1):
        normalized.append({k:v//p**(m*K-d) for k,v in rows[m*L].items()})
    experiments=0
    for j in range(1,min(8,maxm)):
        next_layer=[{}]
        for m in range(1,len(normalized)-1):
            x,y=normalized[m:m+2]
            diff={k:y.get(k,0)-u*x.get(k,0) for k in x.keys()|y.keys()}
            v=min(valuation(z,p) for z in diff.values())
            bound=ceil((1-c)*min(j,m*L))
            assert v>=bound, (p,h,m,j,v,bound)
            next_layer.append(diff)
            experiments+=1
        normalized=next_layer
    return {'prime':p,'height':h,'max_order':N,'all_order_tests':N if h==2 else 0,
            'exceptional_orders_tested':len(first_digit),'higher_differences_tested':experiments,
            'examples_n_r_valuation_unit':sample_rows[:12]}
if __name__=='__main__':
    cases=[(2,2,180),(3,2,300),(5,2,360),(7,2,345),(11,2,400),(2,3,210),(2,4,200),(3,3,270),(3,4,250),(5,3,285)]
    print(json.dumps([trial(*case) for case in cases],indent=2))
