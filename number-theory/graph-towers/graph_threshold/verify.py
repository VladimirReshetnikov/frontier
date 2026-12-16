#!/usr/bin/env python3
"""Exact integer checks: Laurent-binomial orders and tree valuations.
No third-party packages. These are illustrations, not the proof.
"""
from collections import Counter, defaultdict
from itertools import product, combinations
from math import gcd, comb
from functools import reduce
import json


def primitive(v):
    g=reduce(gcd, map(abs,v),0)
    if not g: return None
    w=tuple(x//g for x in v)
    return w if next(x for x in w if x)>0 else tuple(-x for x in w)


def sub(a,b): return tuple(x-y for x,y in zip(a,b))

def vp(a,p):
    assert a
    n=0
    while a%p==0: a//=p; n+=1
    return n


def symbol(steps):
    d=len(steps[0]); c=Counter({(0,)*d:2*len(steps)})
    for s in steps: c[s]-=1; c[tuple(-x for x in s)]-=1
    return {a:b for a,b in c.items() if b}


def invariants(steps,p):
    c=symbol(steps); mu=min(vp(b,p) for b in c.values())
    c={a:(b//p**mu)%p for a,b in c.items() if (b//p**mu)%p}
    dirs={primitive(sub(a,b)) for a,b in combinations(c,2)}
    factors=[]
    for w in sorted(dirs):
        pivot=next(i for i,x in enumerate(w) if x)
        blocks=[]
        for a,b in c.items():
            for a0, terms in blocks:
                dif=sub(a,a0)
                if dif[pivot]%w[pivot]==0:
                    k=dif[pivot]//w[pivot]
                    if dif==tuple(k*x for x in w): terms.append((k,b)); break
            else: blocks.append((a,[(0,b)]))
        order=None
        for a0, terms in blocks:
            low=min(k for k,b in terms); terms=[(k-low,b) for k,b in terms]
            # Sparse polynomial vanishing order without constructing a huge list:
            # repeatedly split by exponent digits; in characteristic p the
            # first digit in base p comes from the minimal child order.
            def leading(ts):
                if len(ts)==1: return 0,next(iter(ts.values()))%p
                children=defaultdict(dict)
                for k,b in ts.items(): children[k%p][k//p]=b
                child={r:leading(t) for r,t in children.items()}
                q=min(v[0] for v in child.values())
                for j in range(p):
                    lead=sum(comb(r,j)*u for r,(o,u) in child.items() if o==q and r>=j)%p
                    if lead:return p*q+j,lead
                raise AssertionError('basis')
            j=leading(dict(terms))[0]
            order=j if order is None else min(order,j)
            if order==0: break
        if order: factors.append([list(w),order])
    return {'mu':mu,'lambda':sum(x[1] for x in factors),'factors':factors}


def tree_val(steps,p,n):
    if n==0: return 0
    d=len(steps[0]); acc=0
    for h in range(1,n+1):
        Q=p**(h-1); q=p*Q; e=(p-1)*Q; shell=0
        for u in product(range(q),repeat=d):
            if not any(x%p for x in u):continue
            # Reduction modulo Phi_{p^h}(Y) in the Y basis.
            c=[0]*q;c[0]=2*len(steps)
            for s in steps:
                a=sum(x*y for x,y in zip(s,u))%q;c[a]-=1;c[-a%q]-=1
            r=[c[j]-c[j%Q+e] for j in range(e)]
            # Shift to Y=1+T, then use Eisenstein uniformizer valuation.
            t=[sum(r[j]*comb(j,i) for j in range(i,e)) for i in range(e)]
            shell+=min(e*vp(x,p)+i for i,x in enumerate(t) if x)
        assert shell%e==0
        acc+=shell//e
    return acc-d*n


def base(p,d):
    return [tuple(int(i==j)+(k if i==d-1 else 0) for i in range(d)) for j in range(d-1) for k in range(p)]


def perturb(s,p,k):
    d=len(s[0]); t=p**k
    return [tuple(x+t*(4**(i+1) if j==0 else 4**(2*(i+1)) if j==1 else 0) for j,x in enumerate(v)) for i,v in enumerate(s)]


def compact3(k): return [(1,0,0),(1,0,1),(0,1,0),(2**k,1,1)]


def main():
    rows=[]
    for p,d in [(2,3),(2,4),(2,5),(3,3),(3,4),(5,3),(5,4),(7,3)]:
        s=base(p,d); b=invariants(s,p)
        assert b['mu']==0 and b['lambda']==(3 if (p,d)==(2,3) else p-1), (p,d,b)
        for k in (1,2,3):
            z=perturb(s,p,k); a=invariants(z,p)
            assert a['mu']==a['lambda']==0,(p,d,k,a)
            assert all((x-y)%p**k==0 for u,v in zip(s,z) for x,y in zip(u,v))
            rows.append({'p':p,'d':d,'k':k,'base':b,'perturbed':a})
    finite=[]
    for k in (2,3):
        s=base(2,3); z=compact3(k)
        assert invariants(z,2)=={'mu':0,'lambda':0,'factors':[]}
        a=[tree_val(s,2,n) for n in range(1,k+2)]
        b=[tree_val(z,2,n) for n in range(1,k+2)]
        assert a[:k]==b[:k]
        finite.append({'k':k,'levels':list(range(1,k+2)),'base':a,'perturbed':b})
    print(json.dumps({'invariant_checks':rows,'exact_tree_valuations':finite},indent=2))
if __name__=='__main__':main()
