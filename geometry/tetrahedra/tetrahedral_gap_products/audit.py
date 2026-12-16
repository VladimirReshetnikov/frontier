#!/usr/bin/env python3
"""Second arithmetic check of the log-gap certificates, independent of
verify.py. Uses rational Taylor series, a Laplacian determinant expansion
and a Laurent expansion of the incident weights. Checks the scalar tests on
a separate uniform grid in g. This file is optional. No third-party packages.
"""
from fractions import Fraction as Q
from itertools import permutations,product,combinations
from functools import lru_cache
from pathlib import Path
from collections import Counter
from math import factorial
import json
if not __debug__: raise SystemExit("Do not disable assertions")
V=range(4)
arcs=list(permutations(V,2))
N=10**10
U=10**23
E={e:tuple(Q(int(e==f)) for f in arcs) for e in arcs}
zero=(0,)*12
def add(*args):return tuple(map(sum,zip(*args)))
def mul(c,x):return tuple(c*y for y in x)
def neg(x):return mul(-1,x)
def minus(a,b):return add(a,neg(b))
def dot(x,y):return sum(a*b for a,b in zip(x,y))

# Assemble the determinant on sum-zero vectors using columns e_i-e_3.
L=[[Counter() for j in V] for i in V]
for i,j in arcs:
    L[j][j][(i,j)]+=1
    L[i][j][(i,j)]-=1
mon=Counter()
for p in permutations(range(3)):
    sign=(-1)**sum(p[i]>p[j] for i,j in combinations(range(3),2))
    choices=[]
    for i,j in enumerate(p):
        v=L[i][j].copy()
        v.subtract(L[i][3])
        choices.append(list(v.items()))
    for (x,a),(y,b),(z,c) in product(*choices):
        mon[tuple(sorted((x,y,z)))]+=sign*a*b*c
trees=[m for m in mon if mon[m]]
assert len(trees)==64 and all(mon[m]==1 for m in trees)
expforms=[neg(add(*(E[e] for e in m))) for m in sorted(trees)]
for i in V:
    a,b,c=sorted(set(V)-{i})
    for j,k in ((b,c),(c,b)):
        expforms.append(add(E[a,j],E[j,k],E[k,a]))
expforms+=list(E.values())

# Expand D_j = 2 H_j sum H_l + H_j / A_0j * (1 - sum A_0l H_l)
# after dividing by H_1 H_2, where H_j = 1/A_j0.
h={j:neg(E[j,0]) for j in (1,2,3)}
def laurent(j):
    out=Counter()
    u=minus(h[j],add(h[1],h[2]))
    out[minus(u,E[0,j])]+=1
    for k in h:
        out[add(u,h[k])]+=2
        out[add(minus(u,E[0,j]),E[0,k],h[k])]-=1
    return out
chi=add(mul(Q(9,10),minus(E[0,1],E[1,0])),
        mul(Q(3,10),minus(add(E[2,0],E[3,0]),add(E[2,1],E[3,1]))))
a,b=laurent(1),laurent(2)
order=[minus(E[0,2],E[0,1]),add(E[0,3],neg(E[0,1]),E[2,0],neg(E[3,0])),
       add(chi,E[1,0],neg(E[2,0])),add(chi,E[1,0],neg(E[3,0])),
       add(chi,E[1,0],neg(E[0,2])),chi]
shift=mul(Q(-1,6),add(*order))
Y=[add(v,shift) for v in order]

# Positive and negative Taylor evaluation use the same power polynomial
# on [-5,5]. Floor at 10^-23 and add a uniform two-unit error.
assert 150*5**55*U < factorial(55)
@lru_cache(maxsize=50000)
def expint(u):
    assert abs(u)<=5
    a,b=u.numerator,u.denominator
    n=d=1
    for k in range(54,0,-1):
        d*=b*k
        n=d+a*n
    v=n*U//d
    return Q(v-2,U),Q(v+2,U)

def center(v):
    c=Q(sum(v),12)
    return tuple(x-c for x in v)
@lru_cache(maxsize=None)
def sparse(v):return [(i,t) for i,t in enumerate(center(v)) if t]
def test(rec,lim,initial,extra,positive):
    site,lam=rec
    w=[Q(j,N) for j in lam]
    assert min(w)>=0
    m=[w[0]/64]*64+[t/2 for t in w[1:5] for i in range(2)]+[t for t in w[5:9] for i in range(3)]
    constant=initial-dot(lim,w[:9])
    slope=list(center(extra))
    err=0
    for f,t in list(zip(expforms,m))+list(positive.items()):
        if not t:continue
        assert t>0
        idx=sparse(f)
        u=sum(s*site[k] for k,s in idx)/N
        v,V=expint(u)
        constant+=t*v*(1-u)
        err+=t*(V-v)*200
        assert 1+abs(u)+15*sum(abs(s) for k,s in idx)<200
        for k,s in idx:slope[k]+=t*v*s
    assert constant-err>15*sum(map(abs,slope))
    counts['accepted']+=1

def case(o):
    a0,a1,w0,w1,s,beta=o['band']
    B=Q(beta,10000)
    g0=1+Q(a0,1000);g1=1+Q(a1,1000)
    lim=[g1**3]+[Q(81,20)**3/(54*g0**3)]*4+[Q(s,1000)]*4
    poly=Counter()
    for x,v in a.items():poly[add(x,shift)]+=v
    for x,v in b.items():poly[add(x,chi,shift)]-=B*v
    good={x:v for x,v in poly.items() if v>0}
    assert set(x for x,v in poly.items() if v<0)==set(Y)
    if B>Q(1,2):
        test(o['skew'],lim,1,neg(chi),{})
        assert 2*B<=1+B/expint(Q(1))[1]
    l,r=o['lower'],o['upper']
    for j,v in enumerate(Y):
        test(o['bounds'][2*j],lim,-Q(l[j],N),v,{})
        test(o['bounds'][2*j+1],lim,Q(r[j],N),neg(v),{})
    it=iter(o['tree'])
    def node(l,r):
        z=next(it)
        if type(z) is int:
            m=round(Q(l[z]+r[z],20000))*10000
            assert l[z]<m<r[z]
            node(l,r[:z]+[m]+r[z+1:])
            node(l[:z]+[m]+l[z+1:],r)
            return
        kind,x,m=z
        assert kind in (0,1) and len(x)==12 and len(m)==21
        v=zero;c=Q(0)
        for j,y in enumerate(Y):
            left,right=Q(l[j],N),Q(r[j],N)
            lo,hi=Q(m[15+j],N),Q(m[9+j],N)
            c+=lo*left-hi*right
            coeff=hi-lo
            if kind:
                f,g=expint(left)[1],expint(right)[1]
                c+=poly[y]*(right*f-left*g)/(right-left)
                coeff+=poly[y]*(g-f)/(right-left)
            v=add(v,mul(coeff,y))
        test((x,m),lim,c,v,good if kind else {})
        counts['leaves']+=1
    node(l,r)
    assert not list(it)
counts=Counter()

# A second cover, independent of the adaptive subdivision in verify.py.
# Use uniform steps of 1/10000 in g, and at most two pieces in omega.
# On one piece the two margins are concave, so test both ends with
# the SAME expression. The switch, when needed, is found by bisection.
from math import isqrt
R = Q(81,20)
c0 = Q(377976314968,10**11)
assert c0**3 < 54 and c0*Q(1072,1000)>R
assert expint(Q(13,10))[0]>Q(36,10)
assert expint(Q(13,10))[1]<Q(15,4)
def scalar_check(o):
    ia,ib,il,ir,cap,weight=o['band']
    left,right=Q(il,100),Q(ir,100)
    beta=Q(weight,10000)
    assert 0<beta<1 and 0<cap<=3600
    for k in range(ia*10,ib*10):
        g0=1+Q(k,10000)
        g1=g0+Q(1,10000)
        if g0*c0>R:continue
        H=R/(g0*c0)
        assert 1<=H<Q(1072,1000)
        D=H-1
        # b^2 <= (2/3)*(8/3)*(g^3-1) using the zero sum.
        b2=Q(2,3)*Q(8,3)*(g1**3-1)
        btop=Q(isqrt((b2*10**24).__floor__())+1,10**12)
        assert btop**2>=b2 and btop<Q(13,20)
        elo,ehi=expint(btop)
        assert elo>0
        room=Q(cap,1000)**2-(ehi**2+2/elo)*(H**6+H**(-6))
        def ok(w,kind):
            z=w*D
            num=240*z
            if kind:
                num=72*z+72*H*D**2*(w*w+3*(1-w)**2)
                num+=2*ehi**2*((1+z)**12-1)
            top=3+3*num/(36-4*H**3)
            return top<room and g1**2*top<R-2*(1-w)*(R-c0*g0)/beta
        if any(ok(left,j) and ok(right,j) for j in (1,0)):
            counts['scalar strips']+=1
            continue
        assert ok(left,0) and ok(right,1)
        l,r=left,right
        for _ in range(20):
            c=(l+r)/2
            if ok(c,0):l=c
            else:r=c
        assert ok(l,0) and ok(l,1) and left<l<right
        counts['scalar strips']+=1
        counts['switches']+=1

data=json.loads(Path(__file__).with_name('certificate.json').read_text())
# For every open grid square there is one closed rectangle containing it.
cover=Counter()
for row in data:
    i,j,k,l,_,_=row['band']
    assert 0<=i<j<=72 and 0<=k<l<=100
    cover.update(product(range(i,j),range(k,l)))
    scalar_check(row)
assert len(cover)==7200 and set(cover.values())=={1}
assert len(data)==32
for row in data:
    case(row)
assert counts['leaves']==1992 and counts['accepted']==2377
print(counts)
print("PASS: scalar cover, determinant, incident-weight algebra and all affine certificates")
