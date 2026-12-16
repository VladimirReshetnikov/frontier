#!/usr/bin/env python3
"""Proof checker for the tetrahedral gap product paper. Python 3.9+, no imports
outside the standard library. Run with python3 verify.py in any directory.
The floating point conversions in the last lines are only for display.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations, combinations
from math import isqrt, factorial
from pathlib import Path
import json

if not __debug__:
    raise SystemExit("Assertions must be enabled. Run without -O or -OO.")
D = 10**10                      # certificate units
H = 10**30                      # exponential units
J = 60                          # denominator of forms
R = F(81,20)
cl = F(3779763149684,10**12)
cu = cl+F(1,10**12)
stats = Counter()
minima = {}

def strict(tag, value):
    assert value > 0, (tag, value)
    if tag not in minima or value < minima[tag]:
        minima[tag] = value

# For 0 <= t <= 8 the truncation tail after degree 60 is at most
# 2 * 8^61 / 61!. Rounding down at each Horner step costs < e^8 units.
assert 2*8**61*H < 50*factorial(61) and 3**8+50 < 7000
@lru_cache(maxsize=30000)
def exp_units(n, d):
    assert d > 0 and abs(n) <= 8*d
    if n < 0:
        l,h = exp_units(-n,d)
        return H*H//h, -((-H*H)//l)
    v = H
    for k in range(60,0,-1):
        v = H + (n*v)//(k*d)
    return v,v+7000

def upper_exp(t):
    return F(exp_units(t.numerator,t.denominator)[1], H)

def upper_sqrt(x):
    return F(1+isqrt(x.numerator*D**2//x.denominator),D)

def scalar(a,b,w0,w1,cap,beta,depth=0):
    """Cover a rectangle of (g,w). Bound by either convex polynomial.
    Subdivide w near the intersection of the two bounds or g if needed.
    """
    assert depth < 22
    if cl*a>R:
        return
    h=R/(cl*a)
    t=h**3
    d=h-1
    u=upper_sqrt(16*(b**3-1)/9)
    e2=upper_exp(2*u)
    pmax=(e2+2*upper_exp(-u))*(t**2+1/t**2)
    den=12-4*t/3
    assert den>0 and 1<=h<=F(109,100)
    # In the logarithmic estimate, sum log p_i <= 4 log h.
    # (exp(v)-1)/v <= (1+exp(v))/2 by the trapezoid inequality.
    assert 3*e2*(1+h**12)<42
    def cover(l,r,k):
        def tests(w,kind):
            z=d*w
            n=240*z if kind==0 else 72*(z+h*(z**2+3*(d-z)**2))+2*e2*((1+z)**12-1)
            f=3+n/den
            return cap**2-pmax-f, beta*(R-b*b*f)-2*(R-cl*a)*(1-w)
        for kind in (0,1):
            L=tests(l,kind)
            U=tests(r,kind)
            if min(*L,*U)>0:
                return [(min(L[0],U[0]),min(L[1],U[1]),kind)]
        if k==0:
            return None
        m=(l+r)/2
        left=cover(l,m,k-1)
        if not left:
            return None
        right=cover(m,r,k-1)
        return left+right if right else None
    cells=cover(w0,w1,12)
    if not cells:
        mid=(a+b)/2
        scalar(a,mid,w0,w1,cap,beta,depth+1)
        scalar(mid,b,w0,w1,cap,beta,depth+1)
    else:
        for s,f,kind in cells:
            stats['scalar '+str(kind)]+=1
            strict('row cap squared',s)
            strict('closing inequality',f)

# The arc (i,j) is directed from j towards i. Generate trees by testing
# incidence and reachability, without using a determinant routine.
E=list(permutations(range(4),2))
def rooted(arcs):
    parent={j:i for i,j in arcs}
    if len(parent)!=3:
        return False
    for v in range(4):
        for _ in range(3):
            v=parent.get(v,v)
        if v in parent:
            return False
    return True
trees=[t for t in combinations(E,3) if rooted(t)]
assert len(trees)==64 and all(sum(e in t for t in trees)==16 for e in E)
cycles=[]
for i in range(4):
    a,b,c=[k for k in range(4) if k!=i]
    cycles.extend([((a,b),(b,c),(c,a)),((a,c),(c,b),(b,a))])
# Conditional tree-count check for the three perfect matchings.
matching=[{(0,i),tuple(j for j in (1,2,3) if j!=i)} for i in (1,2,3)]
groups=Counter(tuple(sum(tuple(sorted(e)) in p for e in t) for p in matching) for t in trees)
assert groups==Counter({(1,1,1):16, **{p:8 for p in permutations((0,1,2))}})

# Every form is an integer vector divided by J. Centering has no effect
# on the sum-zero subspace of log gaps.
forms=[tuple(15-60*(e in t) for e in E) for t in trees]
forms += [tuple(60*(e in t)-15 for e in E) for t in cycles]
forms += [tuple(60*(e==f)-5 for e in E) for f in E]
def diff(i,j):
    return tuple(J*((e==i)-(e==j)) for e in E)
def plus(*forms_):
    return tuple(sum(c) for c in zip(*forms_))
def minus(v):
    return tuple(-x for x in v)
u=diff((0,2),(0,1))
v=diff((0,3),(0,1))
w=diff((2,0),(1,0))
t=diff((2,0),(3,0))
s=diff((2,0),(0,1))
chi=tuple((9*x+3*y+3*z)//10 for x,y,z in zip(diff((0,1),(1,0)),
            diff((2,0),(2,1)),diff((3,0),(3,1))))
zero=(0,)*12
pos=[w,zero,t,s,plus(chi,minus(u)),plus(chi,v,t,minus(u),minus(w))]
neg=[u,plus(v,t),plus(chi,minus(w)),plus(chi,t,minus(w)),
     plus(chi,s,minus(u),minus(w)),chi]
total=plus(*neg)
assert all(a%6==0 for a in total)
shift=tuple(-a//6 for a in total)
pos=[plus(a,shift) for a in pos]
neg=[plus(a,shift) for a in neg]
assert all(sum(z)==0 for z in forms+pos+neg+[chi])

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

@lru_cache(maxsize=None)
def secant(l,r):
    # upper line through two upward-rounded endpoint values
    assert l<r
    a=exp_units(l,D)[1]
    b=exp_units(r,D)[1]
    slope=F((b-a)*D,(r-l)*H)
    return F(a,H)-slope*F(l,D),slope

def cut(x,m,limits,positive=None,negative=None,lo=None,hi=None,linear=None):
    """Lower bound an affine certificate on |x_actual| <= 15.
    x here denotes only the stored tangent sites. Multipliers are m/D.
    """
    assert len(x)==12 and len(m)==(9 if lo is None else 21)
    assert min(m)>=0 and all(type(i) is int for i in x+m)
    W=64*D
    weights=[m[0]]*64+[32*j for j in m[1:5] for _ in range(2)]
    weights += [64*j for j in m[5:9] for _ in range(3)]
    fun=forms
    if positive:
        weights += [64*j for j in positive]
        fun=forms+pos
    assert len(weights)==len(fun)
    value=0
    grad=[0]*12
    for a,mu in zip(fun,weights):
        if not mu:continue
        n=dot(a,x)
        l,r=exp_units(n,J*D)
        # l/H times the tangent factor 1 + a.(X-x/D)/J.
        # Account for its possible negative sign using an absolute error.
        err=(r-l)*(J*D+abs(n)+15*D*sum(map(abs,a)))
        value+=mu*(l*(J*D-n)-err)
        for j,f in enumerate(a):
            grad[j]+=mu*l*f
    value=F(value,W*H*J*D)-dot(m[:9],limits)/D
    grad=[F(k,W*H*J) for k in grad]
    if linear is not None:
        c,a=linear
        value+=c
        grad=[y+F(z,J) for y,z in zip(grad,a)]
    if lo is not None:
        for i,a in enumerate(neg):
            # lambda^+ (a.X - hi) + lambda^- (lo - a.X)
            value+=F(m[15+i]*lo[i]-m[9+i]*hi[i],D**2)
            mult=F(m[9+i]-m[15+i],D)
            if negative:
                b,k=secant(lo[i],hi[i])
                value-=F(negative[i],D)*b
                mult-=F(negative[i],D)*k
            grad=[y+mult*F(z,J) for y,z in zip(grad,a)]
    return value-15*sum(map(abs,grad))

def verify_case(record):
    ia,ib,il,ir,capnum,bnum=record['band']
    a=1+F(ia,1000); b=1+F(ib,1000)
    cap=F(capnum,1000); beta=F(bnum,10000)
    assert 1<=a<b and 0<=il<ir<=100 and 0<cap<=F(36,10) and 0<beta<1
    scalar(a,b,F(il,100),F(ir,100),cap,beta)
    limits=[b**3]+[R**3/(54*a**3)]*4+[cap]*4
    if beta>F(1,2):
        # By relabeling the same upper bound applies to -chi.
        strict('skew',cut(*record['skew'],limits,linear=(F(1),minus(chi))))
        assert 1+beta/upper_exp(F(1))>=2*beta
        stats['skew']+=1
    lo,hi=record['lower'],record['upper']
    assert len(lo)==len(hi)==6 and len(record['bounds'])==12
    for i,form in enumerate(neg):
        assert lo[i]<hi[i]
        for k,(c,h) in enumerate([(-F(lo[i],D),form),(F(hi[i],D),minus(form))]):
            strict('box',cut(*record['bounds'][2*i+k],limits,linear=(c,h)))
            stats['outer cuts']+=1
    B=bnum*(D//10000)
    p=[D,2*D,2*D,D,B,B]
    n=[D,D,B,2*B,B,2*B]
    seq=iter(record['tree'])
    def visit(lower,upper,depth):
        item=next(seq)
        if type(item) is int:
            assert 0<=item<6
            # The generator rounds the midpoint to the nearest 10^-6.
            # Any internal cut works. Ties here use round-to-even.
            k=item
            mid=round(F(lower[k]+upper[k],2*(D//10**6)))*(D//10**6)
            assert lower[k]<mid<upper[k]
            newhi=upper.copy(); newhi[k]=mid
            newlo=lower.copy(); newlo[k]=mid
            stats['splits']+=1
            visit(lower,newhi,depth+1)
            visit(newlo,upper,depth+1)
        else:
            flag,x,m=item
            assert flag in (0,1)
            val=cut(x,m,limits,p if flag else None,n if flag else None,lower,upper)
            label='ratio' if flag else 'empty'
            strict(label,val)
            stats[label]+=1
            stats['max depth']=max(stats['max depth'],depth)
    visit(lo,hi,0)
    assert not list(seq)
    stats['cases']+=1

def main():
    assert cl**3<54<cu**3 and R<cl*F(1072,1000)
    assert exp_units(13,10)[0]*10>36*H and 11*F(13,10)<15
    data=json.loads(Path(__file__).with_name('certificate.json').read_text())
    i=k=0
    for record in data:
        a,b,l,h,_,_=record['band']
        assert a==i and l==k and (k==0 or b==last)
        last=b
        if h==100:i,k=b,0
        else:k=h
        verify_case(record)
    assert k==0 and i==72
    assert stats['ratio']+stats['empty']==stats['splits']+len(data)
    assert stats==Counter({'ratio':1614,'empty':378,'cases':32,'outer cuts':384,
                           'splits':1960,'max depth':17,'skew':1,'scalar 0':113,'scalar 1':269})
    for key,k in [('box',3000),('skew',400000),('ratio',20),('empty',100),
                  ('row cap squared',500),('closing inequality',5)]:
        assert minima[key]>F(k,10**6)
    assert F(27)/R==F(20,3)
    old=F(3615384375,8139434)
    assert F(7629921860107262,10**15)**3<old<F(7629921860107263,10**15)**3
    assert F(20,3)**3<old
    print('PASS: v_* <= 20/3')
    for key,v in sorted(stats.items()): print(f'{key:22s} {v}')
    print('Minimum positive margins (decimal display only)')
    for key,v in sorted(minima.items()): print(f'{key:22s} {float(v):.9g}')

if __name__=='__main__':main()
