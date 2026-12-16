#!/usr/bin/env python3
"""Exact checker for Weighted corners and enclosing tetrahedra.
Run with Python 3.10+ and assertions enabled. Only display uses floats.
"""
from math import factorial, isqrt
from fractions import Fraction as Q
from itertools import combinations, permutations
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from collections import Counter
from pathlib import Path
import json, gzip, sys

if not __debug__:
    raise SystemExit("Run without -O or -OO.")

R = Q(33,8)
c = Q(3779763149684,10**12)   # lower rounding
assert c**3 < 54 < (c+Q(1,10**12))**3
U = 10**10                      # stored integers
J = 360                        # denominator for linear forms
H = 10**22                     # exponential units
assert 2*H < factorial(21)*2**21

def exp_range(a,d):
    """Integer enclosure of H exp(a/d), absolute argument <= 8."""
    assert d > 0 and abs(a) <= 8*d
    if a < 0:
        l,u = exp_range(-a,d)
        return H*H//u, -(-H*H//l)
    d *= 16
    l = H
    for j in range(20,0,-1):
        l = H + a*l//(d*j)
    u = l+3
    for _ in range(4):
        l,u = l*l//H, -(-u*u//H)
    return l,u

def expq(x):
    return tuple(Q(a,H) for a in exp_range(x.numerator,x.denominator))

def sqrt_up(x):
    return Q(isqrt(x.numerator*U*U//x.denominator)+1,U)

def scalars(case):
    i,j,k,B,M,p = case
    assert all(type(n)==int for n in case)
    assert 0<=i<j<=880 and p in (1,4) and B>0 and 0<=k<=80 and 3000<M<=3800
    # Groups of 1/10000 in log g. Upper and lower estimates use
    # monotonicity in each argument. Empty groups are discarded.
    L = expq(Q(i,10000))[0]
    for n in range(i,j):
        A = expq(Q(n,10000))[0]
        D = expq(Q(n+1,10000))[1]
        if c*A>=R:
            continue
        h = R/(c*A)
        b = sqrt_up(16*(D**3-1)/9)
        E = expq(b)
        assert 1<h<Q(11,10) and R>3*D*D
        P = (E[1]**2+2/E[0])*(h**6+h**(-6))
        assert P+R/A**2 < Q(M,1000)**2
        V = (12-4*h**3/3)*(R/D**2-3)/(h-1)
        assert V > 24*(h+2)
        assert V*(2-h) > 72+4*E[1]**2*sum(h**i for i in range(6))
    # Check the power majorant by the derivative of log(g^k beta^p).
    # A zero of that derivative is isolated by bisection.
    W = expq(Q(j,10000))[1]
    assert R>3*W**2
    C = 1 if p==1 else Q(27,16)
    def compare(a,b,depth):
        if c*a>=R:
            return 0
        assert depth<45
        u = min(b,R/c)
        # numerator of derivative after clearing positive factors
        low = k*(R-c*u)*(R-3*u*u)+p*(6*a*a*(R-c*u)-c*u*(R-3*a*a))
        high = k*(R-c*a)*(R-3*a*a)+p*(6*u*u*(R-c*a)-c*a*(R-3*u*u))
        if low>=0:
            a=u
        if high<=0:
            u=a
        if C*u**k*(2*(R-c*a)/(R-3*u*u))**p < Q(B,10**6):
            return 1
        assert u>a
        mid=(a+u)/2
        return compare(a,mid,depth+1)+compare(mid,u,depth+1)
    return compare(L,W,0)

I = range(4)
edges = list(permutations(I,2))
def rooted(t):
    parent = {j:i for i,j in t}
    if len(parent)!=3:
        return False
    for v in I:
        for _ in range(3):
            v=parent.get(v,v)
        if v in parent:
            return False
    return True

trees = [t for t in combinations(edges,3) if rooted(t)]
assert len(trees)==64 and all(sum(e in t for t in trees)==16 for e in edges)
match = [{(0,i),tuple(j for j in (1,2,3) if j!=i)} for i in (1,2,3)]
types = Counter(tuple(sum(tuple(sorted(e)) in p for e in t) for p in match) for t in trees)
assert types==Counter({(1,1,1):16, **{p:8 for p in permutations((2,1,0))}})
cycles=[]
for m in I:
    a,b,d = [i for i in I if i!=m]
    cycles.extend([((a,b),(b,d),(d,a)),((a,d),(d,b),(b,a))])

def plus(*forms):
    return tuple(map(sum,zip(*forms)))
def mult(a,f):
    assert all((a*x)%1==0 for x in f)
    return tuple(int(a*x) for x in f)
def neg(f):
    return tuple(-x for x in f)
def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
zero=(0,)*14
T=(0,)*12+(J,0)
M=(0,)*12+(0,J)
Z = [tuple(J*(e==f)-J//12 for f in edges)+(0,0) for e in edges]
def form(ee):
    return plus(*(Z[edges.index(e)] for e in ee))
W = [neg(plus(form(t),mult(Q(3,10),T))) for t in trees]
C = [plus(form(t),mult(Q(3,10),T)) for t in cycles]
def diff(i,j):
    return plus(form([i]),neg(form([j])))
u = diff((0,2),(0,1))
v = diff((0,3),(0,1))
w = diff((2,0),(1,0))
t = diff((2,0),(3,0))
s = diff((2,0),(0,1))
chi = plus(mult(Q(9,10),diff((0,1),(1,0))),
           mult(Q(3,10),plus(diff((2,0),(2,1)),diff((3,0),(3,1)))))
U0,U1 = [mult(Q(1,2),plus(form(cycles[i]),form(cycles[i+1]))) for i in (0,2)]
def exponents(k,p):
    shift = plus(chi,mult(Q(-1,6),plus(U0,U1))) if p==1 else mult(Q(-1,3),plus(U0,mult(3,U1)))
    r = plus(shift,mult(Q(-k,10),T))
    pos = [w,zero,t,s,plus(r,neg(u)),plus(r,v,t,neg(u),neg(w))]
    other = [u,plus(v,t),plus(r,neg(w)),plus(r,t,neg(w)),plus(r,s,neg(u),neg(w)),r]
    center = mult(Q(-1,6),plus(*other))
    return [plus(a,center) for a in pos],[plus(a,center) for a in other]

@lru_cache(maxsize=50000)
def chord(l,r):
    assert -8*U<=l<r<=8*U
    a=exp_range(l,U)[1]
    b=exp_range(r,U)[1]
    slope=-((a-b)*U//(r-l))  # round up, anchored at the left
    return a*U-slope*l,slope

def verify(record):
    i,j,k,B,cap,p = case = record['case']
    stats=Counter()
    stats['power intervals']=scalars(case)
    pos,other=exponents(k,p)
    coord=other+Z
    fun=W+C+Z+pos
    assert all(sum(a[:12])==0 for a in fun+coord)
    # Coefficients of exponentials are integers in units of 1/(U*D).
    # The RHSs, including R^3/54, use that denominator as well.
    D=10**6*64
    assert (D*R**3/54)%1==0
    rhs=[D,int(D*R**3/54),3*D]
    bounds=[j*D//1000,-i*D//1000,(cap-3000)*D//1000,0]
    PA=[D,2*D,2*D,D,64*B,64*B]
    NB=[D,D,64*B,128*B,64*B,128*B]
    # Every affine lower bound below is stored as
    # (val + U grad.X)/(U*D * H * J * U).
    denom=U*D*H*J*U
    norms=[sum(map(abs,a)) for a in fun]
    minimum=denom
    def cut(cert,outer=None,lo=None,hi=None):
        nonlocal minimum
        x,m=cert
        assert len(x)==14 and len(m)==(18 if outer else 54)
        assert min(m)>=0 and all(type(a)==int for a in x+m)
        radius=16 if outer else 2
        mu=[m[1]*(D//64)]*64+[d*(D//2) for d in m[2:6] for _ in range(2)]
        mu.extend(d*D for d in m[6:10] for _ in range(3))
        val=-(m[1]*rhs[0]+sum(m[2:6])*rhs[1]+sum(m[6:10])*rhs[2]+dot(m[14:18],bounds))*H*J*U
        grad=[0]*14
        grad[12]=(m[14]-m[15])*D*H*J
        grad[13]=(m[16]-m[17]-sum(m[6:10]))*D*H*J
        if outer:
            a,z=outer
            assert m[0]==U and not any(m[10:14])
            val+=z*U*D*H*J
            for b,y in enumerate(a):
                grad[b]+=y*U*D*H
        else:
            mu.extend(m[0]*a for a in PA)
            val+=sum(m[10:14])*3*D*H*J*U
            grad[13]+=sum(m[10:14])*D*H*J
            for h,a in enumerate(coord):
                left,right=lo[h],hi[h]
                beta=m[0]*NB[h] if h<6 else m[10+(h-6)//3]*D
                up,down=m[18+h]*D,m[36+h]*D
                val+=(left*down-right*up)*H*J
                slope=(up-down)*H
                if beta:
                    const,sl=chord(left,right)
                    val-=beta*const*J
                    slope-=beta*sl
                if slope:
                    for b,y in enumerate(a):
                        grad[b]+=slope*y
        for a,weight,norm in zip(fun,mu,norms):
            if not weight:
                continue
            site=dot(a,x)
            l,r=exp_range(site,J*U)
            err=(r-l)*(J*U+abs(site)+radius*norm*U)
            val+=weight*(l*(J*U-site)-err)
            wgt=weight*l
            for b,y in enumerate(a):
                grad[b]+=wgt*y
        margin=val-radius*U*sum(map(abs,grad))
        assert margin>0,(case,stats['leaves'],margin)
        minimum=min(minimum,margin)
    lo,hi=record['lo'],record['hi']
    assert len(lo)==len(hi)==7 and len(record['roots'])==14
    assert all(type(a)==int for a in lo+hi)
    for h in range(7):
        assert -8*U<=lo[h]<hi[h]<=8*U
        cut(record['roots'][2*h],outer=(coord[h],-lo[h]))
        cut(record['roots'][2*h+1],outer=(neg(coord[h]),hi[h]))
        stats['outer']+=2
    assert -2*U<=lo[6] and hi[6]<=2*U
    nodes=iter(record['nodes'])
    def visit(L,H_,depth):
        entry=next(nodes)
        if len(entry)==3:
            d,mid,flag=entry
            assert flag==0 and type(d)==type(mid)==int and 0<=d<18 and L[d]<mid<H_[d]
            stats['form splits' if d<6 else 'row splits']+=1
            h=H_.copy(); h[d]=mid
            l=L.copy(); l[d]=mid
            visit(L,h,depth+1)
            visit(l,H_,depth+1)
        else:
            cut(entry,lo=L,hi=H_)
            stats['leaves']+=1
            stats['row uses']+=int(any(entry[1][10:14]))
            stats['depth']=max(depth,stats['depth'])
    visit(lo[:6]+lo[6:]*12,hi[:6]+hi[6:]*12,0)
    assert not list(nodes)
    assert stats['leaves']==stats['form splits']+stats['row splits']+1
    return case,stats,Q(minimum,denom)

def main():
    with gzip.open(Path(__file__).with_name('certificate.json.gz'),'rt') as f:
        records=json.load(f)
    assert c*expq(Q(88,1000))[0]>R
    for power in (1,4):
        end=0
        for record in records:
            i,j,k,B,cap,p=record['case']
            if p==power:
                assert i==end
                end=j
        assert end==880
    total=Counter()
    depth=0
    minimum=Q(1)
    workers=int(sys.argv[1]) if len(sys.argv)>1 else 3
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for case,stats,margin in pool.map(verify,records):
            print(case,dict(stats),'margin >',float(margin)*.99999,flush=True)
            depth=max(depth,stats.pop('depth'))
            total.update(stats)
            minimum=min(minimum,margin)
    print('totals',dict(total),'max depth',depth)
    assert minimum>Q(1,10**7)
    print('All affine margins exceed 1e-7.')
    assert 27/R==Q(72,11)
    print('PASS. The finite inequalities for 72/11 are verified.')

if __name__=='__main__':
    main()
