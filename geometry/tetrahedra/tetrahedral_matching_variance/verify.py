#!/usr/bin/env python3
"""Exact checker for Matching variance and enclosing tetrahedra.
The circuit construction and fixed-point arithmetic adapt the checker
of the supplied Weighted Corners manuscript.
Run with Python 3.10+ and assertions enabled. Only display uses floats.
"""
from math import factorial, isqrt, lcm
from fractions import Fraction as Q
from itertools import combinations, permutations
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from collections import Counter
from pathlib import Path
import json, gzip, sys

if not __debug__:
    raise SystemExit("Run without -O or -OO.")

R = Q(25,6)
c = Q(3779763149684,10**12)   # lower rounding
assert c**3 < 54 < (c+Q(1,10**12))**3
U = 10**10                      # stored integers
J = 43200                        # denominator for linear forms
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

def scalar(case):
    i,j,k4,B,p,chi,zeta,cap=case
    assert all(type(a)==int for a in case)
    assert 0<=i<j<=980 and 0<cap<=900 and B>0 and 0<=k4<=400
    assert p in (1,4) and 0<=zeta<=400 and (p==1 or zeta==0)
    k=Q(k4,4)
    count=0
    for n in range(i,j):
        g0=expq(Q(n,10000))[0]
        g1=expq(Q(n+1,10000))[1]
        if c*g0>=R: continue
        h=R/(c*g0)
        assert 1<h<Q(111,100) and 3*g1**2<R
        b=sqrt_up(16*(g1**3-1)/9)
        E=expq(b)
        assert (E[1]**2+2/E[0])*(h**6+h**-6)+R/g0**2 < (3+Q(cap,1000))**2
        assert Q(3,4)*b*b+(2+Q(zeta,100))*(h-1)<1
    def check(l,u,depth):
        assert depth<40
        g0,g1=expq(l)[0],expq(u)[1]
        if c*g0>=R: return 0
        # The sign of the logarithmic derivative, with a positive denominator removed.
        low=k*(R-c*g1)*(R-3*g1**2)+p*(6*g0**2*(R-c*g1)-c*g1*(R-3*g0**2))
        high=k*(R-c*g0)*(R-3*g0**2)+p*(6*g1**2*(R-c*g0)-c*g0*(R-3*g1**2))
        if high<=0:
            u=l
            g1=expq(u)[1]
        elif c*g1<R and low>=0:
            l=u
            g0=expq(l)[0]
        if (1 if p==1 else Q(27,16))*expq(k*u)[1]*(2*(R-c*g0)/(R-3*g1**2))**p < Q(B,10**6):
            return 1
        m=(l+u)/2
        assert l<m<u
        return check(l,m,depth+1)+check(m,u,depth+1)
    count=check(Q(i,10000),Q(j,10000),0)
    rect=0
    if p==1:
        alpha=Q(zeta,100)
        for n in range(i,j,10):
            g0=expq(Q(n,10000))[0]
            g1=expq(Q(min(n+10,j),10000))[1]
            if c*g0>=R: continue
            h=R/(c*g0)
            delta=h-1
            a=R/g0**2-3
            lowa=R/g1**2-3
            assert lowa/delta>10
            for m in range(0,80):
                l,u=Q(m,100),Q(m+1,100)
                if l*l>16*(g1**3-1)/9: break
                rect+=1
                E=expq(u)[1]
                y0=l*l*(6-2*l)
                y1=u*u*(6-2*u)
                V=a*(expq(Q(3,4)*u*u)[1]-1)
                w=expq(Q(3,4)*l*l)[0]*lowa*((1-delta)/delta-alpha)
                assert V<Q(1,2) and w>4
                # Coefficients of b^2, d, z and z^2, respectively
                A=-Q(32,3)*V/u**2+(Q(5,3)-V)*(6-2*u)+(1-u/2)**2*(3+2/E+1/E**2)
                D=10*(Q(32,3)-2*V+y0)-(24+Q(4,3)*y1)*(h+2)
                L=(Q(32,3)-2*V+y0)*w-4*y1-72-24*E**2
                N=w*w-4*w-4*E**2*(15+delta*(20+delta*(15+delta*(6+delta))))
                if alpha>0:
                    assert alpha*w>4
                    N+=4*(Q(32,3)-2*V+y0-4*delta)
                assert A>0 and D>0 and L+min(0,N)*delta>0,(case,n,m,float(A),float(D),float(L),float(N))
            assert 16*(g1**3-1)/9<Q(4,5)**2
    return count,rect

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
zero=(0,)*15
T=(0,)*12+(J,0,0)
M=(0,)*12+(0,J,0)
Z = [tuple(J*(e==f)-J//12 for f in edges)+(0,0,0) for e in edges]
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
Aux=(0,)*14+(J,)
matching_forms=[mult(Q(1,4),form([a,a[::-1],b,b[::-1]])) for a,b in match]
circs=[mult(Q(1,2),plus(C[i],neg(C[i+1]))) for i in range(0,8,2)]
def exponents(k,p,weight):
    cc=plus(chi,mult(Q(weight-90,100),diff((0,1),(1,0))))
    shift = plus(cc,mult(Q(-1,6),plus(U0,U1))) if p==1 else mult(Q(-1,3),plus(U0,mult(3,U1)))
    r = plus(shift,mult(Q(-k,40),T),Aux if p==1 else zero)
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
    i,j,k,B,p,weight,zeta,cap = case = record['case']
    stats=Counter()
    stats['power intervals'],stats['rectangles']=scalar(case)
    pos,other=exponents(k,p,weight)
    squares=[] if p==4 else [(1800,f) for f in matching_forms]+[(zeta+(200 if h<2 else 0),f) for h,f in enumerate(circs)]
    coord=other+Z
    fun=W+C+Z+pos
    assert all(sum(a[:12])==0 for a in fun+coord)
    # Coefficients of exponentials are integers in units of 1/(U*D).
    # The RHSs, including R^3/54, use that denominator as well.
    D=lcm(10**6,64,11664,3600*J*U)
    assert (D*R**3/54)%1==0
    rhs=[D,int(D*R**3/54),3*D]
    bounds=[j*D//1000,-i*D//1000,cap*D//1000,0,D]
    PA=[D,2*D,2*D,D,(D//10**6)*B,(D//10**6)*B]
    NB=[D,D,(D//10**6)*B,2*(D//10**6)*B,(D//10**6)*B,2*(D//10**6)*B]
    # Every affine lower bound below is stored as
    # (val + U grad.X)/(U*D * H * J * U).
    denom=U*D*H*J*U
    norms=[sum(map(abs,a)) for a in fun]
    minimum=denom
    def cut(cert,outer=None,lo=None,hi=None):
        nonlocal minimum
        x,m=cert
        assert len(x)==15 and len(m)==(20 if outer else 56)
        assert min(m)>=0 and all(type(a)==int for a in x+m)
        radius=16 if outer else 2
        mu=[m[1]*(D//64)]*64+[d*(D//2) for d in m[2:6] for _ in range(2)]
        mu.extend(d*D for d in m[6:10] for _ in range(3))
        val=-(m[1]*rhs[0]+sum(m[2:6])*rhs[1]+sum(m[6:10])*rhs[2]+dot(m[15:20],bounds))*H*J*U
        grad=[0]*15
        grad[12]=(m[15]-m[16])*D*H*J
        grad[13]=(m[17]-m[18]-sum(m[6:10]))*D*H*J
        grad[14]=(m[14]-m[19])*D*H*J
        # Minorize each nonnegative quadratic term by its tangent.
        if m[14]:
            for coef,formq in squares:
                site=dot(formq,x)
                q=m[14]*coef*site*(D//(3600*J*U))*H
                val-=q*site
                for b,y in enumerate(formq):
                    grad[b]+=2*q*y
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
                up,down=m[20+h]*D,m[38+h]*D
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

def readcase(path):
    with gzip.open(path,'rt') as f:
        return verify(json.load(f))

def main():
    assert 27/R==Q(162,25) and c*expq(Q(98,1000))[0]>R
    assert 2*(R-c)/(R-3)<Q(2,3) and Q(100,111)**3>Q(2,3)
    files=sorted((Path(__file__).resolve().parent/'proof').glob('*.json.gz'))
    assert files
    totals=Counter()
    ends={1:0,4:0}
    maxdepth=0
    smallest=1
    workers=int(sys.argv[1]) if len(sys.argv)>1 else 3
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for case,stats,margin in pool.map(readcase,files):
            i,j,k,B,p,weight,zeta,cap=case
            assert ends[p]==i
            ends[p]=j
            print(case,dict(stats),'margin',float(margin),flush=True)
            maxdepth=max(maxdepth,stats.pop("depth"))
            totals.update(stats)
            smallest=min(smallest,margin)
    assert ends=={1:980,4:980}
    print("Total",dict(totals),"max depth",maxdepth)
    print('Minimum margin',float(smallest))
    print('PASS. Finite inequalities for 162/25 verified.')

if __name__=='__main__':
    main()
