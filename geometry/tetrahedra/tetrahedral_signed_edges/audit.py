#!/usr/bin/env python3
"""Separate replay of the affine tests. The scalar comparisons are in verify.py.
This uses the Laplacian determinant and Laurent expansions, as in the
audit shipped with Matching variance, here in the unnormalized log gaps.
"""
from fractions import Fraction as F
from itertools import product,permutations
from functools import lru_cache
from collections import Counter
from pathlib import Path
from math import lcm,factorial
import json,sys,lzma,multiprocessing
if not __debug__:raise SystemExit("Assertions must be on.")
R=F(426,100)
S=10**11
J=3600
H=10**30
assert 3**10*10**81*H<factorial(81)
@lru_cache(None)
def factor(z):
    assert abs(z)<=10*S*J
    v=H
    for n in range(80,0,-1):
        v=H+v*z//(n*S*J)
    return v

def exp(z):
    # Signed base-10000 digits, each representing an exact rational argument.
    assert abs(z)<=10*S*J
    w=abs(z); step=1 if z>=0 else -1
    v=H
    while w:
        w,i=divmod(w,10000)
        v=v*factor(i*step)//H
        step*=10000
    return v

err=10**11
assert 10*S*J<10000**4 and 3**10+1<60000
assert 4*(60000+1)*3**10*(1+F(60000*3**10,H))**4<err
@lru_cache(50000)
def upper(z):return exp(z*J)+err

def add(*f):return tuple(map(sum,zip(*f)))
def mul(a,f):
    v=tuple(int(a*x) for x in f)
    assert all(a*x==y for x,y in zip(f,v))
    return v
def neg(f):return tuple(-x for x in f)
E=[tuple(int(i==j)*J for j in range(16)) for i in range(16)]
I=range(4)
X=dict(zip(permutations(I,2),E))
s,t,b,y=E[12:]
def laplace():
    def entry(i,j):
        if i==j:return [(1,neg(X[k,j])) for k in I if k!=j]
        return [(-1,neg(X[i,j]))]
    poly=Counter()
    for cols in permutations(range(3)):
        r,u,v=cols
        sign=(u-r)*(v-r)*(v-u)//2
        pieces=[entry(i,j)+[(-w,f) for w,f in entry(i,3)] for i,j in enumerate(cols)]
        for (h,f),(k,g),(a,l) in product(*pieces):
            poly[add(f,g,l)]+=sign*h*k*a
    assert Counter(poly.values())[1]==64 and sum(abs(i) for i in poly.values())==64
    return [f for f in poly if poly[f]]
W=laplace()
def triangle(i):
    a,b,c=sorted(set(I)-{i})
    return (add(X[a,b],X[b,c],X[c,a]),add(X[a,c],X[c,b],X[b,a]))
C=[triangle(i) for i in I]
def sparse(f):return [(i,x) for i,x in enumerate(f) if x]

@lru_cache(None)
def setup(header):
    shift,(p,l,r,rat,up,*pars,table)=json.loads(header)
    D=lcm(64,J,(r-l)*10**6,54*10**6)
    assert rat==10**6*R and p in range(1,8)
    if p==1:assert pars[1]==pars[2] and pars[3]==pars[4] and pars[5]==0
    if p<4:
        j,k=(2,3) if p==2 else (3,2)
        P=[X[0,1],X[0,2],X[0,3],X[2,0],X[3,0],X[2,3]]
        N=[X[1,0],X[1,j],X[1,k],X[j,1],X[k,1],X[j,k]]
        a=add(b,mul(F(-1,4),y),*(mul(F(ti,100),add(pi,neg(ni))) for ti,pi,ni in zip(pars,P,N)))
    elif p==4:
        a=add(mul(4,b),mul(F(-1,6),add(*C[0])),mul(F(-1,2),add(*C[1])))
    else:
        a=(0,)*16
    poly=Counter()
    # coefficients of G10 G20 times the difference of incident weights
    for q,f,v in [(1,(0,)*16,D),(2,a,-27*(D//16) if p==4 else D//20 if p==5 else -D)]:
        prefix=add(f,X[1,0],X[2,0],neg(X[q,0]))
        for k in [1,2,3]:
            poly[add(prefix,neg(X[k,0]))]+=2*v
            poly[add(prefix,neg(X[0,q]),X[0,k],neg(X[k,0]))]-=v
        poly[add(prefix,neg(X[0,q]))]+=v
    sub=[add(X[0,2],neg(X[0,1])),add(X[0,3],X[2,0],neg(X[0,1]),neg(X[3,0])),
         add(a,X[1,0],neg(X[2,0])),add(a,X[1,0],neg(X[3,0])),add(a,X[1,0],neg(X[0,2])),a]
    if p==5:
        sub=sub[:2]+[add(X[0,1],neg(X[0,2])),add(X[0,3],X[1,0],neg(X[3,0]),neg(X[0,2]))]
        z=(0,)*16
    else:
        n=2 if shift else 6
        z=mul(F(-1,n),add(*sub[:n]))
    if p==6:
        # The witness uses separate bounds on the two equal constant terms.
        assert poly[a]==0
        poly[a]-=2*D
    if p==7:
        poly.clear()
        sub=[]
    assert {f for f in poly if poly[f]<0}==set(sub)
    assert len(set(sub))==len(sub)
    forms=[add(z,f) for f in sub]+[(0,)*16]*(6-len(sub))+E[:12]
    costs=[-poly[f] for f in sub]+[0]*(6-len(sub))
    def store(f,w):
        assert sum(map(abs,f))<=40*J
        return sparse(f),w
    exps=[(0,[store(add(z,f),v) for f,v in poly.items() if v>0]),(1,[store(f,D//64) for f in W])]
    if p==6:exps[0][1].append(store(z,2*D))
    exps.extend((2+i,[store(f,D//2) for f in C[i]]) for i in I)
    exps.append((6,[store(add(f,mul(F(-3,10),t)),D//8) for pair in C for f in pair]))
    exps.extend((7+i,[store(X[i,k],D) for k in I if k!=i]) for i in I)
    if p<4:exps.append((len(table)+21,[store(add(f,q,mul(F(-3,2),y)),D//4) for f,q in product(*C[:2])]))
    if p==7:exps.append((len(table)+21,[store(add(f,mul(-3,y)),D//2) for f in C[1]]))
    # add non-exponential terms, denominator D
    aff=[]
    def line(index,c,**v):
        vals=[c]+[v.get(name,0) for name in ['s','t','b','y']]
        assert all((D*a)%1==0 for a in vals)
        aff.append((index,[int(a*D) for a in vals]))
    line(1,-1)
    for i in I:
        line(2+i,-R**3/54)
        line(7+i,-3,s=-1)
        line(11+i,3,s=1)
    line(6,-1)
    line(15,-F(r,1000),s=1);line(16,F(l,1000),s=-1)
    line(17,-F(up,10**5),t=1);line(18,0,t=-1)
    line(19,F(26,100),b=1);line(20,F(-11,10) if p==4 else -4,b=-1)
    for idx,(k,left,right) in enumerate(table):
        line(idx+21,F(l*right-r*left,(r-l)*10**6),s=F(left-right,1000*(r-l)),b=1,t=F(k,40))
    if p<4 or p==7:line(21+len(table),-1)
    else:line(21+len(table),-F(49,100),y=-1)
    line(22+len(table),-F(49,100),y=1)
    if p==7:line(0,-F(72,100),y=1,b=-F(94,100))
    extra={4:[(0,-85,-1)],5:[(0,85,1)],6:[(3,72,1)],7:[(0,85,1)]}.get(p,[(0,-72,-1),(3,-72,-1)])
    assert D%100==0
    return D,exps,aff,[sparse(f) for f in forms],costs,23+len(table)+len(extra),extra

def batch(arguments):
    header,entries=arguments
    D,exps,aff,Fm,nd,m,extra=setup(header)
    for record,box,number in entries:
        d,*v=map(int,record.split())
        power=10**d
        pt=[a*(S//power) for a in v[:16]]
        u=v[16:]
        assert 1<=d<=11 and len(u)==m+(36 if box else 0) and min(u)>=0
        a=0;g=[0]*16
        for h,coeff in aff:
            if not u[h] or (not box and (h in range(11,15) or h==0)):continue
            a+=u[h]*coeff[0]*J*S
            for j in range(4):g[12+j]+=u[h]*coeff[1+j]*J
        if box or number[0]<12:
            for h,(i,k,w) in enumerate(extra,m-len(extra)):
                a+=u[h]*k*(D//100)*J*S
                g[i]+=u[h]*w*D*J
        if not box:
            assert u[0]==power
            a-=number[1]*power*D*J
            for i,w in Fm[number[0]//2]:g[i]+=(-1)**number[0]*w*power*D
        else:
            for i,(l,r) in enumerate(box):
                a+=D*J*(l*u[m+18+i]-r*u[m+i])
                delta=D*(u[m+i]-u[m+18+i])
                if delta:
                    for j,w in Fm[i]:g[j]+=w*delta
        a*=H;g=[x*H for x in g]
        for idx,terms in exps:
            if not u[idx] or (not box and idx==0):continue
            for f,w in terms:
                z=sum(pt[i]*v for i,v in f)
                e=exp(z)
                a+=u[idx]*w*(e*(J*S-z)-1000*err*J*S)
                factor=u[idx]*w*e
                for j,v in f:g[j]+=factor*v
        den=1
        if box:
            factors=[u[0]*num for num in nd]+[D*u[i] for i in range(11,15) for j in range(3)]
            den=lcm(*(r-l for (l,r),v in zip(box,factors) if v))
            a*=den;g=[v*den for v in g]
            for f,(l,r),v in zip(Fm,box,factors):
                if v:
                    q=den//(r-l)*v*S
                    a-=q*J*(r*upper(l)-l*upper(r))
                    slope=q*(upper(r)-upper(l))
                    for i,w in f:g[i]-=w*slope
        rad=([15]*12+[27,12,40,12]) if box else [240]*16
        diff=10*a-S*sum(abs(i)*r for i,r in zip(g,rad))
        assert diff*10**6>den*power*D*H*J*S
    return len(entries)

def jobs(paths,tally):
    ends={p:(330 if p==1 else 0) for p in range(1,8)}
    for path in paths:
        todo=[]
        with lzma.open(path,'rb') as file:
            header=next(file)
            p,l,r=json.loads(header)[1][:3]
            assert l==ends[p] and l<r
            ends[p]=r
            seed=[]
            for i in range(14):
                bnd,body=next(file).split(maxsplit=1)
                todo.append((body,None,(i,int(bnd))))
                seed.append(int(bnd)*(-1)**i)
            assert -3*S<=2*seed[-2]<2*seed[-1]<=3*S
            bounds=list(zip(seed[::2],seed[1::2]))
            assert all(a<b for a,b in bounds)
            stack=[bounds[:6]+[bounds[-1]]*12]
            for line in file:
                box=stack.pop()
                if line.count(b' ')==1:
                    h,bound=map(int,line.split())
                    assert 0<=h<18
                    lo,hi=box[h]
                    assert lo<bound<hi
                    for piece in [(bound,hi),(lo,bound)]:
                        child=box.copy();child[h]=piece;stack.append(child)
                else:
                    todo.append((line,box,None))
                    tally[path.name]+=1
                if len(todo)==1200:
                    yield header,todo
                    todo=[]
            assert not stack
            if todo:yield header,todo
    assert ends=={p:(330 if p in (2,3) else 2700) for p in range(1,8)}

if __name__=='__main__':
    files=sorted((Path(__file__).resolve().parent/'proof').glob('*.xz'))
    tally=Counter()
    with multiprocessing.Pool(int(sys.argv[1]) if sys.argv[1:] else 4) as pool:
        n=sum(pool.imap_unordered(batch,jobs(files,tally)))
    print(dict(tally))
    assert n==sum(tally.values())+14*len(files)
    print('PASS.',n,'affine tests. Scalar checks are separate in verify.py.')
