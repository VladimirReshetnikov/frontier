#!/usr/bin/env python3
"""Integer replay of the finite lemmas for the bound 450/71.
Usage: python3 verify.py [workers].  Python 3.10+, standard library.
The search program is not used.  All tests run with exact arithmetic.
"""
import sys, json, lzma
from fractions import Fraction as Q
from math import lcm, factorial
from pathlib import Path
from itertools import permutations, combinations
from multiprocessing import Pool
from functools import lru_cache
from collections import Counter
if not __debug__: raise SystemExit("Run without -O or -OO")

R=Q(426,100)
c=Q(3779763149684,10**12)  # strict lower enclosure of cube root of 54
assert c**3<54<(c+Q(1,10**12))**3
assert 27/R==Q(450,71)
assert 3*c-8>(R/c)**3 and 3*R-4*R**3/27>1
assert 5*R/c<Q(57,10) and R/c<Q(113,100)
U=10**11                 # subdivision grid
H=10**23                 # exponential grid
J=1800                   # linear forms inside exp
assert 2*H<2**23*factorial(23)

def expint(a,d):
    """Integers bracketing H*exp(a/d)."""
    assert d>0 and abs(a)<=64*d
    if a<0:
        l,u=expint(-a,d)
        return H*H//u,-(-H*H//l)
    s=4 if a<=8*d else 7
    d <<= s
    l=H
    for j in range(22,0,-1):
        l=H+a*l//(d*j)
    u=l+3
    for _ in range(s):
        l,u=l*l//H,-(-u*u//H)
    return l,u

@lru_cache(40000)
def coarse(z):
    return expint(z,10000)

def exp_site(v):
    # split v/(J*U) into a grid value and a remainder less than 1/10000
    assert abs(v)<=64*J*U
    d=J*U//10000
    z,r=divmod(v,d)
    L,Hh=coarse(z)
    a=H
    for n in range(5,0,-1):
        a=H+a*r//(J*U*n)
    return L*a//H,-(-Hh*(a+3)//H)
assert 2*H<10000**6*factorial(6) and (J*U)%10000==0

def exp_lo(x):
    return Q(expint(x.numerator,x.denominator)[0],H)

def exp_hi(x):return Q(expint(x.numerator,x.denominator)[1],H)
delta=Q(57,1000)
assert R/c/20<delta
assert 2*exp_hi(Q(-115,100))+delta<(c/R)**3
for b0 in (Q(-115,100),Q(-26,100)):
    assert exp_lo(Q(72,100)+Q(94,100)*b0)>2*exp_hi(b0)+delta
assert exp_hi(Q(-26,100))<(c/R)**2
assert exp_lo(Q(2))>Q(57,10)
assert exp_lo(Q(3,10))*c>R
assert exp_lo(Q(1))>Q(9,4)

@lru_cache(None)
def endpoint(S,k):
    """Fourth-power upper bound on q^k B(q,S) for 1<=q<=R/c."""
    A=R*S-1
    assert c*A>8*R*(R/c)**2
    def der(q):
        return (k+1)*R*A-(k+2)*c*A*q+8*(2-k)*R*q**3+8*(k-1)*c*q**4
    l=Q(1); h=R/c
    assert der(h)<0
    if der(l)<=0:
        h=l
    else:
        for _ in range(44):
            m=(l+h)/2
            if der(m)>0:l=m
            else:h=m
    assert A-8*h**3>0
    # Compare fourth powers for the fractional slopes.
    K=4*k
    assert K.denominator==1
    return h**(int(K)+4)*(2*S*(R-c*l)/(A-8*h**3))**4

def scalar(case):
    cent,(p,l,r,Rnum,tmax,*pars,lines)=case
    assert all(type(i)==int for i in [cent,p,l,r,Rnum,tmax,*pars])
    assert p in range(1,8) and cent in (0,1) and 0<=l<r<=2700
    assert len(pars)==6
    if p==1:assert pars[1]==pars[2] and pars[3]==pars[4] and pars[5]==0
    assert Rnum==10**6*R and 0<tmax<=120000
    t=Q(tmax,10**6)
    assert c*exp_lo(t)>R
    floor=Q(-11,10) if p==4 else -4
    for h in [l,r]:
        S=3+Q(h,1000)
        assert endpoint(S,Q(0))<exp_lo(Q(-26,100))**4
        for K,left,right in lines:
            assert all(type(v)==int for v in (K,left,right)) and 0<=K<=7200 and (K==0 or K>=4)
            k=Q(K,4)
            v=Q(left if h==l else right,10**6)
            assert v-k*t>=floor and exp_lo(v/4)**16>endpoint(S,k)
    return len(lines)*2

I=range(4)
edges=list(permutations(I,2))
def is_tree(t):
    d={j:i for i,j in t}
    if len(d)!=3:return False
    for j in I:
        for _ in range(3):j=d.get(j,j)
        if j in d:return False
    return True
trees=[t for t in combinations(edges,3) if is_tree(t)]
assert len(trees)==64 and all(sum(e in t for t in trees)==16 for e in edges)
def plus(*args):return tuple(map(sum,zip(*args)))
def times(s,a):return tuple(s*v for v in a)
def sub(a,b):return plus(a,times(-1,b))
N=16
unit=[tuple(int(i==j) for j in range(N)) for i in range(N)]
X=dict(zip(edges,unit))
S,T,B,Y=unit[12:]
O=times(0,S)
def edge_sum(t):return plus(*(X[e] for e in t))
W=[times(-1,edge_sum(t)) for t in trees]
C=[]
for h in I:
    i,j,k=[a for a in I if a!=h]
    C.extend([edge_sum([(i,j),(j,k),(k,i)]),edge_sum([(j,i),(k,j),(i,k)])])

def integer(z):
    assert z%1==0
    return int(z)
def sparse(f,L):
    return [(i,integer(v*L)) for i,v in enumerate(f) if v]

def model(case):
    center,(p,l,r,_,tmax,*pars,lines)=case
    # Each row is a constant, a linear form and (form, coefficient) terms.
    u=sub(X[0,2],X[0,1]);v=sub(X[0,3],X[0,1])
    w=sub(X[2,0],X[1,0]);t=sub(X[2,0],X[3,0]);z=sub(X[2,0],X[0,1])
    if p<4:
        swap=[1,0,2,3] if p==2 else [1,0,3,2]
        reps=[(0,1),(0,2),(0,3),(2,0),(3,0),(2,3)]
        chi=plus(*(times(Q(wt,100),sub(X[i,j],X[swap[i],swap[j]])) for wt,(i,j) in zip(pars,reps)))
        a=plus(B,times(-Q(1,4),Y),chi)
        d=1
    elif p==4:
        a=sub(times(4,B),times(Q(1,6),plus(C[0],C[1],times(3,C[2]),times(3,C[3]))))
        d=Q(27,16)
    else:
        a=O
        d=1
    pos=[w,O,t,z,sub(a,u),sub(plus(a,v,t),plus(u,w))]
    neg=[u,plus(v,t),sub(a,w),sub(plus(a,t),w),sub(plus(a,z),plus(u,w)),a]
    mean=times(Q(1,2),plus(*neg[:2])) if center else times(Q(1,6),plus(*neg))
    coord=[sub(e,mean) for e in neg]+unit[:12]
    costs=[1,1,d,2*d,d,2*d]+[1]*12
    rows=[(0,O,list(zip([sub(e,mean) for e in pos],[1,2,2,1,d,d]))),
          (-1,O,[(e,Q(1,64)) for e in W])]
    if p==5:
        g=Q(1,20)
        terms=[w,O,t,z,O,times(-1,w),sub(t,w),sub(z,plus(u,w))]
        rows[0]=(0,O,list(zip(terms,[1,2,2,1,2*g,g,2*g,g])))
        coord=[u,tuple(plus(v,t)),times(-1,u),sub(plus(v,t),plus(u,w)),O,O]+unit[:12]
        costs=[1,1,g,g,0,0]+[1]*12
    if p==7:
        rows[0]=(-Q(72,100),sub(Y,times(Q(94,100),B)),[])
        coord=[O]*6+unit[:12]
        costs=[0]*6+[1]*12
    rows.extend([(-R**3/54,O,[(e,Q(1,2)) for e in C[2*i:2*i+2]]) for i in I])
    rows.append((-1,O,[(sub(e,times(Q(3,10),T)),Q(1,8)) for e in C]))
    rows.extend([(-3,times(-1,S),[(X[i,j],1) for j in I if j!=i]) for i in I])
    rows.extend([(3,S,[]) for _ in I])  # chords subtracted in replay
    rows.extend([(-v,f,[]) for f,v in [
        (S,Q(r,1000)),(times(-1,S),-Q(l,1000)),(T,Q(tmax,100000)),
        (times(-1,T),0),(B,-Q(26,100)),(times(-1,B),Q(11,10) if p==4 else 4)]])
    for K,L,Hr in lines:
        k=Q(K,4)
        rate=Q(Hr-L,1000*(r-l))
        rows.append((-Q(L,10**6)+rate*Q(l,1000),plus(B,times(Q(k,10),T),times(-rate,S)),[]))
    if p<4:
        rows.append((-1,O,[(plus(C[i],C[j],times(-Q(3,2),Y)),Q(1,4)) for i in (0,1) for j in (2,3)]))
    elif p==7:
        rows.append((-1,O,[(sub(C[i],times(3,Y)),Q(1,2)) for i in (2,3)]))
    else:
        rows.append((-Q(49,100),times(-1,Y),[]))
    rows.append((-Q(49,100),Y,[]))
    if p<4:
        for a in (X[0,1],X[1,0]):rows.append((-Q(72,100),times(-1,a),[]))
    elif p==4:rows.append((-Q(85,100),times(-1,X[0,1]),[]))
    elif p in (5,7):rows.append((Q(85,100),X[0,1],[]))
    else:rows.append((Q(72,100),X[1,0],[]))
    D=lcm(J,54*10**6,64,(r-l)*10**6)
    rr=[(integer(h*D),sparse(f,D),[(sparse(e,J),integer(v*D)) for e,v in terms])
        for h,f,terms in rows]
    return D,rr,[sparse(e,J) for e in coord],[integer(a*D) for a in costs]

@lru_cache(50000)
def chord(l,h):
    assert -64*U<=l<h<=64*U
    a,b=expint(l,U)[1],expint(h,U)[1]
    sl=-((a-b)*U//(h-l))
    return a*U-sl*l,sl

@lru_cache(None)
def prepare(header):
    case=json.loads(header)
    return case,model(case)

def batch(task):
    header,pack=task
    case,(D,rows,coord,costs)=prepare(header)
    m=len(rows)
    best=Q(1)
    def cut(record,lo=None,hi=None,outer=None):
        nonlocal best
        k=record[0]
        assert 1<=k<=11
        scale=10**k
        site=[v*(U//scale) for v in record[1:17]]
        mu=record[17:]
        assert min(mu)>=0 and len(mu)==(m if outer else m+36)
        radii=[240]*16 if outer else [15]*12+[27,12,40,12] # in tenths
        val=0
        grad=[0]*16
        # Lower bound = (val + U grad . X)/(scale D J U H).
        for j in range(m):
            weight=mu[j]
            if not weight:continue
            if outer and (j==0 or 11<=j<15):continue
            if outer and outer[0]==6 and j>=23+len(case[1][-1]):continue
            h,f,terms=rows[j]
            val+=weight*h*J*U*H
            for i,y in f:grad[i]+=weight*y*J*H
            for form,coef in terms:
                v=sum(y*site[i] for i,y in form)
                low,high=exp_site(v)
                error=(high-low)*(J*U+abs(v)+24*U*sum(abs(y) for i,y in form))
                mul=weight*coef
                val+=mul*(low*(J*U-v)-error)
                a=mul*low
                for i,y in form:grad[i]+=a*y
        if outer:
            index,sign,bound=outer
            assert mu[0]==scale
            val-=bound*scale*D*J*H
            for i,y in coord[index]:grad[i]+=sign*scale*y*D*H
        else:
            for h,f in enumerate(coord):
                left,right=lo[h],hi[h]
                up,dn=mu[m+h]*D,mu[m+18+h]*D
                beta=costs[h]*mu[0 if h<6 else 11+(h-6)//3]
                val+=(dn*left-up*right)*H*J
                slope=(up-dn)*H
                if beta:
                    a,b=chord(left,right)
                    val-=beta*a*J
                    slope-=beta*b
                if slope:
                    for i,y in f:grad[i]+=slope*y
        num=10*val-U*sum(v*abs(w) for v,w in zip(radii,grad))
        den=10*scale*D*J*U*H
        assert 10**7*num>den,(case[1][:3],num,den)
        if num*best.denominator<den*best.numerator:best=Q(num,den)
    for record,L,Hr,outer in pack:
        cut(list(map(int,record.split())),L,Hr,outer)
    return tuple(case[1][:3]),best

def jobs(paths,account):
    ends={p:(330 if p==1 else 0) for p in range(1,8)}
    for path in paths:
        with lzma.open(path,'rb') as data:
            header=next(data)
            case=json.loads(header)
            stats=Counter(scalar=scalar(case))
            p,l,r=case[1][:3]
            assert ends[p]==l
            ends[p]=r
            pack=[]
            lo=[];hi=[]
            for i in range(7):
                for sign in (1,-1):
                    token,record=next(data).split(maxsplit=1)
                    a=int(token)
                    pack.append((record,None,None,(i,sign,a)))
                    (lo if sign>0 else hi).append(sign*a)
                    stats['initial']+=1
                assert -64*U<=lo[i]<hi[i]<=64*U
            assert 2*lo[6]>=-3*U and 2*hi[6]<=3*U
            stack=[(lo[:6]+lo[6:]*12,hi[:6]+hi[6:]*12,0)]
            depth=0
            for line in data:
                L,Hr,d=stack.pop()
                if line.count(b' ')==1:
                    j,q=map(int,line.split())
                    assert 0<=j<18 and L[j]<q<Hr[j]
                    stats['negative' if j<6 else 'entry']+=1
                    new=L.copy();new[j]=q
                    stack.append((new,Hr,d+1))
                    new=Hr.copy();new[j]=q
                    stack.append((L,new,d+1))
                else:
                    pack.append((line,L,Hr,None))
                    stats['leaves']+=1
                    depth=max(depth,d)
                    if len(pack)>=1200:
                        yield header,pack
                        pack=[]
            assert not stack and stats['leaves']==1+stats['negative']+stats['entry']
            if pack:yield header,pack
            account[p,l,r]=stats,depth
    assert ends=={p:(330 if p in (2,3) else 2700) for p in range(1,8)}

def main():
    files=sorted((Path(__file__).resolve().parent/'proof').glob('*.xz'))
    workers=int(sys.argv[1]) if len(sys.argv)>1 else 4
    account={};margins={};totals=Counter()
    with Pool(workers) as pool:
        for key,best in pool.imap_unordered(batch,jobs(files,account)):
            margins[key]=min(best,margins.get(key,Q(1)))
    print('group lower upper comparisons leaves depth lower_margin_in_1e-10')
    for key,(stats,depth) in sorted(account.items()):
        totals.update(stats)
        print(*key,stats['scalar'],stats['leaves'],depth,10**10*margins[key]//1)
    print('Totals',dict(totals),'maximum depth',max(t[1] for t in account.values()))
    print('PASS. Finite inequalities for 450/71.')
if __name__=='__main__':main()
