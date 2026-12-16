#!/usr/bin/env python3
"""Exact finite-field count (any prime power q); independent exhaustive checks for q=2,3.
Only the direct enumerator uses field arithmetic and requires prime q.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from collections import Counter, defaultdict
from math import comb
import json

@lru_cache(None)
def gb(q,n,k):
    if k<0 or n<0 or k>n: return 0
    if k==0 or k==n: return 1
    return gb(q,n-1,k-1)+q**k*gb(q,n-1,k)

@lru_cache(None)
def gl(q,k):
    if k<0: return 0
    out=1
    for j in range(k): out*=q**k-q**j
    return out

@lru_cache(None)
def sp(q,n):
    if n<0: return 0
    out=q**(n*n)
    for j in range(1,n+1): out*=q**(2*j)-1
    return out

@lru_cache(None)
def emb(q,n,d,s):
    if min(n,d,s)<0 or 2*s>d or d-s>n: return 0
    h=d-2*s
    out=sp(q,n)//sp(q,n-s)
    for j in range(h): out*=q**(2*(n-s)-j)-q**j
    return out

@lru_cache(None)
def subtypes(q,n,m,w):
    if m<0 or w<0 or 2*w>m or m-w>n: return 0
    h=m-2*w
    return emb(q,n,m,w)//(sp(q,w)*gl(q,h)*q**(2*w*h))

@lru_cache(None)
def chain(q,d,w,steps):
    """Rank/2 law for fixed alternating form of rank 2w plus steps uniform wedges."""
    if d<0 or w<0 or 2*w>d: return ()
    p=[F(0)]*(d//2+1); p[w]=F(1)
    for _ in range(steps):
        out=[F(0)]*len(p)
        for i,v in enumerate(p):
            if not v: continue
            f=d-2*i
            up=(1-F(1,q**f))*(1-F(q,q**f)) if f>=2 else F(0)
            down=F(1,q**(2*f+1))*(1-F(1,q**(2*i))) if i else F(0)
            out[i]+=v*(1-up-down)
            if up: out[i+1]+=v*up
            if down: out[i-1]+=v*down
        p=out
    assert sum(p)==1
    return tuple(p)

@lru_cache(None)
def conditional(q,d,t,w,u):
    """Distribution (i,v) of residual half-rank and dim(ker A intersect U)."""
    out={}
    for i in range(d//2+1):
        m=[]
        for j in range(t+1):
            ch=chain(q,d-j,w,u)
            m.append(F(gb(q,t,j),q**(2*u*j))*(ch[i] if i<len(ch) else 0))
        for v in range(t+1):
            p=sum((-1)**(j-v)*q**comb(j-v,2)*gb(q,j,v)*m[j] for j in range(v,t+1))
            assert p>=0,(q,d,t,w,u,i,v,p)
            if p: out[i,v]=p
    assert sum(out.values())==1
    return out

@lru_cache(None)
def triple(q,a,b,u,w):
    """Uniform cross-block distribution (s,t1,t0), for diagonal ranks 2u,2w."""
    h1,h0=a-2*u,b-2*w
    out=defaultdict(F)
    for k in range(min(h1,b)+1):
        pb=F(gb(q,h1,k)*gb(q,b,k)*gl(q,k),q**(h1*b))
        d=b-k
        for t in range(min(h0,d)+1):
            m=d-t
            if m>2*w: continue
            for z in range(m//2+1):
                num=gb(q,h0,t)*subtypes(q,w,m,z)*q**(m*(h0-t))
                if not num: continue
                pk=F(num,gb(q,b,d))
                for (i,v),p in conditional(q,d,t,z,u).items():
                    out[u+k+i,h1-k,v]+=pb*pk*p
    assert sum(out.values())==1,(q,a,b,u,w,out)
    return dict(out)

@lru_cache(None)
def likelihood(q,n,a,b,u,w,s,t1,t0):
    r=a+b-2*s; c=r-t1-t0
    num=0
    for l in range(r+1):
        count=0
        for k in range(min(l,t0,t1)+1):
            if 0<=l-k<=c:
                count+=gb(q,t0,k)*gb(q,t1,k)*gl(q,k)*gb(q,c,l-k)*q**((l-k)*(t0+t1-k))
        num+=count*emb(q,n,a+b-l,s)
    return F(q**(a*b)*num,emb(q,n,a,u)*emb(q,n,b,w))

def tv(q,n,a,b,u,w):
    p=triple(q,a,b,u,w)
    result=F(0); mass=F(0)
    for (s,t1,t0),v in p.items():
        l=likelihood(q,n,a,b,u,w,s,t1,t0)
        mass+=v*l; result+=v*max(0,1-l)
    assert mass==1
    return result

# Independent Gaussian elimination and direct enumeration over prime fields.
def rank(M,q):
    M=[list(x) for x in M]; m=len(M); n=len(M[0]) if m else 0; r=0
    for j in range(n):
        p=next((i for i in range(r,m) if M[i][j]%q),None)
        if p is None: continue
        M[p],M[r]=M[r],M[p]; z=pow(M[r][j]%q,-1,q)
        M[r]=[(v*z)%q for v in M[r]]
        for i in range(r+1,m):
            c=M[i][j]%q
            if c: M[i]=[(x-c*y)%q for x,y in zip(M[i],M[r])]
        r+=1
    return r

def J(d,u,q):
    H=[[0]*d for _ in range(d)]
    for i in range(u): H[2*i][2*i+1]=1; H[2*i+1][2*i]=-1%q
    return H

def invs(M,a,b,u,w,q):
    H1,H0=J(a,u,q),J(b,w,q)
    C=[H1[i]+list(M[i]) for i in range(a)]+[[(-M[i][j])%q for i in range(a)]+H0[j] for j in range(b)]
    t1=a-2*u-rank(M[2*u:],q)
    t0=b-2*w-rank([list(x[2*w:]) for x in M],q)
    return rank(C,q)//2,t1,t0

def enumerate_triple(q,a,b,u,w):
    c=Counter()
    for xs in product(range(q),repeat=a*b):
        M=[xs[i*b:(i+1)*b] for i in range(a)]
        c[invs(M,a,b,u,w,q)]+=1
    return {k:F(v,q**(a*b)) for k,v in c.items()}

def pairing(x,y,q):
    return sum(x[i]*y[i+1]-x[i+1]*y[i] for i in range(0,len(x),2))%q

def frames(q,n,b,w):
    vectors=list(product(range(q),repeat=2*n)); H=J(b,w,q)
    def rec(cols):
        if len(cols)==b:
            yield cols; return
        j=len(cols)
        for v in vectors[1:]:
            if all(pairing(x,v,q)==H[i][j] for i,x in enumerate(cols)) and rank(cols+[v],q)==j+1:
                yield from rec(cols+[v])
    yield from rec([])

def target(n,a,u):
    ix=list(range(2*u))+[2*i for i in range(u,u+a-2*u)]
    return [tuple(int(j==i) for j in range(2*n)) for i in ix]

def check_frames(q,n,a,b,u,w):
    Y=target(n,a,u); count=Counter()
    for X in frames(q,n,b,w):
        M=[tuple(pairing(y,x,q) for x in X) for y in Y]
        count[invs(M,a,b,u,w,q)]+=1
    total=sum(count.values()); assert total==emb(q,n,b,w)
    p=triple(q,a,b,u,w)
    assert set(count)<=set(p)
    for k,v in p.items(): assert F(count[k],total)==v*likelihood(q,n,a,b,u,w,*k)
    return total

def finite_eta(q,k):
    out=F(1)
    for i in range(1,k+1): out*=1-F(1,q**(2*i))
    return out

def finite_gamma(q,k):
    out=F(1)
    for i in range(1,k+1): out*=1-F(1,q**i)
    return out

def profile(q,e,cut=45):
    theta=finite_gamma(q,2*cut)/finite_eta(q,cut)
    if e>=0: return theta*(1-finite_eta(q,cut)/finite_eta(q,e))
    return sum(theta*F(1,q**(j*(2*j-1)))/finite_gamma(q,2*j) for j in range(-e))

def main():
    cases=matrices=frame_cases=frame_count=0
    for q in (2,3):
        for a in range(1,5):
            for b in range(1,5):
                if q**(a*b)>70000: continue
                for u in range(a//2+1):
                    for w in range(b//2+1):
                        actual=enumerate_triple(q,a,b,u,w); predicted=triple(q,a,b,u,w)
                        assert actual==predicted,(q,a,b,u,w,actual,predicted)
                        assert predicted=={(s,t0,t1):p for (s,t1,t0),p in triple(q,b,a,w,u).items()}
                        cases+=1; matrices+=q**(a*b)
                        for n in range(max(a-u,b-w),max(a-u,b-w)+2): tv(q,n,a,b,u,w)
    for q,n in [(2,1),(2,2),(3,1),(3,2)]:
        for a in range(1,min(2*n,3)+1):
            for b in range(1,min(2*n,3)+1):
                for u in range(a//2+1):
                    for w in range(b//2+1):
                        if not emb(q,n,a,u) or not emb(q,n,b,w) or emb(q,n,b,w)>15000: continue
                        frame_count+=check_frames(q,n,a,b,u,w); frame_cases+=1
    print('Direct cross-block cases:',cases,'matrices:',matrices,flush=True)
    print('Independent frame cases:',frame_cases,'frames:',frame_count,flush=True)
    rows=[]
    for e in (-1,0,1):
        for a in (4,8,12,16,24):
            # Both radicals diverge, both restricted ranks diverge, e fixed.
            b=a; u=w=a//4; n=a+e
            exact=tv(2,n,a,b,u,w)
            rows.append(dict(q=2,e=e,a=a,b=b,rankH1=2*u,rankH0=2*w,radical=a-2*u,TV=float(exact),limit=float(profile(2,e)),error=float(abs(exact-profile(2,e)))))
            print('profile',rows[-1],flush=True)
    # Boundary comparison: both spaces Lagrangian, so slacks vanish.
    for a in (4,8,12,16,24):
        exact=tv(2,a,a,a,0,0)
        rows.append(dict(q=2,e=0,a=a,b=a,rankH1=0,rankH0=0,radical=a,TV=float(exact),limit=None,error=None))
    # A genuine asymmetric example: one frame totally isotropic, other rank 2k.
    for a in (4,8,12,16,24):
        b=a+2*(a//4); n=(a+b)//2; u=0; w=(b-a)//2+(a//4)
        exact=tv(2,n,a,b,u,w)
        rows.append(dict(q=2,e=0,a=a,b=b,rankH1=0,rankH0=2*w,radical=a,TV=float(exact),limit=float(profile(2,0)),error=float(abs(exact-profile(2,0)))))
    summary=dict(exhaustive_cross_block_cases=cases,exhaustive_cross_blocks=matrices,independent_frame_cases=frame_cases,independent_frames=frame_count,profile_examples=rows)
    with open('verification.json','w') as f: json.dump(summary,f,indent=2)
    print('All checks passed.',flush=True)
if __name__=='__main__': main()
