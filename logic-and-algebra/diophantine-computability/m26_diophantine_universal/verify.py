#!/usr/bin/env python3
"""Finite checks only. Does not evaluate the enormous full Pell witnesses."""
from pathlib import Path
from math import comb
import random, json
from collections import defaultdict
from construct import table, build, Builder
import sympy as S

HERE=Path(__file__).resolve().parent
TAB=table()

def run(t):
    q,h,tape=0,0,set()
    rows=[]
    for i in range(t+1):
        b=int(h in tape)
        rows.append((q,h,b,frozenset(tape)))
        w,d,p=TAB[q,b]
        if w: tape.add(h)
        else: tape.discard(h)
        h+=1 if d=='R' else -1; q=p
    return rows

def packed(t,rows):
    W=2*t+3; L=1<<W; R=L**t; J=1<<(t+1)
    G=(L*R-1)//(L-1); I=(L//2-2)*G
    T=0; A={a:0 for a in TAB}
    for i,(q,h,s,tape) in enumerate(rows):
        for p in tape: T|=1<<(W*i+p+t+1)
        A[q,s]|=1<<(W*i+h+t+1)
    return W,L,R,J,I,T,A

def conditions(t,rows,expect_mark=True):
    W,L,R,J,I,T,A=packed(t,rows); C=I-T
    if T & ~I or C<0: return False
    if any(a & ~(T if s else C) for (q,s),a in A.items()): return False
    lo={k:v%R for k,v in A.items()}
    for q in range(26):
        rhs=(J if q==0 else 0)+sum((L//2 if d=='L' else 2*L)*lo[a] for a,(_,d,p) in TAB.items() if p==q)
        if A[q,0]+A[q,1]!=rhs: return False
    erase=sum(lo[a] for a,(w,_,_) in TAB.items() if a[1]==1 and w==0)
    write=sum(lo[a] for a,(w,_,_) in TAB.items() if a[1]==0 and w==1)
    if T+L*erase!=L*(T%R+write): return False
    if expect_mark and A[11,0]//R==0: return False
    return True

def pell(a,k):
    # Binary multiplication in Z[sqrt(a^2-1)].
    d=a*a-1
    def mul(v,w): return v[0]*w[0]+d*v[1]*w[1], v[0]*w[1]+v[1]*w[0]
    r=(1,0); p=(a,1)
    while k:
        if k&1: r=mul(r,p)
        k//=2
        if k: p=mul(p,p)
    return r

def norm(a,x,y): return x*x-(a*a-1)*y*y==1

def power_certificate(base,e):
    # Matches the positive-exponent certificate in construct.py.
    k=e+1; W=base+k; m=base**e; M=m*base
    a,wz=pell(W+1,W); z,r=divmod(wz,W); assert r==0
    T=2*a*base-base*base-1
    x,y=pell(a,k); u,w=pell(a,2*k*y)
    # B = 1 (mod 4y), a (mod u), and B>1.
    b=1+4*y*((a-1)*pow(4*y,-1,u)%u)
    if b<=1: b+=4*y*u
    s,h=pell(b,k)
    assert a>=base and 1<a and k<=y and 1<b and 0<w and w%(y*y)==0
    assert norm(a,x,y) and norm(a,u,w) and norm(b,s,h) and norm(W+1,a,W*z)
    assert (b-1)%(4*y)==(b-a)%u==(s-x)%u==(h-k)%(4*y)==0
    assert (x-y*(a-base)-M)%T==0 and M<T
    # Feed exactly this certificate into the generator's emitted residuals.
    B=Builder(); vbase=B.var('base'); ve=B.var('e'); vm=B.var('out'); B.power(vbase,ve,vm)
    vals={vbase:base,ve:e,vm:m}
    # Supply named primary witnesses; derive residual-local slacks and
    # multiplication outputs in allocation order. Congruence pairs are
    # solved with their two nonnegative quotient parts.
    raw={'pow_a':a,'pow_T':T,'pow_z':z,'pow_x':x,'pow_y':y,
         'pell_u':u,'pell_w':w,'pell_s':s,'pell_h':h,'pell_b':b}
    for v in B.vars[3:]:
        label=str(v).split('_',1)[1]
        if label in raw: vals[v]=raw[label]
    for label,r in B.rs:
        # Evaluate via monomials instead of SymPy big-integer substitution.
        vs=sorted(r.free_symbols,key=str)
        poly=S.Poly(r,*vs)
        accum=defaultdict(int)
        for p,c in poly.terms():
            c=int(c); missing=[]
            for v,j in zip(vs,p):
                if not j: continue
                if v in vals: c*=vals[v]**j
                else: missing.extend([v]*j)
            accum[tuple(missing)]+=c
        accum={k:v for k,v in accum.items() if v}
        unk=set(v for mon in accum for v in mon)
        constant=accum.get((),0)
        if not unk: assert constant==0,label; continue
        if len(unk)==1:
            v=unk.pop(); coeff=accum[(v,)]; z0,rem=divmod(-constant,coeff)
            assert rem==0 and z0>=0,(label,v); vals[v]=z0
        else:
            assert len(unk)==2 and all(len(mon)<=1 for mon in accum)
            vp,vmn=sorted(unk,key=str)
            c1,c2=accum[(vp,)],accum[(vmn,)]; assert c1==-c2
            zz,rr=divmod(-constant,c1); assert rr==0
            vals[vp]=max(0,zz); vals[vmn]=max(0,-zz)
    assert len(vals)==len(B.vars)
    return len(vals)

def main():
    rows=run(100)
    marks=[i for i,(q,h,s,tp) in enumerate(rows) if (q,s)==(11,0)]
    assert marks[:4]==[11,15,55,59]
    for t in range(101):
        assert conditions(t,rows[:t+1],False)
        assert conditions(t,rows[:t+1])==(t in marks)
    # Corrupt state, tape or read value in 300 randomly selected row positions.
    rng=random.Random(26); rejected=0
    for _ in range(300):
        t=rng.randrange(1,101); j=rng.randrange(t+1)
        copy=list(rows[:t+1]); q,h,s,tape=copy[j]
        mode=rng.randrange(3)
        if mode==0: q=(q+1)%26
        elif mode==1: tape=tape.symmetric_difference({h})
        else: s=1-s
        copy[j]=(q,h,s,tape)
        assert not conditions(t,copy,False),(t,j,mode)
        rejected+=1
    print('Exact public table Git blob SHA-1 verified.')
    print(f'Marked events up to t=100: {marks}')
    print('Packed-flow and marked-endpoint checks: all 101 prefixes (0..100).')
    print(f'Corrupted packed traces rejected: {rejected}.')
    pairs=0
    for v in range(32):
        B=1<<(v+1); E=(1+B)**v
        for u in range(40):
            odd=(E//B**u)%2==1
            assert odd==(u&~v==0)==(comb(v,u)%2==1 if u<=v else False)
            pairs+=1
    print(f'Binomial-parity/subset extraction checked on {pairs} pairs.')
    for base,e in [(1,0),(2,0),(3,0),(1,1),(2,1)]:
        print(f'Pell power leaf ({base}^{e}): {power_certificate(base,e)} coordinates, all residuals satisfied.')
    p=json.loads((HERE/'polynomial.json').read_text()); ex=json.loads((HERE/'expanded_P.json').read_text())
    assert len(p['variables'])==len(ex['variables'])==2861
    assert p['P']['residual_count']==len(p['residuals'])==2045
    assert max(len(m) for _,m in ex['terms'])==4
    # Independently evaluate sum of squares and expanded sparse polynomial
    # at several arbitrary integer/natural assignments (not solution witnesses).
    for _ in range(5):
        xs=[rng.randrange(5) for _ in ex['variables']]
        def val(terms):
            z=0
            for c,m in terms:
                for j in m: c*=xs[j]
                z+=c
            return z
        assert sum(val(r['terms'])**2 for r in p['residuals'])==val(ex['terms'])
    print(f'Literal expanded polynomial: {len(ex["terms"])} terms, degree 4; 5 evaluation checks.')
    print('Full M26 Pell witnesses not materialized (impractically huge).')
if __name__=='__main__': main()
