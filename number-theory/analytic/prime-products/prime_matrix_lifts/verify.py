#!/usr/bin/env python3
"""Exact finite algebra tests and constructive prime-lift certificates.
No GRH computation or asymptotic verification is claimed.
"""
import argparse, json, math, itertools, collections
from pathlib import Path
I=(1,0,0,1); U=(1,1,0,1); L=(1,0,1,1)

def mul(A,B,q=None):
    a,b,c,d=A; e,f,g,h=B
    C=(a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h)
    return tuple(x%q for x in C) if q else C

def det(A): return A[0]*A[3]-A[1]*A[2]

def inverse(A,q):
    a,b,c,d=A; e=pow(det(A),-1,q)
    return tuple(x*e%q for x in (d,-b,-c,a))

def product(word,q=None):
    A=I
    for T in word: A=mul(A,T,q)
    return A

def D1(t): return (t,0,0,1)
def D2(t): return (1,0,0,t)
def upper(t): return (1,t,0,1)
def lower(t): return (1,0,t,1)

def prefix_table(m):
    if m==1: return {tuple(x%1 for x in I): ()}
    i=tuple(x%m for x in I); tab={i:()}; todo=collections.deque([i])
    while todo:
        A=todo.popleft()
        for g,T in [('U',U),('L',L)]:
            B=mul(A,T,m)
            if B not in tab: tab[B]=tab[A]+(g,); todo.append(B)
    return tab

TABLE={m:prefix_table(m) for m in (1,2,3,6)}

def prime_divisors(q):
    ps=[]; p=2
    while p*p<=q:
        if q%p==0:
            ps.append(p)
            while q%p==0: q//=p
        p+=1 if p==2 else 2
    if q>1: ps.append(q)
    return ps

def crt_squarefree(res):
    mod=math.prod(p for p,a in res)
    return sum(a*(mod//p)*pow(mod//p,-1,p) for p,a in res)%mod

def chart(M,q):
    """Return positive fixed prefix and six unit parameters for the word."""
    assert q>=2 and math.gcd(det(M),q)==1
    M=tuple(x%q for x in M); delta=det(M)%q; m=math.gcd(q,6)
    if m==1: prefix=()
    else:
        M0=(0,-delta,1,delta)
        B0=mul(M,inverse(M0,m),m)
        prefix=TABLE[m][B0]
    B=product([U if g=='U' else L for g in prefix],q)
    A=mul(inverse(B,q),M,q)
    a,b,c,d=A; ps=prime_divisors(q)
    t=crt_squarefree([(p,1 if p in (2,3) else next(v for v in range(1,p) if (c+v*a)%p)) for p in ps])
    N=mul(lower(t),A,q); a,b,c,d=N
    assert math.gcd(c,q)==1
    r=crt_squarefree([(p,next(v for v in range(1,p) if (v-a)%p and (v*d-delta)%p)) for p in ps])
    s=delta*pow(r,-1,q)%q
    y=c*pow(r,-1,q)%q
    x=(a-r)*pow(c,-1,q)%q
    z=(d-s)*pow(y*s,-1,q)%q
    assert all(math.gcd(v,q)==1 for v in (-t,x,y,z,r,s))
    assert product([lower(-t),upper(x),lower(y),upper(z),D1(r),D2(s)],q)==A
    h=[pow(-t,-1,q),x,pow(y,-1,q),z,r]
    gs=[h[0]]+[h[i]*pow(h[i-1],-1,q)%q for i in range(1,5)]+[s]
    assert all(math.gcd(g,q)==1 for g in gs)
    assert product([U if g=='U' else L for g in prefix]+[D1(gs[0]),L,D1(gs[1]),U,D1(gs[2]),L,D1(gs[3]),U,D1(gs[4]),D2(gs[5])],q)==M
    return prefix,gs

def primes(n):
    arr=bytearray(b'\1')*(n+1); arr[:2]=b'\0\0'
    for p in range(2,math.isqrt(n)+1):
        if arr[p]: arr[p*p:n+1:p]=b'\0'*((n-p*p)//p+1)
    return [p for p in range(2,n+1) if arr[p]]

def distinct_product(pool,q,k,a):
    """Exact subset DP; stores one witness per (length,residue)."""
    dp=[{1%q:()}]+[{} for _ in range(k)]
    for p in pool:
        for j in range(k,0,-1):
            for v,w in dp[j-1].items():
                u=v*p%q
                if u not in dp[j]: dp[j][u]=w+(p,)
        if a in dp[k]: return dp[k][a]
    raise ValueError(f'no length-{k} product for residue {a} in finite pool')

def lift(M,q,X,k,forbidden):
    prefix,gs=chart(M,q)
    pool=[p for p in primes(X) if 2*p>X and p<X and math.gcd(p,q)==1]
    used=set(forbidden); blocks=[]
    for g in gs:
        w=distinct_product([p for p in pool if p not in used],q,k,g)
        blocks.append(w); used.update(w)
    vals=[math.prod(w) for w in blocks]
    A=product([U if g=='U' else L for g in prefix]+[D1(vals[0]),L,D1(vals[1]),U,D1(vals[2]),L,D1(vals[3]),U,D1(vals[4]),D2(vals[5])])
    ps=[p for b in blocks for p in b]
    assert len(ps)==6*k==len(set(ps)); assert not set(ps)&set(forbidden)
    assert all(2*p>X and p<X and math.gcd(p,q)==1 for p in ps)
    assert tuple(x%q for x in A)==tuple(x%q for x in M)
    assert min(A)>0 and det(A)==math.prod(ps) and math.gcd(*A)==1
    assert max(A)<=2**(len(prefix)+4)*det(A)
    return {'modulus':q,'cutoff':X,'k':k,'target':M,'prefix':prefix,'unit_parameters':gs,'prime_blocks':blocks,'lift':A,'determinant':det(A)}

def verify_certificate(c):
    q=c['modulus']; X=c['cutoff']; k=c['k']; b=c['prime_blocks']; ps=[p for w in b for p in w]
    assert len(b)==6 and all(len(w)==k for w in b)
    assert len(ps)==len(set(ps)) and set(ps)<=set(primes(X))
    assert all(X<2*p and p<X and math.gcd(p,q)==1 for p in ps)
    v=[math.prod(w) for w in b]; prefix=c['prefix']; assert set(prefix)<=set('UL')
    A=product([U if g=='U' else L for g in prefix]+[D1(v[0]),L,D1(v[1]),U,D1(v[2]),L,D1(v[3]),U,D1(v[4]),D2(v[5])])
    assert tuple(c['lift'])==A and min(A)>0 and det(A)==c['determinant']==math.prod(ps)
    assert tuple(x%q for x in A)==tuple(x%q for x in c['target'])
    return set(ps)

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--certificates',type=Path,default=Path(__file__).with_name('certificates.json')); args=ap.parse_args()
    print('Positive U,L prefix tables (m, size, maximum length):')
    for m,t in TABLE.items(): print(m,len(t),max(map(len,t.values())))
    assert [len(TABLE[m]) for m in (1,2,3,6)]==[1,6,24,144]
    checked=0
    for q in range(2,22):
        count=0
        for M in itertools.product(range(q),repeat=4):
            if math.gcd(det(M),q)==1: chart(M,q); count+=1
        # Do exact rational product in general to avoid intermediate divisibility ambiguity.
        from fractions import Fraction
        assert count==q**4*math.prod(Fraction((p-1)*(p*p-1),p**3) for p in prime_divisors(q))
        checked+=count; print(f'q={q:2d}: {count:7d} invertible matrices checked')
    print('Total exact chart tests:',checked)
    q=2310; X=6000; k=3
    targets=[(0,1,1,0),(2,1,1,1),(1,17,36,613)] # last determinant=1
    forbidden={p for p in primes(X) if 2*p>X and p<X and math.gcd(p,q)==1}; forbidden=set(sorted(forbidden)[:10]); used=set(forbidden)
    certs=[]
    for M in targets:
        assert math.gcd(det(M),q)==1
        c=lift(M,q,X,k,used); ps=verify_certificate(c); assert not ps&used
        used.update(ps); certs.append(c)
        print('Certificate:',M,'prefix',''.join(c['prefix']) or '(empty)','prime factors',len(ps),'det digits',len(str(c['determinant'])))
    assert len(used)==len(forbidden)+6*k*len(certs)
    data={'note':'Finite exact examples; not a test of the asymptotic GRH estimate. Cutoff chosen for convenience.', 'forbidden':sorted(forbidden),'certificates':certs}
    args.certificates.write_text(json.dumps(data,indent=2)+'\n')
    loaded=json.loads(args.certificates.read_text()); used=set(loaded['forbidden'])
    for c in loaded['certificates']:
        ps=verify_certificate(c); assert not ps&used; used.update(ps)
    print('All saved certificates independently replayed; pairwise disjoint prime factors and forbidden-prime avoidance verified.')

if __name__=='__main__': main()
