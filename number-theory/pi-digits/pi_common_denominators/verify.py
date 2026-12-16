"""Exact finite tests for Common denominators for blocks of pi.
Requires Python 3.10+ only. Run with assertions enabled. No network.
"""
from fractions import Fraction as F
from itertools import product, combinations
from math import gcd, log2
from pathlib import Path
import json

def R(j):
    return F(4,8*j+1)-F(2,8*j+4)-F(1,8*j+5)-F(1,8*j+6)

def floor(x):
    return x.numerator//x.denominator

def prefix(base, n):
    # 0 < R(j) < 4, so truncation after T terms has error < (64/15)16^-T.
    T=1
    partial=F(0)
    while True:
        partial+=R(T-1)/16**(T-1)
        upper=partial+F(64,15*16**T)
        val=floor(partial*base**n)
        if val==floor(upper*base**n):
            return val%base**n, T
        T+=1

def cell(x,N,b,i,n):
    return (x//b**(N-i-n))%b**n, b**n

def witness(cells,q):
    ps=[]
    for a,B in cells:
        p=(q*a+B-1)//B
        if p*B>=q*(a+1):
            return None
        ps.append(p)
    return ps

def least(cells):
    for q in range(1,max(B for a,B in cells)+1):
        ps=witness(cells,q)
        if ps is not None:
            assert gcd(q,*ps)==1
            return q,ps
    raise AssertionError

def length(wins,t):
    r=F(0)
    s=F(0)
    for a,n in sorted(wins):
        e=a+max(0,n-t)
        s+=max(0,e-max(a,r))
        r=max(r,e)
    return s

def root(wins):
    # Breakpoints occur only at integers. The slope on any unit interval is constant.
    for i in range(1+max(n for a,n in wins)):
        g=length(wins,i)-i
        h=length(wins,i+1)-i-1
        if g>=0>=h:
            ans=F(i)+F(g,g-h)
            assert length(wins,ans)==ans
            return ans
    raise AssertionError

def grid_check():
    tests=0
    for b,N in [(2,5),(3,3)]:
        for n in range(1,N+1):
            B=b**n
            for a in range(B):
                for q in range(1,B+1):
                    ps=[p for p in range(q) if q*a<=p*B<q*(a+1)]
                    assert witness([(a,B)],q)==(ps or None)
                    tests+=1
    return tests

def collision_check():
    # All signed boxes in a small model. Check the packing bound used in the paper.
    tests=0
    for k in range(1,4):
        for starts in combinations(range(5),k):
            for ds in product(range(1,4),repeat=k):
                B=[2**d for d in ds]
                S=int(length(list(zip(starts,ds)),0))
                counts={}
                for cs in product(*(range(-v,v+1) for v in B)):
                    m=sum(c*2**a for c,a in zip(cs,starts))
                    counts[m]=counts.get(m,0)+1
                assert max(counts.values())*2**S<=3**k*2**sum(ds)
                tests+=1
    return tests

def local_counts(N,k):
    """Certify all the radius tests in the BBP criterion by integer enclosures.
    Use a long fixed-point sum for 16^n pi, then subtract the short positive
    tail to recover the rational BBP phases to within 32 grid units.
    """
    from bisect import bisect_left, bisect_right
    from collections import Counter
    from math import log, fsum
    def numden(j):
        return 120*j*j+151*j+47, (2*j+1)*(4*j+3)*(8*j+1)*(8*j+5)
    assert N>=16**k and k>=1 and N<=2**26
    L=1<<96
    T=2*N+32
    # P <= pi*16^T < P+T+5, by summing downward-rounded terms.
    P=0
    for j in range(T):
        a,d=numden(j)
        P+=(a<<(4*(T-j)))//d
    assert T+5<16**8
    pts=[]
    for n in range(N,2*N):
        # Real main orbit is within 2 grid units of this integer, modulo L.
        y=(P>>(4*(T-n)-96))%L
        tail=0
        for j in range(1,25):
            a,d=numden(n+j)
            tail+=(a<<(96-4*j))//d
        # The 24 rounding errors cost <24 units and the rest <4/15.
        pts.append((y-tail)%L)
    pts.sort()
    three=[v-L for v in pts]+pts+[v+L for v in pts]
    r=2*L//16**k
    counts=[]
    for v in pts:
        lower=bisect_left(three,v+r-64)-bisect_right(three,v-r+64)
        upper=bisect_right(three,v+r+64)-bisect_left(three,v-r-64)
        assert lower==upper and lower>=1
        counts.append(lower)
    G=fsum(log(16**k*c/N) for c in counts)/N
    hist=sorted(Counter(counts).items())
    print("BBP",N,k,sum(counts),min(counts),max(counts),round(G,6),flush=True)
    return dict(N=N,k=k,pairs=sum(counts),histogram=hist,G_approx=G)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so that the assertions are active.")
    N=144
    x,T=prefix(2,N)
    assert x==int("243f6a8885a308d313198a2e03707344a409",16)
    rows=[]
    for b,n,offsets in [(2,18,[0]),(2,18,[0,2]),(2,18,[0,6]),(2,18,[0,18]),
                          (2,18,[0,55]),(2,18,[0,18,36]),(2,18,[0,18,36,54]),
                          (2,24,[0,24]),(2,24,[0,5]),(2,24,[0,24,48]),
                          (10,5,[0,5]),(16,4,[0,4,8])]:
        m=max(offsets)+n
        z,t=prefix(b,m)
        cells=[cell(z,m,b,i,n) for i in offsets]
        q,ps=least(cells)
        lam=root([(i,n) for i in offsets])
        rows.append(dict(base=b,length=n,offsets=offsets,word_values=[a for a,B in cells],
                         q=q,p=ps,lambda_exact=str(lam),log_q=round(log2(q)/log2(b),4),terms=t))
        print(b,n,offsets,str(lam),q,ps,rows[-1]['log_q'])
    checks=[]
    for n,k,Q in [(10,2,512),(12,2,2048),(16,2,8192),(10,3,512),(14,3,8192)]:
        cells=[cell(x,N,2,j*n,n) for j in range(k)]
        total=primitive=0
        for q in range(1,Q+1):
            ps=witness(cells,q)
            if ps is not None:
                total+=1
                primitive+=int(gcd(q,*ps)==1)
        main_term=F(Q**(k+1),(k+1)*2**(n*k))
        checks.append(dict(n=n,k=k,Q=Q,count=total,primitive=primitive,volume=str(main_term)))
        print(n,k,Q,total,primitive,main_term)
    for n in range(1,80):
        for g in range(0,n+2):
            assert root([(0,n),(g,n)])==min(F(2*n,3),F(n+g,2))
    tests=dict(grid=grid_check(),signed_boxes=collision_check(),two_window=sum(n+2 for n in range(1,80)))
    print(tests)
    bbp_counts=[local_counts(16**k,k) for k in [2,3,4]]
    ans=dict(bbp_counts=bbp_counts,bbp_binary_prefix=f"{x:0144b}",bbp_terms=T,minima=rows,counts=checks,checks=tests)
    print("All finite checks passed.")
    Path("checks.json").write_text(json.dumps(ans,indent=2)+"\n")
if __name__=="__main__":
    main()
