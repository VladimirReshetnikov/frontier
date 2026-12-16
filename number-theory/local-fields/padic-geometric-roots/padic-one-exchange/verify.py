"""Reproduce the one-exchange comparisons with integer arithmetic."""
from itertools import combinations
from math import comb
from fractions import Fraction
from functools import lru_cache

def vp(n,p):
    n=abs(n)
    assert n
    v=0
    while n%p==0:
        n//=p; v+=1
    return v

def bval(n,k,p):
    assert 0<=k<=n
    z=n-k; v=0
    while n:
        n//=p; k//=p; z//=p
        v+=n-k-z
    return v

def formula(p,t,i,d,r):
    V=bval(d,i,p)+bval(d-i-1,t-i-1,p)
    M,n=min((bval(d,k,p)+r*k,-k) for k in range(t,d+1))
    U=max(V-bval(k,i,p)+r*k for k in range(i,t))
    return -n if U>=M else t-1

def cutoff(p,t,i,d):
    V=bval(d,i,p)+bval(d-i-1,t-i-1,p)
    return max(
        Fraction(V-bval(j,i,p)-bval(d,k,p),k-j)
        for k in range(t,d+1) for j in range(i,t))

def det(A):
    A=[list(row) for row in A]
    n=len(A); prev=sign=1
    for k in range(n-1):
        j=next((j for j in range(k,n) if A[j][k]),None)
        if j is None: return 0
        if j!=k: A[k],A[j]=A[j],A[k]; sign=-sign
        pivot=A[k][k]
        for i in range(k+1,n):
            for j in range(k+1,n):
                w=pivot*A[i][j]-A[i][k]*A[k][j]
                assert w%prev==0
                A[i][j]=w//prev
        prev=pivot
    return sign*A[-1][-1]

def cb(n,k):
    return comb(n,k) if k<=n else 0

@lru_cache(maxsize=16)
def minors(t,i,d):
    # Inverse Pascal signs factor as row and column signs; valuations ignore them.
    missing_rows=(i,)+tuple(range(t,d))
    terms=[]
    for missing_cols in combinations(range(d+1),d+1-t):
        m=det([[cb(j,k) for k in missing_rows] for j in missing_cols])
        if m:
            terms.append((m,d*(d+1)//2-sum(missing_cols),
                          next(j for j in range(d,-1,-1) if j not in missing_cols)))
    return terms

def breaks(intercepts):
    # Lower envelope in increasing depth: slopes decrease. A removed line
    # can contribute a tie only at a breakpoint of the retained envelope.
    stack=[]
    for s,v in sorted(intercepts.items(),reverse=True):
        while stack:
            a,b,left=stack[-1]
            x=Fraction(v-b,a-s)
            if left is None or x>left:
                break
            stack.pop()
        stack.append((s,v,x if stack else None))
    return {x for _,_,x in stack if x is not None and x>0}

def compare(t,i,d,p,depths):
    # Same total column index: retain only the smallest minor valuation;
    # ties choose the largest included Taylor index.
    hull={}
    for m,s,k in minors(t,i,d):
        val=vp(m,p)
        hull[s]=min(hull.get(s,(val,-k)),(val,-k))
    R=cutoff(p,t,i,d)
    knots=sorted({Fraction(0),*breaks({s:v for s,(v,_) in hull.items()}),
                  *breaks({k:bval(d,k,p) for k in range(t,d+1)}),
                  *([R] if R>0 else [])})
    depths=set(depths)|set(knots[1:])|{(a+b)/2 for a,b in zip(knots,knots[1:])}|{knots[-1]+1}
    for r in depths:
        expected=-min((v+r*s,k) for s,(v,k) in hull.items())[1]
        got=formula(p,t,i,d,r)
        assert expected==got,(t,i,d,p,r,expected,got)
        assert (got>=t)==(r<=R)
    return len(depths)

def digits(n,p):
    s=0
    while n:
        n,r=divmod(n,p)
        s+=r
    return s

if __name__=='__main__':
    from argparse import ArgumentParser
    ap=ArgumentParser()
    ap.add_argument('--full',action='store_true',help='check Pascal minors through degree 15, codimension 5')
    args=ap.parse_args()
    depths=[Fraction(s) for s in ('1/20','1/8','1/4','1/3','1/2','2/3','1','3/2','2','3','5')]
    count=0
    for d in range(2,16 if args.full else 14):
      for t in range(max(2,d-(4 if args.full else 3)),d+1):
        for i in range(t):
          for p in (2,3,5,7,11):
            count+=compare(t,i,d,p,depths)
    families=[]
    for a in range(4,10):
        families.append((2,2**a,a-3,-1,2**a-1))
    for a in range(3,6):
        for b in (-2,-1,0):
            P=3**a*(1 if b else 2)
            families.append((3,P,a-2 if b else a-1,b,P+b))
    for p in (5,7,11):
      for a in (2,3):
        for u in (1,2,3):
          P=u*p**a
          for b in range(1,p-2):
            families.append((p,P,a-1,-b,P-b))
            if u<3:
                families.append((p,P,a-1,b,P+b))
        families.append((p,2*p**a,a-1,0,2*p**a))
    for p,P,e,b,t in families:
        d=max(t,P); i=d-p**e; c=vp(P,p)-e
        R=Fraction(c,abs(b)+1)
        # Verify the actual transport digit budget independently.
        S=max(digits(j,p) for j in range(t))
        A=max(0,(S+p-3)//(p-1))
        assert e==A-1 and R>Fraction(1,p-1),(p,t,e,A)
        assert cutoff(p,t,i,d)==R
        assert formula(p,t,i,d,R/2)==formula(p,t,i,d,R)==d
        assert formula(p,t,i,d,R+Fraction(1,100))==t-1
    print(f'{count:,} exact Pascal-minor comparisons (including every breakpoint and interval); {len(families)} closed thresholds and digit budgets.')
