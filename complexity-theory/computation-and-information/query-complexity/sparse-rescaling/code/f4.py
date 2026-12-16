"""Small exact F4 and binary-linear-algebra helpers; standard library only.

Represent 0, 1, omega, 1+omega as 0, 1, 2, 3, with omega^2=omega+1.
An F4 coefficient vector is stored as a binary integer with the 1 coordinate
before the omega coordinate for each monomial. All reported ranks are exact.
"""

def mul(a,b):
    t=0
    while b:
        if b&1: t^=a
        b>>=1;a<<=1
        if a&4:a^=7
    return t

def power(a,k):
    v=1
    for _ in range(k):v=mul(v,a)
    return v

def trace(a):
    t=a^mul(a,a)
    assert t in (0,1)
    return t

def exponents(n,d):
    def rec(k,left,pre):
        if k==0:
            yield pre;return
        for a in range(min(3,left)+1):
            yield from rec(k-1,left-a,pre+(a,))
    return list(rec(n,d,()))

def sigma(e):return tuple(0 if a==0 else 1+(2*a-1)%3 for a in e)

def monomial(x,e):
    v=1
    for a,b in zip(x,e):v=mul(v,power(a,b))
    return v

class BinaryBasis:
    def __init__(self):self.pivots={}
    def add(self,r):
        while r:
            bit=r.bit_length()-1
            if bit in self.pivots:r^=self.pivots[bit]
            else:self.pivots[bit]=r;return True
        return False
    def __len__(self):return len(self.pivots)

def rank(rows):
    basis=BinaryBasis()
    for row in rows:basis.add(row)
    return len(basis)

def trace_row(x,mask,exps):
    r=0
    for i,e in enumerate(exps):
        z=mul(mask,monomial(x,e))
        r|=trace(z)<<(2*i)
        r|=trace(mul(2,z))<<(2*i+1)
    return r

def invert_binary(rows):
    """Return rows of inverse of a square full-rank packed binary matrix."""
    n=len(rows)
    aug=[r | (1<<(n+i)) for i,r in enumerate(rows)]
    for j in range(n):
        pivot=next((i for i in range(j,n) if aug[i]>>j&1),None)
        if pivot is None:raise ValueError('singular matrix')
        aug[j],aug[pivot]=aug[pivot],aug[j]
        for i in range(n):
            if i!=j and aug[i]>>j&1:aug[i]^=aug[j]
    assert all((r&((1<<n)-1))==1<<i for i,r in enumerate(aug))
    return [r>>n for r in aug]

def matvec(rows,vector):
    return sum(((r&vector).bit_count()&1)<<i for i,r in enumerate(rows))
