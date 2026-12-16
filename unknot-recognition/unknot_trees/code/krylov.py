"""Zero-error homology threshold test for binary square-zero columns.
Precondition: genuine differential, total homology dimension at least two.
Only the binary matrix storage is packed. Field operations are elementary.
"""
from random import Random, SystemRandom
from functools import lru_cache


def rem(a,b):
    while a and a.bit_length()>=b.bit_length():
        a^=b<<(a.bit_length()-b.bit_length())
    return a


def gcd(a,b):
    while b: a,b=b,rem(a,b)
    return a


def field_mul(p):
    q=1<<(p.bit_length()-1)
    def mul(a,b):
        s=0
        while b:
            if b&1: s^=a
            b>>=1
            a<<=1
            if a&q: a^=p
        return s
    return mul


@lru_cache(None)
def modulus(k):
    # If reducible there is a factor of degree <=k//2.
    # Each monic irreducible of degree i divides X^(2^i)-X.
    for p in range((1<<k)+1,2<<k,2):
        mul=field_mul(p)
        x=2
        for _ in range(k//2):
            x=mul(x,x)
            if gcd(x^2,p)!=1: break
        else:
            return p
    raise ArithmeticError()


def bm(seq,mul,k):
    def inv(a):
        if not a: raise ZeroDivisionError()
        s=a
        for _ in range(k-2): s=mul(mul(s,s),a)
        return mul(s,s)
    C,B=[1],[1]
    L,m,b=0,1,1
    for i,w in enumerate(seq):
        for j in range(1,L+1): w^=mul(C[j],seq[i-j])
        if not w:
            m+=1
            continue
        A=C[:]
        ratio=mul(w,inv(b))
        C += [0]*max(0,len(B)+m-len(C))
        for j,x in enumerate(B): C[j+m]^=mul(ratio,x)
        if 2*L<=i:
            L,B,b,m=i+1-L,A,w,1
        else: m+=1
    return (C+[0]*(L+1))[:L+1]  # monic, highest power first


def decide(cols,seed=None,limit=10):
    n=len(cols)
    if n<2 or n%2: raise ValueError('need even dimension at least 2')
    r=(n-2)//2
    if r==0: return dict(verdict='UNKNOT',trials=0)
    rng=SystemRandom() if seed is None else Random(seed)
    k=(128*(n+1)**2).bit_length()
    mul=field_mul(modulus(k))
    def random_vector(): return [rng.getrandbits(k) for _ in range(n)]
    pairs=[]
    for j,col in enumerate(cols):
        while col:
            x=col & -col
            pairs.append((x.bit_length()-1,j))
            col^=x
    def D(a):
        v=[0]*n
        for i,j in pairs: v[i]^=a[j]
        return v
    def Dt(a):
        v=[0]*n
        for i,j in pairs: v[j]^=a[i]
        return v
    def diag(x,v): return list(map(mul,x,v))
    def dot(x,v):
        s=0
        for a,b in zip(x,v): s^=mul(a,b)
        return s
    for trial in range(1,limit+1):
        X,Y=random_vector(),random_vector()
        def A(a): return diag(Y,Dt(diag(X,D(a))))
        def B(a): return diag(X,D(diag(Y,Dt(a))))
        z,w=random_vector(),random_vector()
        seq=[]
        for _ in range(2*r):
            z=A(z)
            seq.append(dot(w,z))
        p=bm(seq,mul,k)
        if len(p)==r+1:
            return dict(verdict='UNKNOT',trials=trial,degree=r,field_bits=k)
        def sample(op):
            x=random_vector()
            v=x
            for c in p[1:]:
                v=[a^mul(c,b) for a,b in zip(op(v),x)]
            return v
        xs=[sample(A) for _ in range(3)]
        ys=[sample(B) for _ in range(3)]
        if any(any(D(x)) for x in xs) or any(any(Dt(y)) for y in ys): continue
        M=[[dot(x,y) for x in xs] for y in ys]
        det=0
        for j in range(3):
            for h in range(3):
                if j!=h: det^=mul(M[0][j],mul(M[1][h],M[2][3-j-h]))
        if det: return dict(verdict='KNOTTED',trials=trial,degree=len(p)-1,field_bits=k)
    # Deterministic fallback for callers using a fixed test seed
    from detect import binary_rank
    return dict(verdict='UNKNOT' if binary_rank(cols)==r else 'KNOTTED',trials=limit,fallback=True)
