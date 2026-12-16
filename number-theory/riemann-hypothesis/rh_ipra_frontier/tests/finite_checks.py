"""Independent regressions, Python >=3.10, standard library only.
Conventions match the paper, including negative signed prices."""
from itertools import product
from math import ceil, floor
from fractions import Fraction as Fr

def rank(rows,p):
    a=[[x%p for x in row] for row in rows]
    r=0
    for j in range(len(a[0])):
        k=next((i for i in range(r,len(a)) if a[i][j]),None)
        if k is None: continue
        a[r],a[k]=a[k],a[r]
        a[r]=[x*pow(a[r][j],-1,p)%p for x in a[r]]
        for i in range(r+1,len(a)):
            a[i]=[(x-y*a[i][j])%p for x,y in zip(a[i],a[r])]
        r+=1
    return r

# Power basis of F_3[w], w^5=1, 1+w+w^2+w^3+w^4=0.
def w(j):
    if j%5==4: return [2]*4
    return [int(i==j%5) for i in range(4)]
def pairing(l,row):
    return [[sum(x*y for x,y in zip(l,w(row*(3*u+v))))%3
             for v in range(1,5)] for u in range(1,5)]
def fourier():
    for l in product(range(3),repeat=4):
        if any(l):
            for row in range(1,5):
                assert rank(pairing(l,row),3)==4
    blocks=[pairing((1,0,0,0),row) for row in range(5)]
    total=[[sum(M[i][j] for M in blocks)*pow(5,-1,3)%3
            for j in range(4)] for i in range(4)]
    assert total==[[int((3*u+v)%5==0) for v in range(1,5)] for u in range(1,5)]
    assert total[0][1]!=total[1][0]
    print("Fourier: 320 nondegenerate pairings; aggregate =",total)
def tower():
    # Matrix of 1,gamma,...,gamma^31 mod 3 for gamma=w+X, X^8=0 mod 3.
    from math import comb
    cols=[[comb(j,i)*t%3 for i in range(8) for t in w(j-i)] for j in range(32)]
    assert rank(cols,3)==32
    print("Power basis for the lifted Fourier example has rank 32 mod 3.")
def prices():
    gaps=[0,0]
    for n,m,q,r in product(range(-18,19),range(-18,19),range(1,10),range(1,10)):
        A,B=Fr(n,q),Fr(m,r)
        exact=floor(A-B)
        split=floor(A)-ceil(B)
        diff=exact-split
        assert diff==int(0 < B-floor(B) <= A-floor(A))
        gaps[diff]+=1
    print("Same exact row, signed budgets. Gap frequencies (0,1):",gaps)
def residues():
    for p in (3,5,7,11,13):
        for D in (p-1,2*(p-1),p*p-1):
            for d in range(1,80):
                for i in range(d//2+1):
                    H=(D-1)*d+(p+1)*i
                    k=(H+D-1)//D
                    r=H+D-1-D*k
                    assert 0<=r<D
                    assert divmod(H+D-1,D)==(k,r)
                    assert k==d-((d-(p+1)*i)//D)
    print("Top-coordinate exponent accounting checked, including exact multiples.")
if __name__=="__main__":
    fourier()
    tower()
    prices()
    residues()
