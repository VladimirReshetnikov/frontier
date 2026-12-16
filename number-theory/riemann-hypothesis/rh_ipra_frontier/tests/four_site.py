"""Degree-four cross-check over the integral fifth cyclotomic order and Q.
The monomial keys below have four digits. Sums of products retain multiplicity.
No Lean or project dependencies."""
from fractions import Fraction as Q
from itertools import product

p,d,D = 3,4,8
q=p**(2*d)
zero=(0,0,0,0)

def shift(a,b):
    return tuple(x+y for x,y in zip(a,b))
def add(P,a,x):
    P[a]=P.get(a,0)+x
def addr(a):
    return sum(a)*5**4+sum(k*5**i for i,k in enumerate(a))
def unit(u,power=1):
    return tuple(power*int(i==u) for i in range(4))
def mul(A,B):
    P={}
    for a,x in A.items():
        for b,y in B.items():
            add(P,shift(a,b),x*y)
    return P
def fourier(n):
    # Compute 5 sum L_j^n term by term as a vector of 5 roots,
    # then reduce w^4=-1-w-w^2-w^3. No orthogonality shortcut.
    counts={}
    for j in range(5):
        for idx in product(range(4),repeat=n):
            a=tuple(idx.count(i) for i in range(4))
            exponent=j*sum(i+1 for i in idx)%5
            counts.setdefault(a,[0]*5)[exponent]+=1
    F={}
    for a,vec in counts.items():
        v=[Q(t-vec[4],5**(n-1)) for t in vec[:4]]
        assert v[1:]==[0]*3
        F[a]=v[0]
    return F
def residue(x,m):
    x=Q(x)
    return (x.numerator*pow(x.denominator,-1,m))%m
def run():
    F2,F4=fourier(2),fourier(4)
    pi={}
    for u in range(4):
        v=(-3*(u+1))%5-1
        add(pi,shift(unit(u,3),unit(v)),1)
    W4={a:x/14 for a,x in mul(F2,F2).items()}
    assert len(F4)==len(W4)==35 and len({addr(a) for a in F4})==35
    success=0
    for a,A in F4.items():
        B=pi.get(a,0)
        err=-(A-B)/12
        Lam=Q(-1,4)
        res=residue(err,q) # rejects a nonintegral residual
        G=W4[a]-A/12
        assert residue(p*G,p)==residue(Lam*B,p)
        # Cleared product has only X^4 in degree four. The cleared
        # exponential contributes p^3*(Lambda*Pi + 3*err).
        Y=(p**4*residue(W4[a],q)+p**3*(residue(Lam,q)*B+p*res))%q
        assert Y==residue(p**4*G,q)
        # Multiply X^4 by X^28, X^8=3. All nonscalar slots vanish.
        normal=p**4*Y%q
        assert normal==residue(p**8*G,q)
        # Move error into W. Then one multiplier for all words.
        v=residue(W4[a]+err,p**4)
        assert (p**4*v+p**3*residue(Lam,p**4)*B)%p**4==residue(p**4*G,p**4)
        if normal: success+=1
        if a==(3,1,0,0):
            print("a",a,"address",addr(a),"F4",A,"W4",W4[a],"err",err,
                  "G",G,"cleared",Y,"normalized",normal)
    assert success==4
    print("35 addresses verified; 4 nonzero normalized reads mod 6561.")
if __name__=="__main__": run()
