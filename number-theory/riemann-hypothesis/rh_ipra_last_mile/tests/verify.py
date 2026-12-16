"""Finite examples for the article. Standard library only. Python 3.10+."""
from itertools import product,combinations
from fractions import Fraction as Q
from math import factorial,prod
from random import Random
rng = Random(773101)

def words(d,u):
    return [a for a in product(range(d+1),repeat=u) if sum(a)<=d]
def address(d,a):
    return (d+1)**len(a)*sum(a)+sum(x*(d+1)**i for i,x in enumerate(a))
def packing():
    total=0
    for d in range(8):
        for u in range(5):
            W=words(d,u)
            B=(d+1)**u
            N=(d+1)*B
            assert len({address(d,a) for a in W})==len(W)
            assert N<=2*B*(d//2+1) and 2*(d//2)<=d
            for x,y in product(W, repeat=2):
                z=tuple(a+b for a,b in zip(x,y))
                i=address(d,x)+address(d,y)
                assert i==address(d,z) and ((i<N)==(sum(z)<=d))
                total+=1
    print('Packing, all ordered pairs in the stated boxes:',total)

def vp(x,p):
    x=Q(x)
    if not x: raise ValueError('zero valuation requested')
    a,b=x.numerator,x.denominator
    v=0
    while a%p==0: v+=1; a//=p
    while b%p==0: v-=1; b//=p
    return v

def det(A):
    if not A: return Q(1)
    return sum((-1)**j*z*det([row[:j]+row[j+1:] for row in A[1:]]) for j,z in enumerate(A[0]))
def mm(A,B):
    return [[sum(x*y for x,y in zip(r,c)) for c in zip(*B)] for r in A]
def mu(T,p):
    return min(vp(x,p) for I in combinations(T,len(T[0])) if (x:=det(I)))
def eye(n):
    return [[Q(i==j) for j in range(n)] for i in range(n)]
def charge(T,Z,p):
    return mu(T,p)-mu(eye(len(Z[0]))+mm(T,Z),p)
def stacks():
    for p in (2,3,5,7):
        for a in range(1,5):
            T1=[[1,0],[0,p**a]]
            T2=[[p**a,0],[0,1]]
            Z=[[Q(1,p)],[Q(1,p)]]
            assert [charge(T,Z,p) for T in (T1,T2,T1+T2)]==[a+1,a+1,1]
    def filtered(T,Y,Z,p,k=None):
        u,c=len(Y[0]),len(Z[0])
        zblock=[[0]*u+z for z in eye(c)]
        ys=mm(T,Y)
        J=[[x/(Q(p)**(0 if k is None else k)) for x in y]+z for y,z in zip(ys,mm(T,Z))]+zblock
        if k is not None: J.extend(y+[0]*c for y in eye(u))
        return mu(J,p)-mu(T,p)+(0 if k is None else u*k)
    total=0
    for p in [2,3,5]:
        Y,Z=[[1],[0]],[[0],[1]]
        S=eye(2)+[[Q(1,p),Q(1,p)]]
        assert mu(mm(S,Y),p)-charge(S,Z,p)==-1
        assert filtered(S,Y,Z,p)==0
        def matrix(m,n):
            return [[Q(rng.randrange(-5,6),p**rng.randrange(3)) for j in range(n)] for i in range(m)]
        for n,c in [(2,1),(3,1),(3,2),(4,2)]:
            for _ in range(50):
                Y=matrix(n,n-c); Z=matrix(n,c)
                B=[y+z for y,z in zip(Y,Z)]
                if not det(B): continue
                T=eye(n)+matrix(1,n); S=T+matrix(2,n)
                assert charge(S,Z,p)<=charge(T,Z,p)
                k=rng.randrange(-2,3)
                TY=mm(S,Y)
                e=-mu(eye(n-c)+[[x/Q(p)**k for x in row] for row in TY],p)
                assert vp(det(B),p)>=(n-c)*k-e-charge(S,Z,p)
                mixed=filtered(S,Y,Z,p)
                gain=filtered(S,Y,Z,p,k)
                assert vp(det(B),p)>=mixed>=gain>=(n-c)*k-e-charge(S,Z,p)
                assert mixed>=filtered(T,Y,Z,p)
                assert gain>=filtered(T,Y,Z,p,k)
                assert mixed>=mu(TY,p)-charge(S,Z,p)
                # A rational change of target coordinates with nonunit determinant.
                C=eye(n); C[0][0]=p; Ci=eye(n); Ci[0][0]=Q(1,p)
                assert charge(mm(S,C),mm(Ci,Z),p)==1+charge(S,Z,p)
                total+=1
    print('Stack calculations: 16 strict examples and',total,'random nonsingular cases')

def polytest(p,D,I,C,d):
    # Sparse polynomials in two letters over Z/p^(2d)[X]/(X^D-p).
    q=p**(2*d); B=(d+1)**2; N=(d+1)*B; m=d//2
    def scalar(x):
        x=Q(x); return x.numerator*pow(x.denominator,-1,q)%q
    def mon(x,l=0,i=0,j=0):
        return {(l%D,i,j):scalar(Q(x)*p**(l//D))} if i+j<=d else {}
    def add(*args):
        r={}
        for P in args:
            for a,x in P.items(): r[a]=(r.get(a,0)+x)%q
        return {a:x for a,x in r.items() if x}
    def mul(*args):
        r=mon(1)
        for P in args:
            z={}
            for (l,i,j),x in r.items():
                for (h,v,w),y in P.items():
                    if i+v+j+w>d: continue
                    a=((l+h)%D,i+v,j+w)
                    z[a]=(z.get(a,0)+x*y*p**((l+h)//D))%q
            r=add(z)
        return r
    def power(P,L): return mul(*([P]*L))
    def exp(P,correction=False):
        # Reduce the X-power over the integers before reducing a rational.
        return add(*(mul(mon(Q(1 if correction else p**d,p**l*factorial(l)),
                          (p+1+(I if correction else 0))*l),power(P,l)) for l in range(m+1)))
    A=add(mon(2,0,1,1),mon(1,0,0,2),mon(1,1,3,0))
    E=add(mon(1,0,2,0),mon(3,2,1,1),mon(1,0,0,3))
    W=add(mon(1),mon(2,1,1,0))
    left=mul(W,exp(add(A,mul(mon(1,I),E))))
    W1=mul(W,exp(E,True))
    right=mul(W1,exp(A))
    assert left==right
    # Independent multiplication using the single-index addresses.
    def pack(P): return {(l,address(d,(i,j))):x for (l,i,j),x in P.items()}
    raw={}
    for (l,r),x in pack(W1).items():
        for (h,s),y in pack(exp(A)).items():
            if r+s<N:
                u=((l+h)%D,r+s)
                raw[u]=(raw.get(u,0)+x*y*p**((l+h)//D))%q
    assert pack(left)=={a:x for a,x in raw.items() if x}
    # Check the common twist and exact residue weight, including negative shifts.
    for L in range(m+1):
        t=(D-1)*d+(p+1)*L
        k=(t+D-1)//D
        assert 0<=t+D-1-D*k<D
        x=Q(p**d,p**L*factorial(L))
        assert scalar(x)*p**k%q==p**d*(scalar(x*Q(p)**(k-d))%(p**d))%q
    # Check the order budget in each admissible summand.
    for l in range(m+1):
        digits=0; t=l
        while t: digits+=t%p; t//=p
        assert (p+1+I)*l==D*(l+vp(factorial(l),p))+C*digits
    return len(left)
def accounting():
    for _ in range(1000):
        H,S,h,r,m=[rng.randrange(1,30) for i in range(5)]
        X,L,k,e,t,n=[rng.randrange(-30,31) for i in range(6)]
        A=h*H
        R=h*r*(m*X*H-L-2*S*H*k)+H*S*(2*(e+t)-n)
        lo=n+2*(h*r*k-e-t)
        assert h*(A*r*(m*X*H-L)-H*R)==H*S*A*lo
    print("Principal bound, exact equality cases: 1000")

if __name__=='__main__':
    packing(); stacks(); accounting()
    out=[polytest(p,D,I,C,d) for p,D,I,C in [(3,8,8,4),(5,24,24,6),(7,12,6,2)] for d in range(1,11)]
    print('Truncated exponential checks:',len(out),'with',sum(out),'nonzero output cells in total')
