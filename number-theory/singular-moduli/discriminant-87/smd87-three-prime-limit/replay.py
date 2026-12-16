from math import comb, prod
from itertools import permutations
from collections import Counter

H=(549806430204864490157810211181640625,432181202257616392838287353515625,
497577733884372638735595703125,28321090578679361484375000,
85585228375218750,5321761711875)
I=(1,0,0,0,0,0)
def normalized(p):
    assert all(c%p**(3*(6-j))==0 for j,c in enumerate(H))
    return tuple(c//p**(3*(6-j)) for j,c in enumerate(H))
def powers(G,m,n):
    P=[I]
    for _ in range(n):
        a=P[-1]
        P.append(tuple(((a[j-1] if j else 0)-G[j]*a[-1])%m for j in range(6)))
    return P
def mul(a,b,G,m):
    z=[0]*11
    for i,x in enumerate(a):
        for j,y in enumerate(b):z[i+j]+=x*y
    for i in range(10,5,-1):
        for j,h in enumerate(G):z[i-6+j]-=z[i]*h
    return tuple(x%m for x in z[:6])
def det(A):
    A=[list(r) for r in A]
    den=sign=1
    for i in range(len(A)-1):
        j=next((j for j in range(i,len(A)) if A[j][i]),None)
        if j is None:return 0
        if j!=i:A[i],A[j]=A[j],A[i];sign=-sign
        p=A[i][i]
        for j in range(i+1,len(A)):
            for k in range(i+1,len(A)):
                A[j][k]=(p*A[j][k]-A[j][i]*A[i][k])//den
        den=p
    return sign*A[-1][-1]
def cof(A):
    return tuple((-1)**(5+j)*det([r[:j]+r[j+1:] for r in A]) for j in range(6))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def direction(P,h,p,scale):
    a=[x-y for x,y in zip(P[h],I)]
    assert all(x%scale==0 for x in a)
    return tuple(x//scale for x in a)
def vp(z,p,lim=None):
    if not z:
        assert lim is not None
        return lim
    n=0
    while z%p==0:n+=1;z//=p
    return n
A=2**8*3**9
TSTEP=703
SIG={2:7,3:2,5:1}
V={2:7,3:8,5:2}
X=(0,1,0,0,0,0)

def power(b,n,G,M):
    a=I
    while n:
        if n%2:a=mul(a,b,G,M)
        b=mul(b,b,G,M)
        n//=2
    return a

def data(p):
    s=SIG[p]; G=H if p==2 else normalized(p)
    M=p**16; P=powers(G,M*p**s,504)
    D=direction(P,504,p,p**s)
    W=[power(D,i,G,M) for i in range(6)]
    Lam=[det([*W[:5],mul(P[426],W[h],G,M)]) for h in range(5)]
    assert [vp(z%M,p,16) for z in Lam]=={
        2:[7,0,0,3,0],3:[8,6,6,8,9],5:[2,2,2,2,3]}[p]
    print(p,'Lambda_0..4 valuations:',[vp(z%M,p,16) for z in Lam])
    if p==5:
        residues=[[det([*W[:4],W[h],mul(P[426],W[l],G,M)])%125
                   for l in range(6)] for h in (4,5)]
        assert residues==[[75,50,75,75,0,100],[25,100,0,75,25,0]]
        print('5-adic two-row table modulo 125:',residues)

def exponents(t):
    q=TSTEP*t
    return (0,504,1008,1512,504*(4+A*q),426+504*q)

def raw(p,t,M):
    G=H if p in (2,11) else normalized(p)
    return det([power(X,e,G,M) for e in exponents(t)])%M

def independent_raw(p,t,M):
    # Matrix exponentiation of the companion map and a Leibniz determinant.
    G=H if p in (2,11) else normalized(p)
    mat=[[int(i==j+1) if j<5 else -G[i]%M for j in range(6)]
         for i in range(6)]
    es=exponents(t)
    vv=[I for _ in es]
    def mv(a,v):
        return tuple(dot(r,v)%M for r in a)
    for j in range(max(es).bit_length()):
        vv=[mv(mat,v) if (e>>j)&1 else v for e,v in zip(es,vv)]
        mat=[[dot(r,c)%M for c in zip(*mat)] for r in mat]
    return sum((-1)**sum(s[i]>s[j] for i in range(6) for j in range(i+1,6))
               *prod(vv[i][s[i]] for i in range(6))
               for s in permutations(range(6)))%M

def F(p,t,digits):
    q=TSTEP*t
    den=comb(4+A*q,4)
    w=10*SIG[p]+vp(den,p)
    M=p**(digits+w)
    z=raw(p,t,M)
    assert z%p**w==0
    return (z//p**w)*pow(den//p**vp(den,p),-1,p**digits)%p**digits

def lift(p, depth):
    r,j=0,1
    for n in range(1,depth+1):
        rr=[r+i*j for i in range(p) if F(p,r+i*j,n+V[p])==0]
        assert len(rr)==1,(p,n,rr)
        r=rr[0]; j*=p
    return r,j

def crt(pairs):
    y,m=0,1
    for r,n in pairs:
        y+=m*((r-y)*pow(m,-1,n)%n);m*=n
    return y,m

if __name__=='__main__':
    for p in SIG:data(p)
    # The 11-adic check works for all t, even before the p-adic lifting.
    assert power(X,504*TSTEP,H,11)==I and raw(11,0,11)==8
    print('Fourth-prime determinant: 8 modulo 11 for all t.')
    # The local root at 5 does not occur at any collision of the five
    # same-branch nodes, i.e. at A*703*t = -1, -2, -3 or -4.
    collision_residues = [F(5,(-j*pow(A*TSTEP,-1,25))%25,4)//25
                          for j in range(1,5)]
    assert collision_residues == [17,16,10,24]
    print('Normalized 5-adic map at collisions mod 25:',collision_residues)
    target=40
    choices=[]
    for p in SIG:
        r,m=lift(p,target-V[p]+1)
        choices.append(((r+m//p)%m,m))
        print('Prime and exact-depth congruence:',p,*choices[-1])
    t,period=crt(choices)
    assert t>0 and len(set(exponents(t)))==6
    print('t:',t)
    print('Exponents:',*exponents(t))
    print('Witness period:',period)
    for p in SIG:
        zz=F(p,t,target+1)
        assert vp(zz,p)==target
        q=TSTEP*t
        shift=10*SIG[p]+vp(comb(4+A*q,4),p)
        m=p**(shift+target+1)
        z=independent_raw(p,t,m)
        assert z==raw(p,t,m) and vp(z,p)-shift==target
        print('Exact normalized valuation (both methods):',p,vp(zz,p))
    assert raw(11,t,11)==independent_raw(11,t,11)==8
