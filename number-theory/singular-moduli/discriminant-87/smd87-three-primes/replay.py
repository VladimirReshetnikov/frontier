from math import gcd, factorial, prod
from itertools import product, combinations_with_replacement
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
def step_sieve():
    G3,G5=map(normalized,(3,5))
    P2=powers(H,256,1008)
    P3=powers(G3,27,216)
    P5=powers(G5,25,8)
    assert tuple(z%128 for z in P2[504])==I and P2[1008]==I
    assert tuple(z%9 for z in P3[72])==I and P3[216]==I
    D5=direction(P5,8,5,5)
    D2=direction(P2,63,2,16)
    stats=Counter(); step1=Counter(); rest=[]
    for d in range(504):
        if gcd(d,504)!=1:continue
        R=[i*d for i in range(5)]
        C2=cof([P2[r%504] for r in R])
        C3=cof([P3[r%72] for r in R])
        U5=[P5[r%8] for r in R]
        C5=cof(U5)
        for e in range(504):
            same=next((r for r in R if (r-e)%8==0),None)
            V5=P5[e%8] if same is None else mul(P5[same%8],D5,G5,5)
            if dot(C2,P2[e])%128:k=2
            elif dot(C5,V5)%5:k=5
            elif dot(C3,P3[e%72])%9:k=3
            else:rest.append((d,e));continue
            stats[k]+=1
            if d==1:step1[k]+=1
    assert stats=={2:70112,5:2192,3:184}
    assert step1=={2:479,5:23,3:2}
    print('Base 2, 5, 3 certificate counts:',dict(stats))
    leftover=[]
    def every(d,e,p,M,L,P):
        r=[(i*d)%L for i in range(1,5)]
        for a in product(range(p),repeat=4):
            C=cof([P[0]]+[P[x+y*L] for x,y in zip(r,a)])
            if any(dot(C,P[e%L+y*L])%M==0 for y in range(p)):return False
        return True
    lifts=Counter()
    for d,e in rest:
        if every(d,e,2,256,504,P2):lifts[2]+=1
        elif every(d,e,3,27,72,P3):lifts[3]+=1
        else:leftover.append((d,e))
    assert lifts=={2:34,3:22}
    print('Extra lift counts, 2 then 3:',dict(lifts))
    expect={5,13,29,47,79,97,113,121,131,139,155,173,205,223,239,247}
    assert len(leftover)==32 and {d%252 for d,e in leftover}==expect
    for d,e in leftover:
        assert (e-2*d)%504==252
        v=mul(P2[(2*d)%504],D2,H,8)
        C=cof([P2[(j*d)%504] for j in range(5)])
        assert dot(C,v)%8==4
    P=powers(H,512,2016)
    assert P[2016]==I
    confirmations=0
    for d,e in leftover:
        r=[(i*d)%504 for i in range(1,5)]
        for a in product(range(4),repeat=4):
            C=cof([P[0]]+[P[x+504*y] for x,y in zip(r,a)])
            for y in range(4):
                assert dot(C,P[e+504*y])%512==256
                confirmations+=1
    print('Unnormalized modulo-512 lift checks:',confirmations)
    print('Normalized 2-adic determinant is 4 mod 8 in all 32 last pairs.')
    print('All 72,576 pairs certified.')

def eight_sieve():
    G=normalized(5);prec=29;M=5**prec
    P=powers(G,5*M,8); D=direction(P,8,5,5)
    dep=[I]; vals=[vp(factorial(j),5) for j in range(55)]
    for j in range(54):dep.append(mul(dep[-1],D,G,M))
    V=[[mul(P[a],q,G,M) for q in dep] for a in range(8)]
    assert vp(det(dep[:6])%M,5,prec)==2
    out=Counter(); ordered=0
    for aa in combinations_with_replacement(range(8),5):
        R=(0,)+aa; Ns=Counter(R)
        J=Counter(); C=[]
        for a in R:C.append((a,J[a],Ns[a]));J[a]+=1
        A=[V[a][j] for a,j,m in C]
        v=vp(det(A)%M,5,prec)
        assert v<=5
        co=[cof(A[:i]+A[i+1:]) for i in range(6)]
        W=[[5*v+1]*6 for _ in range(6)]
        for j,(a,l,n) in enumerate(C):
            # Beyond h-l=8v+1 the linear digit-sum lower bound is >6v.
            for h in range(n,l+8*v+2):
                b=h-l-vals[h]+vals[l]
                if b>6*v:continue
                for i in range(6):
                    r=vp(dot(co[i],V[a][h])%M,5,prec)
                    W[i][j]=min(W[i][j],b+r-v)
        for k in range(6):
            for i in range(6):
                for j in range(6):W[i][j]=min(W[i][j],W[i][k]+W[k][j])
        # The one-block case is proved directly in the D-power lattice.
        if len(Ns)==1 or all(W[i][i]>0 for i in range(6)):
            out[len(Ns)]+=1
            ordered+=factorial(5)//prod(factorial(s) for s in Counter(aa).values())
    assert [out[k] for k in range(1,7)]==[1,18,144,188,125,12],out
    assert ordered==20491
    print('Mod-eight certified profile counts and ordered assignments:',sorted(out.items()),ordered)

if __name__=='__main__':
    step_sieve()
    eight_sieve()
