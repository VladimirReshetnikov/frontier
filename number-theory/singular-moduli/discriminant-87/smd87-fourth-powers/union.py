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
def eight_sieve():
    G=normalized(5);prec=29;M=5**prec
    P=powers(G,5*M,8); D=direction(P,8,5,5)
    dep=[I]; vals=[vp(factorial(j),5) for j in range(55)]
    for j in range(54):dep.append(mul(dep[-1],D,G,M))
    V=[[mul(P[a],q,G,M) for q in dep] for a in range(8)]
    assert vp(det(dep[:6])%M,5,prec)==2
    out=Counter(); ordered=0; certified=set()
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
            out[len(Ns)]+=1; certified.add(tuple(aa))
            ordered+=factorial(5)//prod(factorial(s) for s in Counter(aa).values())
    assert [out[k] for k in range(1,7)]==[1,18,144,188,125,12],out
    assert ordered==20491
    return certified

if __name__ == '__main__':
    import json, sys
    from math import comb
    mod8=eight_sieve()
    mod12={tuple(row["u"]) for row in json.load(open(sys.argv[1]))}
    assert len(mod12)==6310
    assert all(tuple(sorted((r+1)%12 for r in u)) in mod12 for u in mod12)
    for a in mod8:
        u=(0,)+a
        assert all(tuple(sorted((r-t)%8 for i,r in enumerate(u) if i!=j)) in mod8
                   for j,t in enumerate(u))
    sample=Counter(); weight=Counter()
    for a in combinations_with_replacement(range(24),5):
        b=(0,)+a
        p=tuple(sorted(x%12 for x in b)) in mod12
        q=tuple(sorted(x%8 for x in a)) in mod8
        sample[p,q]+=1
        weight[p,q]+=factorial(5)//prod(factorial(s) for s in Counter(a).values())
    assert sum(sample.values())==comb(28,5) and sum(weight.values())==24**5
    assert sum(v for (p,q),v in weight.items() if p)==1256472//12*2**5
    assert sum(v for (p,q),v in weight.items() if q)==20491*3**5
    print('test at 3, test at 5 | anchored multisets | ordered anchored tuples')
    for k in sorted(weight):
        print(k,sample[k],weight[k])
    good=sum(v for k,v in weight.items() if any(k))
    print(f'combined {good}/{24**5} = {good/24**5:.6%}; ordered unanchored {24*good}/{24**6}')

    # Independent unanchored count over all six-residue multisets.
    check=Counter()
    for u in combinations_with_replacement(range(24),6):
        p=tuple(sorted(x%12 for x in u)) in mod12
        q=tuple(sorted((x-u[0])%8 for x in u[1:])) in mod8
        check[p,q]+=factorial(6)//prod(factorial(s) for s in Counter(u).values())
    assert check=={k:24*v for k,v in weight.items()}
    assert good==6377652
    print('Independent unanchored multiset scan:',comb(29,6),'cases; weighted counts agree.')
