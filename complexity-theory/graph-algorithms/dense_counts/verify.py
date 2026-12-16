"""Reproducible checks. Invoke with Python 3.10+ and assertions enabled."""
import csv
import random
from collections import Counter, defaultdict
from math import comb, prod
from itertools import product, combinations, permutations
from transfer import (powers, slow_powers, transpose, multiply, subsets,
    compositions, minor, local_minor, crossing, split_sign, group_cyclic,
    realize, toeplitz, mixed, direct, sign)
import group_check

def algebra():
    rng=random.Random(135)
    rand=lambda: rng.randrange(-3,4)
    ch=0
    for n in range(1,5):
        for m in range(1,5):
            for d in range(5):
                left=list(compositions(d,n))
                right=list(compositions(d,m))
                for _ in range(10):
                    a,b=rng.choice(left),rng.choice(right)
                    A=[[rand() for j in range(m)] for i in range(n)]
                    assert powers(A,a,b)==slow_powers(A,a,b)
                    ch+=1
    print("Finite differences against labeled choices:",ch)
    ch=0
    for _ in range(8):
        a=list(range(5)); b=a[:]
        rng.shuffle(a);rng.shuffle(b)
        L=[a[:2],a[2:]];R=[b[:2],b[2:]]
        A=[[rand() if (i in L[0])==(j in R[0]) else 0 for j in range(5)] for i in range(5)]
        for I in subsets(range(5)):
            for J in combinations(range(5),len(I)):
                assert minor(A,I,J)==local_minor(A,I,J,L,R)
                ch+=1
    print("Signed local minor factorizations:",ch)
    ch=0
    for _ in range(16):
        l=list(range(9));r=l[:]
        rng.shuffle(l);rng.shuffle(r)
        L=[l[:3],l[3:5],l[5:]]
        R=[r[:4],r[4:8],r[8:]]
        for s in subsets(range(9)):
            assert crossing(s,L,R)==split_sign(s,L)*split_sign(s,R)
            ch+=1
    print("Local and cell crossing signs:",ch)

def coded():
    # Two dense blocks followed by two more, widths 3 -> 5 -> 3.
    # Decode every rank, including out-of-range codes, in each profile.
    L=[[3,0,2],[4,1]]; R=[[2,0,1],[4,3]]
    I=[[1,0],[2]];J=[[1,2],[0]]
    U=[[0 if (i in I[0])!=(j in L[0]) else i+j-2 for j in range(5)] for i in range(3)]
    V=[[0 if (i in R[0])!=(j in J[0]) else 2*i-j+1 for j in range(3)] for i in range(5)]
    A=multiply(U,V)
    cells=[sorted(set(a)&set(b)) for a in L for b in R]
    tot=bad=pr=0
    for S in subsets(range(3)):
        a=tuple(int(i not in S) for i in range(3))
        ans=0
        for occ in compositions(sum(a),4):
            for bits in compositions(len(S),4):
                if any(t>len(c) for t,c in zip(bits,cells)): continue
                pr+=1
                opts=[list(compositions(x,len(c))) for c,x in zip(cells,occ)]
                opts+=[list(combinations(c,b)) for c,b in zip(cells,bits)]
                ranges=[range(1<<(len(o)-1).bit_length()) for o in opts]
                for codes in product(*ranges):
                    tot+=1
                    if any(j>=len(o) for o,j in zip(opts,codes)):
                        bad+=1
                        continue
                    e=[o[j] for o,j in zip(opts,codes)]
                    b=[0]*5
                    for c,y in zip(cells,e):
                        for i,t in zip(c,y): b[i]=t
                    T=sorted(sum(e[4:],()))
                    z=split_sign(S,I)*split_sign(S,J)*crossing(T,L,R)
                    for M,X,Y,A0,B0,s,t in [(U,I,L,a,b,S,T),(V,R,J,b,a,T,S)]:
                        for rows,cols in zip(X,Y):
                            x=[i for i in rows if i in s]; y=[j for j in cols if j in t]
                            if len(x)!=len(y): z=0;break
                            z*=minor(M,x,y)
                            z*=powers([[M[i][j] for j in cols] for i in rows],
                                      [A0[i] for i in rows],[B0[j] for j in cols])
                    ans+=z
        assert ans==minor(A,S,S)*powers(A,a,a)
    assert bad
    print("Encoded two-layer test: profiles, binary words, invalid words:",pr,tot,bad)
    # Precision test with large signed local entries. Each bit slice is
    # summed as an exact count, then reassembled modulo an auxiliary m.
    values=[[(-1)**(i+j)*(2**(130+11*i+j)+17*j+i) for j in range(8)] for i in range(3)]
    exact=sum(prod(a) for a in zip(*values))
    for m in (5,9,13,24,47):
        ans=0
        for ex in product(range(m.bit_length()),repeat=3):
            cnt=sum(prod((x%m>>e)&1 for x,e in zip(a,ex)) for a in zip(*values))
            ans+=cnt<<sum(ex)
        assert ans%m==exact%m
    print("Wide signed entries: five auxiliary moduli passed")

def symbolic():
    p=101
    ch=0
    for n in range(2,12):
        U,V,B=toeplitz(n,lambda a:a+n-1,2*n-1,p)
        for k in range(2*n-1):
            M=realize(U,V,B,[int(a==k) for a in range(2*n-1)],p)
            assert M==[[int(i-j+n-1==k) for j in range(n)] for i in range(n)]
            ch+=1
    print("Two-digit Toeplitz basis tests:",ch)
    for n in range(2,5):
        U,V,B=toeplitz(n,lambda a:abs(a)-1 if a else None,n-1,p)
        total=0
        for s,t in permutations(range(n),2):
            rows=tuple(i for i in range(n) if i!=t)
            result=mixed(U,V,B,rows,rows,[int(i!=s) for i in range(n)],[1]*(n-1),p)
            brute=sum(1 for a in permutations(range(n)) if a[0]==s and a[-1]==t
                      and len({abs(i-j) for i,j in zip(a,a[1:])})==n-1)
            assert result==brute
            total+=result
        print("Graceful ordered paths, full symbolic transfer, n =",n,"count",total)
    ch=0
    for n,p,g in [(2,17,16),(3,7,2),(4,17,4),(5,101,95)]:
        U,V,B=group_cyclic(n,p,g)
        lab=lambda i,j:(j-i)%n
        assert realize(U,V,B,list(range(n)),p)==[[lab(i,j) for j in range(n)] for i in range(n)]
        rows=tuple(range(n))
        A=[[1]*n for i in rows]
        for allowed in ((),rows[1:],rows):
            cases=[([1]*n,[1]*n),([1]*n,[0,n]+[0]*(n-2)),([n]+[0]*(n-1),[1]*n)]
            for t,l in cases:
                val=mixed(U,V,B,rows,allowed,t,l,p)
                assert val==direct(A,rows,allowed,t,l,lab)%p
                ch+=1
    print("Symbolic cyclic maps with degree and difference constraints:",ch)

def tree_data():
    counts=defaultdict(Counter)
    with open("trees.csv") as f:
        for r in csv.DictReader(f):
            n,h,d,c=map(int,r.values())
            assert (n==1 and h==d==0) or (2<=h<=n and 1<=d<=h)
            counts[n][h]+=c
    a=[1,1,2,4,12,40,164,752,4020,23576,155632,1112032,8733628,73547332,670789524]
    b=[1,2,4,4,8,24,32,40,120,296,648,1328,3200,9912,25592]
    for i,(x,y) in enumerate(zip(a,b),1):
        assert sum(counts[i].values())==x and (2*counts[i][2] if i>1 else 1)==y
    print("Tree and path totals through n=15 agree with A033472 and A006967")
    # Independent verification by signed functional maps, not using DFS.
    # Mark a subset of leaves by suppressing incoming arrows. For the binomial
    # moment choose an arbitrary unmarked root, which may itself be a leaf.
    def det(A):
        A=[r[:] for r in A]
        last=s=1
        for i in range(len(A)-1):
            k=next((r for r in range(i,len(A)) if A[r][i]),None)
            if k is None:return 0
            if k!=i:
                A[k],A[i]=A[i],A[k]
                s=-s
            for u in range(i+1,len(A)):
                for v in range(i+1,len(A)):
                    A[u][v]=(A[u][v]*A[i][i]-A[u][i]*A[i][v])//last
            last=A[i][i]
        return s*A[-1][-1]
    for n in range(3,9):
        moments=Counter()
        for B in subsets(range(n)):
            if len(B)==n: continue
            root=next(i for i in range(n) if i not in B)
            R=[i for i in range(n) if i!=root]
            for D in subsets(range(1,n)):
                W=[[int(j not in B and abs(i-j) in D) for j in range(n)] for i in R]
                lap=[[(sum(w) if i==j else -w[j]) for j in R] for i,w in zip(R,W)]
                moments[len(B)]+=(-1)**(n-1-len(D))*det(lap)
        assert all(moments[k]==sum(comb(h,k)*c for h,c in counts[n].items()) for k in range(n))
    print("Independent determinant leaf moments for n=3..8 agree with DFS")
    print("n=15 by leaves (2..14):",*[counts[15][i] for i in range(2,15)])
if __name__=="__main__":
    if not __debug__: raise SystemExit("Assertions must be enabled")
    algebra()
    coded()
    symbolic()
    group_check.test()
    tree_data()
