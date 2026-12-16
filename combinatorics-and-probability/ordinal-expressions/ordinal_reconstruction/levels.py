"""Combinatorial checks for bounded Cantor exponents. Python 3.10+."""
from itertools import combinations, product
from functools import cache
from collections import Counter

def b(k):
    return 1+k*2**(k-1) if k else 1

def c(j):
    return j*2**(j-1)

def digits(v):
    d=Counter()
    r=max(1,v.bit_length())
    while r:
        a,v=divmod(v,c(r))
        assert a<=3
        if a: d[r]=a
        r-=1
    assert not v
    return d

def col_signs(x,r):
    return [1 if x>>i&1 else -1 for i in range(r)]

def masks(row):
    # Integer masks for positive and negative positions.
    p=n=0
    for t in row:
        assert -1<=t<=1
        p=(p<<1)+(t==1)
        n=(n<<1)+(t==-1)
    return p,n

def cluster(q,L,v):
    """Build one array of 16 translated tests and at most 3q/16
    translates for a target v. The remaining digits use isolated clusters.
    A mask pair (p,n) represents the signed sum with weights 5^i."""
    s=(q-1).bit_length()
    f=L-33-s
    d=digits(v)
    rows=[]; cols=[]
    for i in range(16):
        rows.append(masks([0]*s+[1,-1]+
                         [-1 if j==i else 1 for j in range(16)]+
                         [0]*i+[1]*(15-i)+[0]*f))
    for a in range(16,min(f+1,q),16):
        for rep in range(3):
            gate=[int(d[a+i]<=rep) for i in range(16)]
            if sum(gate)==16: continue
            zero=a-sum(gate)
            assert 0<=zero<=f
            cols.append(masks(col_signs(len(cols),s)+[0,0]+gate+
                              [0]*15+[0]*zero+[1]*(f-zero)))
    # A difference of 2 at any coordinate forbids contact.
    def conflict(p,n):
        return (p[0]&n[1]) | (p[1]&n[0])
    assert all(conflict(p,n) for p,n in combinations(cols,2))
    check=Counter()
    for p,n in product(rows,cols):
        if conflict(p,n): continue
        j=L-((p[0]^n[0])|(p[1]^n[1])).bit_count()
        assert j>0
        check[j]+=1
    extra=[j for j,k in d.items() for _ in range(k)
           if j<16 or 16*(j//16)>f]
    assert all(j<=L-2 for j in extra)
    check.update(extra)
    assert check==d and sum(c(j)*k for j,k in check.items())==v
    return 16+len(extra),len(cols)+len(extra)

def suffix(weights):
    # One positive block with the finite remainders 1,...,L.
    S={(0,0)}
    for bits in product((0,1),repeat=len(weights)):
        a=sum(x*y for x,y in zip(bits,weights))
        S.update((a,i+1) for i,x in enumerate(bits) if x)
    return S

def verify_contacts():
    n=0
    for L in range(2,8):
        w=[5**i for i in range(L)]
        S=suffix(w)
        assert len(S)==b(L)
        for a in product((-1,0,1),repeat=L):
            if -1 not in a or 1 not in a: continue
            d=sum(x*y for x,y in zip(a,w))
            count=sum((x+d,y) in S for x,y in S)
            j=a.count(0)
            assert count==(c(j) if j else 0)
            n+=1
    print('direct mixed shifts',n)

def hadamard_test(js):
    # The matrix from the proof. Compute a strictly positive null vector
    # and perturb it generically by exact linear algebra, with a deterministic
    # base chosen to avoid cancellation even against all ternary test rows.
    l=len(js)
    N=1<<(l-1).bit_length()
    H=[[(-1)**((i&j).bit_count()) for i in range(l)] for j in range(N)]
    rest=[[int(i!=j) for i in range(l)] for j in range(l)]
    rest.extend([[int(j>=r-1) for r in js] for j in range(max(js)-1)])
    A=H+[[-v for v in col] for col in H]+rest
    def dot(a,b): return sum(x*y for x,y in zip(a,b))
    u=[sum(col[i] for col in rest) for i in range(l)]
    M=1+sum(map(abs,u))
    w=[M-dot(u,h) for h in H]+[M]*N+[N]*len(rest)
    assert min(w)>0
    # The projection on the kernel is I-H^T A / N on the first N
    # output coordinates, with the remaining output coordinates unchanged.
    vecs=[]
    for j,col in enumerate(A):
        v=[-dot(col,h) for h in H]+[0]*(len(A)-N)
        v[j]+=N
        vecs.append(v)
    B=2+2*max(sum(map(abs,v)) for v in vecs)
    for v in vecs:
        w=[B*x+y for x,y in zip(w,v)]
    assert min(w)>0 and all(dot(w,row)==0 for row in zip(*A))
    S=suffix(w)
    loss=b(len(w))-len(S)
    assert loss==sum(map(c,js))
    print("omitted coordinates",js,"weights",len(w),"deficit",loss)

@cache
def cap(n,t):
    # Up to t lower positive blocks plus a finite group.
    if not t: return 1<<n
    return max(b(i)*cap(n-i,t-1) for i in range(n+1))

def run():
    assert __debug__
    verify_contacts()
    for js in ([1],[1,1],[2,1],[1,2,3],[4,2,1]): hadamard_test(js)
    seq=[max(p*cap(n-p,n) for p in range(1,n+1)) for n in range(1,32)]
    assert all(seq[i]==81*seq[i-5] for i in range(20,31))
    print("A005348",seq)
    from radius import t as trees
    ans=[sum(trees[1:n+1])-n+1 for n in range(1,32)]
    assert [n for n in range(2,32) if ans[n-1]==seq[n-2]]==[2,3,4,5,8]
    assert ans[0]==seq[0]
    assert all(ans[n-1]<seq[n-1] for n in range(2,19))
    assert all(ans[n-1]>seq[n-1] for n in range(19,32))
    assert all(ans[n-1]**5>81**(n-1) for n in range(20,32))
    assert sum(trees[i]*100**i*241**(6-i) for i in range(1,7))>241**6
    print("first strict overtake 19, last shifted equality 8")
    for t in range(1,8):
        for q in range(10,19):
            for r in range(t):
                n=1+t*q+r
                assert max(p*cap(n-p,t) for p in range(1,n+1))==b(q)**(t-r)*b(q+1)**r
    print('balanced capacity cases',9*sum(range(1,8)))
    for q in (1024,1025,2048):
        u=1<<(q-2)
        vals=(0,1,17,u-1,u//3, sum(c(i) for i in range(1,q-12)),u*2-1)
        for L in (q,q+1):
            stats=[cluster(q,L,v) for v in vals]
            a,bmax=map(max,zip(*stats))
            assert 4*a<=q and 2*bmax<=q
            print('q, L, max rows and columns per test family',q,L,a,bmax)

if __name__=='__main__': run()
