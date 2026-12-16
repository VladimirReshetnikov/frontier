"""Exact ring model for the noncommutative reduction, H = S3 in S3 x C2."""
from itertools import permutations, product
from transfer import inverse, multiply, transpose
from math import prod

def mm(a,b,q):
    return [[x%q for x in r] for r in multiply(a,b)]

def eye(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]

def combine(a,b,f,q):
    return [[f(x,y)%q for x,y in zip(r,s)] for r,s in zip(a,b)]

def test():
    H=list(permutations(range(3)))
    n=len(H)
    def mult(a,b): return tuple(a[i] for i in b)
    def inv(a): return tuple(a.index(i) for i in range(3))
    # The left regular action permutes basis vectors by g -> h*g.
    perm=[[H.index(mult(h,g)) for g in H] for h in H]
    iv=[[row.index(j) for j in range(n)] for row in perm]
    I=eye(n)
    p=7
    q=p**5
    # Search the residue field for vectors generating a smallest submodule
    # inside a specified invariant complement, and average a projection.
    def independent(cols):
        basis={}
        idx=[]
        for k,w in enumerate(cols):
            v=list(w)
            for i,u in basis.items():
                v=[(a-v[i]*b)%p for a,b in zip(v,u)]
            if any(v):
                i=next(i for i,a in enumerate(v) if a)
                basis[i]=[a*pow(v[i],-1,p)%p for a in v]
                idx.append(k)
        return [cols[i] for i in idx]
    def avg(P,m):
        return [[sum(P[t[i]][t[j]] for t in iv)*pow(n,-1,m)%m
                 for j in range(n)] for i in range(n)]
    remain=I[:]
    spaces=[]
    trials=0
    while remain:
        best=None
        for coeff in product(range(p),repeat=len(remain)):
            if not any(coeff): continue
            trials+=1
            v=mm([coeff],remain,p)[0]
            cols=independent([[v[i] for i in t] for t in iv])
            if best is None or len(cols)<len(best):
                best=cols
                if len(cols)==1: break
        spaces.append(best)
        full=transpose(independent(best+I))
        proj=avg(mm(transpose(best),inverse(full,p)[:len(best)],p),p)
        remain=independent(transpose(mm(combine(I,proj,lambda a,b:a-b,p),
                                         transpose(remain),p)))
    dims=list(map(len,spaces))
    assert sorted(dims)==[1,1,2,2]
    C=transpose(sum(spaces,[]))
    D=inverse(C,p)
    start=0
    lifted=[]
    needed=0
    for cols in spaces:
        d=len(cols)
        E=avg(mm(transpose(cols),D[start:start+d],p),q)
        start+=d
        needed+=int(mm(E,E,q)!=E)
        for _ in range(3):
            E=mm(mm(E,E,q),combine(I,E,lambda x,y:3*x-2*y,q),q)
        assert mm(E,E,q)==E
        lifted+=transpose(mm(E,transpose(cols),q))
    C=transpose(lifted)
    # Invert over the local ring using unit pivots.
    def invert_mod(A):
        rows=[list(a)+b for a,b in zip(A,I)]
        for j in range(n):
            i=next(i for i in range(j,n) if rows[i][j]%p)
            rows[i],rows[j]=rows[j],rows[i]
            a=pow(rows[j][j],-1,q)
            rows[j]=[z*a%q for z in rows[j]]
            for i in range(n):
                if i!=j:
                    rows[i]=[(u-rows[i][j]*v)%q for u,v in zip(rows[i],rows[j])]
        return [r[n:] for r in rows]
    D=invert_mod(C)
    assert mm(C,D,q)==I
    block=[i for i,k in enumerate(dims) for _ in range(k)]
    def split(A):
        B=mm(mm(D,A,q),C,q)
        assert all(not B[i][j] for i in range(n) for j in range(n) if block[i]!=block[j])
        assert mm(mm(C,B,q),D,q)==A
        return B
    for t in iv: split([I[i] for i in t])
    # Functions on the whole group need not be constant on conjugacy classes.
    G=list(product(range(2),H))
    def w(a,b):
        c,x=a
        d,y=b
        return ((c^d)*313+53*H.index(mult(x,inv(y)))**2+9)%q
    A=[[w(a,b) for b in G] for a in G]
    for i,j in product([0,n],repeat=2):
        split([r[j:j+n] for r in A[i:i+n]])
    print("S3 in S3 x C2: dimensions",dims,"modulus",q,"non-idempotent initial lifts",needed)
    assert needed>0
if __name__=="__main__": test()
