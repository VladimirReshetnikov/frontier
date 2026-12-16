"""Small exact models for the paper. No accelerated contraction is used."""
from itertools import permutations, product, combinations
from math import factorial, comb, prod

def transpose(A):
    return list(map(list, zip(*A)))

def multiply(A, B):
    return [[sum(x*y for x,y in zip(a,b)) for b in zip(*B)] for a in A]

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def subsets(items):
    return (s for k in range(len(items)+1) for s in combinations(items,k))

def subsets_of_size(n,k):
    return combinations(range(n),k)

def compositions(k,m):
    if m == 0:
        if k == 0: yield ()
    elif m == 1:
        yield (k,)
    else:
        for j in range(k+1):
            for tail in compositions(k-j,m-1):
                yield (j,)+tail

def sign(a):
    return (-1)**sum(x>y for i,x in enumerate(a) for y in a[i+1:])

def minor(A,I,J):
    assert len(I)==len(J)
    return sign(J)*sum(sign(p)*prod(A[i][j] for i,j in zip(I,p))
               for p in permutations(J))

def powers(A,a,b):
    """Coefficient of y^b in (Ay)^a by mixed finite differences."""
    if sum(a)!=sum(b): return 0
    total=0
    for t in product(*(range(j+1) for j in b)):
        u=prod(comb(j,x)*(-1)**(j-x) for j,x in zip(b,t))
        total+=u*prod(dot(row,t)**e for row,e in zip(A,a) if e)
    d=prod(map(factorial,b))
    assert total%d==0
    return total//d

def slow_powers(A,a,b):
    choices=[i for i,j in enumerate(a) for _ in range(j)]
    return sum(prod(A[i][j] for i,j in zip(choices,p))
               for p in product(range(len(b)),repeat=len(choices))
               if tuple(p.count(k) for k in range(len(b)))==b)

def split_sign(ordered,groups):
    """Reorder selected coordinates from ordered to the given group order."""
    rank={j:i for i,j in enumerate(ordered)}
    return sign([rank[j] for g in groups for j in g if j in rank])

def local_minor(A,I,J,row_groups,col_groups):
    out=split_sign(I,row_groups)*split_sign(J,col_groups)
    for rows,cols in zip(row_groups,col_groups):
        r=[i for i in rows if i in I]
        c=[i for i in cols if i in J]
        if len(r)!=len(c): return 0
        out*=minor(A,r,c)
    return out

def crossing(occupied,left,right):
    """Two endpoint signs and a cell-level sign, Section 3."""
    # left, right are the lists of ordered coordinates at the sites
    sel=set(occupied)
    cells=[[[x for x in sorted(sel) if x in L and x in R] for R in right] for L in left]
    s=1
    for i,L in enumerate(left):
        loc=[x for x in L if x in sel]
        s*=sign([loc.index(x) for cell in cells[i] for x in cell])
    for j,R in enumerate(right):
        loc=[x for x in R if x in sel]
        s*=sign([loc.index(x) for row in cells for x in row[j]])
    for i,r in enumerate(cells):
        for k in range(i):
            for j,c in enumerate(r):
                for l in range(j+1,len(r)):
                    s*=(-1)**(len(c)*len(cells[k][l]))
    return s

def mixed(U,V,B,rows,allowed,target,labels,mod):
    """[y^target z^labels] of the functional-graph polynomial.
    A=U diag(Bz) V. 'allowed' gives vertices allowed in the signed minor.
    Dense enumeration of every intermediate occupation and every minor.
    """
    n,m=len(U),len(B)
    out=0
    assert sum(target)==sum(labels)==len(rows)
    for S in subsets(allowed):
        a=tuple(int(i in rows and i not in S) for i in range(n))
        b=tuple(t-int(i in S) for i,t in enumerate(target))
        if min(b)<0: continue
        dets=[]
        for T in subsets_of_size(m,len(S)):
            d=minor(U,S,T)*minor(V,T,S)%mod
            if d: dets.append((T,d))
        for u in compositions(sum(a),m):
            # using transpose duality reduces the size of one grid
            # a_i is 0 or 1, so [x^u](Ux)^a = [x^a](U^t x)^u / u!
            z=powers(transpose(U),u,a)//prod(map(factorial,u))
            z=z*powers(V,u,b)%mod
            if not z: continue
            for T,d in dets:
                c=tuple(t+int(i in T) for i,t in enumerate(u))
                out+=(-1)**len(S)*d*z*powers(B,c,labels)
    return out%mod

def inverse(A,p):
    n=len(A)
    rows=[list(a)+[int(i==j) for j in range(n)] for i,a in enumerate(A)]
    for j in range(n):
        t=next(i for i in range(j,n) if rows[i][j]%p)
        rows[t],rows[j]=rows[j],rows[t]
        k=pow(rows[j][j],-1,p)
        rows[j]=[a*k%p for a in rows[j]]
        for i in range(n):
            if i!=j:
                rows[i]=[(a-rows[i][j]*b)%p for a,b in zip(rows[i],rows[j])]
    return [r[n:] for r in rows]

def toeplitz(n,lab,d,p):
    """Two-digit interpolation. lab(i-j) is the index of a variable, or None."""
    from math import isqrt
    b=isqrt(n-1)+1
    q=2*b-1
    E=[[pow(t,j,p) for j in range(q)] for t in range(q)]
    F=inverse(E,p)
    order=list(product(range(q),repeat=2))
    D=[[E[i][j%b]*E[k][j//b]%p for j in range(n)] for i,k in order]
    B=[]
    for i,k in order:
        v=[0]*d
        for l,h in order:
            a=l+b*h-(n-1)
            t=lab(a) if -(n-1)<=a<n else None
            if t is not None: v[t]+=F[l][i]*F[h][k]
        B.append([x%p for x in v])
    return transpose(D),[r[::-1] for r in D],B

def group_cyclic(n,p,root):
    assert pow(root,n,p)==1 and all(pow(root,i,p)!=1 for i in range(1,n))
    # A[i,j] = z[(j-i) mod n]
    V=[[pow(root,i*j,p) for j in range(n)] for i in range(n)]
    B=[[pow(root,-i*j,p) for j in range(n)] for i in range(n)]
    U=[[x*pow(n,-1,p)%p for x in row] for row in B]
    return U,V,B

def realize(U,V,B,z,p):
    return [[a%p for a in row] for row in
            multiply(U,[[dot(b,z)*x for x in v] for b,v in zip(B,V)])]

def direct(A,rows,allowed,target,labels,lab):
    """Tiny ground truth by all functions, including loops."""
    n=len(A)
    out=0
    for js in product(range(n),repeat=len(rows)):
        f=dict(zip(rows,js))
        if any(js.count(i)!=k for i,k in enumerate(target)): continue
        z=[lab(i,j) for i,j in f.items()]
        if any(z.count(i)!=k for i,k in enumerate(labels)): continue
        for i in allowed:
            seen=set()
            while i in allowed and i not in seen:
                seen.add(i)
                i=f[i]
            if i in seen: break
        else:
            out+=prod(A[i][j] for i,j in f.items())
    return out
