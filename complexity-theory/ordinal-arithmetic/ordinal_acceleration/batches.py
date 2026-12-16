"""Checkable reductions. The matrix kernel here is schoolbook by design."""
from math import isqrt
from cnf import size, split, nat, mono, ZERO
from queries import Base, ceildiv


def mm(A, B):
    return [[sum(a*b for a,b in zip(row,col)) for col in zip(*B)] for row in A]


def blank(m, n):
    return [[0]*n for _ in range(m)]


def colored_pairs(m,n,left,right,block,strict=False):
    """Sum weights on all (left >= right) pairs by color. In strict mode use >.
    Each record is (key, color, weight).
    """
    records = [(k,0,i,w) for k,i,w in left]+[(k,1,j,w) for k,j,w in right]
    records.sort(key=lambda z:(z[0],z[1] if strict else -z[1]))
    G = max(1,ceildiv(len(records),block))
    A, B, local, prefix = blank(m,G),blank(G,n),blank(m,n),[0]*n
    for g in range(G):
        B[g] = prefix.copy()
        earlier = []
        for _,side,i,w in records[block*g:block*(g+1)]:
            if side == 1:
                prefix[i] += w
                earlier.append((i,w))
            else:
                A[i][g] += w
                for j,v in earlier:
                    local[i][j] += w*v
    cross = mm(A,B)
    return [[u+v for u,v in zip(a,b)] for a,b in zip(cross,local)]


def shift_table(X,L,block):
    """Return body lengths of the lists (X[i]+f, v) for (f,v) in L[j]."""
    m,n = len(X),len(L)
    lrows = [(e,x,i,x.bit_length(),(1<<x.bit_length())-x,size(e))
             for i,row in enumerate(X) for e,x in row]
    rrows = [(e,y,j,y.bit_length(),(1<<y.bit_length())-y)
             for j,col in enumerate(L) for f,_ in col for e,y in [f[0]]]
    ans = [[size(lam)-2 for lam in L] for _ in X]
    def include(lf,rf,sign=1,strict=False):
        pairs = colored_pairs(m,n,[(lf(e,x,p,u,s)[0],i,lf(e,x,p,u,s)[1])
                                    for e,x,i,p,u,s in lrows],
                               [(rf(e,y,q,v)[0],j,rf(e,y,q,v)[1])
                                    for e,y,j,q,v in rrows],block,strict)
        for i in range(m):
            for j in range(n):
                ans[i][j] += sign*pairs[i][j]
    def equal(testL,testR,sign=1):
        include(testL,testR,sign)
        include(lambda e,x,p,u,s: (e,testL(e,x,p,u,s)[1]),
                lambda e,y,q,v: (e,testR(e,y,q,v)[1]),-sign,True)
    include(lambda e,x,p,u,s:(e,s+p),lambda e,y,q,v:(e,1),1,True)
    equal(lambda e,x,p,u,s:((e,p),p),lambda e,y,q,v:((e,q),1))
    equal(lambda e,x,p,u,s:((e,p),1),lambda e,y,q,v:((e,q),q),-1)
    equal(lambda e,x,p,u,s:(e,1),lambda e,y,q,v:(e,1),-1)
    equal(lambda e,x,p,u,s:((e,-u),1),lambda e,y,q,v:((e,-y),1))
    equal(lambda e,x,p,u,s:((e,x),1),lambda e,y,q,v:((e,v),1))
    return ans


def product_lengths(A,B,block):
    L,b = zip(*(split(x) for x in B))
    table = shift_table([x[0][0] if x else ZERO for x in A],L,block)
    widths = coefficient_widths([x[0][1] if x else 0 for x in A],list(b))
    for i,x in enumerate(A):
        for j,y in enumerate(B):
            if not x:
                table[i][j]=2
                continue
            table[i][j] += 2
            if b[j]:
                c = x[0][1]
                table[i][j] += size(x)-2+widths[i][j]-c.bit_length()
    return table


def power_lengths(A,B,block):
    """All bases must be infinite."""
    L,b = zip(*(split(x) for x in B))
    t = max(v.bit_length() for v in b)
    bases = [Base(x,t) for x in A]
    prefixes = shift_table([x.g for x in bases],L,block)
    digits = coefficient_widths([x.h for x in bases],list(b))
    prev = coefficient_widths([x.h for x in bases],[max(0,v-1) for v in b])
    out = blank(len(A),len(B))
    for i,x in enumerate(bases):
        for j,v in enumerate(b):
            p = prefixes[i][j]
            if v < 2 or x.a:
                out[i][j] = x.result_length(p,v)
            else:
                t = digits[i][j]-1
                last = x.cross.hits[t] if prev[i][j] <= t else x.r
                out[i][j] = 2+x.C0+x.r*(p+t)+last
    return out


def dominance_embedding(U,V):
    """Return left and right ordinal lists and baseline for sum [U_ik>=V_kj]."""
    k = len(V)
    P = 1 << max(v for row in U+V for v in row).bit_length()
    A = [mono(tuple((nat(k-i), 3*P+u) for i,u in enumerate(row))) for row in U]
    B = [tuple((mono(nat(k-i), 5*P-v),1) for i,v in enumerate(col))
         for col in zip(*V)]
    baseline = 2
    prefix = 0
    for l in range(k,0,-1):
        baseline += prefix+size(nat(l))+(P.bit_length()+2)+3
        prefix += size(nat(l))+P.bit_length()+1
    return A,B,baseline


def occurrence_embedding(U,V):
    """Recover the number of pairs u in U_i,v in V_j with u >= v."""
    positions = [(v,-1,j) for j,row in enumerate(V) for v in row]
    positions += [(u,1,i) for i,row in enumerate(U) for u in row]
    offset = 1 << len(positions).bit_length()
    X, Y = [[] for _ in U],[[] for _ in V]
    for index,(_,side,i) in enumerate(sorted(positions),offset):
        (X if side==1 else Y)[i].append(nat(index))
    A = [mono(tuple((e,1) for e in reversed(row))) for row in X]
    B = [tuple((mono(e),1) for e in reversed(col)) for col in Y]
    return A,B,size(nat(offset))+1


def ordered_product(A,B,D,width=None):
    """Ordered matrix product over ordinals below omega**(D+1).
    Matrices here contain coefficient vectors in *increasing* degree.
    """
    n,k,m = len(A),len(B),len(B[0])
    width = width or max(1,isqrt(k))
    def deg(x):
        return next((i for i in range(len(x)-1,-1,-1) if x[i]),-1)
    def value(a,b,t):
        d = deg(a)
        if d < 0:
            return 0
        if t > d:
            return b[t-d] if t-d <= D else 0
        if not b[0]:
            return 0
        return a[t]*b[0] if t == d else a[t]
    result = [[[0]*(2*D+1) for _ in range(m)] for _ in A]
    locked = [[[False]*(2*D+1) for _ in range(m)] for _ in A]
    for start in reversed(range(0,k,width)):
        S = range(start,min(start+width,k))
        total = [blank(n,m) for _ in range(2*D+1)]
        def accumulate(t,a,b):
            T = mm([[a(row[q]) for q in S] for row in A],
                   [[b(bv) for bv in B[q]] for q in S])
            for i in range(n):
                for j in range(m):
                    total[t][i][j] += T[i][j]
        for d in range(D+1):
            accumulate(d,lambda x:x[d] if deg(x)==d else 0,lambda y:y[0])
            accumulate(d,lambda x:x[d] if deg(x)>d else 0,lambda y:int(y[0]>0))
            for f in range(1,D+1):
                accumulate(d+f,lambda x:int(deg(x)==d),lambda y:y[f])
        for i in range(n):
            for j in range(m):
                peak = max((t for t in range(2*D+1) if total[t][i][j]),default=-1)
                for t in range(2*D+1):
                    if locked[i][j][t]:
                        continue
                    if peak <= t:
                        result[i][j][t] += total[t][i][j]
                    else:
                        for q in reversed(S):
                            a,b = A[i][q],B[q][j]
                            result[i][j][t] += value(a,b,t)
                            if deg(a)>=0 and deg(b)>=0 and deg(a)+deg(b)>t:
                                locked[i][j][t] = True
                                break
    return result


def coefficient_widths(A, B):
    """All cross-product widths via dyadic ranks, also accepting zero."""
    def key(x, q):
        # All fractions are <= 1. Sort 1 last and drop only trailing zeros.
        return format(x, '0%db' % (q+1)).rstrip('0')
    def pair(x):
        q = x.bit_length()
        if not x:
            return '',''
        return (key(x,q),key(ceildiv(1 << (2*q-1),x),q))
    pairs = {x:pair(x) for x in A+B}
    ranks = {s:i for i,s in enumerate(sorted({s for p in pairs.values() for s in p}))}
    data = {x:(x.bit_length(),ranks[a],ranks[b]) for x,(a,b) in pairs.items()}
    def width(x,y):
        if not x or not y:
            return 0
        p,ax,bx = data[x]
        q,ay,by = data[y]
        return p+q-1+int(ax>=by if p<=q else ay>=bx)
    return [[width(x,y) for y in B] for x in A]
