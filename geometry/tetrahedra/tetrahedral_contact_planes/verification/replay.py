#!/usr/bin/env python3
"""Adapted from the supplied stability report. Rebuild selected dual leaves from their shapes and witnesses with rational arithmetic.

No floating point operations decide a test. The hexadecimal dyadics in the
sample are parsed as integers. This is NOT a coverage test; see verify.cpp.
"""
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import prod, isqrt
import sys

I = range(4)
E = list(combinations(I, 2))
OTHER = [[j for j in I if i != j] for i in I]
UNIT = 10**18
R = Q(567, 128)
assert 27/R == Q(128,21)
assert R > Q(2700, 619)


def dyadic(s):
    a, b = s.split('p')
    return Q(int(a.replace('.', ''), 16))*Q(2)**(int(b)-4*len(a.partition('.')[2]))


def down(x):
    return Q(x*UNIT//1, UNIT)


def up(x):
    return -down(-x)


def root(x, n):
    """Lower endpoint for the positive nth root, accurate to 1/UNIT."""
    assert x >= 0
    w = x*UNIT**n//1
    if n == 4:
        z = isqrt(isqrt(w))
    elif n == 2:
        z = isqrt(w)
    else:
        z = 1 << ((w.bit_length()+2)//3)
        while z**3 > w:
            z = (2*z + w//(z*z))//3
    assert z**n <= w < (z+1)**n
    return Q(z, UNIT)


def directed_trees():
    # Orient each connected undirected edge triple separately at its four roots.
    out = []
    for tri in combinations(E, 3):
        for start in I:
            nodes, pairs = [start], []
            for i in nodes:
                for j in OTHER[i]:
                    if j not in nodes and tuple(sorted((i, j))) in tri:
                        pairs.append((i,j))
                        nodes.append(j)
            if len(pairs) == 3:
                out.append(pairs)
    assert len(out) == 64
    return out


TREES = directed_trees()


def support_plane(X):
    weights = {e:Q(0) for e in permutations(I, 2)}
    t = 0
    for tree in TREES:
        w = 1/prod(X[e] for e in tree)
        t += w
        for e in tree:
            weights[e] += w
    denom = 3*t*root(t/64, 3)
    return {e: up(R*weights[e]/(denom*X[e])) for e in weights}


def det(P, group):
    # Rows are indexed by original vertices. Eliminate the LAST row.
    w = [[Q(0)]*3 for _ in I]
    for (i, j), r in zip(E, group):
        for k in range(3):
            w[i][k] += r[k]*P[i,j]
            w[j][k] += r[k]*P[j,i]
    a, b, c = [[u-v for u,v in zip(row,w[-1])] for row in w[:3]]
    return sum(a[i]*(b[i-2]*c[i-1]-b[i-1]*c[i-2]) for i in range(3))


def estimates(m, box, X, V):
    J = OTHER[m]
    lohi = {t: (min(p[t,m] for p in V),max(p[t,m] for p in V)) for t in J}
    vals = []
    for r in box[m]:
        for c in product(*(lohi[t] for t in J)):
            vals.append((sum(x/y for x,y in zip(r,c))-1)/(2*sum(1/y for y in c)))
    ends = min(vals),max(vals)
    assert 0 < ends[0] and ends[1] < min(min(row) for row in box[m])
    q = {}
    for t,u in permutations(J,2):
        mid = sum(lohi[t])/2
        rt,ru = X[m,t],X[m,u]
        z = {}
        for h in ends:
            a = root(1-h/rt,2)/(1-h/ru)
            for row in box[m]:
                x,y = row[J.index(t)],row[J.index(u)]
                b = 2*a*root(1-h/x,2)-a*a*(1-h/ru+h*(y-ru)/ru**2)
                z[x,y] = min(z.get((x,y),b),b)
        q[t,u] = [down(z[p[m,t],p[m,u]]*p[u,m]*(2*mid-p[t,m])/mid**2) for p in V]
    return q


def tree_path(box, depth):
    """Recover a sampled cell from the root using exact squared lengths.

    All points have denominator dividing 2**46. At each bisection the
    centroid of the final triangle identifies the required open half.
    """
    scale = 1 << 46
    def encode(x):
        a = x*scale
        assert a.denominator == 1
        return int(a)
    target = [[[encode(x) for x in row] for row in tri] for tri in box]
    center3 = [[sum(col) for col in zip(*tri)] for tri in target]
    t = [[[int(i==j)*scale for j in range(3)] for i in range(3)] for k in I]
    t[0] = [[scale,0,0], [scale//2,scale//2,0],
            [5*scale//16,11*scale//32,11*scale//32]]
    path = ''
    for _ in range(depth):
        best = 0
        for i,tri in enumerate(t):
            for a,b in combinations(range(3),2):
                x,y,z = (u-v for u,v in zip(tri[a],tri[b]))
                d = x*x+y*y+z*z
                if d > best:
                    best,edge = d,(i,a,b)
        i,a,b = edge
        A,B,C = t[i][a],t[i][b],t[i][3-a-b]
        def cross(x,y):
            return (x[0]-C[0])*(y[1]-C[1])-(x[1]-C[1])*(y[0]-C[0])
        P = [v-2*c for v,c in zip(center3[i],C)]
        side = (cross(A,P)-cross(P,B))*cross(A,B)
        assert side != 0
        right = side>0
        path += '1' if right else '0'
        assert all((x+y)%2==0 for x,y in zip(A,B))
        t[i][a if right else b] = [(x+y)//2 for x,y in zip(A,B)]
    assert t == target
    return path


def correction(x, y, lower=0, upper=None):
    """Entrywise upper bounds in expectation for E(x) E(y)."""
    a, b = min(x), max(x)
    if upper is not None:
        a = min(a, upper)
    b = max(lower, b)
    c, d = min(y), max(y)
    eps = Q(1,10**6)
    k = min(100, max(Q(1,1000), (d-c+eps)/(b-a+eps)))
    z = (k*(a+b)-c-d)/2
    return [u*v+(k*u-v-z)**2/(4*k) for u,v in zip(x,y)]


def direct(m, scale, slope, V, box, C, f, gap, Smax):
    assert 1 <= scale <= 30 and Q(1,1000) < slope < 2
    J = OTHER[m]
    pairs = list(combinations(J,2))
    y = [1/(3+sum(1/fun(row[J0.index(m)] for row in box[i])
                  for i in J for J0 in [OTHER[i]])) for fun in (min,max)]
    mid = {i: (min(w[k] for w in box[m])+max(w[k] for w in box[m]))/2 for k,i in enumerate(J)}
    entries = {e: [] for e in pairs}
    offset = {e: [] for e in pairs}
    D = []
    for p in V:
        i,j,k = J
        detC = p[i,j]*p[j,k]*p[k,i] + p[i,k]*p[k,j]*p[j,i]
        product = detC
        for e in pairs:
            i,j = e
            k, = set(J)-set(e)
            x = p[m,i]*p[i,j]+p[m,j]*p[j,i]-p[i,j]*p[j,i]
            assert x >= 0
            offset[e].append(x)
            # Compute this cofactor by replacing one column in the 3x3 matrix.
            def determinant(w):
                M = [[w[r] if c==e else p[r,sum(c)-r] if r in c else 0
                      for c in pairs] for r in J]
                a,b,c = M
                # Order (ij,ik,jk) has negative determinant.
                return -sum(a[t]*(b[t-2]*c[t-1]-b[t-1]*c[t-2]) for t in range(3))
            def lo(t):
                return (2*mid[t]-p[m,t])/mid[t]**2-3
            def hi(t):
                return 1/p[m,t]-3
            def val(s, up):
                return determinant({t:1+s*(hi(t) if ((t in e)==up) else lo(t)) for t in J})
            b_lo = min(val(s,False) for s in y)
            b_hi = max(val(s,True) for s in y)
            assert 0 < b_lo <= b_hi
            entries[e].append(up(scale*b_hi))
            product *= b_lo
        D.append(down(scale*slope*(4*root(product,4)-slope**3)))
    Z = f[:]
    penalty = {}
    for e in pairs:
        b = entries[e]
        Z = [a-x for a,x in zip(Z,correction(b,offset[e]))]
        penalty[E.index(e)] = [up(v+gap*max(0,u-1))
                               for v,u in zip(correction(b,C,upper=1),b)]
    score = [down(d+min(3*z,Smax*z)) for d,z in zip(D,Z)]
    return score, penalty


def check(line):
    tokens = iter(line.split())
    def read():
        return dyadic(next(tokens))
    depth,n = int(next(tokens)),int(next(tokens))
    box = [[[read() for _ in range(3)] for _ in range(3)] for _ in I]
    for tri in box:
        assert all(min(row)>0 and sum(row)==1 for row in tri)
    V = [{(i,j):r[i][k] for i in I for k,j in enumerate(OTHER[i])}
         for r in product(*box)]
    X = {e:sum(p[e] for p in V)/81 for e in V[0]}
    coeff = support_plane(X)
    A = [up(sum(p[e]*c for e,c in coeff.items())) for p in V]
    f = [1-sum(p[i,j]*p[j,i] for i,j in E) for p in V]
    assert min(f)>0
    f0 = (max(f)+min(f))/2
    C = [down(a-R*(u+f0)**2/(4*f0*a)) for a,u in zip(A,f)]
    span = (max(f)-min(f))/2+2*f0*(max(A)-min(A))/min(A)
    gap = up(R*span**2/(4*f0*min(A)))+Q(1,UNIT)
    base = [Q(0)]*81
    bonus = [[Q(0)]*81 for _ in E]
    ratios = {}
    total = 0
    use_contact = False
    Smax = R
    for _ in range(n):
        w,m,mask = read(),int(next(tokens)),int(next(tokens))
        assert w >= 0
        if m>=4:
            k,q = read(), read()
            assert 4<=m<=7 and not mask
            if w:
                use_contact = True
                vals,penalty = direct(m-4,k,q,V,box,C,f,gap,Smax)
                total += w
                for v,d in enumerate(vals):
                    base[v] += w*(d-A[v])
                    for i in range(6):
                        bonus[i][v] += w*(C[v]-(penalty[i][v] if i in penalty else 0))
            continue
        T = [[read() for _ in I] for _ in E]
        assert all(sum(r)==1 and min(r)>=0 for r in T)
        D = [det(p,T) for p in V]
        assert min(D)>0 or max(D)<0
        Smax = min(Smax, R/(3*root(min(map(abs,D)),3)))
        if not w:
            continue
        total += w
        for v,d in enumerate(D):
            base[v] += w*(3*root(abs(d),3)-A[v])
        if m < 0:
            assert mask == 0
            continue
        assert all(T[i][3]==0 for i,e in enumerate(E) if m not in e)
        J = OTHER[m]
        if m not in ratios:
            ratios[m] = estimates(m,box,X,V)
        q = ratios[m]
        idx = {t:E.index(tuple(sorted((m,t)))) for t in J}
        rho = {t:T[idx[t]][3] for t in J}
        for bit,t in enumerate(J):
            if not (mask >> bit)&1:
                continue
            s = [min([rho[t]]+[rho[u]*q[t,u][v] for u in J if u!=t]) for v in range(81)]
            assert min(s)>=0
            eps = Q(1,10**6)
            lam = min(100,max(Q(1,1000),(max(C)-min(C)+eps)/(max(s)-min(s)+eps)))
            shift = (lam*(max(s)+min(s))+max(C)+min(C))/2
            for v,(u,c) in enumerate(zip(s,C)):
                bonus[idx[t]][v] += w*down(u*c-(lam*u+c-shift)**2/(4*lam))
    assert list(tokens)==[] and total>0
    margin = min(b/total+min([y[v]/total for y in bonus]+[C[v]/2])
                 for v,b in enumerate(base))
    assert margin > 0, (depth,margin)
    return margin, tree_path(box,depth), use_contact


if __name__ == '__main__':
    if not __debug__:
        sys.exit('Run without -O.')
    with open(sys.argv[1] if len(sys.argv)>1 else 'samples.txt') as f:
        values = [check(line) for line in f if line.strip()]
    assert values
    paths = sorted(path for margin,path,used in values)
    assert all(not y.startswith(x) for x,y in zip(paths,paths[1:]))
    print('PASS on',len(values),'sampled dual leaves.')
    print('Positive contact-plane weight in',sum(used for _,_,used in values),'leaves.')
    print('Minimum normalized margin, rounded down in units of 10^-12:',min(values)[0]*10**12//1)
    print('PASS: reconstructed distinct, prefix-free paths with depths',min(map(len,paths)),'through',max(map(len,paths)))
