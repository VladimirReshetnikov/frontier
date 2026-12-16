"""Check the minimum enclosing volumes for the cube-octahedron intersections.

Python 3.10+. All calculations, including split selection, use integers or
rational numbers. The proof and normalization appear in the main paper.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import gcd

if not __debug__:
    raise SystemExit("Enable Python assertions.")

DEN = 10000
C = 7737                  # C / DEN < c_* < (C+3) / DEN
assert C*(C+15000)**2 < 4*DEN**3 < (C+3)*(C+15003)**2
assert 1020*(C+15000) < 3000*C and 3000*(C+3) < 1023*(C+15003)

rays = list(product([-1, 1], repeat=3))
rays += [tuple(s*int(j == i) for j in range(3)) for i in range(3) for s in (-1, 1)]


def normal_cones(lower):
    """Triples of facet rays at vertices, for the two combinatorial types."""
    groups = []
    if lower:
        for a in range(8):
            for i, j in combinations(range(8, 14), 2):
                if all((x == 0 or x == z) and (y == 0 or y == z)
                       for x,y,z in zip(rays[i], rays[j], rays[a])):
                    groups.append((a, i, j))
    else:
        for j in range(8, 14):
            for a, b in combinations(range(8), 2):
                agree = all(x == 0 or x == y == z for x,y,z in zip(rays[j], rays[a], rays[b]))
                if agree and sum(x != y for x,y in zip(rays[a], rays[b])) == 1:
                    groups.append((a, b, j))
    assert len(groups) == 24
    return groups


def cases(cones):
    """One representative of every orbit of unordered selections with repeats."""
    def image(i, s, p):
        u = rays[i]
        return rays.index(tuple(u[j]*x for j,x in zip(p, s)))
    maps = []
    for s in product([-1, 1], repeat=3):
        for p in permutations(range(3)):
            maps.append([cones.index(tuple(sorted(image(r,s,p) for r in t))) for t in cones])
    seen = set()
    for g in combinations_with_replacement(range(24), 4):
        if g not in seen:
            seen.update(tuple(sorted(f[i] for i in g)) for f in maps)
            yield g
    assert len(seen) == 17550


def det(x, y, z):
    return (x[0]*(y[1]*z[2]-y[2]*z[1]) + x[1]*(y[2]*z[0]-y[0]*z[2])
            + x[2]*(y[0]*z[1]-y[1]*z[0]))


def kernel(a):
    """Primitive positive kernel for a minimal dependence, or None."""
    v = [rays[i] for i in a]
    if len(a) == 2:
        return (1,1) if all(x == -y for x,y in zip(*v)) else None
    if len(a) == 3:
        if det(*v):
            return
        for i,j in ((0,1), (0,2), (1,2)):
            q = [v[k-2][i]*v[k-1][j] - v[k-2][j]*v[k-1][i] for k in range(3)]
            if any(q):
                break
    if len(a) == 4:
        q = [(-1)**j*det(*(v[:j] + v[j+1:])) for j in range(4)]
    if min(q) > 0 or max(q) < 0:
        d = gcd(*q)
        return tuple(abs(t)//d for t in q)


circuits = {}
for n in (2,3,4):
    for a in combinations(range(14), n):
        q = kernel(a)
        if q:
            circuits[a] = q
            assert all(sum(rays[i][k]*j for i,j in zip(a,q)) == 0 for k in range(3))
assert len(circuits) == 41


def columns(g, cones):
    """Place a positive circuit on all possible slots in the four cones.

    The mask retains all twelve slots for peeling. The reduced record is
    (row 1, row 2, row 3, DEN*cost(C/DEN), A-B, B), with row 4 implicit.
    """
    entries = [i for j in g for i in cones[j]]
    ans = []
    for z in circuits:
        pos = [[n for n,j in enumerate(entries) if j == i] for i in z]
        for t in product(*pos):
            mask = sum(1 << i for i in t)
            vec = [[0]*3 for _ in range(4)]
            A = B = 0
            for i,u,k in zip(z, circuits[z], t):
                if i >= 8:
                    A += u
                else:
                    B += u
                for j in range(3):
                    vec[k//3][j] += rays[i][j]*u
            d = C*A + 15000*B
            ans.append((mask, tuple(map(tuple, vec[:3])) + (d, A-B, B)))
    return ans


@lru_cache(None)
def gap(a, b, c):
    """First result tests all cubic coefficients. Second tests the AM-GM group."""
    v = abs(sum(det(x[0], y[1], z[2]) for x,y,z in permutations((a,b,c))))
    u = (9 * 3000**2 // 4) * v
    def endpoints(z):
        x,y = z[4], z[5]
        if lower:
            return 3000*y + 750*x, 3000*y + 1000*x
        return 3000*y + 1000*x, 3000*y + min(1020*x, 1023*x)
    h,i = endpoints(a)
    j,k = endpoints(b)
    l,m = endpoints(c)
    if lower:
        d = min(h*j*l-750*u, i*j*l+h*k*l+h*j*m-2500*u,
                i*k*l+i*j*m+h*k*m-2750*u, i*k*m-1000*u)
    else:
        # For the upper endpoint use the original (unnormalized) product
        # at C/DEN, increasing in c. This avoids rounding at equality.
        d = min(h*j*l-1000*u, i*j*l+h*k*l+h*j*m-3023*u,
                i*k*l+i*j*m+h*k*m-3046*u, a[3]*b[3]*c[3]-9*DEN**3*v)
    return d, a[4]*b[5]*c[5] + b[4]*c[5]*a[5] + c[4]*a[5]*b[5] - v


def add(a, b):
    return (tuple(tuple(x+y for x,y in zip(p,q)) for p,q in zip(a[:3],b[:3]))
            + tuple(p+q for p,q in zip(a[3:],b[3:])))


def split_key(uv):
    u,v = uv
    diff = sum((p*v[3]-q*u[3])**2 for a,b in zip(u[:3],v[:3]) for p,q in zip(a,b))
    avoid = sum(gap(x,x,x)[0] != 0 for x in uv) if lower else 0
    return (u != v, avoid, Fraction(diff, (u[3]*v[3])**2))


def check(a, depth=0):
    a = tuple(sorted(set(a)))
    counts['depth'] = max(counts['depth'], depth)
    counts['nodes'] += 1
    assert depth <= 60
    bad = []
    group = set()
    for triple in combinations_with_replacement(a, 3):
        r,s = gap(*triple)
        if r < 0:
            x,y,z = triple
            group.update(triple)
            bad.append((s >= 0, Fraction(r, x[3]*y[3]*z[3]), triple))
    if not bad:
        counts['plain'] += 1
        return
    if all(gap(*t)[1] >= 0 for t in combinations_with_replacement(sorted(group), 3)):
        counts['special'] += 1
        return
    _,_,triple = min(bad)
    p,q = max(combinations(triple, 2), key=split_key)
    assert p != q
    new = add(p,q)
    check([v for v in a if v != p]+[new], depth+1)
    check([v for v in a if v != q]+[new], depth+1)


def cover(items, fixed=()):
    """Peel off a multiple of one positive circuit until a slot vanishes."""
    if len(items) + len(fixed) <= 10 or len(items) <= 2:
        counts['cones'] += 1
        check(fixed + tuple(v for mask,v in items))
        return
    def children(m):
        return [[pair for pair in items if not pair[0] & (1<<i)]
                for i in range(12) if m & (1<<i)]
    def cost(pair):
        return sum((len(child)+1)**3 for child in children(pair[0]))
    m,v = min(items, key=cost)
    for child in children(m):
        cover(child, fixed+(v,))


for lower in (False, True):
    cones = normal_cones(lower)
    counts = Counter()
    for g in cases(cones):
        counts['orbits'] += 1
        cover(columns(g, cones))
        gap.cache_clear()
    leaves = counts['special'] + counts['plain']
    assert counts['orbits'] == (412 if lower else 434) and 2*leaves == counts['nodes'] + counts['cones']
    print('Range', '[1/2, 3/4]' if lower else '[3/4, c_*]')
    for key in ('orbits', 'cones', 'nodes', 'plain', 'special', 'depth'):
        print(f'{key:10} {counts[key]:8}')
    print('PASS', flush=True)
