"""Independent finite diagnostics using rational arithmetic.

These checks exercise the planar lemma and the algebraic identities of
the paper. They do not substitute for the two exhaustive passes in verify.cpp.
No solver, geometry library or network access is used.
"""
from fractions import Fraction as F
from itertools import combinations
from random import Random

if not __debug__:
    raise SystemExit("Enable Python assertions.")

rng = Random(467100)


def constants():
    assert F(27) / F(467, 100) == F(2700, 467)
    assert F(2700, 467) < F("5.781585") < F(2700000, 464233)
    assert F(300, 467)**3 > F(26, 100)
    a, b = F("0.31061190962"), F("0.31061190964")
    def poly(q):
        return (6 + 4*q - q*q)**3 - 216*(2-q)
    assert poly(a) < 0 < poly(b)
    assert F("5.55136181") < 9/(1+2*b) < 9/(1+2*a) < F("5.55136182")
    # Polynomial identity for the change of variable in the symmetric proof.
    for q in (a, b, F(1, 3), F(1, 2)):
        eta = 2*q/(2-q)
        beta, d = 1+eta/2, 1-eta/2
        v = ((6*beta-2*eta-d)*q + 6+2*eta)/6
        assert v**3-2*beta**2 == poly(q)/(27*(2-q)**3)
    print("PASS  Constants and root bracket")


def cross2(a, b, c):
    return (b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0])


def steps(pts):
    # Andrew's lower hull, traversed from left to right.
    h = []
    for p in sorted(set(pts)):
        while len(h) >= 2 and cross2(h[-2], h[-1], p) <= 0:
            h.pop()
        h.append(p)
    for (x, y), (u, v) in zip(h, h[1:]):
        if u > x and y > v:
            yield x, y, u-x, y-v


def cone_sum(pts):
    # Sum support differences for normals (dy,dx) on the lower hull.
    return sum(min(dx, dy) - dy*x - dx*y for x, y, dx, dy in steps(pts))


def jump_sum(pts):
    # Independent dual calculation. Enumerate positive crossings of lines.
    sigma = max(1-x-y for x, y in pts)
    total = F(0)
    center = 1-sigma
    for side in range(2):
        center -= min(x for x, y in pts if x+y == 1-sigma)
        lines = {(1-x-y, -x) for x, y in pts}
        times = {(a-c)/(d-b) for (a, b), (c, d) in combinations(lines, 2)
                 if b != d and (a-c)*(d-b) > 0}
        for t in times:
            pairs = [(a+b*t, b) for a, b in lines]
            D = max(pairs)[0]
            slopes = [b for value, b in pairs if value == D]
            total += D*(max(slopes)-min(slopes))
        pts = [(y, x) for x, y in pts]
    assert center >= 0
    return total + sigma*center


def projections():
    base = [(F(0), F(1)), (F(1), F(0))]
    for s in (F(0), F(1, 4), F("0.2745"), F(1, 2), F(1)):
        pts = base+[(F(0), 1-s), (1-s, F(0))]
        assert cone_sum(pts) == jump_sum(pts) == s*(1-s)
    count = 0
    for _ in range(512):
        pts = base + [(F(rng.randrange(-3, 17), 12), F(rng.randrange(-3, 17), 12))
                      for j in range(7)]
        G = cone_sum(pts)
        assert G == jump_sum(pts) and G >= 0
        sigma = max(1-x-y for x, y in pts)
        bx = -min(x for x, _ in pts)
        by = -min(y for _, y in pts)
        # All ordered choices of the two witnesses, including coincidences.
        for x, y in pts:
            for u, v in pts:
                l = sigma*(1-sigma-max(0, x)-max(0, v))
                l -= max(0, 1-sigma+by)*(sigma-1+x+y)
                l -= max(0, 1-sigma+bx)*(sigma-1+u+v)
                assert G >= l
                count += 1
    print("PASS  512 rational projections and", count, "ordered witness pairs")
    print("PASS  5 truncations, including s = 0.2745")


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def diff(x, y):
    return tuple(a-b for a, b in zip(x, y))


def cross(x, y):
    return tuple(x[j]*y[k]-x[k]*y[j] for j, k in ((1, 2), (2, 0), (0, 1)))


def det(x, y, z):
    return dot(x, cross(y, z))


def act(M, x):
    return tuple(dot(row, x) for row in M)


def frames():
    # All test matrices have trace three and strict diagonal dominance.
    idx = range(4)
    n = [tuple(F(-x, 2) for x in row) for row in
         ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))]
    eta = F(185, 256)
    for _ in range(96):
        u, v, x, y, z, *r = [F(rng.randrange(-6, 7), 128) for k in range(8)]
        M = ((1+u, z, y), (z, 1+v, x), (y, x, 1-u-v))
        inv = [tuple(t/det(*M) for t in cross(M[j], M[k]))
               for j, k in ((1, 2), (2, 0), (0, 1))]
        W = [tuple(a+b for a, b in zip(act(inv, t), cross(r, t))) for t in n]
        p = [[dot(diff(n[j], n[i]), act(M, n[j])) for j in idx] for i in idx]
        assert all(sum(row) == 3 for row in p)
        U = {(i, j): tuple(p[i][j]*a+p[j][i]*b for a, b in zip(n[i], n[j]))
             for i, j in combinations(idx, 2)}
        assert all(dot(u, act(M, diff(n[i], n[j]))) == 0 for (i, j), u in U.items())
        assert sum(dot(u, act(M, n[i])) for (i, j), u in U.items()) == (
            9-sum(p[i][j]*p[j][i] for i, j in U))
        for m in idx:
            l = [i for i in idx if i != m]
            a = {i: p[m][i]/p[i][m] for i in l}
            T = sum(a.values()) - 1
            A = {i: tuple(x+a[i]*y for x, y in zip(n[i], n[m])) for i in l}
            for i in idx:
                B = {j: dot(diff(n[j], n[m]), W[i]) for j in l}
                Z = {j: B[j] - sum(a[k]*B[k] for k in l)/T for j in l}
                assert all(sum(A[j][h]*Z[j] for j in l) == W[i][h] for h in range(3))
                if i == m:
                    assert min(Z.values()) > 0
                    continue
                j, k = sorted(set(l)-{i})
                Y = {h: 1-eta*Z[h] for h in l}
                tilted = tuple(Y[i]*x+eta*y for x, y in zip(A[i], W[i]))
                assert abs(det(tilted, A[j], A[k])) == T*abs(det(*n[1:]))
                v = act(M, diff(n[i], n[m]))
                assert dot(W[i], v) == 1+dot(r, cross(n[i], v))
    print("PASS  96 rational contact frames and 1152 tilted determinants")


if __name__ == "__main__":
    constants()
    projections()
    frames()
