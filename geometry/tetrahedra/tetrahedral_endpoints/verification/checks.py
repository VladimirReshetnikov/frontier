"""Exact finite diagnostics, extending checks.py in Projected areas and the volume of enclosing tetrahedra.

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
    assert F(27)/F(117,25) == F(75,13) < F(2700,467)
    assert F(27)/F(271,50) == F(1350,271) < 5
    Rplus = F((468000*2**32+99999)//100000,2**32)
    assert Rplus >= F(117,25) and (3/Rplus)**3 > F(".26")
    for T,c in [(F(1,2),F(".684")), (F("1.09"),F(".45215"))]:
        assert (c+3-T/2)**3 < 27*(2-T)
    assert F(".684")*6/5 > F(".8")
    target = F(121,50)
    for x in [F(".8"), F("1.15")]:
        r = F(3,2)-x
        a,b = x*r-r*r/8, 3*r/2
        assert a-b/2 == F(1,8)-(3*x-F(7,2))**2/8
        assert 4*a+2*x*x/3 == F(15,2)*x-F(23,6)*x*x-F(9,8) > target

    def values(x):
        T,c = F("1.09"),F(".45215")
        b,r = F("2.737")-2*x, F(3,2)-x
        A = (3-x)/4-F(".26")*(F(5,4)-x/2-b)
        B = r*x+(r-b)*(T-x)+(T-x)**2/2
        C = x*(T+c-x)/T-((T+c)/T-x-b)**2/(4*(1/T-F(1,2)))
        return [2*x*x/3+4*q for q in (A,B,C)]

    left,right = F("1.15"),F("1.21")
    v = values(left)
    w = values(right)
    for column,lo in [(v,("2.48414","2.51974","2.46558")),
                      (w,("2.42494","2.42142","2.42078"))]:
        assert all(target < F(y) <= x < F(y)+F(1,100000) for x,y in zip(column,lo))
    # Recover signs of the quadratic terms by exact second differences.
    midpoint = values((left+right)/2)
    assert all(2*midpoint[j]>v[j]+w[j] for j in (1,2))
    assert 4*right/3-F(64,25)<0
    x,d,Y=right,F(".26"),F("1.41")
    assert 2*x+(2-2*x)*Y+Y**2/3 > F("2.49")
    assert 2+2*d-d*d > target
    assert 2+2*d-d*d-(x-1)**2+(x-F(1,2)-2*d)**2/2 == F("2.42635") > target
    print("PASS  Rational bounds for the three cases of the symmetric proof")


def three_tilts():
    n = [tuple(F(-x,2) for x in row) for row in
         ((1,1,1), (1,-1,-1), (-1,1,-1), (-1,-1,1))]
    z = Random(271)
    for m in range(4):
        for trial in range(128):
            tau = [F(z.randrange(101),100) for j in range(3)]
            T = sum(tau)
            w = [tuple(a+(1-t)*b for a,b in zip(n[i],n[m]))
                 for i,t in zip((i for i in range(4) if i!=m),tau)]
            assert all(sum(v[j] for v in w)==(2-T)*n[m][j] for j in range(3))
            assert abs(det(*w)) == abs(2-T)/2
    # Verify the square decomposition and the two-edge algebra.
    for trial in range(512):
        w = {e:F(z.randrange(101),100) for e in combinations(range(4),2)}
        x = sum(w.values())/2
        D = [sum(t for e,t in w.items() if m in e)-x for m in range(4)]
        residual = [t-x/3-(D[m]+D[i])/2 for (m,i),t in w.items()]
        assert (sum(t*t for t in w.values())-sum(r*r for r in residual)
                == 2*x*x/3+sum(a*a for a in D)/2)
        d = -min(D)
        Y = x+d
        y = w[0,1]
        p = Y-y
        theta = x-F(1,2)
        assert y*y-(1-p)*(2*theta-p) == 2*d*y-d*d+(x-1)**2
        assert 2*x+(2-2*x)*Y+2*d*Y-3*d*d == 2+2*d-d*d-2*(x-1)**2
    print("PASS  512 simultaneous tilt determinants and 512 quadratic identities")


def endpoints():
    count = 0
    for _ in range(384):
        pts = [(F(0),F(1)),(F(1),F(0))]
        pts += [(F(rng.randrange(17),16), F(rng.randrange(17),16)) for i in range(8)]
        w = max(1-x-y for x,y in pts)
        G = cone_sum(pts)
        total = 0
        for side in range(2):
            def phi(t):
                return max((1-t)*(1-x-y)-t*x for x,y in pts)
            E = phi(w)
            total += E
            assert 0 <= E <= w*(1-w)
            for a in (F(0),F(1,7),F(1,2),F(11,12),F(1)):
                assert phi(a*w) <= (1-a)*w+a*E
                assert phi(1-a*(1-w)) <= a*E
                count += 2
            pts = [(y,x) for x,y in pts]
        assert total <= G+w*(1-w)
    print("PASS  384 two-ended area estimates and", count, "chord inequalities")


def conversion():
    for _ in range(1024):
        L, b = F(rng.randrange(40),100),F(rng.randrange(50),100)
        S=F(rng.randrange(1,60),100)
        u=S*F(rng.randrange(101),100)
        a,c = F(rng.randrange(1,100),50),F(rng.randrange(1,100),50)
        def fee(s):
            return (1-s-L)*min(1,1/max((1-s+b)*a,s*c))
        assert fee(u)>=fee(S)
    print("PASS  1024 individual loss multipliers")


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
    eta = F(11, 16)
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
    three_tilts()
    endpoints()
    conversion()
