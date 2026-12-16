"""Rational replay of selected weighted leaves, including the skew estimates.
Adapted from replay.py supplied with An upper bound below six for enclosing
tetrahedra. The contact-plane calculations and checks are new.

Python 3.10+, standard library only. The exhaustive proof uses verify.cpp.
"""
from fractions import Fraction as F
from math import isqrt
from itertools import combinations, product
from pathlib import Path
from sys import argv

if not __debug__:
    raise SystemExit("Enable assertions.")
R = F(464233, 100000)
Q = 2**32
indices = range(4)
edges = list(combinations(indices, 2))
signs = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
corners = list(product((-1, 1), repeat=5))


def cube(x):
    """Round the positive cube root down on a 10^-20 grid."""
    assert x > 0
    den = 10**20
    s = x.numerator * den**3 // x.denominator
    a, b = 0, 1 << (s.bit_length() // 3 + 1)
    while b - a > 1:
        m = (a + b) // 2
        if m**3 <= s:
            a = m
        else:
            b = m
    assert a**3 <= s < (a+1)**3
    return F(a, den)


class Form:
    """Constant, linear coefficients and absolute remainder on a unit box."""
    def __init__(self, b, slopes=(0,)*5, error=0):
        self.b = F(b)
        self.v = tuple(map(F, slopes))
        self.err = F(error)
        self.radius = sum(map(abs, self.v)) + self.err
        self.lo, self.hi = self.b - self.radius, self.b + self.radius

    @staticmethod
    def cast(y):
        return y if isinstance(y, Form) else Form(y)

    def __add__(self, y):
        y = self.cast(y)
        return Form(self.b+y.b, (a+b for a, b in zip(self.v, y.v)), self.err+y.err)

    __radd__ = __add__

    def __neg__(self):
        return Form(-self.b, (-a for a in self.v), self.err)

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return (-self) + y

    def __mul__(self, y):
        y = self.cast(y)
        return Form(self.b*y.b, (self.b*b+y.b*a for a, b in zip(self.v, y.v)),
                    self.radius*y.radius+abs(self.b)*y.err+abs(y.b)*self.err)

    __rmul__ = __mul__

    def __truediv__(self, y):
        y = self.cast(y)
        assert y.lo > 0
        a = self.b / y.b
        diff = self - a*y
        return Form(a, (g/y.b for g in diff.v),
                    (diff.err + diff.radius*y.radius/y.lo)/y.b)

    def bound(self, sign):
        return Form(self.b + sign*self.err, self.v)

    def values(self):
        assert not self.err
        return [self.b+sum(v*s for v, s in zip(self.v, t)) for t in corners]


def sec(x, sub=False):
    a, b = x.lo, x.hi
    l, h = 3*cube(a), 3*cube(b)
    chord = l + (x-a)*((h-l)/(b-a))
    return (chord-x if sub else chord).bound(-1)


def path_to(mid, rad):
    c = [Q//2, Q//2, Q, Q, 0]
    w = [Q//2, Q//2, Q, Q, 2*Q]
    path = ''
    while w != rad:
        assert len(path) < 95
        j = w.index(max(w))
        assert w[j] % 2 == 0
        w[j] //= 2
        right = int(mid[j] > c[j])
        c[j] += (2*right - 1)*w[j]
        path += str(right)
    assert mid == c
    return path



R0 = F(9, 2)
eta = F(185, 256)
beta = F(1351*Q//740, Q)
axes = range(3)
normal = [[F(-v, 2) for v in s] for s in signs]


def constants():
    assert 27/R == F(2700000, 464233) < F('5.816045') < F(1125, 188)
    assert (3/R)**3 > F(26, 100)
    def profile(e):
        g = cube(2*(1+e/2)**2)
        return (36*g - 18 - 9*e)/(6+e)
    assert F('4.6423340058') < profile(eta) < F('4.6423340060')
    assert F('4.55952') < profile(F(0)) < F('4.55953')
    # The optimum for the regular shape and the symmetric-body estimate.
    left, right = F("0.72231072112"), F("0.72231072113")
    assert (6-left)**3 > 54*(2+left) and (6-right)**3 < 54*(2+right)
    assert 9*(2+right)/(6-right) < F("4.65")
    assert F("5.81603992") < 3*(6-right)/(2+right)
    assert 3*(6-left)/(2+left) < F("5.81603993")
    assert 12*F("1.6")*F("1.12")/F(".88")*F(".4")**2 < 4
    assert 4*(F(93,91)-1) < F(".3")**2
    print("PASS  Scalar constants, regular profile and symmetric bound")


def norm(u):
    t = sum((abs(x.b)+x.radius)**2 for x in u)
    d = 10**24
    k = isqrt(t.numerator*d*d//t.denominator)+1
    assert k*k >= t*d*d
    return F(k,d)


def cube_form(x):
    u = cube(x.b)
    diff = x-u**3
    y = u + diff/(3*u*u)
    err = (abs(diff.b)+diff.radius)**2/(9*cube(x.lo)**5)
    return Form(y.b, y.v, y.err+err)


def dot(u, v):
    return sum(a*b for a, b in zip(u, v))


def cross(u, v):
    return [u[(i+1)%3]*v[(i+2)%3]-u[(i+2)%3]*v[(i+1)%3] for i in axes]


def tilted(M, det, p, mass, weights, add):
    # Reconstruct the dual frame via cross products of rows.
    dual = [cross(M[(i+1)%3], M[(i+2)%3]) for i in axes]
    W = [[dot(row, n)/det for row in dual] for n in normal]
    L = max(sum(abs(x.b)+x.radius for x in row) for row in M)
    b = R/R0 - 1
    kap = (3+3*b+b*b)*L/det.lo
    d = 10**24
    rho = F(1+isqrt((kap*b).numerator*d*d//(kap*b).denominator), d)
    assert rho*rho >= kap*b
    s = sec(det)/3
    assert s.lo > 0
    lam = (Form(1)/s).bound(1)
    q = R0*s.lo
    U = [dot(a, [M[1][2], M[2][0], M[0][1]]) for a in signs]

    # Cache each ordered pair. The coefficient of the skew vector is
    # reconstructed in Euclidean coordinates using cross products.
    cache = {}
    def get_flag(m, i):
        if (m,i) in cache:
            return cache[m,i]
        idx = sorted(set(indices)-{m})
        A = {l: p[m][l]/p[l][m] for l in idx}
        T = sum(A.values())-1
        assert T.lo > 0
        vectors = {l: [u-v for u,v in zip(normal[l],normal[m])] for l in idx}
        B = {l: [dot(w, W[i])] + cross(normal[i], w) for l,w in vectors.items()}
        D = [sum(A[l]*B[l][k] for l in idx)/T for k in indices]
        Y = {l: [int(k==0)+eta*(D[k]-B[l][k]) for k in indices] for l in idx}
        assert all(v[0].lo > rho*norm(v[1:]) for v in Y.values())
        j,k = sorted(set(idx)-{i})
        prod = T*Y[j][0]*Y[k][0]
        G = cube_form(prod)
        rel = [norm(Y[l][1:])/Y[l][0].lo for l in (j,k)]
        r = rho*max(rel)
        assert r < 1
        curvature = G.hi*(1+r)/(2*(1-r))*sum(h*h for h in rel)
        base = sec(prod)-T-1+sum((1-Y[l][0])*((1+A[l])/4) for l in idx)
        grad = [sum((G/Y[l][0])*Y[l][t] for l in (j,k))
                - sum(Y[l][t]*((1+A[l])/4) for l in idx) for t in (1,2,3)]
        co = {tuple(sorted((m,l))): [z/p[l][m] for z in Y[l]] for l in idx}
        cache[m,i] = base, grad, co, curvature
        return cache[m,i]

    for label, wt in enumerate(weights):
        if not wt:
            continue
        total = 3 if label == 3 else 1
        base = -3*total*eta*lam
        linear = [Form(0) for _ in axes]
        curv = 0
        coeff = {e:[Form(0) for _ in indices] for e in edges}
        for i in indices:
            column = Form(0)
            for m in indices:
                if m == i:
                    continue
                h, = [l for l in axes if signs[m][l] == signs[i][l]]
                if label < 3 and h != label:
                    continue
                alpha = (Form(1) if label != 3 else
                         1+F(3,8)*(3*U[m]+U[i])+beta*(M[h][h]-1))
                assert alpha.lo >= 0
                column += alpha
                a, g, c, z = get_flag(m,i)
                base += alpha*a
                linear = [x + alpha*y for x,y in zip(linear,g)]
                for e,values in c.items():
                    coeff[e] = [x + alpha*y for x,y in zip(coeff[e],values)]
                curv += alpha.hi*z
            assert column.lo == column.hi == total

        for e, co in coeff.items():
            val = base.bound(-1) - (mass*co[0]).bound(1)
            d = norm([x - mass*y for x,y in zip(linear,co[1:])])
            gain = q*max(0, co[0].lo-rho*norm(co[1:])) - 3*total*eta*lam.hi
            g = max(0,gain)/kap - curv
            z = min(rho,d/(2*g)) if g > 0 else rho
            add(e,wt,(val + min(0,gain)*b + g*z*z-d*z).values())


def check(line):
    vals = list(map(int, line.split()))
    assert len(vals) == 23
    c, w, mask, weights = vals[:5], vals[5:10], vals[10], vals[11:]
    assert 0 <= mask <= 15 and min(weights) >= 0 and sum(weights) > 0
    path = path_to(c, w)
    s, d, x, y, z = [Form(F(a, Q), (F(b, Q)*int(i == j) for j in range(5)))
                     for i, (a, b) in enumerate(zip(c, w))]
    a, b, h = s-d, s+d, 3-2*s
    M = [[a, z, y], [z, b, x], [y, x, h]]
    det = a*b*h + 2*x*y*z - a*x*x - b*y*y - h*z*z
    r = cube(det.b)
    A = (R*(2*r+det/(r*r))/3).bound(1)
    mass = A-3
    gram = [[sum(M[k][l]*u[k]*v[l] for k in range(3) for l in range(3))/4
             for v in signs] for u in signs]
    p = [[gram[j][j]-gram[i][j] for j in indices] for i in indices]
    assert all(p[i][j].lo > 0 for i in indices for j in indices if i != j)
    totals = {e: [F(0)]*32 for e in edges}

    def add(e, wt, scores):
        totals[e] = [u+wt*v for u, v in zip(totals[e], scores)]

    for m in indices:
        J = sorted(set(indices)-{m})
        direct, star = weights[2*m:2*m+2]
        if direct:
            t = sum(p[m][i]/p[i][m] for i in J)-1
            rhs = sec(t, True)-1
            for e in edges:
                penalty = (mass/p[sum(e)-m][m]).bound(1) if m in e else 0
                add(e, direct, (rhs-penalty).values())
        if star:
            D = p[J[0]][m]*p[J[1]][m]*p[J[2]][m]/2
            N = {}
            for i, j in combinations(J, 2):
                k, = set(J)-{i, j}
                D += p[i][m]*p[j][m]*(p[m][k]-p[k][m]/2)
                N[i, j] = p[j][k]*p[k][i]+p[i][k]*p[k][j]-p[i][k]*p[j][k]
            common = (sec(D)-A).values()
            for e in edges:
                add(e, star, common)
            if (mask >> m) & 1:
                assert min(q.lo for q in N.values()) > 0
                for e in N:
                    forms = [mass if e == f else (mass*N[e]/N[f]).bound(-1) for f in N]
                    add(e, star, map(min, zip(*(u.values() for u in forms))))
    if any(weights[8:]):
        tilted(M, det, p, mass, weights[8:], add)
    margin = min(min(v) for v in totals.values())/sum(weights)
    assert margin > 0, (path, margin)
    return path, margin


if __name__ == '__main__':
    constants()
    file = Path(argv[1]) if len(argv) > 1 else Path(__file__).with_name("samples.txt")
    data = [check(s) for s in file.read_text().splitlines()]
    paths = sorted(p for p, _ in data)
    assert all(not v.startswith(u) for u, v in zip(paths, paths[1:]))
    depths = list(map(len, paths))
    print("PASS  Distinct prefix-free weighted boxes:", len(paths))
    rows = [list(map(int,line.split())) for line in file.read_text().splitlines()]
    print("Using tilt weights:", sum(any(row[19:]) for row in rows))
    print("Using the fourth array:", sum(row[22] > 0 for row in rows))
    print("Depth range:", min(depths), max(depths))
    print("Minimum normalized lower margin, rounded down in units of 1e-12:",
          min(m for _, m in data)*10**12//1)
