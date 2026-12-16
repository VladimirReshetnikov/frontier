"""Rational checks of the diagonal result and of selected weighted leaves.

Python 3.10+, standard library only. The exhaustive proof uses verify.cpp.
"""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from sys import argv

if not __debug__:
    raise SystemExit("Enable assertions.")
R = F(564, 125)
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


def diagonal():
    assert 27 / R == F(1125, 188) < 6 < F(128, 21)
    assert (3 / R)**3 > F(29, 100)
    q = F(1, 10**20)
    g = cube(F(2))
    lo, hi = F('1.44093026409'), F('1.44093026410')
    assert (lo - 1)**3 < 2 * (lo + 1) * (g - 1)**3
    assert (hi - 1)**3 > 2 * (hi + 1) * (g + q - 1)**3
    b, B = (1 + lo)/2, (1 + hi)/2
    f, G = 3*(g-1), 3*(g+q-1)
    h, H = 3*cube(2*b*b) + f, 3*(cube(2*B*B) + q) + G
    assert F("4.512162894") < h/(cube(hi)+q) < H/cube(lo) < F("4.512162895")
    # Formal nonnegative excesses on the three opposite pairs.
    w, W = (h-2-hi)/2, (H-2-lo)/2
    x, X = (b*f-W)/(B-1), (B*G-w)/(b-1)
    assert F('.56210') < x < X < F('.56212')
    assert F('.13281') < (w-X)/2 < (W-x)/2 < F('.13283')
    print("PASS  Constants, diagonal minimum and formal excesses")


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


def check(line):
    vals = list(map(int, line.split()))
    assert len(vals) == 19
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
    margin = min(min(v) for v in totals.values())/sum(weights)
    assert margin > 0, (path, margin)
    return path, margin


if __name__ == '__main__':
    diagonal()
    file = Path(argv[1]) if len(argv) > 1 else Path(__file__).with_name("samples.txt")
    data = [check(s) for s in file.read_text().splitlines()]
    paths = sorted(p for p, _ in data)
    assert all(not v.startswith(u) for u, v in zip(paths, paths[1:]))
    depths = list(map(len, paths))
    print("PASS  Distinct prefix-free weighted boxes:", len(paths))
    print("Depth range:", min(depths), max(depths))
    print("Minimum normalized lower margin, rounded down in units of 1e-12:",
          min(m for _, m in data)*10**12//1)
