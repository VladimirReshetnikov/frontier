"""Exact interval proof for the unrestricted 5-simplex bound. Python 3.10+.
No imported code, external data, floating point or precomputed subdivision.
"""
from collections import Counter

if not __debug__:
    raise SystemExit("Assertions must be enabled")

S = 10**18
counts = Counter()


class I:
    """Closed interval [lo/S, hi/S]. Input endpoints are scaled integers."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        assert lo <= hi
        self.lo, self.hi = lo, hi

    def __repr__(self):
        return f"[{self.lo},{self.hi}]/{S}"

    def __add__(self, b):
        if type(b) is int:
            return I(self.lo+b*S, self.hi+b*S)
        return I(self.lo+b.lo, self.hi+b.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return b + (-self)

    def __mul__(self, b):
        if type(b) is int:
            x, y = self.lo*b, self.hi*b
            return I(min(x, y), max(x, y))
        a, c = self.lo, self.hi
        d, e = b.lo, b.hi
        products = (a*d, a*e, c*d, c*e)
        return I(min(products)//S, -(-max(products)//S))

    __rmul__ = __mul__

    def __rtruediv__(self, a):
        assert self.lo > 0
        return a * I(S*S//self.hi, -(-S*S//self.lo))

    def __truediv__(self, b):
        if type(b) is int:
            assert b > 0
            return I(self.lo//b, -(-self.hi//b))
        return self * (1/b)

    def __pow__(self, k):
        assert self.lo >= 0 and type(k) is int and k > 0
        q = S**(k-1)
        return I(self.lo**k//q, -((-self.hi**k)//q))

    def half(self):
        c = (self.lo+self.hi)//2
        assert self.lo < c < self.hi
        return I(self.lo, c), I(c, self.hi)


def box(a, b=None):
    """Endpoints in thousandths."""
    return I(a*(S//1000), (a if b is None else b)*(S//1000))


def curvature(A, r, b, v, c, u, depth=0):
    # The common factor (u-r)^2 has already been cancelled.
    if (A*u).hi < 4*S:
        return True
    P = u**3 + 2*r*u**2 + 3*u*r**2 + 4*r**3
    Q = (u+r)*(u**2+r**2) + 4/(u*r)
    if (4*(b-c)*v*P - b**2*u*r**5*Q**2).lo >= 0:
        counts["curvature"] += 1
        return True
    if depth == 12:
        return False
    return all(curvature(A, r, b, v, c, t, depth+1) for t in u.half())


def large(r, depth=0):
    # Here m/A = r^5/(1+r^5), A = 5(1+r^5)/(5r^5-1).
    A = 5*(1+r**5)/(5*r**5-1)
    if A.hi < box(6100).lo or A.lo > 13*S:
        return
    if curvature(A, r, box(1000), (A+5)/6, 0, box(160,1496)):
        return
    assert depth < 16, r
    for rr in r.half():
        large(rr, depth+1)


H = box(12520)
C = box(235)
RHO = box(780)


def params(A, offset):
    r = box(offset) - A*106/1000 if offset else box(854)
    m = (A+5)/6
    w = r**5/(1+r**5)
    F = A-m+r**4-4/r
    d = m-r**4+w*F
    b = A*w/m
    lam = 1-w+b*F/A
    return r, m, w, F, d, b, lam


def pairs(A, d, lam, theta, E, u, e, depth=0):
    # y encloses the largest allowed Y at a given u and e.
    budget = E - e - 3*C*u**2/(4*lam**2)
    if budget.hi < 0:
        return True
    y = I(0, budget.hi)/theta
    J = (E-e+y)/A
    T = 2*d-u-J
    B = A-4*d-u
    L = B*T - (1-T/A)*y - e
    if min(B.lo, T.lo, L.lo) > 0 and (
        (6*d-A-J-RHO)*L - 2*(d+4*u/5)*e
    ).lo > 0:
        counts["pairs"] += 1
        return True
    if depth == 17:
        return False
    if u.hi-u.lo > 5*(e.hi-e.lo):
        return all(pairs(A,d,lam,theta,E,x,e,depth+1) for x in u.half())
    return all(pairs(A,d,lam,theta,E,u,x,depth+1) for x in e.half())


def main_box(A, offset, small):
    r,m,w,F,d,b,lam = params(A,offset)
    if b.lo <= S or lam.lo <= 0 or (2*d-A).hi >= 0:
        return False
    # Mean value enclosure of E = 2H-2A^2+6Ad. Terms in dr cancel
    # except for F * dw/dA, since w(4r^3+4/r^2) = 4r^3.
    mid = (A.lo+A.hi)//2
    a = I(mid,mid)
    dw = -box(106)*5*r**4/(1+r**5)**2 if offset else 0
    grad = -4*A+6*d+6*A*((1+5*w)/6+F*dw)
    E = 2*H-2*a**2+6*a*params(a,offset)[4]+(A-a)*grad
    beta = A*(1-w)/(A-m)
    if beta.lo <= box(150).hi:
        return False
    if not curvature(A,r,beta,A*w,box(150),box(650,1496)):
        return False
    if E.hi < 0:
        return True
    # sum X_i=0 implies X_i^2 <= 5/6 sum X_j^2
    if ((box(2856)-m)**2*box(150)*6-5*E).lo < 0:
        return False
    if not curvature(A,r,b,A*w,0 if small else C,box(650,1300)):
        return False
    theta = b-1
    if small:
        # M >= 3A/5, so M(A-5M/6) decreases in M.
        if (6*d-(E+E/theta)/A-3*A/5).lo < 0:
            return False
        for y in [box(0), E/theta]:
            M = 6*d-b*y/A
            if (M*(A-5*M/6)-E-(1-theta)*y).lo <= 0:
                return False
        return True
    if (4*lam**2*E-3*C).hi > 0:
        return False
    return pairs(A,d,lam,theta,E,box(0,1000),I(0,E.hi))


def cover(A, offset, small, depth=0):
    if main_box(A,offset,small):
        counts["scale"] += 1
        return
    assert depth < 17, (A,offset,small)
    for a in A.half():
        cover(a,offset,small,depth+1)


if __name__ == "__main__":
    assert 650*61 < 40000 and 160*13 <= 4000
    assert 2*1496**4 > 10*1000**4 and 1300**4 > 2856*1000**3
    assert 780**5*10 < 3*1000**5 and 848**5*51 > 1000**5*111//5
    # At A=61/10 the unshifted envelope is strictly above H.
    a = box(6100)
    m = (a+5)/6
    assert ((a-m)*m**4 - ((H-(a**2-50*a+25)/12)/15)**5).lo > 0
    large(box(780,848))
    for a,b,offset in [(5000,5550,1488),(5550,5730,1488),
                       (5730,6050,1495),(6050,6100,0)]:
        cover(box(a,b),offset,a==5000)
        print("covered",a,b,dict(counts),flush=True)
    assert 780**2 * 50 * 1245 * 1000 > 12520 * 3 * 1000**3
    assert 1245**5 < 3*1000**5
    print("H > 313/25 and ratio < 78125/313")
