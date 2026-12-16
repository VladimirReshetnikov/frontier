"""Exact real algebraic check for the small-order census, using SymPy.
The final angular column is for orientation only.
"""
from fractions import Fraction as Q
from math import atan, sqrt
import sympy as sp

X, Y = sp.symbols("X Y")
def horner(poly, lo, hi):
    # Interval Horner with rational endpoints and nonnegative input.
    l = u = Q(0)
    for v in sp.Poly(poly, Y).all_coeffs():
        l, u = min(l*lo, l*hi) + int(v), max(u*lo, u*hi) + int(v)
    return l, u

def locate(poly, bits=300):
    coeff = [int(a) for a in poly.primitive()[1].all_coeffs()]
    assert coeff[0]*coeff[-1] < 0
    def right(z, t):
        value = coeff[0]
        for j, b in enumerate(coeff[1:], start=1):
            value = value*z + (b << (t*j))
        return value*coeff[0] > 0
    top = 1
    while not right(top, 0):
        top *= 2
    z = 0
    for j in reversed(range(top.bit_length())):
        if not right(z+(1<<j), 0):
            z += 1<<j
    for t in range(1, bits+1):
        z *= 2
        if not right(z+1, t):
            z += 1
    return Q(z, 1<<bits), Q(z+1, 1<<bits)

def run():
    H = sp.Integer(1)
    for k in range(1, 37):
        H = sp.Poly((X+Y)*H+(Y*Y-1)*H.diff(Y), X,Y).as_expr()
        if k<=2:
            continue
        terms = sp.Poly(H,X,Y).terms()
        u,v = [sum(c*(-1)**(j//2)*X**(i//2)*Y**(j//2)
                   for (i,j),c in terms if j%2==parity) for parity in (0,1)]
        chain = sp.subresultants(u,v,X)
        assert [sp.degree(h,X) for h in chain] == [k//2] + list(range((k-1)//2,-1,-1))
        R = sp.Poly(chain[-1],Y)
        assert R.degree() == (k-1)**2//4
        signs = R.coeffs()
        variations = sum(1 for r,s in zip(signs,signs[1:]) if r*s<0)
        assert variations == int(k in (15,20,36))
        print("k=%2d  degree=%3d  sign changes=%d"%(k,R.degree(),variations))
        if not variations:
            continue
        J = locate(R)
        L = sp.Poly(chain[-2], X)
        assert L.degree() == 1
        # A specialized gcd of degree one, with no drop of input degree.
        for p in (u,v):
            l,h=horner(sp.Poly(p,X).LC(),*J)
            assert l*h>0
        A,B = [horner(L.nth(i),*J) for i in (1,0)]
        assert A[0]*A[1]>0
        ratios = [-b/a for a in A for b in B]
        I = min(ratios), max(ratios)
        assert I[0]>1
        # Validate displayed rational boxes of width 10^-9.
        ibox,jbox = {15:(118629132929,1815595925),
                     20:(42235663502,19291597), 36:(497953381950,1629200264)}[k]
        for bounds,b in [(I,ibox),(J,jbox)]:
            assert Q(b,10**9)<bounds[0]<=bounds[1]<Q(b+1,10**9)
        print("   X, Y lie in the tabulated intervals.")
        print("   approximate a, theta:", (1+sqrt(I[0]))/2,2*atan(1/sqrt(J[0])))
if __name__ == "__main__":
    run()
