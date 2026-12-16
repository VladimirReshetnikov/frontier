"""Exact, dependency-free certificates for the aspect 1/2 bounds."""
from fractions import Fraction as Q
from math import comb

def multiply(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, v in enumerate(a):
        for j, w in enumerate(b):
            c[i+j] += v*w
    return c

def verify():
    # Upper: degree 34, represented in Lorentz degree 57.
    E = Q(1,4)
    horizontal = [0] + [sign*Q(u,10000)
                        for u in (6499,5566,2760,1022,2240,2549,1250,941)
                        for sign in (-1,1)]
    a = [comb(23,j) for j in range(24)]
    for u in horizontal:
        v2 = E*(1-u*u)-Q(1,10**7)
        assert 0 < v2 and u*u+v2/E < 1
        p = u*u+v2
        a = multiply(a, [1+p-2*u, 2*(p-1), 1+p+2*u])
    assert len(a) == 58 and min(a)>0
    print('Upper: all 58 coefficients positive; relative minimum %.8g' %
          (min(a)/max(a)))
    # Lower: T=2 and an exact crossing witness.
    q = Q(377,1233)
    target = Q(411,250)
    assert Q(5,2)/(Q(7,4)-Q(3,4)*q) == target
    H = 1+Q(20,3)/q+Q(4,3)/q**2
    assert H.numerator**125 > 3**411 * H.denominator**125
    print('Lower: 411/250; exact logarithm comparison passed')
    # At T=3: previous rational witness, plus centered-rate comparison.
    assert 4609**49 > 2**320*49**49
    # h=13/20 gives log(9/4)/log(20/7) > 3/4.
    assert Q(9,4)**4 > Q(20,7)**3
    print('Centered powers: normalized asymptotic degree exceeds 7/4')

if __name__ == '__main__':
    verify()
