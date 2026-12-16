#!/usr/bin/env python3
"""
Symbolic check of the reduction in Proposition 6.1: setting the upper halves of
both operands of a formal cyclic convolution of length n to zero leaves the
coefficients of the formal product of two polynomials of length
n' = floor((n+1)/2)  (so a formal shifter contains a formal multiplier).
"""
import sympy as sp


def check(n):
    x = sp.symbols(f"x0:{n}"); e = sp.symbols(f"e0:{n}")
    cyc = [sum(x[i] * e[(j - i) % n] for i in range(n)) for j in range(n)]
    n1 = (n + 1) // 2
    zero = {x[i]: 0 for i in range(n1, n)}
    zero.update({e[i]: 0 for i in range(n1, n)})
    restricted = [sp.expand(f.subs(zero)) for f in cyc]
    for k in range(2 * n1 - 1):
        prod_coeff = sum(x[i] * e[k - i] for i in range(n1) if 0 <= k - i < n1)
        assert sp.expand(restricted[k] - prod_coeff) == 0
    return n1


if __name__ == "__main__":
    for n in range(2, 21):
        print(f"n = {n:2d}: cyclic convolution restricts to the formal product of length {check(n)}")
    print("ALL FORMAL-REDUCTION CHECKS PASSED")
