#!/usr/bin/env python3
"""Exact derivative values for the curve and vector field in the ProveIt guide."""
from math import comb, factorial
import json


def check(prime, maximum_order):
    q = prime * prime
    period = q - 1
    half = period // 2
    # y^period = (x^3-x)^half.
    witness = {half + 2*j: (-1)**(half-j) * comb(half, j) for j in range(half+1)}
    # The even part in y of (1-3x^2)/(1+y) is (1-3x^2)/(1+x-x^3).
    # Odd functions in y vanish at P after any even number of derivatives.
    rational_coeffs = []
    for j in range(maximum_order // 2 + 1):
        numerator = 1 if j == 0 else (-3 if j == 2 else 0)
        rational_coeffs.append(numerator - (rational_coeffs[j-1] if j >= 1 else 0)
                               + (rational_coeffs[j-3] if j >= 3 else 0))
    # row[k] = (D^(2s) x^k)(0,0); D = 2y d/dx on functions of x.
    row = {0: 1}
    digits = []
    for step in range(1, maximum_order // 2 + 1):
        row = {k: 2*k*((2*k+1)*row.get(k+1, 0) - (2*k-1)*row.get(k-1, 0))
               for k in range(step % 2, step+1, 2)}
        n = 2 * step
        if n % period:
            continue
        m = n // period
        exponent = m * prime - 1
        value = sum(w * row.get(k, 0) for k, w in witness.items())
        divisor = prime**exponent
        assert value % divisor == 0 and value % (prime*divisor) != 0
        rational_value = sum(z * rational_coeffs[k] for k,z in row.items())
        assert rational_value % (divisor * prime) == divisor
        digits.append(value//divisor % prime)
    assert digits[0] == factorial(period)//prime**(prime-1) % prime
    multiplier = (digits[1] * pow(digits[0], -1, prime)) % prime
    assert all(b == (a * multiplier)%prime for a,b in zip(digits, digits[1:]))
    return {'p':prime,'last_order':len(digits)*period,'exceptional_orders':len(digits),
            'first_orders':[period*m for m in range(1,min(6,len(digits))+1)],
            'first_exponents':[prime*m-1 for m in range(1,min(6,len(digits))+1)],
            'first_residues':digits[:6],'multiplier_mod_p':multiplier}
if __name__=='__main__':
    print(json.dumps([check(3,800),check(7,600),check(11,720),check(19,1080)],indent=2))
