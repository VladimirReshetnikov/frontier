#!/usr/bin/env python3
"""Exact checks for the fixed rational function in both prime classes."""
import json


def legendre(a, p):
    x = pow(a % p, (p-1)//2, p)
    return -1 if x == p - 1 else x


def check(p, maximum_order):
    period = p*p - 1
    trace = -sum(legendre(x**3-x, p) for x in range(p))
    # At P=(0,0) and even order only the part even in y contributes.
    # That part equals (1-3x²)/(1+x-x³).
    coeffs = []
    for j in range(maximum_order//2 + 1):
        numerator = int(j == 0) - 3 * int(j == 2)
        coeffs.append(numerator
                      - (coeffs[j-1] if j >= 1 else 0)
                      + (coeffs[j-3] if j >= 3 else 0))

    # row[k] stores the evaluation of D^(2s)(x^k).
    row = {0: 1}
    checks = []
    for s in range(1, maximum_order//2 + 1):
        row = {
            k: 2*k*((2*k+1)*row.get(k+1, 0) - (2*k-1)*row.get(k-1, 0))
            for k in range(s % 2, s+1, 2)
        }
        n = 2*s
        if n % period:
            continue
        m = n//period
        value = sum(z*coeffs[k] for k,z in row.items())
        if p % 4 == 1:
            exponent = 0
            expected_unit = pow(trace, m*(p+1)-1, p)*(trace-1) % p
        else:
            exponent = m*p-1
            expected_unit = 1
        assert expected_unit != 0
        power = p**exponent
        assert value % (p*power) == power*expected_unit
        checks.append([n,exponent,expected_unit])
    return {'prime':p,'frobenius_trace':trace,'orders_tested':len(checks),
            'first_order_exponent_unit':checks[0],
            'last_order_exponent_unit':checks[-1],
            'order_240':next((item for item in checks if item[0]==240), None)}


if __name__ == '__main__':
    cases = [(3,800),(5,600),(7,600),(11,720),(13,850),(17,900),(19,1080),(29,1680)]
    print(json.dumps([check(*entry) for entry in cases], indent=2))
