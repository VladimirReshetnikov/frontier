#!/usr/bin/env python3
"""A simultaneous quadratic example for the polynomial window argument.

Python 3.8+, standard library. Only a block sum is tested here.
We evaluate genuine positive intervals, extrapolate their start and
length, and independently recover the predicted leading coefficient.
All arithmetic on moments is exact modulo 3001.
"""
from math import factorial, isqrt

MOD = 3001
p, q, L = 5, 37, 25
s = p*q
omega = pow(14, (MOD-1)//(p*L), MOD)
assert all(MOD % j for j in range(2, isqrt(MOD)+1))
assert pow(omega, p*L, MOD) == 1 and pow(omega, L, MOD) != 1


def weights(grid, x, leading=False):
    """Weights for evaluating a polynomial, or reading its top coefficient."""
    result = []
    for a in grid:
        numerator = denominator = 1
        for y in grid:
            if y != a:
                numerator *= 1 if leading else x-y
                denominator *= a-y
        result.append(numerator * pow(denominator, -1, MOD) % MOD)
    return result


def dot(u, v):
    return sum(a*b for a, b in zip(u, v)) % MOD


def fibers():
    out = []
    data = (1, 2, 3, 2)
    for i in range(4):
        for j in range(4):
            left, right = 2*i, 9+8*j
            v = (q-(right-left))//2
            t = left-v
            assert 1 <= v < q-v and t+q-v == right
            out.append((v, t, (-1)**(i+j), data[i]*data[j]))
    assert len({v*v % q for v, *_ in out}) == 16
    for a in range(34):
        incidences = [(sig,z) for v,t,sig,z in out if a in (t+v,t+q-v)]
        assert sum(sig for sig,z in incidences) == 0
        assert sum(sig*z for sig,z in incidences) == 0
    assert sum(2*sig*z*z for v,t,sig,z in out) == 8
    return out


def samples(v, t, charge, ell):
    """P(j)=j^2, R(j)=j^2+j+1. Retain square 1 mod p and v^2 mod q."""
    degree = 2 + 2*ell
    start = q*(t*pow(q, -1, p*L) % (p*L))
    starts = [start+i*s*L for i in range(degree+1)]
    lengths = [j*L for j in range(1, degree+3)]
    table = []
    for a in starts:
        row, total, last = [], 0, 0
        for length in lengths:
            for k in range(p*last, p*length):
                for offset in (v,q-v):
                    x = a + offset + q*k
                    if x*x % p != 1:
                        continue
                    # Use the real sampled exponent and remove the common phase.
                    phase = pow(omega, charge*(x*x-1), MOD)
                    total += (x*x+x+1)*pow(x,2*ell,MOD)*phase
            row.append(total % MOD)
            last = length
        table.append(row)
    return starts, lengths, table


def check(charge, ell):
    # tau=1. After cancellation, the numerator has degree <= 2 ell+1.
    grid = [i*L for i in range(1, 2*ell+5)]
    vals = [0]*len(grid)
    for v,t,sig,z in fibers():
        starts, lengths, table = samples(v,t,charge,ell)
        for i,n in enumerate(grid):
            # A negative formal length automatically supplies its sign.
            a = t+z+s*n+(s*n if sig < 0 else 0)
            w = weights(lengths,sig*n)
            vals[i] += dot(weights(starts,a), [dot(row,w) for row in table])
    deg = 2*ell+1
    for x,y in zip(grid[deg+1:],vals[deg+1:]):
        assert dot(weights(grid[:deg+1],x), vals) == y % MOD
    top = dot(weights(grid[:deg+1],0,leading=True),vals)
    top = top*pow(factorial(ell)*s**(2*ell),-1,MOD) % MOD
    moment = (1,14,93)[ell]
    expected = 16*moment*pow(factorial(ell),-1,MOD) if charge % L == 0 else 0
    assert top == expected % MOD
    return top


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Please run without -O, since checks use assertions.")
    for gamma in (0,1,5,25,50):
        print("charge",gamma,"leading coefficients mod 3001",
              [check(gamma,ell) for ell in range(3)])
