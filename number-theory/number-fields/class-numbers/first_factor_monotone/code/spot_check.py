"""Independent recomputation of S^+_U(q), S^-_U(q) for a pseudo-random sample of primes q,
using sympy (isprime / perfect_power) instead of the numpy sieve of enclosures.py.
Compares with data/enclosures.csv.gz.  Usage: spot_check.py [SAMPLE] [U]
"""
import sys, os, gzip, math, random
from sympy import isprime, perfect_power
from common import C_X

N = int(sys.argv[1]) if len(sys.argv) > 1 else 150
U = int(sys.argv[2]) if len(sys.argv) > 2 else 1000
HERE = os.path.dirname(__file__)


def lam(n):
    if isprime(n):
        return 1.0
    pp = perfect_power(n)
    while pp:                      # n = a^e; descend to a prime base if there is one
        a, e = int(pp[0]), int(pp[1])
        if isprime(a):
            return 1.0 / e
        sub = perfect_power(a)
        if not sub:
            return 0.0
        pp = (int(sub[0]), int(sub[1]) * e)
    return 0.0


def S(q, b):
    m = (q - 1) / 2
    x = C_X * q * q
    xlx = x * math.log(x)
    tot = 0.0
    for k in range(1, U + 1):
        n = k * q + b
        l = lam(n)
        if l:
            tot += m * l * (1 - n * math.log(n) / xlx) / n
    return tot


def main():
    rows = {}
    with gzip.open(os.path.join(HERE, '..', 'data', 'enclosures.csv.gz'), 'rt') as f:
        next(f)
        for line in f:
            t = line.split(',')
            rows[int(t[0])] = (float(t[1]), float(t[2]))
    random.seed(20261129)
    qs = sorted(random.sample(sorted(rows), N))
    # make sure a few structured cases are included (Mersenne / Fermat / p^2+1 primes)
    for q in (8191, 65537, 131071, 524287, 1297, 2917, 7057, 10007, 999983, 1000003):
        if q in rows and q not in qs:
            qs.append(q)
    worst = 0.0
    for q in qs:
        worst = max(worst, abs(S(q, 1) - rows[q][0]), abs(S(q, -1) - rows[q][1]))
    print(f'{len(qs)} primes recomputed with sympy; max deviation from stored S^+-: {worst:.3e}')
    ok = worst < 1e-9
    print('SPOT CHECK PASSED' if ok else 'SPOT CHECK FAILED')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
