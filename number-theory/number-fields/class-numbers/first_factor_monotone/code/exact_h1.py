"""Exact values of h_1(q) for all odd primes q < LIMIT, by the formula
    h_1(q) = |Res(X^m + 1, sum_{k<m} (2 g^k mod q - q) X^k)| / (2q)^(m-1),   m=(q-1)/2,
(g a primitive root mod q), which is the class number formula
    h_1(q) = 2q prod_{chi odd} (-B_{1,chi}/2).
Checks: (i) h_1 is strictly increasing from q=19 on;  (ii) 1/log q < R(q) < log q for 5<=q<LIMIT.
Writes data/h1_exact.txt.
"""
import sys, math, os
import flint
from mpmath import mp, mpf, log as mlog, pi as mpi
from common import primitive_root

LIMIT = int(sys.argv[1]) if len(sys.argv) > 1 else 3000
OUT = os.path.join(os.path.dirname(__file__), '..', 'data', 'h1_exact.txt')


def primes_below(n):
    s = bytearray([1]) * n
    s[:2] = b'\0\0'
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(n) if s[i]]


def h1(q):
    m = (q - 1) // 2
    g = primitive_root(q)
    co, v = [], 1
    for _ in range(m):
        co.append(2 * v - q)
        v = v * g % q
    A = flint.fmpz_poly([1] + [0] * (m - 1) + [1])       # X^m + 1
    N = abs(int(A.resultant(flint.fmpz_poly(co))))
    d = (2 * q) ** (m - 1)
    assert N % d == 0, q
    return N // d


def main():
    mp.dps = 60
    ps = [p for p in primes_below(LIMIT) if p > 2]
    vals = {}
    with open(OUT, 'w') as f:
        f.write('# q  h_1(q)   (exact)\n')
        for q in ps:
            vals[q] = h1(q)
            f.write(f'{q} {vals[q]}\n')
    # (i) monotonicity
    bad = [(p, q) for p, q in zip(ps, ps[1:]) if p >= 19 and not vals[p] < vals[q]]
    const = all(vals[p] == 1 for p in ps if p <= 19)
    print(f'exact h_1(q) for {len(ps)} odd primes q < {LIMIT}')
    print('h_1(q)=1 for q<=19:', const, '; h_1(23) =', vals[23])
    print('strictly increasing for 19<=q<%d:' % LIMIT, not bad)
    # (ii) Kummer ratio
    worst_hi, worst_lo, rmin, rmax = None, None, None, None
    for q in ps:
        if q < 5:
            continue
        logG = mlog(2 * q) + mpf(q - 1) / 4 * mlog(mpf(q) / (4 * mpi ** 2))
        r = mlog(mpf(vals[q])) - logG
        ll = mlog(mlog(q))
        slack = ll - abs(r)
        if worst_hi is None or slack < worst_hi[0]:
            worst_hi = (slack, q, r)
        if rmin is None or r < rmin[0]:
            rmin = (r, q)
        if rmax is None or r > rmax[0]:
            rmax = (r, q)
    print('min over 5<=q<%d of loglog q - |r(q)| = %.6f at q=%d (r=%.6f)' %
          (LIMIT, worst_hi[0], worst_hi[1], worst_hi[2]))
    print('min r = %.6f at q=%d ; max r = %.6f at q=%d' % (rmin[0], rmin[1], rmax[0], rmax[1]))
    ok = (not bad) and const and worst_hi[0] > 0
    print('EXACT CHECKS PASSED' if ok else 'EXACT CHECKS FAILED')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
