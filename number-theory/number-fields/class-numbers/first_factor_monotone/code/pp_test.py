"""Empirical test (NOT part of the proof) of Lemma 5.2: the prime-power sums are computed by
brute force (prime powers p^j <= 10^13, j>=2) for a sample of primes q and several U and
compared with the bounds (a), (b), (c).
"""
import math, random
import numpy as np
from common import psi_star, psi_tail

NMAX = 10 ** 13


def sieve(N):
    s = np.ones(N + 1, dtype=np.bool_); s[:2] = False
    for i in range(2, int(N ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0].astype(np.int64)


def main():
    P = sieve(int(NMAX ** 0.5) + 1)
    small = [int(p) for p in P if p < 3000 and p >= 53]
    random.seed(7)
    qs = sorted(set(random.sample(small, 60) + [257, 1297, 2917, 127, 331, 757]))
    Us = (1, 2, 10, 100, 260, 1000)
    psis = {U: (psi_star(U), psi_tail(U)) for U in Us}
    worst = {'a': 1e9, 'b': 1e9, 'c': 1e9}
    for q in qs:
        m = (q - 1) / 2
        hits = {1: [], -1: []}            # (n, j) for odd p
        Po = P[(P != 2) & (P != q)]
        pw = Po.copy(); pm = Po % q
        cur = pm.copy(); alive = np.ones(len(Po), dtype=bool)
        j = 1
        val = Po.astype(np.float64)
        while alive.any():
            j += 1
            val = val * Po
            alive &= val <= NMAX
            cur = cur * pm % q
            for b, res in ((1, 1), (-1, q - 1)):
                idx = np.nonzero(alive & (cur == res))[0]
                for i in idx:
                    hits[b].append((int(Po[i]) ** j, j))
        for b in (1, -1):
            for U in Us:
                sa = m * sum(1.0 / (jj * max(n, q * U)) for n, jj in hits[b])
                sb = m * sum(1.0 / (jj * n) for n, jj in hits[b] if (n - b) // q > U)
                worst['a'] = min(worst['a'], 0.5 * psis[U][0] + 0.9 / q - sa)
                worst['b'] = min(worst['b'], 0.5 * psis[U][1] + 0.9 / q - sb)
            # (c): powers of two
            s2, n2, jj = 0.0, 2, 1
            while n2 < 2 ** 400:
                if n2 % q == (b % q):
                    s2 += m / (jj * n2)
                n2 *= 2; jj += 1
            worst['c'] = min(worst['c'], (q + 1) / (2 * q * math.log2(q - 1)) - s2)
    print(f'{len(qs)} primes q tested; minimal slack: (a) {worst["a"]:.4f}  (b) {worst["b"]:.4f}  (c) {worst["c"]:.4f}')
    print('PP TEST PASSED' if min(worst.values()) >= 0 else 'PP TEST FAILED')


if __name__ == '__main__':
    main()
