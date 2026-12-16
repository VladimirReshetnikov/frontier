#!/usr/bin/env python3
"""
Checks for the proof of Corollary 3.6 (division and square roots).

The Newton iterations themselves are classical and are NOT built here.  What
is checked is the step the proof adds: operands are normalised by a shift
that is realised as a multiplication by a one-hot power of two.

 1. Gate level: leading-one detector (O(n) gates) producing E = 2^k with
    d * E in [2^(n-1), 2^n), followed by the multiplier of Theorem 3.3
    (convolution route, stand-in inside).  Exhaustive for n <= 9.
 2. Integer identities, exhaustive for small sizes:
      floor(x * 2^k / (d * 2^k)) = floor(x / d)   and   r = x - q d;
      floor(sqrt(x)) = floor(sqrt(x * 4^j)) >> j,  and the right shift by j
      equals the high half of a product with 2^(m - j).
"""
from math import isqrt
from circuits import Circuit, exhaustive_words, read_vectors
from intmul import multiply_into


def leading_one_onehot(c, d):
    """E with bit (n-1-t) set, where t is the position of the leading one of d (E = 0 if d = 0)."""
    n = len(d)
    p = [0] * (n + 1)                       # p[j] = OR of d[i], i >= j
    for j in range(n - 1, -1, -1):
        p[j] = c.OR(p[j + 1], d[j])
    h = [c.AND(p[j], c.NOT(p[j + 1])) for j in range(n)]
    return [h[n - 1 - i] for i in range(n)]


def gate_level(n):
    c = Circuit()
    d = c.new_inputs(n)
    E = leading_one_onehot(c, d)
    detector = c.size()
    assert detector <= 6 * n
    with c.category("multiplier"):
        prod, _ = multiply_into(c, d, E, "conv")
    words, nvec = exhaustive_words(n)
    got = read_vectors(c.evaluate(words, nvec), prod, nvec)
    for dv in range(nvec):
        if dv == 0:
            assert got[dv] == 0
        else:
            k = n - dv.bit_length()
            assert got[dv] == dv << k and (1 << (n - 1)) <= got[dv] < (1 << n)
    return nvec, detector


def identities(n):
    for d in range(1, 1 << n):
        k = n - d.bit_length()
        dn = d << k
        for x in range(1 << (2 * n)):
            q = (x << k) // dn
            assert q == x // d and x - q * d == x % d
    m = 2 * n
    for x in range(1 << m):
        z = m - x.bit_length()              # leading zeros
        j = z // 2
        s1 = isqrt(x << (2 * j))
        assert s1 >> j == isqrt(x)
        assert (s1 * (1 << (n - j))) >> n == s1 >> j           # shift realised by a product; s1 < 2^n, j <= n
    return True


if __name__ == "__main__":
    for n in range(2, 10):
        nvec, det = gate_level(n)
        print(f"n = {n}: leading-one detector with {det} gates (<= 6n = {6*n}); d * 2^k correct and normalised for all {nvec} values of d")
    for n in range(1, 6):
        identities(n)
        print(f"n = {n}: normalised division and square-root identities hold for all operands")
    print("ALL NORMALISATION CHECKS PASSED")
