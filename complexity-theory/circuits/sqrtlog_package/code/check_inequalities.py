#!/usr/bin/env python3
"""
Numerical check of the elementary inequalities used in the proofs
(parameter choices of Lemma 3.2 and Theorem 3.3, the decoder count of
Lemma 4.1, the constants in the proof of Theorem 5.1, the index bound of
Proposition 6.1).  Exact integer arithmetic is used wherever possible.
"""
import math
from fractions import Fraction


def ceil_log2(n):
    return (n - 1).bit_length()


def check_n(n):
    b = ceil_log2(n)                      # b = ceil(log2 n) >= 1
    N = -(-n // b)
    assert 1 <= b <= n and N <= n and N * b <= 2 * n          # N <= 2n/b
    assert (1 << b) < 2 * n and n <= (1 << b)
    # coefficient bound and assembly
    assert N * ((1 << b) - 1) ** 2 < 4 * n ** 3 <= 1 << (3 * b + 2) <= 1 << (5 * b)
    assert b * (2 * N - 2) + 5 * b <= 2 * n + 5 * b
    # Fourier route
    Np = 1
    while Np < 2 * N:
        Np *= 2
    assert 2 * N <= Np < 4 * N
    a = (4 * n ** 3 - 1).bit_length()
    q = 1 << a
    assert 4 * n ** 3 <= q < 8 * n ** 3 and q % Np == 0
    L = math.log2(n)
    assert Np * L < 8 * n + 1e-9                               # N' < 8n / log n
    assert 1 + math.log2(Np) <= 5 * L + 1e-12
    assert 1 + math.log2(N) <= 2 * L + 1e-12 if N > 0 else True
    # decoder (Lemma 4.1)
    lam = b
    assert (1 << lam) <= 2 * n - 2
    assert 3 * (1 << lam) + lam - n <= 5 * n + lam <= 6 * n
    # Proposition 6.1
    if n >= 3:
        n1 = (n + 1) // 2
        assert n1 >= 2 and 2 * n1 - 2 < n


def check_gap_constants(n):
    """Proof of Theorem 5.1, for n >= 256."""
    rho = 0
    while 4 * 9 ** (rho + 1) <= n:        # 2*3^(rho+1) <= sqrt(n)
        rho += 1
    assert 4 * 9 ** rho <= n              # 2*3^rho <= sqrt(n): fewer than sqrt(n) vertices in the ball
    root = math.isqrt(n)
    root_up = root if root * root == n else root + 1          # ceil(sqrt n)
    assert 16 * root_up <= n + 15                             # sqrt(n) <= n/16 up to rounding
    lower = (n - root_up) * (rho + 1)                         # <= (n - sqrt n)(rho + 1)
    assert 5 * lower >= n * math.log2(n), (n, rho, lower)


def main():
    for n in range(2, 300001):
        check_n(n)
    for e in range(19, 200):
        for n in ((1 << e) - 1, 1 << e, (1 << e) + 1, 3 * (1 << e) // 2):
            check_n(n)
    print("parameter inequalities verified for 2 <= n <= 300000 and near powers of two up to 2^200")
    for n in range(256, 300001):
        check_gap_constants(n)
    for e in range(19, 400):
        for n in ((1 << e) - 1, 1 << e, (1 << e) + 1):
            check_gap_constants(n)
    k = 1
    while 4 * 9 ** k < 10 ** 120:
        for n in (4 * 9 ** k - 1, 4 * 9 ** k, 4 * 9 ** k + 1):
            if n >= 256:
                check_gap_constants(n)
        k += 1
    print("gap constants (ball radius, (n - sqrt n)(rho+1) >= n log n / 5) verified for 256 <= n <= 300000,")
    print("  near powers of two up to 2^400 and at the thresholds n = 4*9^k up to 10^120")
    # Barrett constant bound
    from intmul import is_prime
    for p in range(2, 5000):
        if is_prime(p):
            ell = p.bit_length()
            assert (1 << (2 * ell)) // p <= 1 << (ell + 1) and ell >= 2
    print("Barrett constant mu <= 2^(ell+1) verified for all primes below 5000")
    print("ALL INEQUALITY CHECKS PASSED")


if __name__ == "__main__":
    main()
