"""Exact arithmetic checks for the nonsplit-torus certificate and its obstruction."""
from fractions import Fraction
from itertools import permutations
from math import gcd
import argparse


def compose(left, right):
    return tuple(left[j] for j in right)


def inverse(p):
    return tuple(p.index(i) for i in range(len(p)))


def is_even(p):
    return sum(x > y for i, x in enumerate(p) for y in p[i + 1:]) % 2 == 0


def order(p):
    identity = tuple(range(len(p)))
    power = p
    n = 1
    while power != identity:
        power = compose(p, power)
        n += 1
    return n


def permutation_group(degree, alternating):
    return [p for p in permutations(range(degree)) if not alternating or is_even(p)]


def conjugate(g, p):
    return compose(compose(inverse(g), p), g)


def induced(group, subgroup, values, p):
    total = sum(values[h] for g in group if (h := conjugate(g, p)) in subgroup)
    return Fraction(total, len(subgroup))


def small_certificates():
    # In A4 the quotient by its Klein four subgroup is cyclic of order three.
    g4 = permutation_group(4, True)
    c2 = {tuple(range(4)), (1, 0, 3, 2)}
    for p in g4:
        pi = induced(g4, c2, dict.fromkeys(c2, 1), p)
        regular = len(g4) * (order(p) == 1)
        assert 3 * pi - regular == 6 * (order(p) <= 2)

    # In A5 the normalizer of a 3-cycle acts on its two generators.
    g5 = permutation_group(5, True)
    generator = (1, 2, 0, 3, 4)
    c3 = {tuple(range(5)), generator, inverse(generator)}
    normalizer = {p for p in g5 if conjugate(p, generator) in c3}
    a4 = {p for p in g5 if p[-1] == 4}
    assert (len(normalizer), len(a4)) == (6, 12)
    sign = {p: 1 if p in c3 else -1 for p in normalizer}
    for p in g5:
        pi_c3 = induced(g5, c3, dict.fromkeys(c3, 1), p)
        pi_a4 = induced(g5, a4, dict.fromkeys(a4, 1), p)
        quadratic = induced(g5, normalizer, sign, p)
        regular = len(g5) * (order(p) == 1)
        assert 5 * pi_c3 - regular == 4 * pi_a4 + 2 * quadratic

    # Only for these fields can a proper subgroup outside the normalizer
    # contain a generator in the proof of the obstruction.
    for p in permutation_group(4, False):
        fixed = sum(i == j for i, j in enumerate(p))
        local = {1: 8, 2: 0, 3: 2, 4: -4}[order(p)]
        assert local == 2 * (1 if is_even(p) else -1) + 2 * (fixed - 1)
    for p in g5:
        fixed = sum(i == j for i, j in enumerate(p))
        local = {1: 12, 2: 0, 3: 3, 5: -3}[order(p)]
        assert local == 3 * (fixed - 1)


def mobius(n):
    count = 0
    p = 2
    while p * p <= n:
        if n % p == 0:
            n //= p
            if n % p == 0:
                return 0
            count += 1
        p += 1
    return (-1) ** (count + (n > 1))


def phi(n):
    return sum(gcd(i, n) == 1 for i in range(1, n + 1))


def check_dihedral(q, m):
    # N=<r,s | r^b=s^2=1, srs=r^-1>, C=<r^(b/m)>.
    b = (q + 1) // 2
    assert b % m == 0
    c = 1 if q % 4 == 3 else 2
    subgroup_step = b // m
    phi_m = phi(m)
    # For the normalized indicator eta, all generators of C have total
    # mass |N|. Verify the integral Mobius expansion at every rotation.
    for exponent in range(b):
        lhs = 2 * b if b // gcd(exponent, b) == m else 0
        rhs = sum(mobius(d) * 2 * b for d in range(1, m + 1)
                  if m % d == 0 and exponent % (subgroup_step * d) == 0)
        assert lhs == rhs

    # Multiplicities of the rational witness on N. Rotations in a
    # two-dimensional representation have eigenvalues zeta^(+/-j).
    degree = 0
    rotation_signs = [1, -1] if b % 2 == 0 else [1]
    for rotation_sign in rotation_signs:
        for reflection_sign in (1, -1):
            eta = rotation_sign ** subgroup_step
            # In the odd-b case the baseline is Reg_N + triv + sgn.
            baseline = 1 if q % 4 == 3 else 2
            multiplicity = baseline - c * eta
            assert multiplicity >= 0
            degree += multiplicity
    for j in range(1, (b - 1) // 2 + 1):
        d = m // gcd(j, m)
        eta = 2 * Fraction(mobius(d), phi(d))
        multiplicity = 2 - c * eta
        assert multiplicity >= 0 and (phi_m * multiplicity).denominator == 1
        degree += 2 * multiplicity
    assert degree == (q + 1 if c == 1 else q + 3)


def odd_prime_powers(limit):
    sieve = bytearray([1]) * (limit + 1)
    for p in range(2, limit + 1):
        if not sieve[p]:
            continue
        for composite in range(p * p, limit + 1, p):
            sieve[composite] = 0
        if p == 2:
            continue
        q = p
        while q <= limit:
            yield q
            q *= p


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=500)
    args = parser.parse_args()
    small_certificates()
    normalizers = squares = 0
    for q in sorted(odd_prime_powers(args.limit)):
        if q < 7:
            continue
        b = (q + 1) // 2
        check_dihedral(q, b)
        normalizers += 1
        if q % 4 == 3 and b // 2 > 5:
            check_dihedral(q, b // 2)
            squares += 1
    print("Checked both positive identities on all elements of A4 and A5.")
    print("Checked both exceptional restrictions on all elements of S4 and A5.")
    print(f"Through q={args.limit}: {normalizers} full-torus and {squares} "
          "square-subgroup normalizer checks passed.")
