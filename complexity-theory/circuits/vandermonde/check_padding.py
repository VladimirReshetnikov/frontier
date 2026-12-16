#!/usr/bin/env python3
"""Finite checks for the near-consecutive integer padding lemma.

Run python3 check_padding.py with Python 3.8+ and the standard library.

The full tests evaluate permanents with column exponents 1,...,n by a
subset dynamic program. They use the actual integer nodes, without first
replacing congruent rows by identical ones. The largest test retains only
the p-adic digits through the digit being tested. Separate tests check
lifted dummy rows with nonconsecutive columns and the repeated-residue
coefficient at a larger prime. None of these tests proves the theorem.
"""
from itertools import permutations
from math import factorial


def valuation(n, p):
    assert n > 0
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def permanent(nodes, exponents, modulus=None):
    """Subset DP for per(x_i^j), with j in the given exponent list."""
    n = len(nodes)
    assert len(exponents) == n
    full = (1 << n) - 1
    dp = [0] * (full + 1)
    dp[0] = 1
    powers = [[pow(x, j, modulus) for j in exponents] for x in nodes]
    popcount = getattr(int, "bit_count", lambda bits: bin(bits).count("1"))
    for used in range(full):
        total = dp[used]
        if modulus:
            total %= modulus
        if not total:
            continue
        row = powers[popcount(used)]
        free = full ^ used
        while free:
            bit = free & -free
            dp[used | bit] += total * row[bit.bit_length() - 1]
            free ^= bit
    return dp[full] % modulus if modulus else dp[full]


def normalize(value, p, exponent, factor):
    """Compute value/(p^exponent * factor) modulo p, checking integrality."""
    v = valuation(factor, p)
    quotient, remainder = divmod(value, p ** (exponent + v))
    assert remainder == 0
    unit = factor // p**v
    return quotient * pow(unit, -1, p) % p


def repeated_coefficient(p, c, exponents):
    """Multiply the column linear forms modulo p, truncating each y_r at c.

    The target is the coefficient of product_r y_r^c. This calculation
    does not use the determinant or the claimed value of the coefficient.
    Exponent vectors of monomials are encoded in base c+1.
    """
    assert len(exponents) == c * (p - 1)
    places = [(c + 1)**i for i in range(p - 1)]
    dp = {0: 1}
    for j in exponents:
        weights = [pow(r, j, p) for r in range(1, p)]
        next_dp = {}
        for index, value in dp.items():
            if not value:
                continue
            for place, weight in zip(places, weights):
                if index // place % (c + 1) < c:
                    target = index + place
                    next_dp[target] = (next_dp.get(target, 0) + value * weight) % p
        dp = next_dp
    return dp.get((c + 1)**(p - 1) - 1, 0)


def check_lifts():
    # c=8 gives 16 distinct rows. The factorial factor has 3-adic order 4.
    p, c = 3, 8
    nodes = [r + p * t for r in range(1, p) for t in range(c)]
    factor = factorial(c)**(p - 1)
    assert valuation(factor, p) == 4
    for exponents in (list(range(5, 21)), list(range(1, 32, 2)),
                      list(range(1, 16)) + [17]):
        value = permanent(nodes, exponents, p**5)
        observed = normalize(value, p, 0, factor)
        assert observed == repeated_coefficient(p, c, exponents)
    print("p=3: lifted 16-row dummy layer, three column sets verified")


def check_full(p, k, active, modular=False):
    """Check the entire reduction, including the valuation and all layers."""
    m = len(active)
    assert len(set(active)) == m and all(1 <= x <= p for x in active)
    nodes = [p**(k - 1) * x for x in active]
    levels = [k - 1] * m
    factor = 1
    for level in range(k - 2, -1, -1):
        c = p**(k - level - 1) - 1
        units = [u for u in range(1, p * c + 1) if u % p]
        assert len(units) == (p - 1) * c
        nodes.extend(p**level * u for u in units)
        levels.extend([level] * len(units))
        factor *= factorial(c)**(p - 1)
    n = len(nodes)
    assert n == len(set(nodes)) == p**k - p - (k - 1) * (p - 1) + m
    assert 1 <= min(nodes) <= max(nodes) <= p**k
    exponent = sum(j * level for j, level in enumerate(levels, 1))
    v = valuation(factor, p)
    modulus = p**(exponent + v + 1) if modular else None
    value = permanent(nodes, range(1, n + 1), modulus)
    observed = normalize(value, p, exponent, factor)
    # Independent brute force on the unpadded instance.
    expected = 0
    for perm in permutations(range(1, m + 1)):
        product = 1
        for x, j in zip(active, perm):
            product *= x**j
        expected += product
    assert observed == expected % p
    kind = "modular" if modular else "integer"
    print(f"p={p}, k={k}, active={active}, n={n}, E={exponent}, v={v}: "
          f"{kind} DP recovered {observed} mod {p}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Please run without -O, since checks use assertions.")
    for k in (2, 3, 4):
        for a in (1, 2):
            check_full(2, k, (a,))
    for active in ((2,), (1, 2), (2, 3)):
        check_full(3, 2, active)
    check_full(5, 2, (1, 3))
    check_full(3, 3, (2,), modular=True)
    check_lifts()
    # A 36-row repeated-residue layer, without a full 36-row subset DP.
    assert repeated_coefficient(7, 6, range(4, 40)) == 1
    print("p=7: 36-row repeated-residue coefficient verified")
