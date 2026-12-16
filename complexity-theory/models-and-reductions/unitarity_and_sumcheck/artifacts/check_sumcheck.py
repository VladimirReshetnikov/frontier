#!/usr/bin/env python3
"""Check the doubled path sum and every partial sum in the two-qubit example."""

from fractions import Fraction
from itertools import product


def phase(a, b):
    """Multilinear extension of the CZ phase table."""
    return 1 - 2 * a * b


def integrand(a, b, c, d):
    return phase(a, b) * phase(c, d)


def residual(prefix, t):
    remaining = 3 - len(prefix)
    return sum(integrand(*prefix, t, *tail)
               for tail in product((0, 1), repeat=remaining))


def formula(prefix, t):
    if len(prefix) == 0:
        return 4 - 4 * t
    if len(prefix) == 1:
        a, = prefix
        return 2 - 4 * a * t
    if len(prefix) == 2:
        a, b = prefix
        return phase(a, b) * (2 - 2 * t)
    a, b, c = prefix
    return phase(a, b) * phase(c, t)


def main():
    amplitude = Fraction(sum(phase(a, b) for a, b in product((0, 1), repeat=2)), 4)
    probability = Fraction(sum(integrand(*bits) for bits in product((0, 1), repeat=4)), 16)
    assert probability == amplitude**2 == Fraction(1, 4)
    print(f"Amplitude of 00 = {amplitude}. Acceptance probability = {probability}.")
    p = 7
    checks = 0
    for prefix_length in range(4):
        for prefix in product(range(p), repeat=prefix_length):
            for t in range(p):
                assert residual(prefix, t) % p == formula(prefix, t) % p
                checks += 1
    print(f"Checked {checks} residual evaluations over F_{p} by Boolean-tail enumeration.")
    for challenge in (0, 1):
        constant = residual((challenge,), 0) % p
        linear = (residual((challenge,), 1) - constant) % p
        print(f"First challenge {challenge}: Q_2 coefficients (constant, linear) = ({constant}, {linear}).")


if __name__ == "__main__":
    main()
