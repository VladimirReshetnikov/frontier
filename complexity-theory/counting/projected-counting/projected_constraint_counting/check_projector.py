"""Check the sharp integer-polynomial projector in Theorem 4.2."""

from itertools import product
from math import factorial


def build_projector(q, s, table):
    """Return ordinary coefficients, in increasing degree, for prime q."""
    d, modulus = s * (q - 1), q**s
    row = [table[x % q] for x in range(d + 1)]
    power = [0] * (d + 1)
    falling = [1]
    for j in range(d + 1):
        unit, delta = factorial(j), row[0]
        while unit % q == 0:
            assert delta % q == 0
            unit //= q
            delta //= q
        coeff = delta * pow(unit, -1, modulus) % modulus
        for i, a in enumerate(falling):
            power[i] = (power[i] + a * coeff) % modulus
        falling = [(a - j * b) % modulus
                   for a, b in zip([0] + falling, falling + [0])]
        row = [b - a for a, b in zip(row, row[1:])]
    return power


def check():
    polynomials = evaluations = 0
    for q, precision in ((2, 8), (3, 5), (5, 4), (7, 3)):
        for s in range(1, precision + 1):
            modulus = q**s
            for table in product((0, 1), repeat=q):
                coefficients = build_projector(q, s, table)
                d = len(coefficients) - 1
                # The top forward difference equals d! times the leading term.
                top = factorial(d) * coefficients[-1] % modulus
                assert top == (-q)**(s-1) * sum(table) % modulus
                assert bool(top) == (0 < sum(table) < q)
                polynomials += 1
                for x in range(modulus):
                    value = 0
                    for a in reversed(coefficients):
                        value = (x * value + a) % modulus
                    assert value == table[x % q]
                    evaluations += 1
    print(polynomials, "projectors and", evaluations, "residue evaluations passed")


if __name__ == "__main__":
    check()
