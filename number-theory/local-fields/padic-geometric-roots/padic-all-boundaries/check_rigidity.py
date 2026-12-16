"""Exact finite tests of rigidity, the first mixed plateau and a collision.

No numerical root finding is needed. Integer elimination computes reduced
degrees. These tests supplement the proof in report.tex.
"""
from itertools import combinations
from math import comb, gcd


def valuation(x, p):
    assert x
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v


def maxima(support, p, q):
    """Choose a scaled Taylor pivot, breaking weight ties to the right.

    In each elimination step all unprocessed rows get a distinct leading
    degree by cancelling the pivot column. A combination of the resulting
    rows has maximal surviving degree equal to one of those pivots.
    """
    rows = [[comb(e, k) for k in range(e + 1)] for e in support]
    scale = (q // p) * (p - 1)
    pivots = set()
    for i, row in enumerate(rows):
        _, col = min((scale * valuation(x, p) + k, -k)
                     for k, x in enumerate(row) if x)
        col = -col
        assert col not in pivots
        pivots.add(col)
        for j in range(i + 1, len(rows)):
            other = rows[j]
            a, b = other[col], row[col]
            for k, x in enumerate(row):
                other[k] = b * other[k] - a * x
            for k in range(len(row), len(other)):
                other[k] *= b
            g = gcd(*other)
            assert g
            rows[j] = [x // g for x in other]
    return pivots


def check():
    tested = 0
    for p, q, width in [(2, 2, 12), (2, 4, 11), (2, 8, 10),
                         (3, 3, 12), (3, 9, 11), (5, 5, 9)]:
        n = p * p
        for t in range(2, min(n, width) + 1):
            for support in combinations(range(width), t):
                degree = max(maxima(support, p, q))
                target = q * (t - 1)
                if len({x % q for x in support}) > 1:
                    assert degree < target
                elif t < n or sum(x // q for x in support) % p == 0:
                    assert degree == target
                else:
                    assert degree == q * n
                tested += 1
        if p <= 3:
            for e in (n - 1, n):
                support = [k * q for k in [*range(n - 1), e]]
                assert max(maxima(support, p, q)) == q * e
                tested += 1
            # Add one term outside the common class.
            assert max(maxima(sorted([1, *support]), p, q)) == q * n
            tested += 1
    assert maxima((0, 2, 4, 8), 2, 2) == {0, 2, 4, 8}
    # Check the three distinct quotient roots and their multiplicities.
    product = [1]
    for beta in (1, 1, 5, -7):
        assert beta % 4 == 1
        product = [x - beta * y for x, y in zip([0, *product], [*product, 0])]
    assert product == [-35, 72, -38, 0, 1]
    print(f"{tested} support checks and the six-root collision passed.")


if __name__ == "__main__":
    check()
