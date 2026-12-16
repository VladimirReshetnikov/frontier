"""Independent finite checks for the comparative survey. Python 3.10+, standard library.

These tests do not import or execute any archived program. They check finite
instances and identities, not the asymptotic or external theorems.
"""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import ceil, gcd, isqrt


def require(condition, case):
    if not condition:
        raise AssertionError(case)


def cap_grid(maximum, s):
    u = 1
    while True:
        yield u
        if u == maximum:
            return
        u = min(maximum, u + max(1, u // s))


def log_upper(n, s):
    """Upper bound for ln(n), with additive error at most 1/s."""
    h = n.bit_length() - 1
    y = F(n, 1 << h)
    j = 0
    while 2 * (h + 1) * F(1, 3) ** (2 * j + 1) / (1 - F(1, 9)) > F(1, s):
        j += 1

    def bound(x):
        z = (x - 1) / (x + 1)
        return (sum(2 * z ** (2 * i + 1) / (2 * i + 1) for i in range(j))
                + 2 * F(1, 3) ** (2 * j + 1) / (1 - F(1, 9)))

    return h * bound(F(2)) + bound(y)


def schedules():
    """Compare exact products of integer powers, avoiding log roundoff."""
    cases = 0
    for denom in (1, 2, 5):
        s = 4 * denom
        log = {u: log_upper(2 * u + 2, s) for u in range(1, 49)}
        for runs in combinations_with_replacement(range(1, 49), 3):
            blocks = {u: sum((a - 1) // u + 1 for a in runs)
                      for u in range(1, runs[-1] + 1)}
            score = {u: (2 * u + 2) ** b for u, b in blocks.items()}
            first = [u for u in blocks if blocks[u] != blocks.get(u - 1)]
            require(min(map(score.get, first)) == min(score.values()), runs)
            require(len(first) <= 1 + 2 * sum(isqrt(a) for a in runs), runs)
            approx = min(cap_grid(runs[-1], s), key=lambda u: log[u] * blocks[u])
            require(score[approx] ** denom <= min(score.values()) ** (denom + 1),
                    (runs, denom, approx))
            cases += 1
    return cases


def shell_blocks():
    """All sampled monotone dyadic moduli with ratios up to two."""
    cases = 0
    for ratios in product((F(1), F(3, 2), F(2)), repeat=8):
        a = [F(1)]
        for ratio in ratios:
            a.append(a[-1] / ratio)
        for j in range(1, 9):
            low = sum(F(4) ** (i-j) * a[2 * block] ** 2 / block
                      for block in (1, 2, 4) for i in range(block, min(2 * block, j)))
            require(3 * low <= 2 * a[j] ** 2, (ratios, j))
            cases += 1
    return cases


def marker_check():
    """Verify the intersection encoding on arbitrary three-color words."""
    def encode(n, word):
        atoms = {('layer', p, t) for p in (2, 3, 5, 7, 11)
                 for t in range(1, 4) if n % (p ** t) == 0}
        return atoms | {('tag', i, x) for i, x in enumerate(word)}

    cases = 0
    for triple in combinations(range(1, 13), 3):
        common = len({gcd(x, y) for x, y in combinations(triple, 2)}) == 1
        for colors in product(range(3), repeat=3):
            sets = [encode(n, (c,)) for n, c in zip(triple, colors)]
            forced = len({frozenset(x & y) for x, y in combinations(sets, 2)}) == 1
            require(forced == (common and len(set(colors)) != 2), (triple, colors))
            cases += 1
    return cases


def bands():
    """Check the height recurrence and geometric skipped-band estimates."""
    cases = 0
    for d in range(2, 12):
        delta = F(d - 1, d)
        left = 1
        for _ in range(25):
            # Round the logarithmic allowance up to an integer bit count.
            right = ceil((left + 2 * left.bit_length()) / delta)
            require(delta * right >= left + 2 * left.bit_length(), (d, left))
            require(right <= 7 * left, (d, left))
            # For write budget (j+1)2^((1-delta)j), after factoring out
            # 2^(left-delta*right), the sum over j>=right is bounded
            # by (right+1) times sum (u+1)(3/4)^u = 16.
            require(16 * (right + 1) * (1 + left) <= 128 * 4 ** left.bit_length(),
                    (left, right))
            left = right
            cases += 1
    return cases


def palette_check():
    """Check the affine palette bound on cycles of lengths 5, 7 and 9."""
    cases = 0
    for a in (2, 3, 4):
        # Each independent set of C_(2a+1) has size at most a.
        # For b<=a, a (2b+1)-cycle coloring pulls back along a closed
        # walk of length 2a+1. For b>a use disjoint copies and a remainder.
        def f(b):
            return 2 * b + ceil(F(b, a))

        for q in range(1, 13):
            slope = F(f(q), q)
            remainder = max(f(r) - slope * r for r in range(q))
            for b in range(1, 13):
                value = b
                for k in range(1, 9):
                    value = f(value)
                    lower = b * F(2 * a + 1, a) ** k
                    upper = b * slope ** k + remainder * (slope ** k - 1) / (slope - 1)
                    require(lower <= value <= upper, (a, q, b, k))
                    cases += 1
    return cases


if __name__ == "__main__":
    for check in (schedules, shell_blocks, marker_check, bands, palette_check):
        print(f"{check.__name__}: {check():,} passing cases")
