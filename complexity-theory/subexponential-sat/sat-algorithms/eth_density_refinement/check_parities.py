"""Exact small cases for the Vandermonde checks and the parity sampler.

Run with Python 3.10 or later. The field labels are the polynomial basis.
A seed consists of two affine parameters, an evaluation point and a
linear functional. Group the four coordinates into two independent pairs.
"""
from collections import Counter
from itertools import product


def require(ok, data):
    if not ok:
        raise ArithmeticError(data)


def field(q):
    modulus = {8: 0b1011, 32: 0b100101, 64: 0b1000011, 128: 0b10000011}[q]

    def times(a, b):
        z = 0
        while b:
            if b & 1:
                z ^= a
            a <<= 1
            if a & q:
                a ^= modulus
            b >>= 1
        return z

    table = [[times(a, b) for b in range(q)] for a in range(q)]
    for row in table[1:]:
        require(len(set(row)) == q, "field multiplication")
    return table


def local_code():
    mul = field(8)
    tested = 0
    for d in range(1, 9):
        for z in range(1, 1 << d):
            powers = [1] * d
            for h in range(z.bit_count()):
                total = 0
                for j, v in enumerate(powers):
                    if z >> j & 1:
                        total ^= v
                    powers[j] = mul[v][j]
                if total:
                    break
            require(total, (d, z))
            tested += 1
    return tested


def sampler(m, p):
    t = 8 * p
    q = 1 << (max(m, 4 * t) - 1).bit_length()
    mul = field(q)
    pairs = list(product(range(q), repeat=2))
    positions = Counter(tuple((mul[a][j] ^ b) % m for j in range(t)) for a, b in pairs)
    # Use one representative per Frobenius orbit. The polynomial
    # has binary coefficients, so either all orbit members vanish or none do.
    # Each mask extracts one binary coordinate of the field evaluation.
    evaluators = []
    unseen = set(range(q))
    while unseen:
        c = min(unseen)
        y, size = c, 0
        while y in unseen:
            unseen.remove(y)
            size += 1
            y = mul[y][y]
        masks = [0] * (q.bit_length() - 1)
        power = 1
        for j in range(t):
            for k in range(len(masks)):
                masks[k] |= ((power >> k) & 1) << j
            power = mul[power][c]
        evaluators.append((size, masks))
    values = {}
    tested = 0
    for z in range(1 << m):
        if z.bit_count() * p < m:
            continue
        rejected = 0
        for seq, count in positions.items():
            pattern = sum(((z >> e) & 1) << j for j, e in enumerate(seq))
            if pattern not in values:
                # Exactly q/2 functionals detect a nonzero field element.
                values[pattern] = (q // 2) * sum(size for size, masks in evaluators
                    if any((mask & pattern).bit_count() & 1 for mask in masks))
            rejected += count * values[pattern]
        require(10 * rejected >= 3 * q ** 4, (m, p, z, rejected))
        tested += 1
    return tested


if __name__ == "__main__":
    print("Nonzero local words checked", local_code())
    print("Sampler words checked", sum(sampler(m, p) for m in range(1, 8)
                                       for p in (1, 2, 3)))
    for b in range(1, 2001):
        w = (2 * b - 1).bit_length()
        d = 1
        lhs, rhs = 131072 * b * w, 1
        while lhs > rhs:
            lhs *= 19
            rhs *= 20
            d *= 16
        require(64 * b <= d <= 16 * (131072 * b * w) ** 55, b)
        require((d - 1).bit_length() <= 994 * w, b)
    print("Degree and field-size bounds checked for B = 1 through 2000")
