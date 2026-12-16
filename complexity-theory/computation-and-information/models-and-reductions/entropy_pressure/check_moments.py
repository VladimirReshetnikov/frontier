#!/usr/bin/env python3
"""Reproducible checks of positive moment compression at order 3/2.

Run with Python 3.11 or later, no dependencies. All grid operations, moment
checks, null vectors, weight updates, cube-root rounding decisions and matrix
products use exact integers or Fractions. Only the reported power queries use
Decimal square roots. These finite examples are consistency checks, not proofs
of a uniform bound or benchmarks of the asymptotic running time.
"""

from collections import defaultdict
from decimal import Decimal, getcontext
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import comb, gcd, prod


def pow2(exponent):
    return F(2) ** exponent


def floor_log2(q):
    assert q > 0
    e = q.numerator.bit_length() - q.denominator.bit_length()
    return e if pow2(e) <= q else e - 1


def null_vector(columns):
    """Find a dependence by exact integer elimination, or certify independence."""
    basis = {}
    for j, column in enumerate(columns):
        v = list(column)
        c = [int(j == k) for k in range(len(columns))]
        for i in sorted(basis):
            if not v[i]:
                continue
            u, b = basis[i]
            s, t = u[i], v[i]
            v = [s * x - t * y for x, y in zip(v, u)]
            c = [s * x - t * y for x, y in zip(c, b)]
            divisor = gcd(*v, *c)
            if divisor > 1:
                v = [x // divisor for x in v]
                c = [x // divisor for x in c]
        pivot = next((i for i, x in enumerate(v) if x), None)
        if pivot is None:
            assert min(c) < 0 < max(c) and sum(c) == 0
            return c
        basis[pivot] = v, c
    return None


def compress_cell(nodes, degree):
    """Count multiplicities, then reduce support by positive rational moves."""
    d = len(nodes[0])
    monomials = [a for k in range(degree + 1)
                 for a in combinations_with_replacement(range(d), k)]
    assert len(monomials) == comb(d + degree, d)
    features = {x: tuple(prod(x[i] for i in a) for a in monomials)
                for x in set(nodes)}
    active = []
    for x in nodes:
        active.append((x, F(1)))
        c = null_vector([features[z] for z, _ in active])
        if c is not None:
            step = min(w / t for (_, w), t in zip(active, c) if t > 0)
            updated = [(z, w - step * t) for (z, w), t in zip(active, c)]
            assert all(w >= 0 for _, w in updated)
            active = [(z, w) for z, w in updated if w]
    assert len(active) <= len(monomials)
    assert all(w > 0 for _, w in active)
    # Integer nodes differ from normalized dyadic coordinates by one common
    # factor. Matching integer monomials is equivalent degree by degree.
    for k in range(len(monomials)):
        assert sum(features[z][k] for z in nodes) == sum(
            w * features[z][k] for z, w in active)
    return active, len(monomials)


def compress(columns, bits, degree, name):
    """Use a separate power-of-two upper scale for each coordinate."""
    grid = 1 << bits
    maxima = list(map(max, zip(*columns)))
    scales = [pow2(-floor_log2(1 / q)) if q else F(1) for q in maxima]
    buckets = defaultdict(list)
    for column in columns:
        node = tuple(int(x * grid / s) for x, s in zip(column, scales))
        assert all(0 <= t <= grid for t in node)
        # Bit length separates zero and makes nonzero cells ratio at most two.
        buckets[tuple(t.bit_length() for t in node)].append(node)
    atoms, checks = [], 0
    for nodes in buckets.values():
        active, count = compress_cell(nodes, degree)
        checks += count
        for node, weight in active:
            point = tuple(t * s / grid for t, s in zip(node, scales))
            atoms.append((point, weight))
    assert sum(w for _, w in atoms) == len(columns)
    assert len(atoms) < len(columns)
    print(f'{name}: {len(columns)} -> {len(atoms)} atoms, '
          f'{len(buckets)} cells, {checks} exact moment equalities')
    return atoms


def absorb(atoms, precision):
    """Multiply by a dyadic lower approximation to w^(2/3) via integer cubes."""
    result = []
    for point, w in atoms:
        step = pow2(floor_log2(w * w) // 3 - precision)
        lo, hi = 1 << precision, 2 << precision
        target = (w * w) / step**3
        while lo + 1 < hi:
            mid = (lo + hi) // 2
            if mid**3 <= target:
                lo = mid
            else:
                hi = mid
        assert lo**3 <= target < (lo + 1)**3
        result.append(tuple(x * lo * step for x in point))
    return result


def decimal(q):
    return Decimal(q.numerator) / Decimal(q.denominator)


def power_query(columns, query):
    answer = Decimal(0)
    for column in columns:
        z = decimal(sum(x * y for x, y in zip(column, query)))
        answer += z * z.sqrt()
    return answer


def face_check():
    # Wide row scales, two coordinate faces, a very thin strip, a zero atom,
    # and two points with a coordinate below the normalized grid resolution.
    sx, sy = pow2(-180), pow2(93)
    vals = [F(i, 64) for i in range(36, 61)]
    points = list(product(vals[::3], repeat=2))
    points += [(x, F(0)) for x in vals] + [(F(0), y) for y in vals]
    points += [(pow2(-12), y) for y in vals]
    points += [(pow2(-30), vals[0]), (vals[2], pow2(-30)), (F(0), F(0))]
    columns = [(sx * x, sy * y) for x, y in points]
    proxy = absorb(compress(columns, 18, 5, 'Faces'), 60)
    assert any(x == 0 and y > 0 for x, y in proxy)
    assert any(y == 0 and x > 0 for x, y in proxy)
    errors = []
    for j in range(65):
        query = (F(j, 64) / sx, F(64 - j, 64) / sy)
        exact = power_query(columns, query)
        errors.append(abs(power_query(proxy, query) / exact - 1))
    print(f'Maximum relative discrepancy on 65 queries: {max(errors):.5E}')
    assert max(errors) < Decimal('1e-4')


def multiply(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e + b*g, a*f + b*h, c*e + d*g, c*f + d*h)


def hmm_check():
    # Edge-emitting stationary HMM. The sum of the two matrices is doubly
    # stochastic, so pi=(1/2,1/2). Each visible word carries its matrix product.
    matrices = [tuple(F(t, 256) for t in row)
                for row in ((81, 50, 47, 78), (79, 46, 49, 82))]
    a, b, c, d = map(sum, zip(*matrices))
    assert a + b == c + d == a + c == b + d == 1
    words = [(F(1), F(0), F(0), F(1))]
    for _ in range(6):
        words = [multiply(x, y) for x in words for y in matrices]
    proxy = absorb(compress(words, 25, 2, 'HMM length 6'), 60)
    exact = [multiply(x, y) for x in words for y in words]
    joined = [multiply(x, y) for x in proxy for y in proxy]
    final = absorb(compress(joined, 25, 2, 'HMM squared'), 60)
    assert len(exact) == 2**12
    assert sum(map(sum, exact)) == 2
    query = (F(1, 2),) * 4
    reference = power_query(exact, query)
    error = abs(power_query(final, query) / reference - 1)
    print(f'HMM length 12, all 4096 words: relative discrepancy {error:.5E}')
    assert error < Decimal('1e-3')


if __name__ == '__main__':
    getcontext().prec = 75
    face_check()
    hmm_check()
