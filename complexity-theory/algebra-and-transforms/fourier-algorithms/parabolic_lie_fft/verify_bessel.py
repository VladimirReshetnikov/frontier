"""Exact class-by-class check of the Bessel--Kloosterman identity.

Run with Python 3.8 or newer. Only the standard library is needed.
For each prime q in {2, 3, 5}, compare the coefficients of every GL(3,q)
conjugacy class before applying a character. We use the trace of the
induced-model matrix unit on one side and the printed class formula on
the other. The calculation takes place in the q-th cyclotomic ring.
"""

from collections import defaultdict
from itertools import combinations, product


def nullity(matrix, eigenvalue, q):
    """Dimension of the eigenspace over F_q, for a 3 by 3 matrix."""
    rows = [
        [(entry - eigenvalue * (i == j)) % q for j, entry in enumerate(row)]
        for i, row in enumerate(matrix)
    ]
    if not any(any(row) for row in rows):
        return 3

    # Calls are only made at roots of the characteristic polynomial.
    # A nonzero two-row minor is then equivalent to rank two.
    for i, j in combinations(range(3), 2):
        for a, b in combinations(range(3), 2):
            if (rows[i][a] * rows[j][b] - rows[i][b] * rows[j][a]) % q:
                return 1
    return 2


def class_key(matrix, q):
    """In dimension three these invariants distinguish all Jordan types."""
    (a, b, c), (d, e, f), (h, i, j) = matrix
    trace = (a + e + j) % q
    second = (a * e + a * j + e * j - b * d - c * h - f * i) % q
    det = (a * (e * j - f * i) - b * (d * j - f * h) + c * (d * i - e * h)) % q
    assert det != 0, matrix

    for x in range(1, q):
        if (x**3 - trace * x**2 + second * x - det) % q == 0:
            dimension = nullity(matrix, x, q)
            if dimension > 1:
                # There can be at most one repeated root, and it lies in F_q.
                return trace, second, det, x, dimension
    return trace, second, det, "cyclic"


def trace_coefficients(q, m1, m2):
    """Return q^4 times the coefficients computed by the induced action."""
    coefficients = defaultdict(lambda: [0] * q)
    inverse1, inverse2 = pow(m1, -1, q), pow(m2, -1, q)
    field = range(q)

    for a, b, c, d in product(field, repeat=4):
        if (a * d - b * c) % q == 0:
            continue
        for c1 in field:
            # Resolve the product of the linear part with the input coset
            # into an output coset and an upper unipotent matrix.
            if (a * m1 + b * c1 - m2) % q:
                continue
            c2 = (c * m1 + d * c1) % q
            x = b * inverse2 % q
            if (d - c2 * x + 1) % q:
                continue

            for e, f in product(field, repeat=2):
                z = (c2 * inverse2 * e - f) % q
                phase = (c1 * inverse1 + c2 * inverse2 - x - z) % q
                matrix = ((e, -b, a), (f, -d, c), (1, 0, 0))
                coefficients[class_key(matrix, q)][phase] += 1
    return coefficients


def subtract_class_formula(coefficients, q, m1, m2):
    """Subtract q^2 times the printed right side for q^2 W."""
    u = m2
    r = m2 * pow(m1, -1, q) % q
    exceptional = ((1, int(r == q - 1), 0), (0, 1, 0), (0, 0, -r))
    coefficients[class_key(exceptional, q)][0] -= q**2

    cyclic = ((2 - r) % q, (1 - 2 * r) % q, -r % q, "cyclic")
    coefficients[cyclic][0] += q**2

    for trace, second in product(range(q), repeat=2):
        terms = coefficients[trace, second, -r % q, "cyclic"]
        numerator = trace - second - 1 - r
        for t in range(1, q):
            phase = (t + numerator * pow(t * u, -1, q)) % q
            terms[phase] -= q**2


def check(q):
    for m1, m2 in product(range(1, q), repeat=2):
        coefficients = trace_coefficients(q, m1, m2)
        subtract_class_formula(coefficients, q, m1, m2)
        for key, terms in coefficients.items():
            # For prime q the only rational relation on the q powers of
            # a primitive root is a multiple of 1 + X + ... + X^(q-1).
            assert len(set(terms)) == 1, (q, m1, m2, key, terms)
    print(f"q = {q}: all {(q - 1)**2} entries agree on every class")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without optimization so the assertions are active.")
    for prime in (2, 3, 5):
        check(prime)
