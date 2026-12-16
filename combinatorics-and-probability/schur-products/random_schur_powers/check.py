#!/usr/bin/env python3
"""Exact finite checks for the Schur-power manuscript. Run with Python 3.9+."""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import factorial, prod


class Field:
    """GF(2), GF(3), or GF(4) in the polynomial basis 1, u (u^2=u+1)."""

    def __init__(self, q):
        assert q in (2, 3, 4)
        self.q = q
        self.add = tuple(tuple((x ^ y) if q == 4 else (x + y) % q
                               for y in range(q)) for x in range(q))
        self.neg = tuple(next(y for y in range(q) if self.add[x][y] == 0)
                         for x in range(q))
        if q == 4:
            self.mul = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))
        else:
            self.mul = tuple(tuple(x * y % q for y in range(q)) for x in range(q))
        self.inv = (None,) + tuple(next(y for y in range(q) if self.mul[x][y] == 1)
                                   for x in range(1, q))

    def multiply(self, xs):
        ans = 1
        for x in xs:
            ans = self.mul[ans][x]
        return ans


def row_basis(rows, field):
    """Canonical reduced row-echelon basis over the indicated field."""
    pivots = {}
    for raw in rows:
        row = list(raw)
        for pivot in sorted(pivots):
            c = field.neg[row[pivot]]
            if c:
                row = [field.add[x][field.mul[c][y]]
                       for x, y in zip(row, pivots[pivot])]
        pivot = next((i for i, x in enumerate(row) if x), None)
        if pivot is None:
            continue
        inv = field.inv[row[pivot]]
        row = [field.mul[inv][x] for x in row]
        for j, old in pivots.items():
            c = field.neg[old[pivot]]
            if c:
                pivots[j] = [field.add[x][field.mul[c][y]] for x, y in zip(old, row)]
        pivots[pivot] = row
    return tuple(tuple(pivots[p]) for p in sorted(pivots))


def monomial_evaluation(points, k, d, field):
    """Rows of the full homogeneous degree-d monomial evaluation matrix."""
    return [tuple(field.multiply(x[i] for i in term) for x in points)
            for term in combinations_with_replacement(range(k), d)]


def projective_reps(q, k):
    return [x for x in product(range(q), repeat=k) if next((a for a in x if a), 0) == 1]


def predicted_dimension(q, k, d):
    counts = [1] + [0] * d
    for _ in range(k):
        counts = [sum(counts[max(0, j-q+1):j+1]) for j in range(d+1)]
    return sum(counts[j] for j in range(d, 0, -(q-1)))


def predicted_projective_distance(q, k, d):
    if d > (k-1)*(q-1):
        return 1
    a, b = divmod(d-1, q-1)
    return (q-b)*q**(k-2-a)


def words(basis, length, field):
    """Enumerate linear combinations once per coefficient vector."""
    def visit(i, word):
        if i == len(basis):
            yield word
            return
        yield from visit(i+1, word)
        for c in range(1, field.q):
            child = tuple(field.add[x][field.mul[c][y]] for x, y in zip(word, basis[i]))
            yield from visit(i+1, child)
    yield from visit(0, (0,)*length)


def mother_checks():
    print("EXHAUSTIVE MOTHER-CODE CHECKS")
    print("q k d | formal rows | D | number of codewords | projective length,min | affine weight fraction")
    cases = [(2,3,2),(2,3,3),(2,4,3),(3,2,3),(3,2,4),
             (3,3,2),(3,3,3),(4,2,4),(4,2,5),(4,3,2)]
    for q, k, d in cases:
        field = Field(q)
        reps = projective_reps(q, k)
        mat = monomial_evaluation(reps, k, d, field)
        basis = row_basis(mat, field)
        dim = len(basis)
        assert dim == predicted_dimension(q, k, d)
        weight_counts = Counter(sum(a != 0 for a in c) for c in words(basis,len(reps),field))
        assert weight_counts[0] == 1 and sum(weight_counts.values()) == q**dim
        least = min(w for w in weight_counts if w)
        assert least == predicted_projective_distance(q,k,d)
        print(f"{q} {k} {d} | {len(mat):2} | {dim:2} | {q**dim:5} | "
              f"{len(reps):2},{least:2} | {Fraction((q-1)*least,q**k)}")

    print()
    print("ADDITIONAL FROBENIUS DIMENSION CHECKS (no codeword enumeration)")
    for q, k, d in [(2,5,4),(3,4,5),(4,3,5),(4,4,6)]:
        mat = monomial_evaluation(projective_reps(q,k), k, d, Field(q))
        dim = len(row_basis(mat, Field(q)))
        assert dim == predicted_dimension(q,k,d)
        print(f"GF({q}), k={k}, d={d}: {len(mat)} formal monomials, evaluation rank {dim}")


def direct_product_check(q,k,d):
    """Independently generate Schur powers using every codeword in a systematic code."""
    f = Field(q)
    unit = [tuple(int(i==j) for i in range(k)) for j in range(k)]
    pts = unit + list(product(range(q), repeat=k))[1::2]
    n = len(pts)
    gen = row_basis(zip(*pts), f)
    code = list(words(gen,n,f))
    products = (tuple(f.multiply(column) for column in zip(*choice))
                for choice in combinations_with_replacement(code,d))
    assert row_basis(products,f) == row_basis(monomial_evaluation(pts,k,d,f),f)
    dim = len(row_basis(monomial_evaluation(pts,k,d,f),f))
    print(f"GF({q}), k={k}, d={d}, n={n}: full Schur-product and evaluation row spaces agree, rank {dim}")


def exact_rank_distribution(q,k,d):
    """Sum over multisets of projective points and zero, restoring iid affine weights."""
    field = Field(q)
    reps = [(0,)*k] + projective_reps(q,k)
    columns = list(zip(*monomial_evaluation(reps,k,d,field)))
    D = predicted_dimension(q,k,d)
    for n in (D-1,D,D+1):
        total = Counter()
        conditioned = Counter()

        @lru_cache(maxsize=None)
        def ranks(support):
            return (len(row_basis((columns[i] for i in support), field)),
                    len(row_basis((reps[i] for i in support), field)))

        for seq in combinations_with_replacement(range(len(reps)),n):
            counts = Counter(seq)
            rank, original = ranks(tuple(counts))
            ways = factorial(n) // prod(factorial(a) for a in counts.values())
            ways *= (q-1)**(n-counts[0])
            total[rank] += ways
            if original == k:
                conditioned[rank] += ways
        assert sum(total.values()) == q**(k*n)
        assert sum(conditioned.values()) == prod(q**n-q**j for j in range(k))
        maximal = min(n,D)
        good = Fraction(conditioned[maximal],sum(conditioned.values()))
        print(f"GF({q}), k={k}, d={d}, D={D}, n={n}: "
              f"iid full {Fraction(total[maximal],sum(total.values()))}; "
              f"conditioned full {good}; conditioned histogram {dict(sorted(conditioned.items()))}")


if __name__ == "__main__":
    mother_checks()
    print("\nDIRECT COORDINATEWISE PRODUCT CHECKS")
    direct_product_check(2,3,3)
    direct_product_check(4,2,3)
    print("\nEXACT SMALL RANK LAWS")
    print("Full means the largest possible rank, min(n,D).")
    print("Histograms count ordered generator matrices with original row rank k, by Schur-power rank.")
    print("The two probabilities concern iid affine columns and conditioning on original row rank k.")
    print("These small-k probabilities are finite checks, not estimates of the limit.")
    exact_rank_distribution(2,3,2)
    exact_rank_distribution(2,3,3)
    exact_rank_distribution(4,2,3)
    print("\nAll checks passed.")
