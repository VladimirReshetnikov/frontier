"""Exact finite checks for the conic extremal theorem. Python 3, standard library."""

from collections import Counter
from itertools import combinations, product


def projective_points(p):
    return ([(1, x, y) for x in range(p) for y in range(p)]
            + [(0, 1, y) for y in range(p)] + [(0, 0, 1)])


def dot(a, b, p):
    return sum(x * y for x, y in zip(a, b)) % p


def character(p):
    squares = {x * x % p for x in range(1, p)}
    return [0] + [1 if a in squares else -1 for a in range(1, p)]


def check_conic(p):
    chi = character(p)
    points = [(1, t, t*t % p) for t in range(p)] + [(0, 0, 1)]
    multiplicity = Counter()
    for dual in product(range(p), repeat=3):
        scores = [chi[dot(v, dual, p)] for v in points]
        coefficient = sum(scores)
        multiplicity[coefficient] += 1
        assert bool(coefficient) == (scores.count(0) == 1)
    k = (p*p-1)//2
    assert multiplicity == {0: p**3 - 2*k, p: k, -p: k}
    print(f"p={p}  degree={k}  normalized eigenvalue counts={dict(sorted(multiplicity.items()))}")


def check_smallest_plane():
    p = 3
    points = projective_points(p)
    # In characteristic three, the Legendre symbol equals its argument mod 3.
    # The moment condition is exactly sum(sign_i * representative_i) = 0.
    # Enumerate every support of size <=4 and all its signs.
    connected = Counter()
    for m in range(1, 5):
        for support in combinations(points, m):
            if any(all(dot(v, L, p) == 0 for v in support) for L in points):
                continue
            for signs in product((-1, 1), repeat=m):
                if any(sum(s*v[i] for s, v in zip(signs, support)) % p for i in range(3)):
                    continue
                assert max(sum(dot(v, L, p) == 0 for v in support) for L in points) <= 2
                connected[m] += 1
    assert connected == {4: 468}
    print("p=3 exhaustive search of degrees 1 through 4: 468 labelled minimizers")


if __name__ == "__main__":
    for prime in (3, 7, 11, 19, 23, 31):
        check_conic(prime)
    check_smallest_plane()
