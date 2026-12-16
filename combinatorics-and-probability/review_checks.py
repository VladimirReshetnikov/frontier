"""Independent finite checks for the comparative review. Uses only Python 3.10+."""

from fractions import Fraction
from itertools import combinations, product
from math import prod


def subsets(values):
    for k in range(len(values) + 1):
        yield from combinations(values, k)


def direct_counts(labels, types):
    """Form distinct unions of actual generators. The two marks are bits 0 and 1."""
    family = {0}
    for z in labels:
        generator = sum(1 << i for i, t in enumerate(types) if z not in t)
        family |= {x | generator for x in family}
    return sum((x & 3).bit_count() for x in family), len(family)


def exterior_failure(labels, left, right, aux):
    """Detect a private omission for every chosen type and cover the exterior."""
    constraints = {frozenset(t for t in aux if z not in t) for z in labels - left}
    minimal = [a for a in constraints if not any(b < a for b in constraints)]
    masks = {t: sum(1 << i for i, a in enumerate(minimal) if t in a) for t in aux}
    for chosen in subsets(left & right):
        if not chosen:
            continue
        private = set(chosen)
        reachable = {0}
        for z in private:
            reachable = {u | m for t, m in masks.items() if private - t == {z}
                         for u in reachable}
        if (1 << len(minimal)) - 1 in reachable:
            return True
    return False


def check_masks():
    labels = frozenset(range(4))
    types = [frozenset(s) for s in subsets(labels) if len(s) < len(labels)]
    cases = 0
    for left, right in combinations(types, 2):
        available = [t for t in types if t not in (left, right)]
        for size in range(4):
            for aux in combinations(available, size):
                # Every sublist is realized by absorbing the other types
                # into the translating set. Erasing a mark is harmless.
                by_count = any(n < total for keep in subsets(aux)
                               for n, total in [direct_counts(labels, (left, right) + keep)])
                by_mask = (exterior_failure(labels, left, right, aux) or
                           exterior_failure(labels, right, left, aux))
                assert by_count == by_mask
                cases += 1
    assert cases == 39_690
    print("Obstruction tests matched direct unions on", cases, "marked systems.")


def check_edge_counts():
    for d in (1, 2):
        # Two symmetric rooted branches at the ends of the marked edge.
        edges = [3]
        n = 2
        for root in range(2):
            neighbor = n
            n += 1
            edges.append((1 << root) | (1 << neighbor))
            for _ in range(d):
                child = n
                n += 1
                edges.append((1 << neighbor) | (1 << child))
                for _ in range(d):
                    edges.append((1 << child) | (1 << n))
                    n += 1
        unions = {0}
        for edge in edges:
            unions |= {u | edge for u in unions}
        b = (1 + 2**d)**d
        q = 2**(d*d) + b
        total = q*q + (q-1)**2 + 2*b*(q-1)
        assert len(unions) == total
        for root in range(2):
            count = sum((u >> root) & 1 for u in unions)
            assert 2*count - total == 2*q-1
        print("Edge example at maximum degree", d+1, "has", total, "unions.")


def check_ternary():
    # For each unordered four-vector prefix, its negative sum is forced.
    # Count each five-element zero sum only when that sum comes last.
    for d in (3, 4):
        vectors = list(product(range(3), repeat=d))
        index = {x: i for i, x in enumerate(vectors)}
        add = [[index[tuple((a+b) % 3 for a, b in zip(x, y))]
                for x in vectors] for y in vectors]
        neg = [index[tuple((-a) % 3 for a in x)] for x in vectors]
        total = 0
        for a, b, c, e in combinations(range(1, 3**d), 4):
            f = neg[add[add[a][b]][add[c][e]]]
            if f <= e:
                continue
            block = (a, b, c, e, f)
            if all(neg[x] not in block for x in block):
                total += 1
        j3, j4 = [prod(3**d - 3**i for i in range(r)) for r in (3, 4)]
        assert total == j3//8 + j4//120
        print("Ternary signed supports of size five in dimension", d, "=", total)


def check_sectors():
    # Normalize a=pi and b/pi=2/3-k*t. Verify the moving-angle calculation
    # on a rational grid using finite differences of the polynomial terms.
    for k, gamma in product((Fraction(i, 6) for i in range(-6, 13)),
                            (Fraction(j, 5) for j in range(11))):
        def excess(t):
            b = Fraction(2, 3) - k*t
            c = 1 - gamma*t
            z = 1 - c*c
            first = ((1+c)**2 + 3*b*z)/4
            second = z * (3*(1+b*b)*c*c + 2*b*z)/4
            return t*(first-1) + t*t*second

        # Degree at most eight, divisible by t^3. Evaluate the quotient
        # at zero by Lagrange interpolation from six positive points.
        ts = [Fraction(j, 1000) for j in range(1, 7)]
        cubic = sum(excess(u)/u**3 * prod(v/(v-u) for v in ts if v != u) for u in ts)
        slope = Fraction(13, 6) - 3*k/2
        assert cubic == gamma*slope - gamma**2/4
        assert cubic <= max(0, slope)**2
    print("Symmetric-sector cubic matched 209 exact test pairs.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python without -O to retain assertions.")
    check_masks()
    check_edge_counts()
    check_ternary()
    check_sectors()
