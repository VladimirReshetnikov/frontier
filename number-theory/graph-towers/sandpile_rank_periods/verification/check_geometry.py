"""Independent exact checks for the graph gadgets and tangent configurations.

Uses Python 3 standard library. Run with: python3 check_geometry.py.
"""
from itertools import combinations


def bareiss(matrix):
    """Fraction-free determinant for positive definite integer matrices."""
    a = [row[:] for row in matrix]
    previous = 1
    for i in range(len(a) - 1):
        pivot = a[i][i]
        assert pivot
        for j in range(i + 1, len(a)):
            for k in range(i + 1, len(a)):
                numerator = pivot * a[j][k] - a[j][i] * a[i][k]
                a[j][k], remainder = divmod(numerator, previous)
                assert remainder == 0
        previous = pivot
    return a[-1][-1]


def subdivision_trees(n, edges, edge):
    edges = edges[:]
    edges.remove(edge)
    edges.extend([(edge[0], n), (n, edge[1])])
    laplacian = [[0] * (n + 1) for _ in range(n + 1)]
    for x, y in edges:
        laplacian[x][x] += 1
        laplacian[y][y] += 1
        laplacian[x][y] -= 1
        laplacian[y][x] -= 1
    return bareiss([row[:-1] for row in laplacian[:-1]])


def graph_checks():
    prism = [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3),
             (0, 3), (1, 4), (2, 5)]
    cases = [
        ('K4, one subdivided edge', 4, list(combinations(range(4), 2)), (0, 1), 24),
        ('Prism, subdivided vertical edge', 6, prism, (0, 3), 105),
        ('Prism, subdivided horizontal edge', 6, prism, (0, 1), 110),
    ]
    print('Spanning-tree counts by exact Laplacian cofactor determinants')
    for name, n, edges, edge, expected in cases:
        trees = subdivision_trees(n, edges, edge)
        assert trees == expected
        print(f'  {name}: {trees}')


def product_factors(p, factors):
    """Coefficient of U^i V^(d-i) stored at position i; retain explicit zeroes."""
    coefficients = [1]
    for factor in factors:
        product = [0] * (len(coefficients) + len(factor) - 1)
        for i, a in enumerate(coefficients):
            for j, b in enumerate(factor):
                product[i + j] = (product[i + j] + a * b) % p
        coefficients = product
    return coefficients


def quotient_length(p, q, coefficients):
    """Rank of multiplication by P in F_p[U,V]/(U^q,V^q), degree by degree."""
    degree = len(coefficients) - 1
    terms = [(i, c) for i, c in enumerate(coefficients) if c]
    total_rank = 0
    for source in range(2 * q - 1 - degree):
        pivots = {}
        for exponent_u in range(max(0, source - q + 1), min(source, q - 1) + 1):
            column = {exponent_u + i: c for i, c in terms
                      if exponent_u + i < q and source - exponent_u + degree - i < q}
            while column:
                lead = min(column)
                multiplier = column[lead]
                if lead not in pivots:
                    inverse = pow(multiplier, -1, p)
                    pivots[lead] = {j: a * inverse % p for j, a in column.items()}
                    break
                for j, a in pivots[lead].items():
                    residue = (column.get(j, 0) - multiplier * a) % p
                    if residue:
                        column[j] = residue
                    else:
                        column.pop(j, None)
        total_rank += len(pivots)
    return q * q - total_rank


def curve_checks():
    # For the first two configurations the slopes contain 0, 1 and infinity.
    # Their cross-ratios generate the field of the remaining slopes. The cubic
    # z^3+z^2+1 has no root in F2; z^2+1 has no root in F3.
    # In the third case both quadratics are irreducible over F3. Frobenius acts
    # on four roots by a double transposition, preserving every cross-ratio.
    anchors = [[0, 1], [1, 0], [1, -1]]  # U, V, V-U
    cases = [
        ('three anchors and an irreducible cubic', 2, anchors + [[1, 1, 0, 1]], 3, 3),
        ('three anchors and an irreducible quadratic', 3, anchors + [[1, 0, 1]], 2, 2),
        ('two conjugate pairs, split over F9', 3, [[1, 0, 1], [1, 1, 2]], 1, 2),
    ]
    print('\nCross-ratio examples; correction = quotient length - degree * q')
    for name, p, factors, expected_period, start in cases:
        coefficients = product_factors(p, factors)
        degree = len(coefficients) - 1
        records = []
        for n in range(start, start + 2 * expected_period + (expected_period == 1)):
            q = p ** n
            length = quotient_length(p, q, coefficients)
            records.append((n, q, length, length - degree * q))
        corrections = [c for _, _, _, c in records]
        period = next(k for k in range(1, len(corrections) + 1)
                      if corrections[k:] == corrections[:-k])
        assert period == expected_period, records
        print(f'  F{p}, {name}; degree {degree}, cross-ratio field degree {expected_period}')
        for n, q, length, correction in records:
            print(f'    n={n}, q={q}: length={length}, correction={correction}')
        print(f'    Least period in the computed sample: {period}')


if __name__ == '__main__':
    graph_checks()
    curve_checks()
