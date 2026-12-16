"""Numerical checks for signed slopes in the real plane.

Use Python 3.11 or later. Coordinates are pairs of decimal numbers.
The calculations check the finite data, without constructing an extension.
"""

from decimal import Decimal as D, localcontext
from itertools import combinations


def difference(z, w):
    return z[0] - w[0], z[1] - w[1]


def norm(z):
    return (z[0] ** 2 + z[1] ** 2).sqrt()


def slope(source, target, sign):
    """Divide the target vector by the source or its conjugate."""
    x, y = source
    y *= sign
    u, v = target
    q = x * x + y * y
    return (u * x + v * y) / q, (v * x - u * y) / q


def seminorms(points, images):
    """Precompute edge and incident-pair costs, then minimize over signs."""
    indices = tuple(range(len(points)))
    by_sign = []
    for sign in (1, -1):
        costs = []
        for a in indices:
            edges = []
            for b in indices:
                if b == a:
                    continue
                z = difference(points[b], points[a])
                s = slope(z, difference(images[b], images[a]), sign)
                edges.append((b, norm(z).ln(), s))
                costs.append(({a, b}, abs(norm(s) - 1)))
            for (b, r, s), (c, t, u) in combinations(edges, 2):
                cost = norm(difference(s, u)) / (1 + abs(r - t))
                costs.append(({a, b, c}, cost))
        by_sign.append(costs)

    def value(subset):
        return min(max(v for support, v in costs if support <= subset)
                   for costs in by_sign)

    return {n: max(value(set(subset)) for subset in combinations(indices, n))
            for n in range(2, len(indices) + 1)}


def main():
    zero, one = D(0), D(1)
    print(" k      max over 2 to 5       all 6        three-point flip")
    with localcontext() as context:
        context.prec = 70
        for k in (3, 6, 12, 18):
            tau = D(-k).exp()
            left = [(zero, zero), (tau, zero), (zero, tau)]
            right = [(one + x, y) for x, y in left]
            reflected = [(x, -y) for x, y in right]
            values = seminorms(left + right, left + reflected)
            small = max(values[n] for n in range(2, 6))
            assert small == values[5] and small <= D(3) / (1 + k)
            assert abs(values[6] - 2) < D("1e-60")

            line = [(zero, zero), (tau, zero), (one, zero)]
            flipped = [line[0], (-tau, zero), line[2]]
            flip = seminorms(line, flipped)[3]
            expected = 2 / ((1 - tau) * (1 + k + (1 - tau).ln()))
            assert abs(flip - expected) < D("1e-60")
            print(f"{k:2d}      {small:.12f}       {values[6]:.1f}          {flip:.12f}")


if __name__ == "__main__":
    main()
