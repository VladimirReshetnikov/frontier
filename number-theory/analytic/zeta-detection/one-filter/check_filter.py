"""Reproduce compact-filter identities and a signed toy inversion; Python 3 stdlib."""
import cmath
import math


def integral(f, lo, hi, panels=2048):
    """Composite Simpson rule, used here only for numerical consistency checks."""
    assert panels > 0 and panels % 2 == 0
    step = (hi - lo) / panels
    return step / 3 * (
        f(lo) + f(hi)
        + 4 * sum(f(lo + j * step) for j in range(1, panels, 2))
        + 2 * sum(f(lo + j * step) for j in range(2, panels, 2))
    )


a = math.exp(-1)
C = math.pi * (1 - a * a) / 2


def b(v):
    v = abs(v)
    return (math.exp(-v) - a * a * math.exp(v)) / 2 if v <= 1 else 0


def bhat(t):
    return (1 - 2 * a * math.cos(t) + a * a) / (1 + t * t)


def coordinate(t):
    return 0.5 - integral(
        lambda v: b(v) * (math.sin(t * v) / v if v else t), 0, 1
    ) / C


def solve(matrix, rhs):
    """Small dense system with partial pivoting."""
    rows = [list(values) + [value] for values, value in zip(matrix, rhs)]
    size = len(rows)
    for col in range(size):
        pivot = max(range(col, size), key=lambda i: abs(rows[i][col]))
        assert abs(rows[pivot][col]) > 1e-15
        rows[col], rows[pivot] = rows[pivot], rows[col]
        lead = rows[col][col]
        rows[col] = [x / lead for x in rows[col]]
        for i in range(size):
            if i != col:
                scale = rows[i][col]
                rows[i] = [x - scale * y for x, y in zip(rows[i], rows[col])]
    return [row[-1] for row in rows]


def main():
    for t in [-31, -6, -1, 0, 0.125, 2, 10, 45]:
        fourier = 2 * integral(lambda v: b(v) * math.cos(t * v), 0, 1)
        assert abs(fourier - bhat(t)) < 2e-9
        primitive = 0.5 - integral(bhat, 0, t, 16384) / (2 * C)
        assert abs(primitive - coordinate(t)) < 1e-9
        assert abs(coordinate(t) + coordinate(-t) - 1) < 1e-13
    imag_z = integral(
        lambda v: b(v) * (math.sinh(v / 2) / v if v else 0.5), 0, 1
    ) / C
    R = lambda y: ((y - 0.5) ** 2 + imag_z ** 2) ** 2
    print(f"C={C:.10f}, z=0.5+{imag_z:.10f}i")
    for t in [0, 2, 10]:
        print(f"u({t:+3d})={coordinate(t):.9f}   u({-t:+3d})={coordinate(-t):.9f}")
    for left, right in [(-15, -7), (-1.2, 0), (0, 0.25), (3, 20)]:
        ratio = abs(
            (coordinate(left) - coordinate(right))
            / (math.atan(left) - math.atan(right))
        )
        assert (1 - a) ** 2 / (2 * C) <= ratio <= (1 + a) ** 2 / (2 * C)
    print("Fourier identities, inverse bounds and reflection checks passed.")

    # The last two frequencies agree EXACTLY on the dyadic grid.
    t0 = 1.5
    ordinates = [-1.5, t0, t0 + 2 * math.pi / math.log(2)]
    multiplicities = [2, 1, 4]
    ys = [coordinate(t) for t in ordinates]
    weights = [m * R(y) / (0.25 + t*t)
               for y, t, m in zip(ys, ordinates, multiplicities)]
    assert abs(cmath.exp(1j * math.log(2) * (ordinates[2] - ordinates[1])) - 1) < 1e-13
    d = len(ys)
    moments = [sum(w*y**j for y, w in zip(ys, weights)) for j in range(2*d)]
    # Recover the monic annihilator from moments and confirm its three roots.
    hankel = [[moments[i+j] for j in range(d)] for i in range(d)]
    poly = solve(hankel, [-moments[d+i] for i in range(d)]) + [1]
    assert max(abs(sum(c * y**j for j, c in enumerate(poly))) for y in ys) < 1e-9
    vandermonde = [[y**i for y in ys] for i in range(d)]
    recovered_weights = solve(vandermonde, moments[:d])
    recovered_orders = [w*(0.25 + t*t)/R(y) for w, t, y in zip(recovered_weights, ordinates, ys)]
    assert max(abs(m-target) for m, target in zip(recovered_orders, multiplicities)) < 1e-8
    print("Synthetic moment inversion at opposite and dyadically aliased ordinates:")
    for t, y, m in zip(ordinates, ys, recovered_orders):
        print(f"  t={t:+.8f}   u={y:.8f}   multiplicity={m:.8f}")
    print("All numerical checks passed. The toy spectrum is not arithmetic data.")


if __name__ == "__main__":
    main()
