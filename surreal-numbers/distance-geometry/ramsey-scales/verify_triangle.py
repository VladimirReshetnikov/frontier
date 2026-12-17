"""Certify the kernel bound for unit-equilateral-triangle avoidance in R^3.

Run with Python 3.8 or newer. All computations use integers and fractions.

Let p(r) be the stationary, rotation-averaged probability of two occupied
points at distance r and let delta = p(0). Reflect a regular tetrahedron
in its base. Write b for the number of occupied base vertices and u,v for
the two tip indicators. If there is no occupied unit triangle, then b <= 2
and b = 2 forces u = v = 0. Hence

    b(b-1) + b(u+v) - uv <= b,
    12 p(1) - p(sqrt(8/3)) <= 3 delta.

Three equally spaced points with indicators X,Y,Z give XY+YZ-XZ <= Y.
Thus 2 p(a) - p(2a) - delta <= 0 at every positive spacing a.

With s(x) = sin(x)/x and s(0) = 1, this program checks

    G(x) = 12 s(x) - s(sqrt(8/3) x)
           + sum_a w_a (2 s(ax) - s(2ax) - 1) >= -58/25.

In the radial spectral representation p(r) = integral s(rx) dnu(x),
the measure has mass delta and at least delta^2 at zero. Since G(0) = 11,
the inequalities imply 11 delta^2 - (58/25)(delta-delta^2) <= 3 delta.
The resulting upper bound is 133/333. The companion paper justifies the
spectral representation and the application to arbitrary colorings.
"""

from fractions import Fraction as F
from math import factorial, isqrt


# Each row gives (100 a, 10000 w_a).
WEIGHTS = (
    (1, 543), (2, 785), (3, 324), (4, 1130), (6, 427), (7, 76),
    (8, 2241), (16, 2761), (17, 3123), (18, 75), (29, 1464),
    (31, 923), (32, 4703), (33, 3880),
)
L = 10**16
N = 20_000
STEP = F(1, 20)
BOUND = F(58, 25)


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def rotations():
    """Yield the integer angle L*t and coefficient 10000*c per sinc term.

    The exact angle is the argument increment for one grid step. The
    irrational increment has square 1/150. Every increment is rounded
    down with error below 1/L.
    """
    check(L % 2000 == 0 and STEP == F(1, 20), "incompatible grid")
    yield L // 20, 120000
    yield isqrt(L * L // 150), -10000
    for r, w in WEIGHTS:
        yield r * L // 2000, 2 * w
        yield r * L // 1000, -w


def add_term(grid, angle, coefficient):
    """Accumulate the term at j=1,...,N in units of 1/(10000 L)."""
    t = F(angle, L)
    check(F(1, 2000) <= t < F(82, 1000), "step outside Taylor range")
    # Taylor polynomials through degree 11, rounded down. The error in
    # each coordinate is below 2/L by Taylor's theorem and rounding.
    cosine = sum((-1)**i * t**(2*i) / factorial(2*i) for i in range(6))
    sine = sum((-1)**i * t**(2*i+1) / factorial(2*i+1) for i in range(6))
    C, S = (L * cosine) // 1, (L * sine) // 1
    u, v = L, 0
    for j in range(1, N + 1):
        u, v = (u*C - v*S) // L, (u*S + v*C) // L
        grid[j] += coefficient * ((L * v) // (j * angle))


def main():
    check(all(r > 0 and w > 0 for r, w in WEIGHTS), "invalid weight")
    total = sum(w for _, w in WEIGHTS)
    check(total == 22455, "incorrect weight sum")

    # Beyond x=1000 use |s(y)| <= 1/|y|. Here 1/sqrt(8/3) < 1.
    tail_coefficient = 13 + sum(F(w, 40*r) for r, w in WEIGHTS)
    check(tail_coefficient < 73, "tail coefficient")
    check(F(total, 10000) + 73 / (N * STEP) < BOUND, "tail bound")

    # In Euclidean norm the approximate rotation differs from rotation
    # by t by at most 5/L. Rounding a vector adds at most 2/L. Thus
    # e_j <= (1 + 5/L)e_(j-1) + 7/L for the error after j steps.
    # The next two checks give the Taylor estimate and e_j <= 8j/L
    # by induction for j <= N.
    check(F(82, 1000)**12 / factorial(12) < F(1, L), "Taylor remainder")
    check(40 * N <= L, "rotation error induction")
    # Divide by jt >= j/2000, allow one more rounding error, and add
    # j/L for the angle approximation since |s'| <= 1.
    terms = list(rotations())
    abs_sum = F(sum(abs(c) for _, c in terms), 10000)
    grid_error = abs_sum * F(8 * 2000 + 1 + N, L)
    check(grid_error < F(1, 10**9), "grid error")

    # G(0) is known exactly. Only positive indices use the recurrence.
    grid = [-total * L] * (N + 1)
    grid[0] = 11 * 10000 * L
    for angle, coefficient in terms:
        add_term(grid, angle, coefficient)
    minimum = min(grid)
    check(minimum > -23110 * L, "grid minimum")

    # The integral s(x) = integral_0^1 cos(tx) dt gives |s''| <= 1/3.
    # The error of linear interpolation over a step h is <= h^2 max|G''|/8.
    curvature = F(44, 9) + sum(2 * F(w, 10000) * F(r, 100)**2
                               for r, w in WEIGHTS)
    interpolation_error = curvature * STEP**2 / 8
    check(interpolation_error < F(1, 500), "interpolation error")
    check(F(2311, 1000) + grid_error + interpolation_error < BOUND,
          "kernel lower bound")
    density = (3 + BOUND) / (11 + BOUND)
    check(density == F(133, 333) < F(2, 5), "density bound")
    print(f"Minimum integer grid value = {minimum} at j = {grid.index(minimum)}")
    print(f"Kernel >= -{BOUND} everywhere. Density <= {density} < 2/5.")


if __name__ == "__main__":
    main()
