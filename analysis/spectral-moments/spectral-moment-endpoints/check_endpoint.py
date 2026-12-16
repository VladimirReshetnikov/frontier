"""Exact checks for selected tied-tail endpoint examples. Requires SymPy."""
from math import comb
from sympy import Poly, Rational, S, symbols

T, z = symbols("T z")


def interval_poly(p, a, b):
    """Outward-exact Horner enclosure on a rational interval."""
    low = high = S.Zero
    for c in p.all_coeffs():
        products = (low * a, low * b, high * a, high * b)
        low, high = min(products) + c, max(products) + c
    return low, high


def separated(p, a, b):
    low, high = interval_poly(p, a, b)
    return low > 0 or high < 0


def check(label, d, tail, predicted, k=6, r=2):
    """Observe q_i=1/tail[i], normalized leading entry 1."""
    es = [S.One] + [S.Zero] * d
    for y in [S.One] * r + [Rational(1, v) ** k for v in tail]:
        for j in range(d, 0, -1):
            es[j] += y * es[j-1]
    bs = [
        sum((-1)**i * comb(r+i-1, i) * es[j-i] * T**i
            for i in range(j+1))
        for j in range(d+1)
    ]
    m = d - 1
    v = Poly(sum((-1)**j * bs[j] * z**(m-j) for j in range(d)), z)
    eq = Poly(bs[d], T)
    a, b = Rational(99, 100), Rational(101, 100)
    assert eq.count_roots(a, b) == 1
    negative = eq.eval(a) < 0
    assert (eq.eval(b) < 0) != negative
    conditions = [Poly(v.discriminant(), T), Poly(v.eval(0), T),
                  Poly(v.eval(Rational(1, 2)), T)]
    for steps in (64, 128, 256, 512):
        for _ in range(steps):
            mid = (a + b) / 2
            value = eq.eval(mid)
            if not value:
                a = b = mid
                break
            if (value < 0) == negative:
                a = mid
            else:
                b = mid
        if all(separated(p, a, b) for p in conditions):
            break
    else:
        raise RuntimeError("Could not certify continuation interval")
    vmid = Poly(v.as_expr().subs(T, (a+b)/2), z)
    positive = vmid.count_roots(0, Rational(1, 2))
    real = vmid.count_roots(-S.Infinity, S.Infinity)
    assert real == predicted and positive == real
    print(f"{label:<25} d={d} k={k} positive={positive}/{m} "
          f"sharp={positive == m}")


if __name__ == "__main__":
    check("wrong-parity doubleton", 3, [2, 2, 4, 8], 0)
    check("right-parity doubleton", 4, [2, 2, 4, 8, 16], 3)
    check("two slots of four", 3, [2, 2, 2, 2, 4], 0)
    check("one slot of three", 3, [2, 4, 4, 4, 8], 2)
    check("fully retained tripleton", 4, [2, 2, 2, 4, 8], 1)
    check("interior forbidden pair", 4, [2, 4, 4, 8, 16], 1)

    # At the original maximum the cubic lower envelope can be attained.
    # The degree-three theorem then fixes the sharp upper endpoint exactly.
    from sympy import floor, sqrt

    for powered_tail in ([Rational(1, 64)] * 3,
                         [Rational(1, 64)] * 3 + [Rational(1, 4096)]):
        residual_sum = sum(powered_tail)
        square_sum = sum(y**2 for y in powered_tail)
        cube_sum = sum(y**3 for y in powered_tail)
        n = floor(residual_sum**2 / square_sum)
        a = (residual_sum +
             sqrt(((n+1)*square_sum-residual_sum**2)/n)) / (n+1)
        b = residual_sum - n*a
        assert n*a**3 + b**3 == cube_sum
        print(f"corrected cubic endpoint  n={n} A={a} B={b} endpoint=1")
