"""Exact checks for the open-disk spectrum and the extremal Taylor remainder.

Usage: python3 verify.py
All root counts are obtained from Taylor coefficients and rational valuations.
"""
from fractions import Fraction
from math import comb, gcd


def vp(x, p):
    if not x:
        raise ValueError("valuation of zero is not required")
    if isinstance(x, Fraction):
        return vp(x.numerator, p) - vp(x.denominator, p)
    value = 0
    while x % p == 0:
        x //= p
        value += 1
    return value


def digits(n, p):
    total = 0
    while n:
        n, r = divmod(n, p)
        total += r
    return total


def remainder(m, a, d):
    """K in the X-monomial basis, using ordinary binomial expansions."""
    coeff = [Fraction(0) for _ in range(max(a, m * d) + 1)]
    coeff[a] = 1
    choose = Fraction(1)
    for k in range(m + 1):
        for i in range(k + 1):
            coeff[d * i] -= choose * (-1) ** (k - i) * comb(k, i)
        choose = choose * (Fraction(a, d) - k) / (k + 1)
    return coeff


def taylor(coeff):
    """Integer/rational change X=1+Z."""
    return [sum(c * comb(i, j) for i, c in enumerate(coeff) if i >= j and c)
            for j in range(len(coeff))]


def disk_count(valuations, r, opened=False):
    weighted = [(v + r * i, i if opened else -i, i)
                for i, v in valuations]
    return min(weighted)[2]


def predicted(m, p, delta):
    base = m + 1
    q = 1
    idx = {base}
    while q < base:
        q *= p
        idx.add(q * ((base + q - 1) // q))
    b = max(idx)
    if delta == 0:
        return b
    def key(j):
        return delta * j + Fraction(digits(j, p), p - 1), -j
    return min(idx, key=key)


def pascal_spectrum(E, p, r, opened):
    """Reverse or forward tie-breaking on the Gauss-normalized Taylor basis."""
    n = max(E)
    rows = [[comb(i, j) if j <= i else 0 for j in range(n + 1)] for i in E]
    pivots = []
    while rows:
        row = rows.pop()
        valuations = [(i, vp(c, p)) for i, c in enumerate(row) if c]
        pivot = disk_count(valuations, r, opened)
        pivots.append(pivot)
        for idx, other in enumerate(rows):
            if other[pivot]:
                update = [v * row[pivot] - other[pivot] * u
                          for u, v in zip(row, other)]
                g = gcd(*update)
                rows[idx] = [v // g for v in update]
    return sorted(pivots)


def main():
    supports = 0
    count_checks = 0
    for p in (2, 3, 5, 7):
        c = Fraction(1, p - 1)
        for d in (p, 2 * p, p * p):
            for a in (1, p + 1):
                for m in (1, 2, 3, 4, 6, 8):
                    if m*d > 160:
                        continue
                    E = sorted({a, *(d*i for i in range(m+1))})
                    coeff = taylor(remainder(m, a, d))
                    vals = [(j, vp(x, p)) for j, x in enumerate(coeff) if x]
                    assert min(j for j, _ in vals) == m + 1
                    supports += 1
                    for delta in map(Fraction, ("0", "1/60", "1/9", "1/2", "2")):
                        top = predicted(m, p, delta)
                        assert disk_count(vals, c + delta, delta == 0) == top
                        expected = [*range(m + 1), top]
                        actual = pascal_spectrum(E, p, c + delta, delta == 0)
                        assert expected == actual, (p, a, d, m, delta, expected, actual)
                        count_checks += 1
    print(f"Passed {count_checks} full spectra and simultaneous root counts "
          f"across {supports} parameter tuples.")
    for p, k in ((2, 4), (2, 6), (3, 2), (3, 3), (5, 2), (7, 2)):
        m = p ** k
        e = (p - 1) * m - 1
        coeff = taylor(remainder(m, 1, p))
        vals = [(j, vp(x, p)) for j, x in enumerate(coeff) if x]
        count_at_sphere = disk_count(vals, Fraction(m, e))
        count_inside = disk_count(vals, Fraction(m, e), opened=True)
        assert (count_at_sphere, count_inside) == (p*m, m+1)
        assert min(j for j, _ in vals) == m+1 and gcd(m, e) == 1
        print(f"p={p}, m={m}: {e} noncentral roots at v_p(X-1)={m}/{e}.")

    for p, k in ((3, 2), (3, 3), (3, 4), (5, 3)):
        m = (p ** k - 1) // (p - 1)
        vals = [(j, vp(x, p)) for j, x in enumerate(taylor(remainder(m, 1, p))) if x]
        sizes = []
        for i in range(k):
            e = (p - 2) * p ** i
            r = Fraction(e + 1, (p - 1) * e)
            sizes.append(disk_count(vals, r) - disk_count(vals, r, opened=True))
            assert sizes[-1] == e and r.denominator == e
        print(f"p={p}, m={m}: verified successive annular factors of degrees {sizes}.")


if __name__ == "__main__":
    main()
