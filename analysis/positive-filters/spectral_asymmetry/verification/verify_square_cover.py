"""Verify the finite certificate and the infinite tail using integer arithmetic.

Run with Python 3.8+ in any directory. The CSV sits beside this script.
The variable t in this checker is the square of the target radius.
"""
import csv
from collections import defaultdict
from fractions import Fraction
from math import isqrt
from pathlib import Path

SCALE = 10**12


def sqrt_lower(x):
    """A rational lower bound for the square root of a nonnegative fraction."""
    return Fraction(isqrt(SCALE**2 * x.numerator // x.denominator), SCALE)


def sqrt_upper(x):
    return sqrt_lower(x) + Fraction(1, SCALE)


def lattice(name):
    """Return the period, positive residue representatives, and normalized width."""
    if name.startswith("m"):
        m = int(name[1:])
        assert m >= 2
        return Fraction(m), list(map(Fraction, range(1, m))), Fraction(m - 1, m)
    assert name.startswith("r")
    r = Fraction(name[1:])
    assert 1 < r < 3
    return 1 + r, [Fraction(1), r], 2 / (1 + r)


def read_slabs():
    path = Path(__file__).with_name("square_cover.csv")
    with path.open(newline="") as source:
        for record in csv.DictReader(source):
            a, b = Fraction(record["a"]), Fraction(record["b"])
            density = Fraction(int(record["density_millionths"]), 10**6)
            assert 1 <= a < b and density > 0
            yield a, b, density, lattice(record["template"])


def check():
    slabs = list(read_slabs())
    cost = Fraction(0)
    leading = Fraction(0)
    remainder = Fraction(0)
    for a, b, density, (period, residues, width) in slabs:
        cost += width * density * (sqrt_upper(1 / a) - sqrt_lower(1 / b))
        leading += density * sqrt_lower(a) * len(residues) / period * (1 / a - 1 / b)
        remainder += density * sqrt_upper(a) * len(residues)

    # Beyond the cutoff, occupation is at least leading*sqrt(t)-remainder/sqrt(t).
    cutoff = 2
    while leading * sqrt_lower(Fraction(cutoff)) - remainder / sqrt_lower(Fraction(cutoff)) < 1:
        cutoff += 1

    # On a slab, alias h contributes density/sqrt(h) throughout [h*a,h*b).
    # Round its contribution DOWN before recording the start and end.
    jumps = defaultdict(int)
    for a, b, density, (period, residues, width) in slabs:
        for residue in residues:
            h = residue
            while h * a <= cutoff:
                weight = (density * sqrt_lower(1 / h) * SCALE).__floor__()
                jumps[h*a] += weight
                jumps[h*b] -= weight
                h += period

    assert min(jumps) == 1
    events = sorted(t for t in jumps if t < cutoff)
    occupancy = 0
    low = None
    for t in events:
        occupancy += jumps[t]
        low = occupancy if low is None else min(low, occupancy)
    assert low >= SCALE
    assert cost < Fraction(23569, 100000)
    ceiling = -((-cost * SCALE).__floor__())
    print(f"{len(slabs)} slabs and {len(events)} finite cells")
    print(f"least certified occupation >= {low}/{SCALE}")
    print(f"analytic tail starts at squared radius {cutoff}")
    print(f"total width coefficient <= {ceiling}/{SCALE}")


if __name__ == "__main__":
    check()
