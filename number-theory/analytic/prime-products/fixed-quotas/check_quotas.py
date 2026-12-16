"""Exact finite checks for Removing Fixed Quotas from Finite Abelian Group Sums.

Run with Python 3.9 or later. The two probability distributions in each row
are counted with integers. Floating point is used only to display distances
and the limiting normal prediction.
"""
from collections import defaultdict
from fractions import Fraction
from math import comb, erf, exp, sqrt


def configurations(boxes, capacity, marks, fixed):
    # A state records how many marks have been placed and how many boxes are odd.
    # Fixed-size model: choose a set of marked slots.
    # Independent model: send distinct labelled marks to boxes.
    current = {(0, 0): 1}
    for _ in range(boxes):
        new = defaultdict(int)
        for (used, odd), count in current.items():
            limit = min(capacity, marks - used) if fixed else marks - used
            for k in range(limit + 1):
                ways = comb(capacity if fixed else marks - used, k)
                new[used + k, odd + k % 2] += count * ways
        current = new
    counts = [current.get((marks, odd), 0) for odd in range(boxes + 1)]
    denominator = comb(boxes * capacity, marks) if fixed else boxes**marks
    assert sum(counts) == denominator
    assert all(counts[k] == 0 for k in range(boxes + 1) if (k - marks) % 2)
    return [Fraction(count, denominator) for count in counts]


def sharpness():
    # The sign mean in one half equals the Krawtchouk coefficient below.
    for h in range(5, 41):
        for s in (2, 4):
            numerator = sum((-1)**k * comb(h, k) * comb(h, s-k)
                            for k in range(s+1))
            mean = Fraction(numerator, comb(2*h, s))
            expected = (-Fraction(1, 2*h-1) if s == 2 else
                        Fraction(3, (2*h-1)*(2*h-3)))
            assert mean == expected
    print("Half-quota identities passed for h = 5,...,40 (two and four marks).")


def transition():
    print("R     h     marks  exact TV    asymptotic curve")
    for boxes, capacity in [(4, 2), (9, 3), (16, 4), (25, 5), (36, 6), (49, 7)]:
        marks = boxes
        p = configurations(boxes, capacity, marks, fixed=True)
        q = configurations(boxes, capacity, marks, fixed=False)
        tv = sum(abs(x-y) for x, y in zip(p, q)) / 2
        sigma = sqrt((1-5*exp(-4))/4)
        displacement = exp(-2) * sqrt(boxes) / capacity
        prediction = erf(displacement / (2*sqrt(2)*sigma))
        print(f"{boxes:<5} {capacity:<5} {marks:<6} {float(tv):.8f}  {prediction:.8f}")


if __name__ == "__main__":
    sharpness()
    transition()
