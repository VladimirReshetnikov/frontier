#!/usr/bin/env python3
"""Exact arithmetic certificate for the tetrahedral-enclosure upper bound.

All inequalities are checked using fractions.Fraction; Decimal is used only
for readable output.  This script certifies the numerical constants in the
paper.  The geometric lemmas are proved in the paper, not established by
this finite arithmetic calculation.

Run with any Python 3 installation:
    python3 verify.py
"""

from decimal import Decimal, localcontext
from fractions import Fraction as Q


def decimal(q, places=15):
    """Format a rational number without first converting it to a float."""
    with localcontext() as ctx:
        ctx.prec = max(80, places + 30)
        value = Decimal(q.numerator) / Decimal(q.denominator)
        return format(value, f".{places}f")


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def main():
    lower = Q(9, 2)
    upper = Q(112499, 12500)
    W = Q(112500, 112499)
    e = Q(1, 472)
    r = W**3
    alpha = 1 + 12 * W * e
    G = 3 * W * alpha**3 - 3
    p0 = 4 / alpha**3 - 3 * W

    # Hypotheses needed for the two stages of the facet-centroid lemma.
    # The refined polynomial bound uses k = 4*delta and delta <= 1/96.
    require(Q(20, 3) - Q(64, 96) == 6, "refined polynomial coefficient")
    require(W > 1, "W must exceed one")
    require(0 < r - 1 < Q(1, 9216), "centroid refinement regime")
    require((r - 1) / 6 < e**2, "chosen centroid error bound")
    require(0 < e < Q(1, 96), "small centroid error")

    # The reflected-tetrahedron hull contains a positive-volume box.
    require(alpha > 1, "positive dilation")
    require(0 < G < 1, "positive box half-width product")
    require(p0 == (1 - G) / alpha**3, "box-volume identity")
    require(p0 > 0, "positive inscribed-box volume")
    require(p0 < W, "inscribed-box lower estimate below body-volume bound")

    # Main contradiction: the box enclosure gives tetrahedron volume < |S|.
    margin = 2 * p0**2 - W**3
    require(margin > 0, "strict enclosing-tetrahedron contradiction")

    # Small rational comparisons also suffice for a readable paper proof.
    W_coarse = Q(100001, 100000)
    alpha_coarse = Q(2051, 2000)
    p_coarse = Q(17, 24)
    r_coarse = Q(1001, 1000)
    require(W < W_coarse, "coarse W estimate")
    require(alpha < alpha_coarse, "coarse dilation estimate")
    p_intermediate = 4 / alpha_coarse**3 - 3 * W_coarse
    require(p0 > p_intermediate > p_coarse, "coarse box-volume estimate")
    require(W**3 < W_coarse**3 < r_coarse, "coarse volume-ratio estimate")
    require(r_coarse < 2 * p_coarse**2, "coarse strict contradiction")

    # Translate the normalized contradiction to the universal interval.
    require(upper == 9 / W, "claimed upper endpoint")
    require(lower < upper < 9, "strict interval improvement")
    require(9 - upper == Q(1, 12500), "improvement over nine")

    print("Exact arithmetic certificate: all comparisons passed.")
    print("All proof comparisons use Fraction; displayed decimals use Decimal.")
    print()
    for name, value in (("W", W), ("e", e), ("alpha", alpha)):
        print(f"{name} = {value} = {decimal(value)}")
    print(f"r - 1 = {decimal(r - 1)} < 1/9216")
    print(f"(r - 1)/6 = {decimal((r - 1)/6, 18)} < e^2 = {decimal(e**2, 18)}")
    print(f"G = {decimal(G)} < 1")
    print(f"p0 = {decimal(p0)} > 17/24")
    print(f"2*p0^2 - W^3 = {decimal(margin)} > 0")
    print()
    print("Coarse rational certificate:")
    print("  W < 100001/100000; alpha < 2051/2000;")
    print(f"  p0 > {p_intermediate} > 17/24;")
    print("  W^3 < 1001/1000 < 2*(17/24)^2 = 289/288.")
    print()
    print(f"Upper endpoint: 9/W = {upper} = {decimal(upper, 5)}")
    print(f"Certified interval: [{lower}, {upper}]")
    print("Reduction of upper endpoint from nine: 1/12500 = 0.00008")


if __name__ == "__main__":
    main()
