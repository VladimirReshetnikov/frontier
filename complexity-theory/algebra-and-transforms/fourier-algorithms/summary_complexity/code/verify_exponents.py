"""Exact certificates for the summary-tradeoff exponent examples.

Integer comparisons establish every asserted sign. Floating-point values
are printed only to make the exponents readable.
"""

from fractions import Fraction
from math import log2
import json


def h2(a: Fraction) -> float:
    x = float(a)
    return -x * log2(x) - (1 - x) * log2(1 - x)


def exact_certificates(d: int, a: Fraction, kappa: Fraction) -> dict:
    """Check delta>0 and rho<1/2 by integer powers only."""
    p, q = a.numerator, a.denominator
    c, e = kappa.numerator, kappa.denominator
    assert 0 < 2 * p < q
    assert d >= 2 and a > Fraction(1, d + 1)
    # h2(p/q)<1 iff 2^q p^p(q-p)^(q-p)>q^q.
    entropy_left = 2**q * p**p * (q - p) ** (q - p)
    entropy_right = q**q
    # rho<1/2 after multiplying the logarithmic inequality by 2eq.
    residual_left = q ** (2 * c * q) * d ** (2 * c * (q - p))
    residual_right = (
        2 ** (q * (e + 2 * c))
        * p ** (2 * c * p)
        * (q - p) ** (2 * c * (q - p))
    )
    assert entropy_left > entropy_right
    assert residual_left < residual_right
    ha = h2(a)
    rho = float(kappa) * (ha + (1 - float(a)) * log2(d) - 1)
    delta = float(kappa) * (1 - ha)
    return {
        "d": d,
        "alpha": str(a),
        "kappa": str(kappa),
        "delta_positive_exact": entropy_left > entropy_right,
        "rho_less_than_half_exact": residual_left < residual_right,
        "delta_display": delta,
        "rho_display": rho,
        "rho_margin_display": 0.5 - rho,
        "input_over_rank_exponent_display": float(kappa) * log2((d + 1) / 2),
    }


def explicit_parameters(sigma: Fraction) -> tuple[int, Fraction, Fraction, int]:
    assert 0 < sigma < Fraction(1, 2)
    a = (1 + 6 * sigma) / (4 + 8 * sigma)
    threshold = 4 / (1 - 2 * sigma)
    r = threshold.numerator // threshold.denominator + 1
    d = 2**r - 1
    kappa = (Fraction(1, 2) + sigma) / (r - 1)
    # The uniform h2(a)<=1 proof, entirely rational.
    limit = (Fraction(1, 2) + sigma) * (1 - a)
    assert limit == Fraction(3, 8) + sigma / 4
    assert limit * Fraction(r, r - 1) < Fraction(1, 2)
    assert r > threshold
    return d, a, kappa, r


if __name__ == "__main__":
    result = {
        "clean_example": exact_certificates(31, Fraction(2, 5), Fraction(1, 6)),
        "clean_integer_certificates": {
            "rho_lhs": 5**5 * 31**3,
            "rho_rhs": 2**22 * 3**3,
            "delta_lhs": 2**7 * 3**3,
            "delta_rhs": 5**5,
        },
        "general_corollary_examples": [],
    }
    for sigma in [Fraction(1, 10), Fraction(1, 6), Fraction(1, 4), Fraction(2, 5), Fraction(9, 20)]:
        d, a, kappa, r = explicit_parameters(sigma)
        entry = exact_certificates(d, a, kappa)
        entry.update(sigma=str(sigma), binary_local_width=r)
        result["general_corollary_examples"].append(entry)
    print(json.dumps(result, indent=2))
