#!/usr/bin/env python3
"""Exact certificate for a three-frequency ternary digit recurrence test.

No floating-point optimization, numerical pi, SciPy, or external package is
used by this verifier.  Fractions are exact.  The theorem certified here is
a polynomial inequality.  It does NOT establish its orbit-average premise
at pi and does NOT prove normality or a positive digit frequency of pi.

Observable:
 F(x)=(7691*cos(2*pi*x)+1866*cos(8*pi*x)-443*cos(50*pi*x))/10000.
Coboundary:
 g(x)=sum(C[j-1]*cos(2*pi*j*x),j=1..10)/100000.
Conclusion:
 F(x)+g(3*x)-g(x)>=23/125 outside the middle third, and >=-13/5 everywhere.

The candidate was found with a floating-point linear program; none of that
search is used in this check.  The checking method uses the convex-hull
property of normalized Bernstein coefficients and exact dyadic subdivision.
"""
from fractions import Fraction
from math import comb
import json
from pathlib import Path


C = [-25189, 38091, 16958, -28849, 40357,
     -16030, 8786, 5292, -8713, 4162]
FREQUENCIES = [1, 4, 25]
WEIGHTS = [7691, 1866, -443]
WEIGHT_DENOMINATOR = 10000
COBOUNDARY_DENOMINATOR = 100000
THRESHOLD = Fraction(23, 125)
GLOBAL_LOWER = Fraction(-13, 5)


def poly_add(a, b):
    return [(a[i] if i < len(a) else 0) +
            (b[i] if i < len(b) else 0)
            for i in range(max(len(a), len(b)))]


def poly_scale(a, c):
    return [c*x for x in a]


def chebyshev_polynomials(n):
    out = [[1], [0, 1]]
    while len(out) <= n:
        out.append(poly_add([0] + poly_scale(out[-1], 2),
                            poly_scale(out[-2], -1)))
    return out


def affine_power_coefficients(p, a, b):
    """Coefficients of p(a+(b-a)*t), exactly."""
    d = len(p)-1
    return [sum(Fraction(p[i])*comb(i,j)*a**(i-j)*(b-a)**j
                for i in range(j, d+1)) for j in range(d+1)]


def bernstein_coefficients(p):
    """p(t)=sum beta[k]*binom(d,k)*t**k*(1-t)**(d-k)."""
    d = len(p)-1
    return [sum(Fraction(p[j])*Fraction(comb(k,j), comb(d,j))
                for j in range(k+1)) for k in range(d+1)]


def subdivide(b):
    """Normalized Bernstein vectors on the two half intervals."""
    left, right = [b[0]], [b[-1]]
    while len(b) > 1:
        b = [(x+y)/2 for x, y in zip(b, b[1:])]
        left.append(b[0])
        right.append(b[-1])
    return left, right[::-1]


def certify(p, a, b, depth):
    original = bernstein_coefficients(affine_power_coefficients(p, a, b))
    panels = [original]
    for _ in range(depth):
        panels = [part for old in panels for part in subdivide(old)]
    minima = [min(panel) for panel in panels]
    assert all(m > 0 for m in minima), "Certificate is not strictly positive."
    # This is an independent recomputation of each panel from the power
    # polynomial, verifying the de Casteljau localization, not a floating check.
    for j, panel in enumerate(panels):
        lo = a+(b-a)*Fraction(j, 2**depth)
        hi = a+(b-a)*Fraction(j+1, 2**depth)
        direct = bernstein_coefficients(affine_power_coefficients(p, lo, hi))
        assert direct == panel, "Subdivision and direct expansion disagree."
    return {
        'interval': [str(a), str(b)],
        'depth': depth,
        'panels': len(panels),
        'degree': len(p)-1,
        'coefficients_checked': sum(map(len, panels)),
        'every_bernstein_coefficient_positive': True,
        'minimum_exact': str(min(minima)),
        'panel_minima_exact': [str(m) for m in minima],
        'direct_panel_expansion_agrees': True,
    }


def verify():
    assert sum(abs(a) for a in WEIGHTS) == WEIGHT_DENOMINATOR
    T = chebyshev_polynomials(30)
    # H=100000*(F+g composed with T3-g), in u=cos(2*pi*x).
    H = [0]
    for n, a in zip(FREQUENCIES, WEIGHTS):
        H = poly_add(H, poly_scale(T[n], 10*a))
    for j, a in enumerate(C, 1):
        H = poly_add(H, poly_scale(poly_add(T[3*j], poly_scale(T[j], -1)), a))
    assert len(H) == 31 and all(isinstance(a, int) for a in H)
    outside = poly_add(H, [-COBOUNDARY_DENOMINATOR*THRESHOLD])
    inside = poly_add(H, [-COBOUNDARY_DENOMINATOR*GLOBAL_LOWER])
    outside_check = certify(outside, Fraction(-1,2), Fraction(1), 8)
    inside_check = certify(inside, Fraction(-1), Fraction(-1,2), 2)
    assert Fraction(outside_check['minimum_exact']) > 1
    assert Fraction(inside_check['minimum_exact']) > 5000
    g_bound = Fraction(sum(abs(a) for a in C), COBOUNDARY_DENOMINATOR)
    assert g_bound == Fraction(192427, 100000)
    penalty = THRESHOLD-GLOBAL_LOWER
    assert penalty == Fraction(348, 125)
    return {
        'scope': 'Exact finite polynomial certificate; the pi orbit average remains unproved.',
        'frequencies': FREQUENCIES,
        'weight_numerators': WEIGHTS,
        'weight_denominator': WEIGHT_DENOMINATOR,
        'wiener_norm': 1,
        'coboundary_numerators': C,
        'coboundary_denominator': COBOUNDARY_DENOMINATOR,
        'threshold': str(THRESHOLD),
        'global_lower_bound': str(GLOBAL_LOWER),
        'g_sup_norm_upper_bound': str(g_bound),
        'visit_penalty': str(penalty),
        'boundary_numerator': str(2*g_bound),
        'finite_frequency_bound': 'N1(N)/N >= (23-125*A_N)/348 - 192427/(139200*N)',
        'H_integer_power_coefficients': H,
        'outside_certificate': outside_check,
        'inside_certificate': inside_check,
    }


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O: assertions are part of this verifier.')
    result = verify()
    target = Path(__file__).resolve().parents[1] / 'checks' / 'ternary_threshold_checks.json'
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps(result, indent=2)+'\n')
    print('All exact checks passed.')
    for key in ('threshold','global_lower_bound','g_sup_norm_upper_bound','finite_frequency_bound'):
        print(key+': '+str(result[key]))
    for key in ('outside_certificate','inside_certificate'):
        r = result[key]
        print(key+': '+str(r['coefficients_checked'])+' coefficients, minimum '+r['minimum_exact'])
