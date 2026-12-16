#!/usr/bin/env python3
"""Exact reproducible checks for implicit coefficient calculus (stdlib only).

Independent comparisons: t-adic fixed-point iteration versus scalar tree
profiles; a coupled fixed point versus a rational formula and its cleared
polynomial residual; Frobenius sums; and division-free Good inversion.
Finite checks corroborate the paper's proofs, rather than replacing them.
"""

from __future__ import annotations
from dataclasses import dataclass
from math import comb, factorial
import json

Poly = dict[tuple[int, ...], int]


@dataclass(frozen=True)
class Ring:
    """Sparse polynomials with parameter/source degree truncations."""
    parameters: int
    degree: int
    sources: int = 0
    nilpotence: int | None = None
    modulus: int | None = None

    @property
    def dimensions(self):
        return self.parameters + self.sources

    def clean(self, poly):
        out = {}
        for exponents, coefficient in poly.items():
            assert len(exponents) == self.dimensions
            if sum(exponents[:self.parameters]) > self.degree:
                continue
            if self.nilpotence is not None and sum(exponents[self.parameters:]) >= self.nilpotence:
                continue
            if self.modulus is not None:
                coefficient %= self.modulus
            if coefficient:
                out[exponents] = coefficient
        return out

    def const(self, coefficient):
        return self.clean({(0,) * self.dimensions: coefficient})

    def monomial(self, exponents, coefficient=1):
        return self.clean({exponents: coefficient})

    def variable(self, index):
        return self.monomial(tuple(int(i == index) for i in range(self.dimensions)))

    def add(self, *polys):
        out = {}
        for poly in polys:
            for key, value in poly.items():
                out[key] = out.get(key, 0) + value
        return self.clean(out)

    def scale(self, poly, scalar):
        return self.clean({key: scalar * value for key, value in poly.items()})

    def multiply(self, *polys):
        result = self.const(1)
        for poly in polys:
            out = {}
            for left, lv in result.items():
                for right, rv in poly.items():
                    key = tuple(x + y for x, y in zip(left, right))
                    if sum(key[:self.parameters]) > self.degree:
                        continue
                    if self.nilpotence is not None and sum(key[self.parameters:]) >= self.nilpotence:
                        continue
                    out[key] = out.get(key, 0) + lv * rv
            result = self.clean(out)
        return result

    def power(self, poly, exponent):
        assert exponent >= 0
        result = self.const(1)
        for _ in range(exponent):
            result = self.multiply(result, poly)
        return result

    def derivative(self, poly, index):
        out = {}
        for key, value in poly.items():
            if key[index]:
                new_key = list(key)
                new_key[index] -= 1
                out[tuple(new_key)] = value * key[index]
        return self.clean(out)

    def compose(self, poly, arguments):
        assert self.sources == 0 and len(arguments) == self.parameters
        terms = []
        for key, value in poly.items():
            term = self.const(value)
            for argument, exponent in zip(arguments, key):
                term = self.multiply(term, self.power(argument, exponent))
            terms.append(term)
        return self.add(*terms)


def solve_fixed_point(ring, phi):
    """Solve w_i=t_i phi_i(w), using only parameter-adic iteration."""
    variables = [ring.variable(i) for i in range(ring.parameters)]
    w = [{} for _ in variables]
    for _ in range(ring.degree):
        w = [ring.multiply(t, value) for t, value in zip(variables, phi(w))]
    final = [ring.multiply(t, value) for t, value in zip(variables, phi(w))]
    assert final == w, "Fixed point failed to stabilize"
    return w


def profiles(arities, budget):
    if not arities:
        yield {}
        return
    q, *tail = arities
    for count in range(budget // (q - 1) + 1):
        for rest in profiles(tail, budget - (q - 1) * count):
            yield {q: count, **rest}


def scalar_profile_series(ring, linear, weights):
    """Plane-tree formula, expanded by the negative-binomial theorem."""
    terms = []
    for profile in profiles(sorted(weights), ring.nilpotence - 2):
        leaves = 1 + sum((q - 1) * k for q, k in profile.items())
        vertices = 1 + sum(q * k for q, k in profile.items())
        denominator, weight = factorial(leaves), 1
        for q, k in profile.items():
            denominator *= factorial(k)
            weight *= weights[q] ** k
        count, remainder = divmod(factorial(vertices - 1), denominator)
        assert remainder == 0
        for extra in range(max(0, ring.degree - vertices + 1)):
            coefficient = count * weight * comb(vertices + extra - 1, extra) * linear ** extra
            terms.append(ring.monomial((vertices + extra, leaves), coefficient))
    return ring.add(*terms)


def check_scalar_profiles():
    cases, comparisons = 0, 0
    families = [(2, {2: 1, 3: -2}, range(2, 8)),
                (-1, {3: 2, 5: 1}, range(2, 9)),
                (0, {2: -1, 4: 2}, range(3, 8))]
    for linear, weights, nilpotencies in families:
        for m in nilpotencies:
            ring = Ring(1, 18, 1, m)
            a = ring.variable(1)
            def phi(w):
                return [ring.add(a, ring.scale(w[0], linear), *(
                    ring.scale(ring.power(w[0], q), coefficient)
                    for q, coefficient in weights.items()))]
            direct = solve_fixed_point(ring, phi)[0]
            explicit = scalar_profile_series(ring, linear, weights)
            assert direct == explicit, (linear, weights, m)
            comparisons += (ring.degree + 1) * m
            cases += 1
    return {"cases": cases, "coefficient_comparisons_including_zeros": comparisons,
            "parameter_degree": 18}


def inverse_one_minus_xy(ring, exponent):
    return ring.add(*(ring.monomial((k, k, 0, 0), comb(exponent + k - 1, k))
                      for k in range(ring.degree // 2 + 1)))


def coupled_data(ring):
    x, y, a, b = [ring.variable(i) for i in range(4)]
    xy = ring.multiply(x, y)
    d = ring.add(ring.const(1), ring.scale(xy, -1))
    aa = ring.add(ring.multiply(x, a), ring.multiply(xy, b))
    bb = ring.add(ring.multiply(xy, a), ring.multiply(y, b))
    up = ring.add(ring.multiply(aa, ring.power(d, 2)),
                  ring.multiply(x, ring.power(aa, 2)),
                  ring.multiply(xy, ring.power(bb, 2)))
    vp = ring.add(ring.multiply(bb, ring.power(d, 2)),
                  ring.multiply(xy, ring.power(aa, 2)),
                  ring.multiply(y, ring.power(bb, 2)))
    return x, y, a, b, d, aa, bb, up, vp


def check_coupled():
    ring = Ring(2, 12, 2, 3)
    x, y, a, b, d, aa, bb, up, vp = coupled_data(ring)
    def phi(w):
        u, v = w
        return [ring.add(a, v, ring.power(u, 2)),
                ring.add(b, u, ring.power(v, 2))]
    direct_u, direct_v = solve_fixed_point(ring, phi)
    dinv, dinv3 = inverse_one_minus_xy(ring, 1), inverse_one_minus_xy(ring, 3)
    explicit_u = ring.add(ring.multiply(aa, dinv), ring.multiply(ring.add(
        ring.multiply(x, ring.power(aa, 2)), ring.multiply(x, y, ring.power(bb, 2))), dinv3))
    explicit_v = ring.add(ring.multiply(bb, dinv), ring.multiply(ring.add(
        ring.multiply(x, y, ring.power(aa, 2)), ring.multiply(y, ring.power(bb, 2))), dinv3))
    assert (direct_u, direct_v) == (explicit_u, explicit_v)

    # Cleared residual degree is at most 13, so the degree-20 bound below
    # discards no parameter monomial in this polynomial identity check.
    exact = Ring(2, 20, 2, 3)
    x, y, a, b, d, aa, bb, up, vp = coupled_data(exact)
    d3, d6 = exact.power(d, 3), exact.power(d, 6)
    residual_u = exact.add(exact.multiply(up, d3), exact.scale(exact.multiply(x,
        exact.add(exact.multiply(a, d6), exact.multiply(vp, d3), exact.power(up, 2))), -1))
    residual_v = exact.add(exact.multiply(vp, d3), exact.scale(exact.multiply(y,
        exact.add(exact.multiply(b, d6), exact.multiply(up, d3), exact.power(vp, 2))), -1))
    assert not residual_u and not residual_v
    return {"parameter_degree": 12,
            "coefficient_comparisons_including_zeros": 2 * comb(14, 2) * 6,
            "exact_cleared_polynomial_residuals": 2,
            "sample_u_x5_y2_a2": direct_u.get((5, 2, 2, 0), 0),
            "sample_u_x4_y2_ab": direct_u.get((4, 2, 1, 1), 0),
            "sample_v_x2_y5_b2": direct_v.get((2, 5, 0, 2), 0)}


def frobenius_explicit(ring, q, linear, nonlinear):
    terms, source_power, top_exponent = [], 1, 0
    while source_power < ring.nilpotence:
        internal = (source_power - 1) // (q - 1)
        exponent = source_power + internal
        top_exponent = exponent
        for extra in range(max(0, ring.degree - exponent + 1)):
            coefficient = nonlinear ** internal * comb(exponent + extra - 1, extra) * linear ** extra
            terms.append(ring.monomial((exponent + extra, source_power), coefficient))
        source_power *= q
    return ring.add(*terms), top_exponent


def check_frobenius():
    configurations = [(2, 2, m, 1, 1) for m in (2, 3, 4, 5, 8, 9)]
    configurations += [(3, 3, m, 1, 1) for m in (2, 3, 4, 5, 9, 10)]
    configurations += [(2, 4, m, 1, 1) for m in (3, 5, 8, 17)]
    configurations += [(3, 3, 10, 2, 2), (3, 9, 11, 1, 2)]
    comparisons, samples = 0, []
    for p, q, m, linear, nonlinear in configurations:
        ring = Ring(1, 30, 1, m, p)
        a = ring.variable(1)
        def phi(w):
            return [ring.add(a, ring.scale(w[0], linear),
                             ring.scale(ring.power(w[0], q), nonlinear))]
        direct = solve_fixed_point(ring, phi)[0]
        explicit, exponent = frobenius_explicit(ring, q, linear, nonlinear)
        assert direct == explicit, (p, q, m)
        comparisons += (ring.degree + 1) * m
        if (p, q, m, linear, nonlinear) in ((2, 2, 8, 1, 1), (3, 3, 9, 1, 1), (2, 4, 17, 1, 1)):
            samples.append({"p": p, "q": q, "m": m, "denominator_exponent": exponent,
                            "nonzero_source_degrees": sorted({key[1] for key in direct})})
    return {"cases": len(configurations), "parameter_degree": 30,
            "coefficient_comparisons_including_zeros": comparisons, "samples": samples}


def restrict_to_support(poly, active):
    return {key: value for key, value in poly.items()
            if all(key[j] == 0 for j in range(len(key)) if j not in active)}


def good_coefficient(ring, phis, f, n):
    active = [i for i, power in enumerate(n) if power]
    if not active:
        return f.get((0, 0), 0)
    restricted = [restrict_to_support(poly, active) for poly in phis]
    f = restrict_to_support(f, active)
    matrix = []
    for i in active:
        row = []
        for j in active:
            diagonal = restricted[i] if i == j else {}
            correction = ring.multiply(ring.variable(j), ring.derivative(restricted[i], j))
            row.append(ring.add(diagonal, ring.scale(correction, -1)))
        matrix.append(row)
    if len(active) == 1:
        determinant = matrix[0][0]
    else:
        determinant = ring.add(ring.multiply(matrix[0][0], matrix[1][1]),
                               ring.scale(ring.multiply(matrix[0][1], matrix[1][0]), -1))
    rhs = ring.multiply(f, determinant, *(ring.power(restricted[i], n[i] - 1) for i in active))
    return rhs.get(n, 0)


def check_good():
    configurations = [(4, 2, 2), (4, 0, 1), (8, 2, 4), (8, 0, 2), (8, 4, 1)]
    comparisons, boundary_comparisons, samples = 0, 0, []
    for modulus, c1, c2 in configurations:
        ring = Ring(2, 8, modulus=modulus)
        u, v = ring.variable(0), ring.variable(1)
        phis = [ring.add(ring.const(c1), u, v, ring.power(u, 2), ring.multiply(u, v)),
                ring.add(ring.const(c2), u, ring.scale(v, 3), ring.power(v, 2))]
        observables = [ring.const(1), u,
            ring.add(ring.power(u, 2), ring.scale(ring.multiply(u, v), 2), ring.power(v, 3)),
            ring.add(ring.const(1), u, v, ring.multiply(u, v))]
        direct = solve_fixed_point(ring, lambda w: [ring.compose(phi, w) for phi in phis])
        for observable_index, f in enumerate(observables):
            composition = ring.compose(f, direct)
            for total in range(ring.degree + 1):
                for n1 in range(total + 1):
                    n = (n1, total - n1)
                    got, want = good_coefficient(ring, phis, f, n), composition.get(n, 0)
                    assert got == want, (modulus, c1, c2, observable_index, n, got, want)
                    comparisons += 1
                    boundary_comparisons += int(n[0] == 0 or n[1] == 0)
        if (modulus, c1, c2) == (8, 0, 2):
            samples = [{"coefficient_of_u": list(n), "value_mod_8": direct[0].get(n, 0)}
                       for n in ((1, 0), (1, 1), (2, 1), (1, 2), (3, 2))]
    return {"systems": len(configurations), "observables_per_system": 4,
            "parameter_degree": 8, "coefficient_comparisons": comparisons,
            "including_zero_coordinate_indices": boundary_comparisons,
            "propagation_from_zero_constant_example": samples}


def main():
    result = {
        "arithmetic": "Exact Python integers and finite residue rings; standard library only",
        "scalar_profiles": check_scalar_profiles(),
        "coupled_rational_formula": check_coupled(),
        "frobenius": check_frobenius(),
        "division_free_good": check_good(),
        "status": "All assertions passed",
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
