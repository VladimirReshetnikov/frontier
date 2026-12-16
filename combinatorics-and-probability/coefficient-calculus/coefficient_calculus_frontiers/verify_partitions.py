#!/usr/bin/env python3
"""Reproducible numerical checks for weighted near-diagonal Bell coefficients.

Dependencies: Python 3.10+ and mpmath.  Matplotlib is optional, for --figure.
These checks are independent finite computations, not mathematical proofs and
not interval-certified numerical estimates.

Usage:
    python verify_partitions.py
    python verify_partitions.py --output partition_checks.json \
        --figure lattice_correction.pdf
"""

from __future__ import annotations

import argparse
from fractions import Fraction
from functools import lru_cache
import json
import math
from pathlib import Path
from typing import Iterable, Sequence

import mpmath as mp

mp.mp.dps = 80
TOL = mp.mpf("1e-50")


def mpq(value: Fraction | int) -> mp.mpf:
    value = Fraction(value)
    return mp.mpf(value.numerator) / value.denominator


def number(value, digits: int = 25) -> str:
    return mp.nstr(value, digits)


def falling(value: int, length: int) -> int:
    if length < 0:
        raise ValueError("Negative falling-factorial length")
    if length > value:
        return 0
    return math.prod(range(value - length + 1, value + 1))


def rising(value: int, length: int) -> int:
    return math.prod(range(value, value + length))


def get_weight(weights: Sequence[Fraction], size: int) -> Fraction:
    return weights[size] if size < len(weights) else Fraction(0)


def bell_partial(weights: Sequence[Fraction], n: int, k: int) -> Fraction:
    """Exact rational Bell recurrence; this does not use the defect formula."""
    weights = tuple(Fraction(x) for x in weights)

    @lru_cache(None)
    def rec(size: int, count: int) -> Fraction:
        if size == count == 0:
            return Fraction(1)
        if count <= 0 or size < count:
            return Fraction(0)
        return sum(
            (
                Fraction(math.comb(size - 1, j - 1))
                * get_weight(weights, j)
                * rec(size - j, count - 1)
                for j in range(1, size - count + 2)
            ),
            Fraction(0),
        )

    return rec(n, k)


def profile_vectors(r: int, types: Sequence[int]) -> Iterable[tuple[int, ...]]:
    """All nonnegative higher-block profiles with total defect at most r."""
    current = [0] * len(types)

    def rec(pos: int, remainder: int):
        if pos == len(types):
            yield tuple(current)
            return
        q = types[pos] - 1
        for count in range(remainder // q + 1):
            current[pos] = count
            yield from rec(pos + 1, remainder - count * q)

    yield from rec(0, r)


def direct_profile_weight(
    n: int,
    r: int,
    weights: Sequence[Fraction],
    types: Sequence[int],
    counts: Sequence[int],
) -> Fraction:
    """Direct labelled partition multiplicity formula, in exact rationals."""
    J = sum((j - 1) * count for j, count in zip(types, counts))
    L = sum((j - 2) * count for j, count in zip(types, counts))
    pairs = r - J
    singletons = n - 2 * r + L
    if pairs < 0 or singletons < 0:
        return Fraction(0)
    result = (
        Fraction(math.factorial(n), math.factorial(singletons) * math.factorial(pairs))
        * get_weight(weights, 1) ** singletons
        * get_weight(weights, 2) ** pairs
        / (2**pairs)
    )
    for j, count in zip(types, counts):
        result *= get_weight(weights, j) ** count
        result /= math.factorial(j) ** count * math.factorial(count)
    return result


def pair_baseline(n: int, r: int, weights: Sequence[Fraction]) -> Fraction:
    return (
        Fraction(
            math.factorial(n),
            math.factorial(n - 2 * r) * 2**r * math.factorial(r),
        )
        * get_weight(weights, 1) ** (n - 2 * r)
        * get_weight(weights, 2) ** r
    )


def b_activity(weights: Sequence[Fraction], j: int) -> Fraction:
    a1, a2 = get_weight(weights, 1), get_weight(weights, 2)
    return (
        2 ** (j - 1)
        * a1 ** (j - 2)
        * get_weight(weights, j)
        / (math.factorial(j) * a2 ** (j - 1))
    )


def exact_activities(
    n: int, r: int, weights: Sequence[Fraction], types: Sequence[int]
) -> list[Fraction]:
    u = n - 2 * r + 1
    return [
        b_activity(weights, j)
        * Fraction(falling(r, j - 1), rising(u, j - 2))
        for j in types
    ]


def poisson_product(counts: Sequence[int], means: Sequence[mp.mpf]) -> mp.mpf:
    result = mp.exp(-sum(means, mp.mpf(0)))
    for count, mean in zip(counts, means):
        if count:
            if mean == 0:
                return mp.mpf(0)
            result *= mean**count / math.factorial(count)
    return result


def check_exact_case(
    name: str, weights: Sequence[Fraction], n: int, r: int
) -> dict:
    assert n >= 2 * r and r >= 2
    types = tuple(
        j
        for j in range(3, min(r + 1, len(weights) - 1) + 1)
        if get_weight(weights, j) > 0
    )
    u = n - 2 * r + 1
    D = pair_baseline(n, r, weights)
    W = bell_partial(weights, n, n - r)
    alphas = exact_activities(n, r, weights, types)
    A = sum(alphas, Fraction(0))
    Q1 = sum(((j - 1) * a for j, a in zip(types, alphas)), Fraction(0))
    Q2 = sum(((j - 2) * a for j, a in zip(types, alphas)), Fraction(0))
    epsilon = Q1 * Q1 / (2 * r) + Q2 * Q2 / (2 * u)

    direct_sum = Fraction(0)
    defect_sum = Fraction(0)
    overlap = mp.mpf(0)
    weighted_poisson_sum = mp.mpf(0)
    checked_profiles = 0

    for counts in profile_vectors(r, types):
        J = sum((j - 1) * m for j, m in zip(types, counts))
        L = sum((j - 2) * m for j, m in zip(types, counts))
        direct = direct_profile_weight(n, r, weights, types, counts)
        defect = Fraction(falling(r, J), rising(u, L))
        for j, m in zip(types, counts):
            defect *= b_activity(weights, j) ** m / math.factorial(m)
        assert direct == D * defect
        direct_sum += direct
        defect_sum += defect

        denominator_r = math.prod(
            falling(r, j - 1) ** m for j, m in zip(types, counts)
        )
        numerator_u = math.prod(
            rising(u, j - 2) ** m for j, m in zip(types, counts)
        )
        correction = Fraction(falling(r, J), denominator_r) * Fraction(
            numerator_u, rising(u, L)
        )
        assert 0 <= correction <= 1
        qmass = poisson_product(counts, [mpq(a) for a in alphas])
        pmass = mpq(direct / W)
        overlap += min(pmass, qmass)
        weighted_poisson_sum += qmass * mpq(correction)
        checked_profiles += 1

    assert direct_sum == W
    assert defect_sum == W / D
    acceptance = mpq(defect_sum) * mp.exp(-mpq(A))
    assert abs(weighted_poisson_sum - acceptance) < TOL
    actual_tv = 1 - overlap
    assert actual_tv >= -TOL
    assert acceptance <= 1 + TOL
    assert acceptance >= 1 - mpq(epsilon) - TOL
    assert actual_tv <= 1 - acceptance + TOL
    assert actual_tv <= mpq(epsilon) + TOL

    return {
        "model": name,
        "n": n,
        "r": r,
        "positive_profiles": checked_profiles,
        "bell_value_exact": str(W),
        "normalizer_exact": str(W / D),
        "activity_sum": number(mpq(A)),
        "epsilon": number(mpq(epsilon)),
        "acceptance": number(acceptance),
        "total_variation": number(max(mp.mpf(0), actual_tv)),
        "exact_bell_vs_profiles": True,
        "exact_defect_identity_profilewise": True,
        "coefficient_and_tv_inequalities": True,
    }


def saddle(
    n: int, k: int, weights: Sequence[Fraction]
) -> tuple[mp.mpf, mp.mpf, list[mp.mpf]]:
    """Solve z F'(z)/F(z)=n/k by monotone bisection."""
    support = [j for j in range(1, len(weights)) if weights[j] > 0]
    target = mp.mpf(n) / k
    if not min(support) < target < max(support):
        raise ValueError("The target mean must be inside the support hull.")

    # This deterministic boundary model has an exact elementary saddle.
    # Keeping its integer means exact also avoids a harmless floor-roundoff
    # artifact in the sharp fractional-part bound.
    if support == [1, 2]:
        r = n - k
        t, s = mp.mpf(n - 2 * r), mp.mpf(r)
        z = 2 * mpq(weights[1]) * s / (mpq(weights[2]) * t)
        y = t / (mpq(weights[1]) * z)
        return z, y, [mp.mpf(0), t, s]

    coeff = [
        mpq(get_weight(weights, j)) / math.factorial(j)
        for j in range(len(weights))
    ]

    def values(z):
        terms = [coeff[j] * z**j for j in range(len(coeff))]
        F = sum(terms, mp.mpf(0))
        mean = sum((j * terms[j] for j in range(len(terms))), mp.mpf(0)) / F
        return F, mean, terms

    lo, hi = mp.mpf(0), mp.mpf(1)
    while values(hi)[1] < target:
        hi *= 2
    for _ in range(280):
        mid = (lo + hi) / 2
        if values(mid)[1] < target:
            lo = mid
        else:
            hi = mid
    z = (lo + hi) / 2
    F, mean, terms = values(z)
    y = k / F
    means = [y * term for term in terms]
    assert abs(mean - target) < mp.mpf("1e-65")
    return z, y, means


def poisson_mass(mean: mp.mpf, index: int) -> mp.mpf:
    if index < 0:
        return mp.mpf(0)
    if index == 0:
        return mp.exp(-mean)
    return mp.exp(-mean) * mean**index / math.factorial(index)


def check_centered_case(
    name: str, weights: Sequence[Fraction], n: int, r: int
) -> dict:
    k = n - r
    z, y, means = saddle(n, k, weights)
    t, s = means[1], means[2]
    types = tuple(j for j in range(3, len(weights)) if weights[j] > 0)
    high_means = [means[j] for j in types]
    VJ = sum(((j - 1) ** 2 * means[j] for j in types), mp.mpf(0))
    VL = sum(((j - 2) ** 2 * means[j] for j in types), mp.mpf(0))
    theta_s, theta_t = s - mp.floor(s), t - mp.floor(t)
    sharp = (VJ + theta_s * (1 - theta_s)) / (2 * s)
    sharp += (VL + theta_t * (1 - theta_t)) / (2 * t)
    coarse = VJ / s + VL / t
    Ms = poisson_mass(s, int(mp.floor(s)))
    Mt = poisson_mass(t, int(mp.floor(t)))
    W = bell_partial(weights, n, k)
    overlap = mp.mpf(0)
    acceptance = mp.mpf(0)
    true_mass = Fraction(0)
    count = 0

    for counts in profile_vectors(r, types):
        J = sum((j - 1) * m for j, m in zip(types, counts))
        L = sum((j - 2) * m for j, m in zip(types, counts))
        K2, K1 = r - J, n - 2 * r + L
        direct = direct_profile_weight(n, r, weights, types, counts)
        if direct == 0:
            continue
        p = direct / W
        q = poisson_product(counts, high_means)
        correction = poisson_mass(s, K2) / Ms * poisson_mass(t, K1) / Mt
        assert -TOL <= correction <= 1 + TOL
        true_mass += p
        overlap += min(mpq(p), q)
        acceptance += q * correction
        count += 1

    assert true_mass == 1
    assert abs(s + sum(((j - 1) * means[j] for j in types), mp.mpf(0)) - r) < TOL
    assert abs(t - sum(((j - 2) * means[j] for j in types), mp.mpf(0)) - (n - 2 * r)) < TOL
    tv = 1 - overlap
    log_prefactor = (
        mp.loggamma(n + 1)
        + k
        - k * mp.log(y)
        - n * mp.log(z)
        + mp.log(Ms)
        + mp.log(Mt)
    )
    reconstructed = mp.exp(log_prefactor) * acceptance
    assert abs(reconstructed / mpq(W) - 1) < TOL
    assert tv <= 1 - acceptance + TOL
    assert 1 - acceptance <= sharp + TOL
    assert sharp <= coarse + TOL
    assert acceptance <= 1 + TOL

    return {
        "model": name,
        "n": n,
        "r": r,
        "positive_profiles": count,
        "saddle_z": number(z),
        "saddle_y": number(y),
        "singleton_mean_t": number(t),
        "doubleton_mean_s": number(s),
        "high_profile_tv": number(max(mp.mpf(0), tv)),
        "rejection_probability": number(max(mp.mpf(0), 1 - acceptance)),
        "sharp_epsilon": number(max(mp.mpf(0), sharp)),
        "coarse_epsilon": number(max(mp.mpf(0), coarse)),
        "normalizer_relative_residual": number(abs(reconstructed / mpq(W) - 1)),
        "mean_equations_checked": True,
        "conditioning_identity_and_bounds": True,
    }


def critical_normalizer(model: str, n: int, r: int) -> mp.mpf:
    """Independent O(r^2) coefficient recurrence; no profile approximation."""
    k = n - r
    if model == "sets":
        f = [1 / mp.factorial(i + 1) for i in range(r + 1)]
    elif model == "permutations":
        f = [mp.mpf(1) / (i + 1) for i in range(r + 1)]
    else:
        raise ValueError(model)
    coefficients = [mp.mpf(1)]
    for d in range(1, r + 1):
        coefficient = sum(
            (
                ((k + 1) * i - d) * f[i] * coefficients[d - i]
                for i in range(1, d + 1)
            ),
            mp.mpf(0),
        ) / d
        coefficients.append(coefficient)
    return (
        coefficients[r]
        * mp.power(2, r)
        * mp.factorial(r)
        * mp.exp(mp.loggamma(n - 2 * r + 1) - mp.loggamma(n - r + 1))
    )


def critical_activity_data(model: str, n: int, r: int) -> dict[str, mp.mpf]:
    u = n - 2 * r + 1
    alphas: dict[int, mp.mpf] = {}
    for j in range(3, r + 2):
        b = (
            mp.power(2, j - 1) / mp.factorial(j)
            if model == "sets"
            else mp.power(2, j - 1) / j
        )
        alphas[j] = b * falling(r, j - 1) / rising(u, j - 2)
    lam, beta = alphas[3], alphas[4]
    B = sum((alphas[j] for j in range(4, r + 2)), mp.mpf(0))
    T1 = sum(((j - 1) * alphas[j] for j in range(4, r + 2)), mp.mpf(0))
    T2 = sum(((j - 2) * alphas[j] for j in range(4, r + 2)), mp.mpf(0))
    R0 = (2 * lam**4 + 8 * lam**3 + 3 * lam**2) / (r * (r - 1))
    R0 += lam**2 / (2 * u)
    Rextra = (2 * lam * T1 + T1**2 / 2) / r
    Rextra += (lam * T2 + T2**2 / 2) / u
    delta = 2 * lam**2 / r
    # Cancellation-safe positive exp remainder at high precision.
    exp_rem = mp.expm1(B) - B
    bound = (B - beta) + exp_rem + delta * mp.expm1(B) + mp.exp(B) * (R0 + Rextra)
    return {"lambda": lam, "beta": beta, "delta": delta, "bound": bound}


def critical_tables() -> dict:
    rows = []
    limits = {}
    for model in ("sets", "permutations"):
        c = mp.mpf(2) / 3 if model == "sets" else mp.mpf(4) / 3
        d = mp.mpf(1) / 3 if model == "sets" else mp.mpf(2)
        H1 = c + 2 * c * c - 2 * c - d
        limits[model] = {
            "square_subsequence": number(mp.exp(-c) * H1),
            "half_lattice_subsequence": number(mp.exp(-c) * (H1 + c)),
        }
        for r in (10, 20, 40, 80, 160):
            for family, n in (("squares", r * r), ("half_lattice", r * r + r)):
                Z = critical_normalizer(model, n, r)
                P0 = 1 / Z
                data = critical_activity_data(model, n, r)
                approx = 1 + data["beta"] - data["delta"]
                error = abs(Z * mp.exp(-data["lambda"]) - approx)
                assert error <= data["bound"] + TOL
                tau = mp.mpf(r * r) / n
                H = c * tau + (2 * c * c - 2 * c - d) * tau * tau
                scale_approx = mp.exp(-c * tau) * (1 + H / r)
                rows.append(
                    {
                        "model": model,
                        "family": family,
                        "r": r,
                        "n": n,
                        "pair_only_probability": number(P0),
                        "scaled_difference_from_fixed_limit": number(r * (P0 - mp.exp(-c))),
                        "finite_lambda": number(data["lambda"]),
                        "four_block_activity": number(data["beta"]),
                        "second_correction_error": number(error),
                        "explicit_second_correction_error_bound": number(data["bound"]),
                        "moving_scale_error_times_r_squared": number(r * r * (P0 - scale_approx)),
                        "finite_error_bound_checked": True,
                    }
                )
    return {"limits": limits, "rows": rows}


def run() -> dict:
    """Run a targeted, reproducible suite and return JSON-serializable results."""
    exact_rows = []
    cases = ((4, 2), (6, 2), (8, 3), (10, 4), (12, 5), (18, 5))
    rational_poly = tuple(
        Fraction(x) for x in (0, Fraction(3, 2), Fraction(5, 3), Fraction(7, 4), Fraction(11, 5))
    )
    for name in ("sets", "permutations", "rational_polynomial"):
        for n, r in cases:
            if name == "sets":
                weights = tuple(Fraction(0 if j == 0 else 1) for j in range(n + 1))
            elif name == "permutations":
                weights = (Fraction(0),) + tuple(Fraction(math.factorial(j - 1)) for j in range(1, n + 1))
            else:
                weights = rational_poly
            exact_rows.append(check_exact_case(name, weights, n, r))

    centered_specs = [
        ("sets_degree_4", tuple(map(Fraction, (0, 1, 1, 1, 1))), 12, 2),
        ("sets_degree_4", tuple(map(Fraction, (0, 1, 1, 1, 1))), 12, 5),
        ("rational_degree_4", rational_poly, 20, 4),
        ("rational_degree_4", rational_poly, 24, 8),
        ("no_triples", tuple(map(Fraction, (0, 1, 2, 0, 3))), 18, 4),
        ("singles_and_pairs", tuple(map(Fraction, (0, 2, 3))), 10, 3),
    ]
    centered_rows = [
        check_centered_case(name, weights, n, r)
        for name, weights, n, r in centered_specs
    ]
    critical = critical_tables()
    return {
        "status": "all targeted checks passed",
        "methodological_note": (
            "Bell and profile identities use exact rational arithmetic. Exponentials, "
            "saddle solutions, total-variation sums and asymptotic tables use 80-digit "
            "mpmath arithmetic. These computations support, but do not replace, "
            "the paper's proofs; they are not interval-certified."
        ),
        "precision_decimal_digits": mp.mp.dps,
        "summary": {
            "exact_bell_cases": len(exact_rows),
            "exact_positive_profiles": sum(row["positive_profiles"] for row in exact_rows),
            "centered_finite_cases": len(centered_rows),
            "centered_positive_profiles": sum(row["positive_profiles"] for row in centered_rows),
            "critical_table_rows": len(critical["rows"]),
            "finite_second_correction_bounds_checked": len(critical["rows"]),
        },
        "exact_activity_checks": exact_rows,
        "centered_conditioning_checks": centered_rows,
        "critical_lattice_checks": critical,
    }


def make_figure(results: dict, output: Path) -> None:
    """Optional publication-size plot; matplotlib is only needed here."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update(
        {
            "font.family": "serif",
            "font.size": 10,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "savefig.bbox": "tight",
            "pdf.fonttype": 42,
        }
    )
    fig, axes = plt.subplots(1, 2, figsize=(8.2, 3.25), sharex=True)
    colors = {"squares": "#176B76", "half_lattice": "#AD5537"}
    labels = {"squares": r"$n=r^2$", "half_lattice": r"$n=r^2+r$"}
    limit_keys = {"squares": "square_subsequence", "half_lattice": "half_lattice_subsequence"}
    critical = results["critical_lattice_checks"]
    for ax, model, title in zip(
        axes, ("sets", "permutations"), ("Set partitions", "Permutations")
    ):
        for family in ("squares", "half_lattice"):
            rows = [
                row
                for row in critical["rows"]
                if row["model"] == model and row["family"] == family
            ]
            x = [1 / row["r"] for row in rows]
            y = [float(row["scaled_difference_from_fixed_limit"]) for row in rows]
            limit = float(critical["limits"][model][limit_keys[family]])
            ax.plot(x, y, "o-", color=colors[family], label=labels[family], markersize=4)
            ax.axhline(limit, color=colors[family], ls="--", lw=1, alpha=0.8)
            ax.plot([0], [limit], marker="s", color=colors[family], markersize=4)
        ax.set_title(title)
        ax.set_xlabel(r"$1/r$")
        ax.grid(alpha=0.18, linewidth=0.6)
        ax.set_xlim(-0.004, 0.104)
        ax.legend(frameon=False, fontsize=9)
    axes[0].set_ylabel(r"$r\,[P_0-e^{-c}]$")
    fig.tight_layout()
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("partition_checks.json"))
    parser.add_argument("--figure", type=Path)
    args = parser.parse_args()
    results = run()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    if args.figure is not None:
        make_figure(results, args.figure)
    print(json.dumps({"status": results["status"], **results["summary"]}, indent=2))


if __name__ == "__main__":
    main()

