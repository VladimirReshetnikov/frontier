#!/usr/bin/env python3
"""Reproduce the conductor 7297 example, the shift calculation, and its figure.

Run with Python 3.10+, NumPy, and Matplotlib:
    python verify.py
Writes example.json and staircase.pdf beside this file.
"""
from fractions import Fraction as F
from math import isqrt, log, sqrt
from pathlib import Path
import json

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
P, R, Q = 5, 7, 7297


def prime(n):
    return n >= 2 and all(n % j for j in range(2, isqrt(n) + 1))


def char_table():
    primes = [j for j in range(2, P * P + 1) if prime(j)]
    assert prime(Q) and Q % 8 == 1
    # The exponents modulo four define chi(5^k) = i^k.
    discrete_logs = {}
    residue = 1
    for k in range(Q - 1):
        assert residue not in discrete_logs
        discrete_logs[residue] = k
        residue = (residue * 5) % Q
    assert residue == 1 and len(discrete_logs) == Q - 1
    assert discrete_logs[Q - 1] % 4 == 0
    rows = []
    for ell in primes:
        power = discrete_logs[ell]
        legendre = pow(ell, (Q - 1) // 2, Q)
        assert legendre == (Q - 1 if ell in (P, R) else 1)
        rows.append(dict(prime=ell, discrete_log=power, quartic_exponent=power % 4))
    active_powers = []
    for ell in primes:
        n = ell
        while n <= P * P:
            if discrete_logs[n] % 2:
                active_powers.append(n)
            n *= ell
    assert sorted(active_powers) == [P, R]
    for q in range(P * P + 1, Q):
        if q % 8 == 1 and prime(q):
            assert any((pow(ell, (q - 1) // 2, q) == q - 1) !=
                       (ell in (P, R)) for ell in primes)
    return rows


def characteristic(k, z, u, v):
    """Characteristic polynomial of B*B, evaluated via its continuant."""
    if k == 0:
        return 1
    old, current = 1, z - u * u
    for _ in range(2, k + 1):
        old, current = current, (z - u*u - v*v)*current - (u*v)**2*old
    return current


def det(matrix):
    """Exact Gaussian elimination on rational matrices."""
    m = [list(map(F, row)) for row in matrix]
    product = F(1)
    for j in range(len(m)):
        pivot = next((i for i in range(j, len(m)) if m[i][j]), None)
        if pivot is None:
            return F(0)
        if pivot != j:
            m[j], m[pivot] = m[pivot], m[j]
            product = -product
        pivot_value = m[j][j]
        product *= pivot_value
        for i in range(j + 1, len(m)):
            coefficient = m[i][j] / pivot_value
            for b in range(j + 1, len(m)):
                m[i][b] -= coefficient * m[j][b]
    return product


def check_continuants():
    for k in range(1, 10):
        for u, v in ((3, 5), (2, -1)):
            # Start from the bidiagonal matrix itself, not the recurrence.
            b = [[u*(i == j) + v*(i == j+1) for j in range(k)] for i in range(k)]
            gram = [[sum(b[m][i]*b[m][j] for m in range(k))
                     for j in range(k)] for i in range(k)]
            for z in range(k + 1):
                assert det([[z*(i == j) - gram[i][j] for j in range(k)]
                            for i in range(k)]) == characteristic(k, z, u, v)


def check_uniform_cells():
    # Exact cell model of intervals [0,L) on a rational log mesh. Construct
    # the undirected graph induced by BOTH shifts on the full mesh and count
    # its components directly. Isolated cells have spectral value zero.
    cases = 0
    for a in range(2, 16):
        for h in range(1, a):
            for length in range(1, 2*a + 1):
                adjacent = [set() for _ in range(length)]
                for i in range(length):
                    for shift in (a, a+h):
                        j = i+shift
                        if j < length:
                            adjacent[i].add(j)
                            adjacent[j].add(i)
                seen = set()
                sizes = []
                for i in range(length):
                    if i in seen:
                        continue
                    remaining = [i]
                    size = 0
                    while remaining:
                        x = remaining.pop()
                        if x not in seen:
                            seen.add(x)
                            size += 1
                            remaining.extend(adjacent[x] - seen)
                    if size > 1:
                        sizes.append(size)
                d = max(length-a, 0)
                predicted = sorted(2*((d-1-j)//h+1) for j in range(min(h,d)))
                assert sorted(sizes) == predicted
                cases += 1
    return cases


def sigma(k, u, v):
    if not k:
        return 0.
    b = u * np.eye(k) + v * np.eye(k, k, -1)
    sv = float(np.linalg.svd(b, compute_uv=False)[0])
    # The actual character differences have opposite signs at 5 and 7.
    signed = 1j*(u*np.eye(k) - v*np.eye(k, k, -1))
    full = np.block([[np.zeros((k,k)), signed.conj().T],
                     [signed, np.zeros((k,k))]])
    assert abs(float(np.linalg.eigvalsh(full)[-1]) - sv) < 2e-12
    return sv


def profile():
    u, v = 2*log(P)/sqrt(P), 2*log(R)/sqrt(R)
    ratio = F(R, P)
    rows = []
    lower, k = F(1), 0
    while lower < P*P:
        upper = F(P) if k == 0 else min(F(P)*ratio**k, F(P*P))
        rows.append(dict(k=k, lower=str(lower), upper=str(upper),
                         optimal_value=sigma(k, u, v)))
        lower, k = upper, k + 1
    assert [x["upper"] for x in rows] == ["5","7","49/5","343/25","2401/125","25"]
    assert all(b["optimal_value"] > a["optimal_value"] for a,b in zip(rows,rows[1:]))
    return rows


def check_smooth_packets(rows, prime_rows):
    """Integrate the original prime-side correlations of explicit extremizers."""
    # Rational comparisons select the correct side, including at endpoints.
    a, h = log(P), log(R / P)
    k_by_x = lambda x: next(row["k"] for row in rows
                             if F(row["lower"]) < x <= F(row["upper"]))
    u, v = 2*log(P)/sqrt(P), 2*log(R)/sqrt(R)
    c, d = -1j*u, 1j*v
    nodes, weights = np.polynomial.legendre.leggauss(104)
    cutoffs = [F(6), F(7), F(8), F(49,5), F(11), F(343,25), F(16),
               F(2401,125), F(22), F(25)]
    cases = 0
    for cutoff in cutoffs:
        k = k_by_x(cutoff)
        w = log(float(cutoff)) - a - (k-1)*h
        # A bump strictly inside the longest chain's interval of seeds.
        center, radius = w/2, w/4
        starts = np.r_[h*np.arange(k), a+h*np.arange(k)]
        matrix = np.conj(c)*np.eye(k) + np.conj(d)*np.eye(k,k,-1)
        left, values, right_star = np.linalg.svd(matrix)
        right = right_star.conj().T
        for sign in (-1,1):
            coefficients = np.r_[right[:,0], sign*left[:,0]]
            def packet(t):
                ts = (t[:,None]-starts-center)/radius
                bump = np.zeros_like(ts)
                mask = abs(ts) < 1
                bump[mask] = np.exp(-1/(1-ts[mask]**2))
                return bump @ coefficients
            t = (starts[:,None] + center + radius*nodes).ravel()
            integration_weights = np.tile(radius*weights, len(starts))
            base_values = packet(t)
            def correlation(shift):
                return np.dot(integration_weights, np.conj(base_values)*packet(t+shift))
            norm_sq = correlation(0).real
            total = 0.
            for row in prime_rows:
                ell, power_character = row["prime"], 1+0j
                ell_character = 1j**row["quartic_exponent"]
                n = ell
                while n < cutoff:
                    power_character *= ell_character
                    coeff = (power_character-power_character.conjugate())*log(ell)/sqrt(n)
                    total -= 2*(coeff*correlation(log(n))).real
                    n *= ell
            assert abs(total/norm_sq - sign*values[0]) < 1e-10
            cases += 1
    return cases


def plot(rows):
    fig, ax = plt.subplots(figsize=(7, 3.0), constrained_layout=True)
    for row in rows:
        x0, x1 = (float(F(row[c])) for c in ("lower", "upper"))
        y = row["optimal_value"]
        ax.plot([x0, x1], [y, y], color="#183c63", linewidth=2)
        ax.plot(x0,y,"o",ms=5,mec="#183c63",mfc="white",zorder=5)
        ax.plot(x1,y,"o",ms=5,mec="#183c63",mfc="#183c63",zorder=5)
    ax.set(xlabel=r"$x=e^L$", ylabel="Optimal discrepancy", xlim=(0.5,25.55),
           ylim=(-0.14,3.05), xticks=[1,5,7,9.8,13.72,19.208,25],
           xticklabels=["1","5","7","9.8","13.72","19.208","25"])
    ax.spines[["top","right"]].set_visible(False)
    ax.grid(axis="y",alpha=0.23)
    fig.savefig(HERE/"staircase.pdf", metadata={"Title":"Quartic character discrepancy at conductor 7297"})
    plt.close(fig)


if __name__ == "__main__":
    table = char_table()
    check_continuants()
    cases = check_uniform_cells()
    rows = profile()
    packets = check_smooth_packets(rows, table)
    data = dict(conductor=Q, generator=P, characters="chi(5^k)=i^k and its conjugate",
                primes=table, active_prime_powers=[P,R],
                endpoint_rule="Each row excludes its lower endpoint and includes its upper endpoint.",
                intervals=rows, exact_grid_cases=cases, smooth_packet_checks=packets)
    (HERE/"example.json").write_text(json.dumps(data, indent=2)+"\n")
    plot(rows)
    print(json.dumps(data, indent=2))
