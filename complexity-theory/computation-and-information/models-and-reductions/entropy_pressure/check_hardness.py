#!/usr/bin/env python3
"""Check the entropy-rate counting reduction on one six-variable 3-CNF.

Run with Python 3.11 or later. Only the standard library is needed.
The block law and all HMM cylinder checks use exact rational arithmetic.
The rate oracle is simulated by high-precision Decimal arithmetic in nats.
The decoder receives an integer representing the rate times 2**RATE_BITS.
Enumeration is used only for the test instance, the oracle and verification.
"""

from collections import Counter
from decimal import Decimal, ROUND_FLOOR, localcontext
from fractions import Fraction as F
from functools import lru_cache
from itertools import product


N = 6
# Literals are signed, one-based variable indices. Positive means unnegated.
CLAUSES = ((1, -2, 3), (1, -2, -4), (1, -2, 5),
           (1, -2, -6), (3, -4, 5), (1, 3, 5))
M = len(CLAUSES)
T = F(1, 2**32)
RATE_BITS = 256
ORDERS = (F(1), F(1, 2), F(3, 2))


def dec(x):
    return Decimal(x.numerator) / Decimal(x.denominator)


def violations(word):
    return sum(not any(word[abs(lit) - 1] == (lit > 0) for lit in clause)
               for clause in CLAUSES)


def normalizer(n, m, t):
    # Every clause with three distinct variables is violated on 2**(n-3) words.
    return 2**n + m * t * 2**(n - 3)


def check_hmm(block, length):
    """Compare all words up to length with a uniform phase of iid blocks."""
    # Component zero is uniform. The others force their clause to be false.
    forced = [{}] + [{abs(lit) - 1: int(lit < 0) for lit in clause}
                     for clause in CLAUSES]
    z = normalizer(N, M, T)
    weights = [2**N / z] + [T * 2**(N - 3) / z] * M
    states = list(product(range(M + 1), range(N)))
    initial = {(j, i): weights[j] / N for j, i in states}
    assert sum(initial.values()) == 1
    edges = {}
    for j, i in states:
        next_states = ([((j, i + 1), F(1))] if i + 1 < N else
                       [((k, 0), w) for k, w in enumerate(weights)])
        for bit in (0, 1):
            emit = F(bit == forced[j][i]) if i in forced[j] else F(1, 2)
            edges[j, i, bit] = [(s, emit * p) for s, p in next_states if emit]

    def step(dist, bit):
        nxt = Counter()
        for (j, i), prob in dist.items():
            for state, weight in edges[j, i, bit]:
                nxt[state] += prob * weight
        return nxt

    assert step(initial, 0) + step(initial, 1) == initial

    @lru_cache(None)
    def segment(start, bits):
        return sum(p for word, p in block.items()
                   if word[start:start + len(bits)] == bits)

    def direct(bits, start):
        prob = F(1)
        while bits:
            take = min(N - start, len(bits))
            prob *= segment(start, bits[:take])
            bits, start = bits[take:], 0
        return prob

    def visit(bits, dist):
        expected = sum(direct(bits, i) for i in range(N)) / N
        assert sum(dist.values()) == expected, bits
        if len(bits) < length:
            for bit in (0, 1):
                visit(bits + (bit,), step(dist, bit))

    visit((), initial)
    print(f"Verified stationarity for {len(states)} states and "
          f"{2**(length + 1) - 2} nonempty binary words through length {length}.")


def simulate_rate_floor(block, order, digits):
    """Evaluate H_order(block)/N and quantize to a dyadic grid."""
    with localcontext() as ctx:
        ctx.prec = digits
        probs = [dec(p) for p in block.values()]
        if order == 1:
            h = -sum(p * p.ln() for p in probs)
        else:
            a = dec(order)
            h = sum((a * p.ln()).exp() for p in probs).ln() / (1 - a)
        return int((h * (2**RATE_BITS) / N).to_integral_value(rounding=ROUND_FLOOR))


def coefficient(order, j):
    # For Shannon use (1+u) log(1+u), otherwise use (1+u)**order.
    if order == 1:
        return F(1) if j == 1 else F((-1)**j, j * (j - 1))
    c = F(1)
    for i in range(j):
        c *= (order - i) / (i + 1)
    return c


def histogram(moments):
    """Evaluate the Lagrange basis at the unknown violation counts by moments."""
    counts = []
    for k in range(len(moments)):
        poly = [F(1)]
        for other in range(len(moments)):
            if k == other:
                continue
            # Multiply by (x - other) / (k - other), constant term first.
            poly = [(a - other * b) / (k - other)
                    for a, b in zip([F(0)] + poly, poly + [F(0)])]
        count = sum(c * v for c, v in zip(poly, moments))
        assert count.denominator == 1 and count >= 0
        counts.append(int(count))
    return counts


def decode(n, m, t, order, rate_numerator):
    """Recover counts from the rate grid point and public parameters alone."""
    z = dec(normalizer(n, m, t))
    h = Decimal(n * rate_numerator) / (2**RATE_BITS)
    if order == 1:
        residual = z * (z.ln() - h)
    else:
        a = dec(order)
        residual = (a * z.ln() + (1 - a) * h).exp() - 2**n
    moments = [2**n]
    worst = Decimal(0)
    for j in range(1, m + 1):
        residual /= dec(t)
        c = dec(coefficient(order, j))
        estimate = residual / c
        moment = round(estimate)
        worst = max(worst, abs(estimate - moment))
        residual -= c * moment
        moments.append(moment)
    return histogram(moments), worst


def main():
    assert all(len({abs(lit) for lit in clause}) == 3 for clause in CLAUSES)
    failures = {word: violations(word) for word in product(range(2), repeat=N)}
    counts = Counter(failures.values())
    truth = [counts[j] for j in range(M + 1)]
    z = normalizer(N, M, T)
    block = {word: (1 + T * k) / z for word, k in failures.items()}
    assert sum(block.values()) == 1
    print(f"Enumerated {2**N} assignments. Counts by number of violations = {truth}")
    check_hmm(block, N + 2)
    for order in ORDERS:
        # Check that an independent precision increase gives the same grid cell.
        lo = simulate_rate_floor(block, order, 160)
        assert lo == simulate_rate_floor(block, order, 240)
        worst = Decimal(0)
        with localcontext() as ctx:
            ctx.prec = 160
            for rate in (lo, lo + 1):
                recovered, error = decode(N, M, T, order, rate)
                assert recovered == truth
                worst = max(error, worst)
        label = "Shannon" if order == 1 else f"Renyi {order}"
        print(f"{label} recovered {recovered[0]} satisfying assignments at both "
              f"{RATE_BITS}-bit grid endpoints. Maximum rounding distance = {worst:.3E}")


if __name__ == "__main__":
    main()
