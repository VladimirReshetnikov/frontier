#!/usr/bin/env python3
"""Exhaustive checks for tensor measurement identities, using exact arithmetic.

This validates finite instances of algebraic identities. It does not establish
the asymptotic counting theorem or certify global research priority.
"""
from collections import Counter
from fractions import Fraction
from itertools import product
import hashlib
import json
from pathlib import Path


def add(a, b, q):
    return a ^ b if q == 4 else (a + b) % q


def mul(a, b, q):
    if q != 4:
        return a * b % q
    # F_4 = F_2[t]/(t^2+t+1), represented by bits.
    z = 0
    while b:
        if b & 1:
            z ^= a
        b >>= 1
        a <<= 1
        if a & 4:
            a ^= 7
    return z


def vectors(q, n):
    return tuple(product(range(q), repeat=n))


def evaluate(coeffs, idx, xs, q):
    value = 0
    for c, indices in zip(coeffs, idx):
        term = c
        for x, i in zip(xs, indices):
            term = mul(term, x[i], q)
        value = add(value, term, q)
    return value


def check_model(q, dims):
    idx = tuple(product(*(range(n) for n in dims)))
    all_vectors = tuple(vectors(q, n) for n in dims)
    probes = tuple(product(*all_vectors))
    prefixes = tuple(product(*all_vectors[:-1]))
    last_basis = tuple(tuple(int(i == j) for i in range(dims[-1]))
                       for j in range(dims[-1]))
    histogram = Counter()
    max_bias = Fraction(0)
    nonzero = 0
    for coeffs in product(range(q), repeat=len(idx)):
        counts = Counter(evaluate(coeffs, idx, xs, q) for xs in probes)
        zero_contractions = sum(
            all(evaluate(coeffs, idx, xs + (e,), q) == 0 for e in last_basis)
            for xs in prefixes
        )
        bias = Fraction(zero_contractions, len(prefixes))
        for a in range(q):
            predicted = (1 - bias) / q + (bias if a == 0 else 0)
            assert Fraction(counts[a], len(probes)) == predicted
        if any(coeffs):
            nonzero += 1
            histogram[str(bias)] += 1
            max_bias = max(max_bias, bias)
    bound = 1 - Fraction(q - 1, q) ** (len(dims) - 1)
    assert max_bias == bound
    # The tensor x_{1,0} ... x_{d,0} attains the maximal bias exactly.
    pure = tuple(int(indices == (0,) * len(dims)) for indices in idx)
    pure_counts = Counter(evaluate(pure, idx, xs, q) for xs in probes)
    pure_zero_probability = Fraction(pure_counts[0], len(probes))
    assert pure_zero_probability == 1 - Fraction(q - 1, q) ** len(dims)
    return {
        "field_size": q,
        "dimensions": dims,
        "tensor_dimension": len(idx),
        "tensors_checked": q ** len(idx),
        "probes_per_tensor": len(probes),
        "nonzero_tensors": nonzero,
        "exact_nonzero_bias_histogram": dict(sorted(histogram.items())),
        "maximum_bias": str(max_bias),
        "pure_tensor_zero_probability": str(pure_zero_probability),
    }


def check_bhattacharyya_binary():
    # p=1/5 has sqrt(p(1-p))=2/5, so all overlap values are rational.
    nu = [Fraction(4, 5), Fraction(1, 5)]
    overlap = [Fraction(1), Fraction(4, 5)]
    bnu = sum(overlap) / 2
    assert bnu == Fraction(9, 10)
    checked = []
    for b in (Fraction(0), Fraction(1, 4), Fraction(1, 2), Fraction(3, 4), Fraction(1)):
        mu = [b + (1 - b) / 2, (1 - b) / 2]
        direct = sum(m * a for m, a in zip(mu, overlap))
        assert direct == b + (1 - b) * bnu
        checked.append({"bias": str(b), "overlap": str(direct)})
    return checked


def exact_scalar_ml_experiment(N=3):
    # A 1x1x1 tensor over F2: its coefficient is one unknown bit.
    # Each product probe is one with probability 1/8 and zero otherwise.
    # Enumerate designs, noise, and ML ties exactly.
    p = Fraction(1, 5)
    design_probability = {0: Fraction(7, 8), 1: Fraction(1, 8)}
    mean_error = Fraction(0)
    for a in product((0, 1), repeat=N):
        pa = Fraction(1)
        for x in a:
            pa *= design_probability[x]
        errors = []
        for true in (0, 1):
            error = Fraction(0)
            for z in product((0, 1), repeat=N):
                pz = p ** sum(z) * (1-p) ** (N-sum(z))
                y = tuple((x * true) ^ e for x, e in zip(a, z))
                scores = []
                for candidate in (0, 1):
                    residual = tuple(v ^ (x * candidate) for v, x in zip(y, a))
                    scores.append(p ** sum(residual) * (1-p) ** (N-sum(residual)))
                best = max(scores)
                winners = [i for i,s in enumerate(scores) if s == best]
                success = Fraction(int(true in winners),len(winners))
                error += pz * (1-success)
            errors.append(error)
        assert errors[0] == errors[1]
        mean_error += pa * errors[0]
    b = Fraction(3,4)
    pairwise_bound = (b + (1-b)*Fraction(9,10)) ** N
    assert mean_error <= pairwise_bound
    return {"N":N,"messages":2,"designs_enumerated":2**N,
            "noise_words_per_message_design":2**N,
            "exact_average_ml_error":str(mean_error),
            "exact_pairwise_overlap_bound":str(pairwise_bound),
            "uniform_message_error_verified":True}


def main():
    data = {
        "status":"PASS",
        "models":[check_model(2,(2,2,2)),check_model(3,(1,2,2)),check_model(4,(1,2,1))],
        "rational_bhattacharyya_checks":check_bhattacharyya_binary(),
        "tiny_ml_experiment":exact_scalar_ml_experiment(),
        "limits":"Finite checks, not an asymptotic proof. F4 uses t^2+t+1."
    }
    destination = Path(__file__).with_name("tensor_exact_validation.json")
    destination.write_text(json.dumps(data, indent=2)+"\n")
    print(json.dumps(data, indent=2))


if __name__ == "__main__":
    main()
