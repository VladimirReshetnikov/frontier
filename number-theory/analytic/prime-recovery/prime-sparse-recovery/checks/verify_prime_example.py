#!/usr/bin/env python3
"""Exact arithmetic certificate for the small prime-sampling example.

This verifies a finite example, not GRH or the asymptotic sampling theorem.
No third-party packages are required.
"""

from itertools import combinations_with_replacement
import json
from pathlib import Path


def is_prime(n):
    return n >= 2 and all(n % d for d in range(2, int(n**0.5) + 1))


def legendre(p, q):
    v = pow(p % q, (q - 1) // 2, q)
    return 0 if v == 0 else (1 if v == 1 else -1)


def row(p):
    signs = [legendre(p, q) for q in (3, 5, 7, 11)]
    result = []
    for mask in range(16):
        value = 1
        for j in range(4):
            if mask & (1 << j):
                value *= signs[j]
        result.append(value)
    return result


def main():
    primes = [2, 13, 17, 19, 23, 29, 31, 37,
              41, 43, 47, 59, 71, 79, 97, 331]
    assert len(set(primes)) == 16 and all(is_prime(p) for p in primes)
    assert all(1155 % p != 0 for p in primes)
    A = [row(p) for p in primes]
    assert len({tuple(r) for r in A}) == 16
    gram = [[sum(r[i] * r[j] for r in A) for j in range(16)]
            for i in range(16)]
    assert gram == [[16 if i == j else 0 for j in range(16)]
                    for i in range(16)]
    packets = list(combinations_with_replacement(range(16), 2))
    words = [tuple(r[i] + r[j] for r in A) for i, j in packets]
    minimum = 16
    minimum_pairs = 0
    tested = 0
    for i in range(len(words)):
        for j in range(i):
            tested += 1
            distance = sum(a != b for a, b in zip(words[i], words[j]))
            if distance < minimum:
                minimum, minimum_pairs = distance, 1
            elif distance == minimum:
                minimum_pairs += 1
    assert tested == 9180 and minimum == 4
    # Mask 0: principal; 1: chi_3; 2: chi_5; 3: chi_3 chi_5.
    first = tuple(r[0] + r[3] for r in A)
    second = tuple(r[1] + r[2] for r in A)
    different = [p for p, a, b in zip(primes, first, second) if a != b]
    assert different == [2, 17, 23, 47]
    received = list(first)
    for p in different[:2]:
        received[primes.index(p)] = second[primes.index(p)]
    assert sum(a != b for a, b in zip(received, first)) == 2
    assert sum(a != b for a, b in zip(received, second)) == 2
    output = {
        "scope": "Exact finite certificate; not a proof of the asymptotic theorem or GRH",
        "modulus": 1155,
        "local_moduli": [3, 5, 7, 11],
        "primes": primes,
        "matrix": A,
        "gram_matrix": gram,
        "gram_identity": "A^T A = 16 I_16 (exact integers)",
        "dictionary_size": 16,
        "two_factor_packets": len(packets),
        "packet_pairs_checked": tested,
        "minimum_packet_distance": minimum,
        "pairs_attaining_minimum": minimum_pairs,
        "sharp_pair_masks": [[0, 3], [1, 2]],
        "sharp_pair_disagreement_primes": different,
        "two_error_ambiguity_verified": True,
        "guaranteed_error_erasure_patterns": "e + 2 t < 4",
    }
    target = Path(__file__).with_name("prime_example_certificate.json")
    target.write_text(json.dumps(output, indent=2) + "\n")
    print(json.dumps({k: v for k, v in output.items()
                      if k not in ("matrix", "gram_matrix")}, indent=2))


if __name__ == "__main__":
    main()
