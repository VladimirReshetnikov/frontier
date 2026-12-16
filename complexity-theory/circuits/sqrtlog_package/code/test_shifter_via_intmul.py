#!/usr/bin/env python3
"""
Proof of Theorem 4.2(a): the cyclic shifter obtained from an integer
multiplier,  y = (x * 2^(k mod n)) folded modulo 2^n - 1  (the two halves of the
product never overlap, so folding is a bitwise XOR).  Both multiplier routes
of Theorem 3.3 are exercised at gate level.
"""
import random
from circuits import Circuit, decoder, exhaustive_words, words_from_vectors, read_vectors
from intmul import multiply_into


def build(n, route):
    lam = max(1, (n - 1).bit_length())
    c = Circuit()
    x = c.new_inputs(n)
    k = c.new_inputs(lam)
    e = decoder(c, k)
    ebar = [e[j] if j + n >= len(e) else c.XOR(e[j], e[j + n]) for j in range(n)]   # the integer 2^(k mod n)
    with c.category("multiplier"):
        z, info = multiply_into(c, x, ebar, route)
    y = [c.XOR(z[j], z[j + n]) for j in range(n)]
    return c, y, lam


def reference(xv, kv, n):
    s = kv % n
    return ((xv << s) | (xv >> (n - s))) & ((1 << n) - 1) if s else xv


def check(n, route, exhaustive):
    c, y, lam = build(n, route)
    nin = n + lam
    if exhaustive:
        words, nvec = exhaustive_words(nin); vectors = range(nvec)
    else:
        rng = random.Random(7 * n)
        vectors = [rng.getrandbits(nin) for _ in range(512)]
        words, nvec = words_from_vectors(vectors, nin)
    got = read_vectors(c.evaluate(words, nvec), y, nvec)
    for t, v in enumerate(vectors):
        assert got[t] == reference(v & ((1 << n) - 1), v >> n, n), (n, route, v)
    cats = c.size_by_category()
    assert cats.get("overhead", 0) <= 7 * n
    return nvec, cats


if __name__ == "__main__":
    print(f"{'n':>4} {'route':>8} {'tests':>7} {'mode':>10} {'overhead gates':>14} {'7n':>5} {'multiplier gates':>16}")
    for route in ("fourier", "conv"):
        for n, ex in [(2, True), (3, True), (4, True), (5, True), (6, True), (7, True), (8, True), (9, True),
                      (16, False), (24, False)]:
            nvec, cats = check(n, route, ex)
            print(f"{n:>4} {route:>8} {nvec:>7} {'exhaustive' if ex else 'random':>10} "
                  f"{cats.get('overhead', 0):>14} {7*n:>5} {cats.get('multiplier', 0) + cats.get('standin', 0):>16}")
    print("ALL SHIFTER-VIA-MULTIPLICATION CHECKS PASSED")
