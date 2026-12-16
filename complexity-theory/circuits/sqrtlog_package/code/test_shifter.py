#!/usr/bin/env python3
"""Exhaustive and randomized verification of the shifter of Theorem 4.2(b)."""
import random, sys
from circuits import exhaustive_words, words_from_vectors, read_vectors
from shifter import build_shifter


def reference(xv, kv, n):
    s = kv % n
    return ((xv << s) | (xv >> (n - s))) & ((1 << n) - 1) if s else xv


def check(n, multiplier, exhaustive):
    c, x, k, y, lam = build_shifter(n, multiplier)
    nin = n + lam
    if exhaustive:
        words, nvec = exhaustive_words(nin)
        vectors = range(nvec)
    else:
        rng = random.Random(1000 * n + len(multiplier))
        vectors = [rng.getrandbits(nin) for _ in range(4096)]
        words, nvec = words_from_vectors(vectors, nin)
    val = c.evaluate(words, nvec)
    got = read_vectors(val, y, nvec)
    for t, v in enumerate(vectors):
        xv, kv = v & ((1 << n) - 1), v >> n
        assert got[t] == reference(xv, kv, n), (n, multiplier, xv, kv)
    cats = c.size_by_category()
    ov = cats.get("overhead", 0)
    assert ov <= 6 * n + lam, (n, ov)             # overhead bound claimed in the proof
    return nvec, ov, cats.get("standin_mult", 0), lam


def main():
    print("cyclic shifter  (x,k) -> x * t^(k mod n)  in F_2[t]/(t^n-1)")
    print(f"{'n':>4} {'mult':>10} {'tests':>9} {'mode':>10} {'overhead gates':>15} {'6n+lam':>7} {'stand-in gates':>15}")
    for n in list(range(2, 13)):
        for mult in ("schoolbook", "karatsuba"):
            nvec, ov, st, lam = check(n, mult, exhaustive=True)
            print(f"{n:>4} {mult:>10} {nvec:>9} {'exhaustive':>10} {ov:>15} {6*n+lam:>7} {st:>15}")
    for n in (16, 17, 31, 32, 33, 64, 100, 127, 128, 200, 256):
        for mult in ("schoolbook", "karatsuba"):
            nvec, ov, st, lam = check(n, mult, exhaustive=False)
            print(f"{n:>4} {mult:>10} {nvec:>9} {'random':>10} {ov:>15} {6*n+lam:>7} {st:>15}")
    print("ALL SHIFTER CHECKS PASSED")


if __name__ == "__main__":
    main()
