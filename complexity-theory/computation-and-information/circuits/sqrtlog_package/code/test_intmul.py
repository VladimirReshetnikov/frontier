#!/usr/bin/env python3
"""Verification of the reductions in the proofs of Theorem 3.3 (integer multiplication)."""
import math, random, time
from circuits import exhaustive_words, words_from_vectors, read_vectors
from intmul import build_multiplier, bertrand_prime, linnik_prime


def barrett_exhaustive():
    """Barrett quotient estimate of Lemma 3.1: qhat in {q-1, q} for all u < p^2."""
    for p in [2, 3, 5, 7, 11, 13, 17, 31, 61, 127, 251, 257, 509, 521]:
        ell = p.bit_length()
        mu = (1 << (2 * ell)) // p
        assert mu < (1 << (ell + 2))
        for u in range(p * p):
            qhat = (u * mu) >> (2 * ell)
            assert qhat in (u // p - 1, u // p) and 0 <= u - qhat * p < 2 * p
    print("Barrett estimate verified exhaustively for 14 primes (all u < p^2)")


def parameter_table():
    print("parameter table for eight values of n (b = ceil(log2 n), N = ceil(n/b), q = 2^a >= 4n^3);")
    print("the inequalities themselves are checked systematically by check_inequalities.py")
    print(f"{'n':>9} {'b':>3} {'N':>7} {'Bertrand prime':>22} {'bits':>4} {'Linnik prime p=1 mod q':>24} {'bits':>4} {'p/q':>5} {'bits/log2 n':>11}")
    for e in (3, 4, 6, 8, 10, 12, 16, 20):
        n = 1 << e
        b = (n - 1).bit_length(); N = -(-n // b)
        pb = bertrand_prime(n); pl, q = linnik_prime(n)
        assert N * (2 ** b - 1) ** 2 < pb and N * (2 ** b - 1) ** 2 < pl
        assert 4 * n ** 3 <= 2 ** (3 * b + 2) <= 2 ** (5 * b)
        print(f"{n:>9} {b:>3} {N:>7} {pb:>22} {pb.bit_length():>4} {pl:>24} {pl.bit_length():>4} {pl//q:>5} "
              f"{pl.bit_length()/math.log2(n):>11.3f}")


def check(n, route, exhaustive, nrand=1024, depth=0):
    c, x, y, out, info = build_multiplier(n, route, depth)
    if exhaustive:
        words, nvec = exhaustive_words(2 * n)
        vectors = range(nvec)
    else:
        rng = random.Random(n)
        edge = [0, 1, (1 << n) - 1, 1 << (n - 1)]
        vectors = [a | (bb << n) for a in edge for bb in edge]
        vectors += [rng.getrandbits(2 * n) for _ in range(nrand - len(vectors))]
        words, nvec = words_from_vectors(vectors, 2 * n)
    val = c.evaluate(words, nvec)
    got = read_vectors(val, out, nvec)
    m = (1 << n) - 1
    for t, v in enumerate(vectors):
        assert got[t] == (v & m) * (v >> n), (n, route, v)
    return nvec, info, c.size_by_category()


def main():
    t0 = time.time()
    barrett_exhaustive()
    parameter_table()
    for route, sizes in (("fourier", [(2, True), (3, True), (4, True), (5, True), (6, True), (7, True), (8, True),
                                      (12, False), (16, False), (24, False), (32, False)]),
                         ("conv", [(2, True), (3, True), (4, True), (5, True), (6, True), (7, True), (8, True),
                                   (12, False), (16, False), (24, False), (32, False), (48, False), (64, False)])):
        print()
        print(f"gate-level multiplier, route '{route}'")
        print(f"{'n':>4} {'tests':>7} {'mode':>10} {'b':>2} {'N':>3} {'Np':>3} {'p':>9} {'ell':>3} "
              f"{'F_p ops (lin/mul/cmul/add)':>27} {'assembly gates':>14} {'<= 40n':>7} {'stand-in gates':>14}")
        for n, ex in sizes:
            nvec, info, cats = check(n, route, ex)
            ov = cats.get("overhead", 0)
            assert ov <= 40 * n
            f = info["fp_ops"]
            ops = f"{f['lin']}/{f['mul']}/{f['cmul']}/{f['add']}"
            print(f"{n:>4} {nvec:>7} {'exhaustive' if ex else 'random':>10} {info['b']:>2} {info['N']:>3} "
                  f"{str(info['Np'] or '-'):>3} {info['p']:>9} {info['ell']:>3} {ops:>27} {ov:>14} {40*n:>7} "
                  f"{cats.get('standin', 0):>14}")
    print()
    print("two-level bootstrap built explicitly (outer route as stated; every integer product inside an")
    print("F_p-multiplication is again the multiplier of Theorem 3.3, convolution route, schoolbook at the bottom)")
    print(f"{'n':>4} {'outer route':>11} {'tests':>7} {'mode':>10} {'total gates':>12}")
    for route, sizes in (("conv", [(2, True), (3, True), (4, True), (5, True), (6, True), (8, False)]),
                         ("fourier", [(2, True), (3, True), (4, True)])):
        for n, ex in sizes:
            nvec, info, cats = check(n, route, ex, nrand=256, depth=1)
            print(f"{n:>4} {route:>11} {nvec:>7} {'exhaustive' if ex else 'random':>10} {sum(cats.values()):>12}")
    print(f"ALL INTEGER MULTIPLICATION CHECKS PASSED  ({time.time()-t0:.0f} s)")


if __name__ == "__main__":
    main()
