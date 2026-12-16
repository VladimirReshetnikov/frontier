#!/usr/bin/env python3
"""Certified finite data for pi used in the paper.

Everything is exact integer/rational arithmetic on a rigorous enclosure
  L / 10^D  <  pi  <  (L + 2) / 10^D
obtained from Machin's formula with integer arithmetic (no floating point).

Outputs (JSON on stdout / file):
  * binary prefix statistics (cross-check of the attached manuscripts),
  * the first partial quotients of pi (certified: they agree for both ends
    of the enclosure), with repetition statistics,
  * greedy expansion of pi-3 in the golden-ratio base, certified by
    interval arithmetic in Z[phi].
"""
import json
import sys
from fractions import Fraction
from math import isqrt


# ---------------------------------------------------------------- pi enclosure
def arctan_inv(x, scale):
    """floor-ish value of scale*arctan(1/x) with explicit error control.

    Returns (lo, hi) integers with lo <= scale*arctan(1/x) <= hi.
    """
    # alternating series: sum (-1)^k / ((2k+1) x^(2k+1))
    total = 0
    term = scale // x          # floor(scale / x^(2k+1)), truncation error < 1
    x2 = x * x
    k = 0
    nterms = 0
    while term:
        t = term // (2 * k + 1)
        total += t if k % 2 == 0 else -t
        term //= x2
        k += 1
        nterms += 1
    # each of the nterms summands is wrong by < 2 (two floors); the omitted
    # tail of the alternating series is < 1 in absolute value (scaled units).
    err = 2 * nterms + 2
    return total - err, total + err


def pi_enclosure(digits):
    """Integers (lo, hi, D) with lo/10^D < pi < hi/10^D, hi - lo small."""
    guard = 12
    D = digits + guard
    scale = 10 ** D
    # Machin: pi = 16 arctan(1/5) - 4 arctan(1/239)
    a_lo, a_hi = arctan_inv(5, scale)
    b_lo, b_hi = arctan_inv(239, scale)
    lo = 16 * a_lo - 4 * b_hi
    hi = 16 * a_hi - 4 * b_lo
    return lo, hi, D


# ---------------------------------------------------------------- words
def longest_repeat(seq):
    """Length and positions of a longest repeated factor (overlaps allowed).

    Simple exact method: binary search on the length with a dictionary of
    tuples (exact comparison, no hashing shortcuts beyond Python's dict).
    Positions are 0-based start indices in seq.
    """
    n = len(seq)

    def find(L):
        seen = {}
        for i in range(n - L + 1):
            key = tuple(seq[i:i + L])
            if key in seen:
                return seen[key], i
            seen[key] = i
        return None

    lo, hi = 0, n - 1
    best = None
    while lo < hi:
        mid = (lo + hi + 1) // 2
        r = find(mid)
        if r:
            lo, best = mid, r
        else:
            hi = mid - 1
    return lo, best


def first_repeat_start(seq, L):
    """Least j such that the length-L factor at j occurred at some i<j."""
    seen = set()
    for i in range(len(seq) - L + 1):
        key = tuple(seq[i:i + L])
        if key in seen:
            return i
        seen.add(key)
    return None


def complexity(seq, L):
    return len({tuple(seq[i:i + L]) for i in range(len(seq) - L + 1)})


# ---------------------------------------------------------------- binary
def binary_stats(lo, hi, D, nbits):
    two = 1 << nbits
    f_lo = (lo * two) // 10 ** D
    f_hi = (hi * two) // 10 ** D
    assert f_lo == f_hi, "enclosure too wide for the requested bits"
    frac = f_lo - 3 * two
    bits = [(frac >> (nbits - 1 - i)) & 1 for i in range(nbits)]
    rows = []
    for N in (512, 2048, 8192, 32768):
        if N > nbits:
            break
        pre = bits[:N]
        ones = sum(pre)
        changes = sum(1 for i in range(N - 1) if pre[i] != pre[i + 1])
        ell, pos = longest_repeat(pre)
        rows.append(dict(N=N, ones=ones, changes=changes, longest_repeat=ell,
                         witness=pos))
    c10 = {}
    for i in range(nbits - 9):
        k = tuple(bits[i:i + 10])
        c10[k] = c10.get(k, 0) + 1
    c12 = {tuple(bits[i:i + 12]) for i in range(nbits - 11)}
    return dict(rows=rows, words10=len(c10), min10=min(c10.values()),
                max10=max(c10.values()), words12=len(c12)), bits


# ---------------------------------------------------------------- CF
def cf_terms(num, den, limit):
    out = []
    while den and len(out) < limit:
        a, r = divmod(num, den)
        out.append(a)
        num, den = den, r
    return out


def certified_cf(lo, hi, D, limit):
    A = cf_terms(lo, 10 ** D, limit)
    B = cf_terms(hi, 10 ** D, limit)
    n = 0
    while n < min(len(A), len(B)) and A[n] == B[n]:
        n += 1
    # the last common term may be affected when one expansion ends; drop 2
    return A[:max(0, n - 2)]


def cf_stats(cf):
    a = cf[1:]                      # a_1, a_2, ...
    N = len(a)
    res = dict(count=N, first=cf[:20], max=max(a), argmax=a.index(max(a)) + 1)
    ell, pos = longest_repeat(a)
    res["longest_repeat"] = ell
    res["longest_repeat_starts_1based"] = [pos[0] + 1, pos[1] + 1]
    res["longest_repeat_word"] = a[pos[0]:pos[0] + ell]
    res["R"] = {L: first_repeat_start(a, L) for L in range(1, 9)}
    res["p_N"] = {L: complexity(a, L) for L in range(1, 7)}
    # prefix squares a_1..a_s = a_{s+1}..a_{2s}
    res["prefix_squares"] = [s for s in range(1, N // 2 + 1)
                             if a[:s] == a[s:2 * s]]
    # best "early repetition" ratio  t/(r+s)  over all (r,s,t)
    best = (0.0, None)
    # for every pair of positions sharing a block of length >= 3 extend
    index = {}
    L0 = 3
    for i in range(N - L0 + 1):
        index.setdefault(tuple(a[i:i + L0]), []).append(i)
    for key, lst in index.items():
        if len(lst) < 2:
            continue
        for x in range(len(lst)):
            for y in range(x + 1, min(len(lst), x + 40)):
                i, j = lst[x], lst[y]
                t = L0
                while j + t < N and a[i + t] == a[j + t]:
                    t += 1
                ratio = t / j           # r=i, s=j-i, r+s=j
                if ratio > best[0]:
                    best = (ratio, (i, j - i, t))
    res["max_t_over_r_plus_s"] = best[0]
    res["argmax_r_s_t"] = best[1]
    # Khinchin-type sanity: frequency of 1,2,3
    res["freq"] = {k: a.count(k) / N for k in (1, 2, 3)}
    return res


# ---------------------------------------------------------------- golden base
class ZPhi:
    """Exact numbers x + y*phi with rational x,y; phi^2 = phi + 1."""
    __slots__ = ("x", "y")

    def __init__(self, x, y=0):
        self.x, self.y = Fraction(x), Fraction(y)

    def mul_phi(self):
        return ZPhi(self.y, self.x + self.y)

    def sub_int(self, k):
        return ZPhi(self.x - k, self.y)


def phi_bounds(prec_bits):
    """Rational lower/upper bounds for phi with error < 2^-prec_bits."""
    s = 1 << (2 * prec_bits)
    r = isqrt(5 * s)                # floor(sqrt(5)*2^prec)
    lo = Fraction((1 << prec_bits) + r, 1 << (prec_bits + 1))
    hi = Fraction((1 << prec_bits) + r + 1, 1 << (prec_bits + 1))
    return lo, hi


def golden_digits(lo, hi, D, ndigits):
    """Greedy phi-expansion digits of pi-3, certified by intervals.

    We iterate T(x)=phi*x - floor(phi*x) on an interval [xl, xh] of exact
    rationals (rounded outward to a fixed binary grid).  A digit is accepted
    only if both ends give the same floor.
    """
    prec = int(ndigits * 0.72) + 200
    grid = 1 << prec
    pl, ph = phi_bounds(prec + 64)
    xl = Fraction(lo, 10 ** D) - 3
    xh = Fraction(hi, 10 ** D) - 3
    digs = []
    for _ in range(ndigits):
        yl, yh = xl * pl, xh * ph
        dl, dh = yl.numerator // yl.denominator, yh.numerator // yh.denominator
        if dl != dh:
            break
        digs.append(dl)
        yl -= dl
        yh -= dl
        # outward rounding to the grid keeps numbers small
        xl = Fraction((yl.numerator * grid) // yl.denominator, grid)
        xh = Fraction(-((-yh.numerator * grid) // yh.denominator), grid)
    return digs


def main():
    ndec = int(sys.argv[1]) if len(sys.argv) > 1 else 22000
    lo, hi, D = pi_enclosure(ndec)
    assert hi - lo < 10 ** 9
    out = {"decimal_digits_enclosed": D - 10}
    s = str(lo // 10 ** (D - 60))
    out["pi_head"] = s[0] + "." + s[1:41]

    bstats, bits = binary_stats(lo, hi, D, 32768)
    out["binary"] = bstats

    cf = certified_cf(lo, hi, D, 10 ** 6)
    out["cf"] = cf_stats(cf)

    gd = golden_digits(lo, hi, D, 20000)
    g = dict(count=len(gd), head="".join(map(str, gd[:60])),
             ones=sum(gd), has_11=any(gd[i] == gd[i + 1] == 1
                                      for i in range(len(gd) - 1)))
    ell, pos = longest_repeat(gd)
    g["longest_repeat"] = ell
    g["longest_repeat_starts_0based"] = list(pos)
    g["R"] = {L: first_repeat_start(gd, L) for L in (8, 12, 16, 20, 24)}
    g["p_N"] = {L: complexity(gd, L) for L in (4, 8, 12, 16)}
    out["golden"] = g
    json.dump(out, sys.stdout, indent=1)
    print()


if __name__ == "__main__":
    main()
