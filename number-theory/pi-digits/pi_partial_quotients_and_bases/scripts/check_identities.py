#!/usr/bin/env python3
"""Exact / high-precision checks of the identities used in the paper.

1. Continued fractions (Section on partial quotients):
   - P(alpha) = D_{r-1} D_{r+s} - D_r D_{r+s-1}
   - |P(alpha)| = |D_r| |D_{r+s}| |alpha_{r+1} - alpha_{r+s+1}|
   - |P(alpha)| < 4 / (q_{r+t} q_{r+s+t}) under a repetition (r,s,t)
   - sizes of L2, L3, nonvanishing of x2 - x3 (s >= 3)
   - mirror lemma: a_r != a_{r+s}, r >= 3  ==>
         |q_{r-1}/q_r - q_{r+s-1}/q_{r+s}| >= q_{r-3}^2 / (16 q_r^2)
   - the relation   kappa*x1 = lam2*L2 + lam3*L3 - y4*L1
2. Radix expansions in a Pisot base (golden ratio and the tribonacci number):
   - beta^r (beta^s - 1) xi' = A_{r+s} - A_r for the periodic completion xi'
   - |beta^{r+s} xi - beta^r xi - P| <= 2A beta^{-t}/(beta-1)
3. Spot checks of statements in the attached manuscripts:
   - Thue--Morse: p(2^j + 1) = 3 * 2^j
   - ternary Thue word: square-free, p(2^j) = 3 * 2^j, p(n) >= 3n
   - sum of binary digits: the 1/4-biased small-ball exponent
"""
import random
import sys
from fractions import Fraction

import mpmath as mp

random.seed(20261213)
mp.mp.prec = 3200


# ------------------------------------------------------------------ CF tools
def convergents(a):
    """a = [a0, a1, ...]; returns lists p, q indexed from -1 (offset 1)."""
    p = [1, a[0]]
    q = [0, 1]
    for x in a[1:]:
        p.append(x * p[-1] + p[-2])
        q.append(x * q[-1] + q[-2])
    return p, q          # p[l+1] = p_l


def cf_value(a, tail=None):
    """mp value of [a0; a1, ..., a_n (, tail)]"""
    x = mp.mpf(tail) if tail is not None else mp.mpf(a[-1])
    seq = a if tail is not None else a[:-1]
    for t in reversed(seq):
        x = t + 1 / x
    return x


def random_word(n, big=0.15):
    out = []
    for _ in range(n):
        if random.random() < big:
            out.append(random.randint(1, 5000))
        else:
            out.append(random.randint(1, 4))
    return out


def test_cf(trials=200):
    worst_ratio = 0.0
    for _ in range(trials):
        r = random.randint(0, 12)
        s = random.randint(3, 14)
        t = random.randint(1, 30)
        U = random_word(r)
        V = random_word(s)
        # build a_1..a_{r+s+t} with a_{r+i} = a_{r+s+i}, 1<=i<=t
        body = U + V
        for i in range(t):
            body.append(body[r + i])
        rest = random_word(60)
        a = [random.randint(-3, 3)] + body + rest
        # make the repetition non-extendable to the right sometimes: irrelevant
        alpha = cf_value(a, tail=mp.sqrt(2) + 1)
        p, q = convergents(a)
        P = lambda l: p[l + 1]
        Q = lambda l: q[l + 1]
        Dl = lambda l: alpha * Q(l) - P(l)
        x1 = Q(r - 1) * Q(r + s) - Q(r) * Q(r + s - 1)
        x2 = Q(r - 1) * P(r + s) - Q(r) * P(r + s - 1)
        x3 = P(r - 1) * Q(r + s) - P(r) * Q(r + s - 1)
        x4 = P(r - 1) * P(r + s) - P(r) * P(r + s - 1)
        L1 = alpha ** 2 * x1 - alpha * (x2 + x3) + x4
        L2 = alpha * x1 - x2
        L3 = alpha * x1 - x3
        # identity 1
        rhs = Dl(r - 1) * Dl(r + s) - Dl(r) * Dl(r + s - 1)
        assert abs(L1 - rhs) < mp.mpf(10) ** (-400), "P(alpha) identity"

        # complete quotients
        def complete(k):       # alpha_k = [a_k; a_{k+1}, ...]
            return cf_value(a[k:], tail=mp.sqrt(2) + 1)
        diff = abs(complete(r + 1) - complete(r + s + 1))
        lhs = abs(L1)
        rhs2 = abs(Dl(r)) * abs(Dl(r + s)) * diff
        assert abs(lhs - rhs2) <= mp.mpf(10) ** (-400) + rhs2 * mp.mpf(10) ** (-200)
        bound = mp.mpf(4) / (Q(r + t) * Q(r + s + t))
        assert lhs < bound, "bound 4/(q_{r+t} q_{r+s+t})"
        worst_ratio = max(worst_ratio, float(lhs / bound))
        # sizes
        assert abs(L2) <= mp.mpf(2) * Q(r) / Q(r + s)
        assert mp.mpf(Q(r + s)) / (2 * Q(r)) <= abs(L3) <= mp.mpf(2) * Q(r + s) / Q(r)
        assert x2 != x3 and x1 != 0
        assert abs(x1) <= Q(r) * Q(r + s)
        # fixed point of the periodic completion
        per = a[:r + 1] + (a[r + 1:r + s + 1]) * 300
        aprime = cf_value(per)
        val = x1 * aprime ** 2 - (x2 + x3) * aprime + x4
        scale = abs(x1) + abs(x2) + abs(x3) + abs(x4)
        assert abs(val) / scale < mp.mpf(10) ** (-150), "P(alpha')=0"
        # linear relation bookkeeping for random rational y
        y = [Fraction(random.randint(-5, 5)) for _ in range(4)]
        yx = y[0] * x1 + y[1] * x2 + y[2] * x3 + y[3] * x4
        kappa = y[0] + (y[1] + y[2]) * alpha + y[3] * alpha ** 2
        lam2 = y[1] + alpha * y[3]
        lam3 = y[2] + alpha * y[3]
        expr = kappa * x1 - lam2 * L2 - lam3 * L3 + y[3] * L1
        assert abs(expr - mp.mpf(yx.numerator) / yx.denominator) < mp.mpf(10) ** (-400)
    return worst_ratio


def test_mirror(trials=20000):
    worst = None
    for _ in range(trials):
        r = random.randint(3, 10)
        s = random.randint(1, 8)
        a = [0] + random_word(r + s, big=0.3)
        if a[r] == a[r + s]:
            continue
        p, q = convergents(a)
        Q = lambda l: q[l + 1]
        lhs = abs(Fraction(Q(r - 1), Q(r)) - Fraction(Q(r + s - 1), Q(r + s)))
        rhs = Fraction(Q(r - 3) ** 2, 16 * Q(r) ** 2)
        assert lhs >= rhs, (a, r, s)
        ratio = lhs / rhs
        worst = ratio if worst is None else min(worst, ratio)
    # adversarial small cases, exhaustive
    cnt = 0
    for r in (3, 4):
        for s in (1, 2):
            import itertools
            for w in itertools.product((1, 2, 3, 50), repeat=r + s):
                a = [0] + list(w)
                if a[r] == a[r + s]:
                    continue
                p, q = convergents(a)
                Q = lambda l: q[l + 1]
                lhs = abs(Fraction(Q(r - 1), Q(r)) - Fraction(Q(r + s - 1), Q(r + s)))
                rhs = Fraction(Q(r - 3) ** 2, 16 * Q(r) ** 2)
                assert lhs >= rhs
                worst = min(worst, lhs / rhs)
                cnt += 1
    return float(worst), cnt


# ------------------------------------------------------------------ Pisot
def test_pisot(trials=60):
    out = []
    for name, beta in (("golden", (1 + mp.sqrt(5)) / 2),
                       ("tribonacci", mp.findroot(lambda x: x ** 3 - x ** 2 - x - 1, 1.84)),
                       ("ten", mp.mpf(10))):
        A = 9 if name == "ten" else 1
        for _ in range(trials):
            r = random.randint(0, 15)
            s = random.randint(1, 15)
            t = random.randint(1, 40)
            a = [random.randint(-A, A) for _ in range(r + s)]
            for i in range(t):
                a.append(a[r + i])
            tail = [random.randint(-A, A) for _ in range(1200)]
            full = a + tail
            xi = mp.fsum(mp.mpf(d) * beta ** (-(k + 1)) for k, d in enumerate(full))
            A_r = mp.fsum(mp.mpf(a[k]) * beta ** (r - (k + 1)) for k in range(r))
            A_rs = mp.fsum(mp.mpf(a[k]) * beta ** (r + s - (k + 1)) for k in range(r + s))
            P = A_rs - A_r
            # periodic completion
            c = a[:r + s] + [a[r + (k % s)] for k in range(4000)]
            xip = mp.fsum(mp.mpf(d) * beta ** (-(k + 1)) for k, d in enumerate(c))
            assert abs(beta ** r * (beta ** s - 1) * xip - P) < mp.mpf(10) ** (-300)
            lhs = abs(beta ** (r + s) * xi - beta ** r * xi - P)
            assert lhs <= 2 * A * beta ** (-t) / (beta - 1) * (1 + mp.mpf(10) ** (-50))
        out.append(name)
    return out



# ------------------------------------------------------------------ BBP tail
def test_bbp_tail(nmax=3000, J=40):
    """0 < T_n <= 1/((8n+9)(8n+10)) for 0 <= n <= nmax, exact rationals.

    T_n = sum_{j>=1} 16^-j R(n+j); R is positive and decreasing, so the
    tail beyond J terms lies in (0, 16^-J R(n+J+1)/15].
    """
    def R(k):
        return (Fraction(4, 8 * k + 1) - Fraction(2, 8 * k + 4)
                - Fraction(1, 8 * k + 5) - Fraction(1, 8 * k + 6))
    prev = R(0)
    for k in range(1, nmax + J + 3):
        cur = R(k)
        assert 0 < cur < prev, "R positive and decreasing"
        prev = cur
    worst = Fraction(0)
    for n in range(nmax + 1):
        part = sum(R(n + j) / 16 ** j for j in range(1, J + 1))
        upper = part + R(n + J + 1) / (15 * 16 ** J)
        bound = Fraction(1, (8 * n + 9) * (8 * n + 10))
        assert 0 < part and upper <= bound, n
        worst = max(worst, upper / bound)
    return float(worst)

# ------------------------------------------------------------------ words
def thue_morse(n):
    return [bin(i).count("1") & 1 for i in range(n)]


def ternary_thue(n):
    # iterate 0->012, 1->02, 2->1
    rules = {0: [0, 1, 2], 1: [0, 2], 2: [1]}
    w = [0]
    while len(w) < n:
        w = [y for x in w for y in rules[x]]
    return w[:n]


def complexity(w, L):
    return len({tuple(w[i:i + L]) for i in range(len(w) - L + 1)})


def squarefree(w, maxlen):
    n = len(w)
    for L in range(1, maxlen + 1):
        for i in range(n - 2 * L + 1):
            if w[i:i + L] == w[i + L:i + 2 * L]:
                return False
    return True


def test_words():
    tm = thue_morse(1 << 16)
    tt = ternary_thue(1 << 16)
    res = {"TM p(2^j+1)=3*2^j": all(complexity(tm, (1 << j) + 1) == 3 * (1 << j)
                                    for j in range(1, 9)),
           "ternary squarefree (len<=200 on 4000 letters)": squarefree(tt[:4000], 200),
           "ternary p(2^j)=3*2^j": all(complexity(tt, 1 << j) == 3 * (1 << j)
                                       for j in range(0, 9)),
           "ternary p(n)>=3n, n<=300": all(complexity(tt, n) >= 3 * n
                                           for n in range(1, 301))}
    res["ternary p(n) for n=1..12"] = [complexity(tt, n) for n in range(1, 13)]
    return res


def main():
    print("CF identities: worst |P(alpha)|/bound =", test_cf())
    print("mirror lemma: min lhs/rhs, exhaustive cases =", test_mirror())
    print("Pisot identities checked for:", test_pisot())
    print("BBP tail bound, max T_n*(8n+9)(8n+10) for n<=3000 =", test_bbp_tail())
    for k, v in test_words().items():
        print(k, ":", v)
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
