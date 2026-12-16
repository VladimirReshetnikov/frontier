#!/usr/bin/env python3
"""Certified bounds at x=1/3 in the stationary two-state example.

The computations use integers only, including evaluation of logarithms.
The straightforward word enumeration here is independent of the compression
algorithm. The truncation and rounding errors are both bounded explicitly.
"""

from math import gcd

K = 16
S = 1 << 96
J = 36


def ceildiv(a, b):
    return -((-a) // b)


def reduced_log(n, d):
    """Enclose S*log(n/d) for 1 <= n/d <= 2 using 2*atanh(v)."""
    assert d <= n <= 2*d and d > 0
    u, v = n-d, n+d
    # Scaled lower and upper bounds on ((n-d)/(n+d))**(2*j+1).
    lo = S*u // v
    hi = ceildiv(S*u, v)
    a = b = 0
    for j in range(J):
        a += (2*lo) // (2*j+1)
        b += ceildiv(2*hi, 2*j+1)
        lo = (lo*u*u) // (v*v)
        hi = ceildiv(hi*u*u, v*v)
    # Absolute tail <= 2*3^(-2J-1)/(1-1/9) < 3^(-2J).
    return a, b + ceildiv(S, 3**(2*J))


LN2_LO, LN2_HI = reduced_log(2, 1)


def information(num, den):
    """Enclose S*log(den/num) for a word of probability num/den."""
    assert 0 < num <= den
    e = den.bit_length() - num.bit_length()
    if num << e > den:
        e -= 1
    a, b = reduced_log(den, num << e)
    return a + e*LN2_LO, b + e*LN2_HI


def digits(v):
    sign = '-' if v < 0 else ''
    return f"{sign}{abs(v)//10**9}.{abs(v)%10**9:09d}"


def report(name, lo, hi):
    assert lo <= hi
    lower = (lo*10**9)//S
    upper = ceildiv(hi*10**9, S)
    print(name, 'in', '['+digits(lower)+', '+digits(upper)+']')


def main():
    # Accumulate h and minus Lambda. The empty binary word has zero cost.
    hlo = glo = 3*LN2_LO//2
    hhi = ghi = ceildiv(3*LN2_HI, 2)
    roots = set()
    cols = [(1, 1)]
    for k in range(1, K+1):
        cols = [pair for a, b in cols
                for pair in ((a+b, 2*a+4*b), (4*a+2*b, a+b))]
        den = 3 * 8**k
        total = hs = ht = gs = gt = 0
        for a, b in cols:
            assert a != b
            # Equal roots iff the positive projective ratios coincide.
            g = gcd(a, b)
            key = (a//g, b//g)
            assert key not in roots
            roots.add(key)
            num = a + 2*b
            total += num
            il, iu = information(num, den)
            hs += num*il
            ht += num*iu
            gs += il
            gt += iu
        assert total == den
        hlo += hs // (den * 2**(k+2))
        hhi += ceildiv(ht, den * 2**(k+2))
        glo += gs // 4**(k+1)
        ghi += ceildiv(gt, 4**(k+1))
    tail = ceildiv((K+2)*LN2_HI, 2**(K+2))
    hhi += tail
    ghi += 2*tail
    assert len(roots) == 2**(K+1)-2
    print(len(roots), 'distinct finite-word zeros through length', K)
    report('h(1/3)', hlo, hhi)
    report('Lambda(1/3)', -ghi, -glo)
    report('D_rate(uniform || P)', glo-2*LN2_HI, ghi-2*LN2_LO)


if __name__ == '__main__':
    main()
