"""Exact finite examples for the complexity theory papers.

Run with Python 3.10+ without -O. Only the standard library is used.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, gcd, isqrt


def extend(hist):
    """Multiplicity of irreducibles of degree 2^k, after wreathing with C2."""
    out = Counter()
    for k, n in hist.items():
        out[2*k] += 2*n
        out[2*k+1] += n*(n-1)//2
        for j, m in hist.items():
            if j > k:
                out[k+j+1] += n*m
    return +out


def moment(hist, numerator, root):
    """Bound sum of d^(numerator/4) given a bound on 2^(1/4)."""
    total = 0
    for k, n in hist.items():
        a, b = divmod(k*numerator, 4)
        total += n*(1 << a)*root**b
    return total


def ln_bounds(x):
    """Use the positive series 2 atanh((x-1)/(x+1)) and a geometric tail."""
    assert 1 <= x <= 2
    z = Q(x-1, x+1)
    lower = 2*sum(z**k/k for k in range(1, 32, 2))
    return lower, lower + 2*z**33/(33*(1-z*z))


def log2_bounds(x):
    e = x.numerator.bit_length() - x.denominator.bit_length()
    if x < 1 << e:
        e -= 1
    lo, hi = ln_bounds(x/(1 << e))
    a, b = ln_bounds(Q(2))
    return e + lo/b, e + hi/a


def check_circuits():
    # Binary packing, including the second reshaping variable.
    n, p, r, w = 1024, 41, 11, 17
    assert p.bit_length() < r
    assert (n + 4) < 2**(2**(p.bit_length() - 2)) and r == (n + 1).bit_length()
    assert 81*r < n and w == 2*p.bit_length() + (r-1).bit_length() + 1
    packed = sum((p-1) << (2*r*w*i) for i in range(82))
    square = (packed * packed) >> (2*r*w*81)
    expected = 82*(p-1)**2
    assert expected == 131200 and expected % p == 0
    assert (square % (1 << w)) % p == 5 and ((square >> w) % (1 << w)) == 1
    # y=3/4, z=q/2^12. Even the closest possible rounding fails.
    assert min(abs(2**14 - 3*q) for q in range(2**13)) == 1
    print("carry and reciprocal witnesses verified")


def check_groups():
    # Left multiplication need not preserve left cosets.
    def mul(a, b):
        return tuple(a[i] for i in b)

    a, g = (1, 0, 2), (2, 1, 0)
    assert mul(a, g) not in {g, mul(g, a)}
    # F2^3. Each nonzero form can be active on only four arguments.
    assert 2**3 % 7 == 1 and all(2**j % 7 != 1 for j in (1, 2))
    inputs = list(product(range(2), repeat=3))[1:]
    for f in inputs:
        assert sum(sum(x*y for x, y in zip(f, v)) % 2 for v in inputs) == 4
    assert 3*len(inputs) > 5*4
    for p in (3, 5):
        assert 2 not in {x*x % p for x in range(p)}
    assert 3 not in {x*x % 5 for x in range(5)}
    # I and the four distinct upper-right units are independent.
    units = list(product((0, 1), (2, 3)))
    assert len(set(units)) + 1 == 5
    assert all(j != k for (i, j), (k, l) in product(units, repeat=2))
    # The order/exponent distinction on the supersingular family.
    for k in (2, 4, 6, 10):
        q, t = 4**k, 2**k-1
        assert gcd(t, 2) == 1 and (q-1) % t == 0
        assert next(c for c in range(1, t+1) if pow(q, c, t*t) == 1) == t
    print("scalar restriction, cosets, nonresidues, matrix units and extension degrees verified")


def check_moments_and_partitions():
    # The positive masses differ despite matching moments.
    for m in range(2, 17):
        gaps = [sum((-1)**(j+1)*comb(m, j)*j**r for j in range(1, m+1))
                for r in range(m)]
        assert gaps == [1] + [0]*(m-1)
    # State 0 deletes, 1 means clique and 2 means independent.
    total = 0
    for states in product(range(3), repeat=4):
        if states.count(0) != 1:
            continue
        if all(states[i] != states[j] or states[i] == 0 or
               ((states[i] == 1) == ((j-i) % 2 == 1))
               for i, j in combinations(range(4), 2)):
            total += 1
    assert total == 12 and total*7**4 == 28812 > comb(4, 1)*8**4
    print("moment witnesses and 12 split partitions verified")


def check_leaves():
    # Fixed degree cap r=1. U, L and S are bit masks. In these tests
    # the locked vertices are independent. Check all 5-vertex graphs.
    n, delta, r = 5, 3, 1
    edges = list(combinations(range(n), 2))
    vs = range(n)
    trials = 0
    for bits in range(1 << len(edges)):
        adj = [0]*n
        for e, (i, j) in enumerate(edges):
            if bits >> e & 1:
                adj[i] |= 1 << j
                adj[j] |= 1 << i
        for locks in range(1 << n):
            und = ((1 << n)-1) ^ locks
            if any(locks >> i & 1 and adj[i] & locks for i in vs):
                continue
            deg = [(a & und).bit_count() for a in adj]
            cap = [r - (a & locks).bit_count() for a in adj]
            if min(cap) < 0 or any(deg[i] >= delta + cap[i] for i in vs):
                continue
            hot = [i for i in vs if deg[i] > cap[i]]
            S = und
            while True:
                if all(S >> i & 1 or (adj[i] & ~S).bit_count() <= r for i in vs):
                    trials += 1
                    budget = S.bit_count()
                    assert len(hot) <= budget*(delta+r)
                    assert sum(deg[i] for i in hot) <= budget*(delta+r)*(r+2)
                if not S:
                    break
                S = (S-1) & und
    print(f"{trials:,} feasible graph, lock and deletion configurations verified")


def check_profiles():
    # For a single outside profile, compare direct powers
    # with the expansion over the exact set of colors used.
    for q in range(3, 10):
        for m in range(1, 12):
            weights = [sum((-1)**(a-j)*comb(a, j)*j**m for j in range(a+1))
                       for a in range(q+1)]
            for h in range(q+1):
                assert sum(comb(h, a)*weights[a] for a in range(1, h+1)) == h**m
    print("onto-map expansion verified for 3 through 9 colors")


def check_scan_and_support():
    # With D_*(a)=1, the sum of the exponents is at least one.
    # At a scalar product each numerator is 1, and 1/(3M)<1.
    # Each coordinate vector attains the maximum. A zero vector
    # would exceed the direct input/output cost even for B=1.
    for j in (8, 16, 65, 128):
        m = j
        price = Q(j, 3*m)
        assert price == Q(1, 3)
        assert (m * price / 2) < 3*j < Q(m*j, 2)
    # Surface points generated from nonnegative rational triples.
    for a in product(range(4), repeat=3):
        if not any(a):
            continue
        eta = 1/sum(Q(1, v) for v in a) if all(a) else 0
        surface = [Q(v)/ (sum(a)-eta) for v in a]
        assert sum(surface) >= 1
        assert all(sum(surface)-v <= 1 for v in surface)
    # Restricted matching example in the multiplicity paper.
    from itertools import permutations
    rows = ('11100', '01101', '00101', '11110')
    hist = [sum(all(rows[i][j] == '1' for i, j in enumerate(perm))
                for perm in permutations((0, 1, 2, last))) for last in (3, 4)]
    assert hist == [1, 6]
    print("unit-scale batch prices and restricted matching counts verified")


def check_examples():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    check_circuits()
    check_groups()
    check_moments_and_partitions()
    check_leaves()
    check_scan_and_support()
    check_profiles()


def check_wreath():
    hist = Counter({0: 2})
    m = 6
    for j in range(1, m+1):
        assert sum(n << (2*k) for k,n in hist.items()) == 2**(2**j-1)
        if j < m:
            hist = extend(hist)
    scale = 10**15
    i = isqrt(isqrt(2*scale**4))
    lo, hi = Q(i, scale), Q(i+1, scale)
    assert lo**4 < 2 < hi**4
    w_lo = moment(hist, 9, lo)
    w_hi = moment(hist, 9, hi)
    v_hi = moment(hist, 18, hi)
    # r = V/W^2 decreases forever once r < 1/3 since r_next <= sqrt(8)*r^2.
    r_hi = v_hi/w_lo**2
    assert 0 < r_hi < Q(2,10**6)
    # The multiplier W_next / W^2 is in [2 + (2^(5/4)-2)(1-r_hi), 2^(5/4)].
    factor_lo = 2 + (2*lo-2)*(1-r_hi)
    lower = log2_bounds(factor_lo*w_lo)[0]/2**m
    upper = log2_bounds(2*hi*w_hi)[1]/2**m
    assert Q(108312986,10**8) < lower < upper < Q(108312988,10**8)
    print("Verified 1.08312986 < lambda < 1.08312988 by exact rational inequalities")


if __name__ == "__main__":
    check_examples()
    check_wreath()
