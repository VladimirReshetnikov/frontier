#!/usr/bin/env python3
"""Finite checks for Local block complexity and the digits of multiples of pi.

Use Python 3.10+ with assertions enabled. No third-party modules required.
These checks reproduce the small enumeration in Section 2 and illustrate
additional identities. They are not a proof checker for the analytic argument.
"""
from fractions import Fraction as F
from itertools import combinations, product
from collections import Counter


def square_suffix(w, step=1):
    return any(w[-2*d:-d] == w[-d:] for d in range(step, len(w)//2+1, step))


def extend(words, letters, test):
    return [w+a for w in words for a in letters if test(w+a)]


def graphs():
    words = ['']
    counts = [1]
    for _ in range(16):
        words = extend(words, '01', lambda w: not w.endswith('00')
                       and not square_suffix(w, 2))
        counts.append(len(words))
    assert counts == [1,2,3,5,5,6,7,9,7,7,8,9,5,3,2,1,0]
    print("No loops, survivor counts from length 0 through 16")
    print(" ", counts)
    # Independent check directly over all words of length 16.
    for x in product('01', repeat=16):
        w = ''.join(x)
        assert '00' in w or any(square_suffix(w[:i], 2) for i in range(4,17))

    pairs = [frozenset(p) for p in combinations('012', 2)]
    words = ['']
    for i in range(1,12):
        words = extend(words, '012', lambda w: not square_suffix(w))
        if i == 8:
            for w in words:
                assert {frozenset(w[j:j+2]) for j in range(7)} == set(pairs)
            print("All unordered pairs present in all", len(words), "ternary codes of length 8")
    # Each high suffix pair must contribute L on one return. The common
    # departure y must contribute on the same occurrence or a different return.
    # Positions 1..10 have a guaranteed preceding letter.
    for w, high in product(words, pairs):
        income = [a for a in range(1,11) if frozenset(w[a-1:a+1]) == high]
        depart = [a for a in range(1,10) if '0' not in w[a:a+2]]
        assert any(a == b or w[a] != w[b] for a,b in product(income, depart))
        assert set(w[1:]) == set("012")
    print("One loop, suffix and departure allocations:", len(words)*len(pairs))

    # Two loops. The cross arcs are x and y, the loops are a and b.
    walks = [('', i) for i in (0, 1)]
    for j in range(16):
        walks = [(w+a, i ^ (a in 'xy')) for w,i in walks
                 for a in ('by' if i else 'ax') if not square_suffix(w+a)]
    for w,i in walks:
        assert 'a' in w[1:-1] and 'b' in w[1:-1]
        assert 'xy' in w or 'yx' in w
        assert 'ya' in w and 'xb' in w
    print("Two loops, checked all", len(walks), "square-free walks of length 16")


def sharp():
    t = bytes(i.bit_count() & 1 for i in range(129*256+130))
    T = bytes(1+t[i]-t[i+1] for i in range(len(t)-1))
    for j in range(1,9):
        n = 1 << j
        assert len({t[i:i+n+1] for i in range(128*(n+1))}) == 3*n
        assert len({T[i:i+n] for i in range(128*n)}) == 3*n
    print("Thue-Morse and ternary difference coding: both sharp for 2^j, 1 <= j <= 8")


def margin():
    # Lower bound for (2+e) A (1-eta) - (1+e) theta - 1, divided by e^2.
    top = F(1, 8)
    lower = (1-top)/4 - (2+top)*(F(1,32)+F(1,512))
    assert lower > F(1,8)
    n = 0
    for i in range(8,257):
        eps = F(1,i)
        x = 1-eps/2
        theta = x*x
        eta = eps**2/512
        A = x-eps**2/32
        B = x-eps**2/64
        threshold = A*(1-eta)
        assert theta < threshold < A < B < x < 1
        for j in range(17):
            rho = F(j,16)
            nu = 2-rho+eps
            for beta in (theta/2, theta):
                g = nu*(threshold-beta) - (1-beta-rho*(threshold-beta))
                assert g == (2+eps)*threshold - (1+eps)*beta - 1
                assert g >= eps**2*lower
                n += 1
    print("Determinant margin: lower bound", lower, "times epsilon^2;", n, "tests")


def atan_bounds(b, length):
    # Machin's formula with alternating-series bounds.
    left = sum(F((-1)**j, (2*j+1)*b**(2*j+1)) for j in range(length))
    right = left + F((-1)**length, (2*length+1)*b**(2*length+1))
    return min(left,right), max(left,right)


def pi_bounds():
    a,b = atan_bounds(5,145)
    c,d = atan_bounds(239,50)
    return 16*a-4*d, 16*b-4*c


def bbp():
    lo,hi = pi_bounds()
    def term(i):
        return F(4,8*i+1)-F(2,8*i+4)-F(1,8*i+5)-F(1,8*i+6)
    prefix = [F(0)]
    for n in range(100):
        prefix.append(prefix[-1]+term(n)/16**n)
    checked = 0
    for i in range(81):
        for s in (0,1,4,8,16):
            x = prefix[i+s+1]
            tol = F(23,960*16**s*(i+s+1)**2)
            assert -tol < 16**i*(lo-x) <= 16**i*(hi-x) < tol
            checked += 1
    print("BBP rational head enclosures versus Machin bounds:", checked)


def multiplier_demo():
    # Certify an upper bound on D(N,M) by a lower bound on all small divisors.
    lo,hi = pi_bounds()
    b,N,M,r = 2,64,10,5
    H = b**M
    B = b**r
    lower = F(1)
    maxoff = 0
    for i in range(N+1):
        freq = Counter()
        u,v = lo*b**i,hi*b**i
        for q in range(1,H+1):
            x,y = u*q,v*q
            assert x//1 == y//1
            lower = min(lower, q*min(x%1,1-y%1))
            assert (x*B)//1 == (y*B)//1
            freq[((x*B)//1)%B] += 1
        maxoff = max(maxoff,max(abs(freq[j] - H//B) for j in range(B)))
    assert lower>0
    j = 0
    while lower * 2**j <= 1:
        j += 1
    print("Illustration only, b=2, N=64, M=10, h=1..1024")
    print("  D(64,10) <",j,"by simultaneous rational enclosures")
    print("  largest absolute deviation of a 5-bit count from 32:",maxoff)



def widths():
    from width import approx_pi, best_product, minimum_proxy, select
    tested = 0
    for d in range(1,49):
        for a in range(d):
            best = d
            for cap in range(1,2*d+1):
                r = (cap*a) % d
                best = min(best, cap*min(r,d-r))
                assert best_product(a,d,cap) == F(best,d)
                tested += 1
    print("Continued fractions versus exhaustive minima:", tested, "tests")
    lo,hi = pi_bounds()
    for b in (2,3,5,10,16):
        for n in (3,7,11):
            for m in range(1,4):
                x = approx_pi(b,n,m)
                assert max(abs(lo-x),abs(hi-x)) < F(1,b**(n+4*m))
                d = x.denominator
                best = d
                for i in range(n+1):
                    a = (x.numerator*b**i) % d
                    for q in range(1,b**m+1):
                        r = (q*a) % d
                        best = min(best, q*min(r,d-r))
                assert minimum_proxy(b,n,m) == F(best,d)
    print("Complete rational rectangle minima: 45 tests")
    for b,size,mode in [(2,128,False),(10,64,False),(2,12,True)]:
        n,m,t,u = select(b,size,mode)
        assert u is not None
        assert minimum_proxy(b,n,m) - F(1,b**(2*m)) >= F(1,b**u)
        print(f"  b={b}, N={n}, M={m}, t={t}, D(N,M) <= {u}")



if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Please run with assertions enabled")
    graphs()
    sharp()
    margin()
    bbp()
    widths()
    multiplier_demo()
    print("All finite checks passed.")

