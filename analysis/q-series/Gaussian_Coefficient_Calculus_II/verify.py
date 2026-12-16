"""Exact regression tests and high-precision experiments for Volume II.
Python 3.10+. Use --exact for the standard-library tests without mpmath.
No output file or network dependency. All floating comparisons are diagnostics.
"""
from itertools import combinations, product
from math import comb, factorial, prod, gcd
from fractions import Fraction as Q
from collections import Counter
import sys


def euler_coeffs(a):
    """Factor exponents, prime divisor zeta transform, then log derivative."""
    N = sum(a)
    D = (N*N-sum(x*x for x in a)) // 2
    v = [0] + [j*(sum(x >= j for x in a)-int(N >= j))
               for j in range(1, D+1)]
    prime = [True]*(D+1)
    for p in range(2, D+1):
        if prime[p]:
            for j in range(1, D//p+1):
                v[p*j] += v[j]
                if j > 1:
                    prime[p*j] = False
    c = [1]
    for i in range(1, D+1):
        z, rem = divmod(sum(v[j]*c[i-j] for j in range(1, i+1)), i)
        assert rem == 0
        c.append(z)
    return c


def multiply(a, b):
    c = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return c


def rectangle(m, k):
    """Exact row by multiplying by 1-q^(m+j) and dividing by 1-q^j."""
    c = [1] + [0]*(m*k)
    for j in range(1, k+1):
        for i in range(m*k, m+j-1, -1):
            c[i] -= c[i-m-j]
        for i in range(j, m*k+1):
            c[i] += c[i-j]
    return c


def by_subsets(a):
    n, c = 0, [1]
    for k in a:
        b = [0]*(n*k+1)
        for y in combinations(range(n+k), k):
            b[sum(y)-k*(k-1)//2] += 1
        c = multiply(c, b)
        n += k
    return c


def partitions(n, cap=None):
    c = [1]+[0]*n
    for j in range(1, min(n, cap or n)+1):
        for i in range(j, n+1):
            c[i] += c[i-j]
    return c


def det(a):
    """Fraction-free Bareiss with row pivoting."""
    a = [list(row) for row in a]
    z, sign = 1, 1
    for k in range(len(a)-1):
        if not a[k][k]:
            j = next((j for j in range(k+1, len(a)) if a[j][k]), None)
            if j is None:
                return 0
            a[j], a[k] = a[k], a[j]
            sign = -sign
        for i in range(k+1, len(a)):
            for j in range(k+1, len(a)):
                a[i][j], rem = divmod(a[i][j]*a[k][k]-a[i][k]*a[k][j], z)
                assert rem == 0
        z = a[k][k]
    return sign*a[-1][-1]


def toeplitz(c, r, d):
    return det([[c[r+i-j] for j in range(d)] for i in range(d)])


def exact():
    cases = 0
    for length in range(2, 6):
        for a in product(range(1, 6), repeat=length):
            if sum(a) > 13:
                continue
            c = by_subsets(a)
            assert c == euler_coeffs(a) == c[::-1]
            N = sum(a)
            assert sum(c) == factorial(N)//prod(factorial(b) for b in a)
            P = lambda j: sum(x**j for x in range(1, N+1))-sum(
                        sum(x**j for x in range(1, b+1)) for b in a)
            m = lambda j: Q(sum(w*(2*i-len(c)+1)**j
                              for i, w in enumerate(c)), (2**j)*sum(c))
            assert m(2) == Q(P(2), 12)
            assert m(4)-3*m(2)**2 == -Q(P(4),120)
            cases += 1
    print("Exact word lists, including second and fourth cumulants:", cases)
    pairs = 0
    for n in range(2, 42):
        for k in range(1, n//2+1):
            c = rectangle(n-k, k)
            assert sum(c[::2])-sum(c[1::2]) == (
                0 if k%2 and not n%2 else comb(n//2, k//2))
            pairs += 1
    print("q=-1 evaluations:", pairs)
    p = partitions(2601)
    z = [toeplitz(p, i, 2) for i in range(1,2601)]
    assert min(abs(x) for x in z) > 0
    assert [j+1 for j,x in enumerate(z) if x<0] == list(range(1,26,2))
    print("Partition tests through 2600. Negative differences:", [x for x in z if x<0])
    for k,m in [(8,8),(16,32),(30,60),(64,64),(30,150),(56,125)]:
        c = rectangle(m,k)
        bad = [i for i in range(1,k*m//2+1) if c[i]**2 <= c[i-1]*c[i+1]]
        print("Rectangle", (k,m), "nonpositive distances:", *bad)
    # Independent colored partitions and stabilization in the equal-class case.
    for b in (1,2,3,7,15):
        n = 36
        row = [1]+[0]*n
        for _ in range(b):
            for j in range(1,n+1):
                for i in range(j,n+1):
                    row[i] += row[i-j]
        prodrow = [1]
        for j in range(1,b+1):
            prodrow = multiply(prodrow,rectangle(n*j,n)[:n+1])[:n+1]
        assert row == prodrow
    print("Colored partition prefixes checked through degree 36 for b = 1, 2, 3, 7, 15.")
    # Exact values in the short proof of the uniform local estimate.
    for N in range(4,12):
        for k in range(3,min(N,5)+1):
            # count ordered draws with and without a repeated site by their sum
            plain = [1]
            for _ in range(k):
                plain = multiply(plain,[1]*N)
            shift = k*(k-1)//2
            distinct = [0]*shift+[x*factorial(k) for x in rectangle(N-k,k)]+[0]*shift
            assert len(plain)==len(distinct)
            assert all(0 <= x-y <= comb(k,2)*N**(k-2) for x,y in zip(plain,distinct))
    print("Local collision bounds checked for N = 4,...,11.")
    # Check GUE trace moments by Wick contraction, with dimension symbolic.
    def pairings(seq):
        if not seq:
            yield []
        else:
            for j in range(1, len(seq)):
                for tail in pairings(seq[1:j]+seq[j+1:]):
                    yield [(seq[0], seq[j])]+tail
    def tracepoly(lengths):
        succ = []
        for b in lengths:
            k = len(succ)
            succ.extend(k+(j+1)%b for j in range(b))
        out = Counter()
        for pairs in pairings(list(range(len(succ)))):
            nxt = {u: succ[v] for p in pairs for u,v in (p, p[::-1])}
            n = 0
            while nxt:
                n += 1
                x = next(iter(nxt))
                while x in nxt:
                    x = nxt.pop(x)
            out[n] += 1
        return out
    assert tracepoly([3,3]) == {3:12,1:3}
    assert tracepoly([4]) == {3:2,1:1}
    print("Wick trace polynomials verified.")


def numerical():
    import mpmath as mp
    mp.mp.dps = 65
    a = mp.pi**2/6
    p = partitions(12010)
    print("n d   scaled partition determinant   cubic alone   corrected")
    for n,d in [(100,2),(400,3),(1600,4),(6400,6),(12000,7)]:
        J = prod(factorial(j) for j in range(1,d))
        R = (mp.mpf(toeplitz(p,n,d))/p[n]**d /
             (mp.sqrt(a)/(2*mp.mpf(n)**mp.mpf('1.5')))**(d*(d-1)//2)/J)
        print(n,d,mp.nstr(R,12),mp.nstr(mp.exp(-d**3/(4*mp.sqrt(a*n))),12),
              mp.nstr(mp.exp(-(d**3+d*(d-1))/(4*mp.sqrt(a*n))),12))
    print("width height r   relative error, leading and corrected saddle")
    for k,m,r in [(20,40,400),(32,90,300),(80,80,150),(9,520,1200),
                  (40,200,700),(64,128,4096)]:
        c = rectangle(m,k)
        def cumulants(t,order=4):
            if not t:
                S = lambda j: sum((m+a)**j-a**j for a in range(1,k+1))
                return [mp.mpf(k*m)/2,mp.mpf(S(2))/12,mp.mpf(0),-mp.mpf(S(4))/120]
            C = [mp.mpf(0)]*order
            for a in range(1,k+1):
                for j,sg in ((a,1),(a+m,-1)):
                    q = mp.exp(-t*j)
                    y = j/(1-q)
                    C[0] += sg*y*q
                    if order == 4:
                        C[1] += sg*y**2*q
                        C[2] += sg*y**3*q*(1+q)
                        C[3] += sg*y**4*q*(1+4*q+q*q)
            return C
        t = mp.mpf(0)
        if 2*r != k*m:
            lo,hi = mp.mpf(0),mp.mpf(2)
            for _ in range(155):
                t = (lo+hi)/2
                if cumulants(t,1)[0] > r:
                    lo = t
                else:
                    hi = t
        mu,v,c3,c4 = cumulants(t)
        assert abs(mu-r) < mp.mpf('1e-34')
        Z = mp.fprod(mp.expm1(-t*(j+m))/mp.expm1(-t*j) for j in range(1,k+1)) if t else comb(m+k,k)
        base = mp.exp(t*r)*Z/mp.sqrt(2*mp.pi*v)/c[r]
        corr = c4/(8*v**2)-5*c3**2/(24*v**3)
        print(k,m,r,mp.nstr(base-1,10),mp.nstr(base*(1+corr)-1,10))
    root_check(mp)


def root_check(mp):
    print("d N k b J   N * absolute multiplicative error in first resonance profile")
    w = mp.mpc("0.37","0.41")
    for d,p in [(1,0),(3,1),(5,2)]:
        h = next(j for j in range(d) if (p*j+1)%d == 0)
        for N in (241, 961, 3841):
            for k in (7,N//3):
                b = (N-h)%d
                J = len(range(b,k,d))
                z0 = 2*mp.pi*mp.j/d
                def F(x):
                    def term(j):
                        return -mp.expm1(z0*((p*j)%d+j/(N+x)))
                    return mp.fprod(term(N-k+j)/term(j) for j in range(1,k+1))
                alpha = mp.mpf(k)/N
                A = (mp.log(mp.sin(mp.pi*alpha)/(mp.pi*alpha))
                        -mp.j*mp.pi*alpha*(1-alpha))/d
                pred = (mp.rf((w+b)/d,J)/mp.rf(mp.mpf(1+b)/d,J))*mp.exp((w-1)*A)
                error = abs(F(w)/F(mp.mpf(1))/pred-1)
                print(d,N,k,b,J,mp.nstr(N*error,9))
                assert error*N < 100
                for s in range(min(J,4)):
                    W = -b-s*d
                    # q = exp(2 pi i * (p*(N+W)+1)/(d*(N+W))).
                    den = d*(N+W)
                    order = den//gcd(den,p*(N+W)+1)
                    assert N//order-k//order-(N-k)//order == 1


if __name__ == "__main__":
    exact()
    if "--exact" not in sys.argv:
        numerical()

