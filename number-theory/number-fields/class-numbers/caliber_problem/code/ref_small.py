"""Reference (slow, transparent) computations for small discriminants.

For a positive non-square discriminant D:
  * reduced forms straight from the definition (a>0, c<0, omega>1, -1<omega'<0),
  * the count via the parametrisation  b^2+4ac'=D, |a-c'|<b  (Lemma 1),
  * the cycles under the continued-fraction map (=> class number h and period lengths),
  * the identity  sum log(omega) = h*R = sqrt(D)*L(1,chi_D)/2  (checked numerically).
"""
import math, sys
from math import isqrt
from fractions import Fraction
import mpmath as mp

def is_fund(D):
    if D <= 1: return False
    def sqfree(n):
        p = 2
        while p*p <= n:
            if n % (p*p) == 0: return False
            p += 1
        return True
    if D % 4 == 1: return sqfree(D)
    if D % 4 == 0:
        m = D//4
        return m % 4 in (2,3) and sqfree(m)
    return False

def reduced_by_definition(D):
    """all (a,b,c) with b^2-4ac=D, a>0, omega=(b+sqrt D)/(2a)>1, -1<omega'<0.
    Exact integer tests: compare with sqrt(D) through squares."""
    out = []
    r = isqrt(D)
    for b in range(-r-1, r+2):
        if (b-D) % 2: continue
        num = b*b - D
        if num % 4: continue
        m = num//4            # = a*c
        if m == 0: continue
        for a in range(1, abs(m)+1):
            if m % a: continue
            c = m//a
            # omega' = (b - sqrt D)/(2a) in (-1,0)  <=>  b<sqrtD  and  sqrtD < b+2a
            # omega  = (b + sqrt D)/(2a) > 1        <=>  sqrtD > 2a-b
            def lt_sqrt(x):   # x < sqrt(D)
                return x < 0 or x*x < D
            def gt_sqrt(x):   # x > sqrt(D)
                return x > 0 and x*x > D
            if lt_sqrt(b) and gt_sqrt(b+2*a) and lt_sqrt(2*a-b):
                out.append((a,b,c))
    return sorted(out)

def reduced_by_lemma(D):
    """(a,b,c') positive, b^2+4ac'=D, |a-c'|<b ; returns (a,b,-c')."""
    out = []
    r = isqrt(D)
    for b in range(1, r+1):
        if (b-D) % 2: continue
        m = (D-b*b)//4
        if (D-b*b) % 4 or m <= 0: continue
        for a in range(1, m+1):
            if m % a: continue
            c = m//a
            if abs(a-c) < b:
                out.append((a,b,-c))
    return sorted(out)

def cf_step(form, D):
    """omega=(b+sqrtD)/(2a) reduced  ->  omega1 = 1/(omega - floor(omega)), as a form."""
    a,b,c = form
    r = isqrt(D)
    q = (b + r)//(2*a)           # floor(omega), exact since sqrt D irrational
    # omega - q = (b-2aq + sqrtD)/(2a);  1/(.) = 2a/(b-2aq+sqrtD) = 2a(sqrtD-(b-2aq))/(D-(b-2aq)^2)
    b1 = -(b - 2*a*q)
    a1 = (D - b1*b1)//(4*a)
    assert (D - b1*b1) % (4*a) == 0
    c1 = (b1*b1 - D)//(4*a1)
    return (a1, b1, c1), q

def cycles(D):
    forms = reduced_by_lemma(D)
    S = set(forms); cyc = []
    while S:
        f0 = min(S); f = f0; L = []
        while True:
            L.append(f); S.discard(f)
            f, _ = cf_step(f, D)
            assert f in set(forms), (D, f)
            if f == f0: break
        cyc.append(L)
    return forms, cyc

def kron(D, n):
    """Kronecker symbol (D/n) for n>=1."""
    if n == 1: return 1
    res = 1
    e = 0
    while n % 2 == 0:
        n //= 2; e += 1
    if e:
        if D % 2 == 0: return 0
        if e % 2 and D % 8 in (3,5): res = -res
    # now n odd: Jacobi symbol (D/n)
    a = D % n
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3,5): res = -res
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3: res = -res
        a %= n
    return res if n == 1 else 0

def L1(D):
    """L(1,chi_D) for D>0 fundamental: -(1/sqrtD) sum chi(r) log sin(pi r/D)."""
    mp.mp.dps = 30
    s = mp.mpf(0)
    for r in range(1, D):
        k = kron(D, r)
        if k: s += k*mp.log(mp.sin(mp.pi*r/D))
    return -s/mp.sqrt(D)

if __name__ == "__main__":
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
    bad = 0
    kap = {}
    for D in range(5, N+1):
        r = isqrt(D)
        if r*r == D or D % 4 not in (0,1): continue
        A = reduced_by_definition(D); B = reduced_by_lemma(D)
        if A != B: bad += 1; print("MISMATCH", D, A, B)
        if is_fund(D):
            forms, cyc = cycles(D)
            kap[D] = len(forms)
            if D < 700:
                lhs = sum(mp.log((b+mp.sqrt(D))/(2*a)) for a,b,c in forms)
                rhs = mp.sqrt(D)*L1(D)/2
                if abs(lhs-rhs) > mp.mpf(10)**(-15):
                    bad += 1; print("IDENTITY FAILS", D, lhs, rhs)
    print("discriminants checked up to", N, "mismatches:", bad)
    for m in (1,2,3):
        print("caliber", m, ":", [D for D in sorted(kap) if kap[D]==m])
