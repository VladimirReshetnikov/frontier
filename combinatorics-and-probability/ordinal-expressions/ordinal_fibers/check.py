#!/usr/bin/env python3
"""Independent finite checks for Ordinal sums and power towers. Python 3.10+.
Run without -O. Fiber comparisons use exact arithmetic. Entropy displays use floats. No external packages.
"""
from collections import Counter
from fractions import Fraction as Fr
from functools import cache
from itertools import permutations
from math import comb, factorial, log, pi

def compositions(n):
    if n == 0:
        yield ()
    for k in range(1, n+1):
        for rest in compositions(n-k):
            yield (k,) + rest

def flatten_terms(parts):
    # Decreasing exponents with a private lower exponent for each group's tags.
    return [((2*(len(parts)-i), 1 << j),(2*(len(parts)-i)-1,j+1))
            for i,k in enumerate(parts) for j in range(k)]

def sum_cnf(terms):
    a = []
    for term in terms:
        for e,c in term:
            while a and a[-1][0] < e:
                a.pop()
            if a and a[-1][0] == e:
                c += a.pop()[1]
            a.append((e,c))
    return tuple(a)

def predicted_profile(parts):
    # counts of states by reciprocal probability
    m = parts[0]
    c = Counter({Fr(m): m})
    for k in parts[1:]:
        n = m+k
        d = Counter()
        for i,v in c.items():
            d[i*Fr(n,m)] += v
            for j in range(1,k+1):
                d[i*Fr(n,m)*j*comb(n-1,j)] += v*j*comb(k,j)
        m,c = n,d
    return Counter({int(factorial(m)/a): v for a,v in c.items()})

def verify_sums(limit=7):
    print("n   max support    Shannon maximum   minimum collision probability")
    for n in range(1,limit+1):
        rows = []
        for parts in compositions(n):
            counts = Counter(sum_cnf(w) for w in permutations(flatten_terms(parts)))
            assert Counter(counts.values()) == predicted_profile(parts)
            N = factorial(n)
            rows.append((len(counts),sum(v/N*log(N/v) for v in counts.values()),
                        Fr(sum(v*v for v in counts.values()),N*N)))
        single = [1] + [r*comb(n-1,r) for r in range(1,n)]
        entropy = log(n)+sum(map(log,single))/n
        col = sum(Fr(1,n*n*s) for s in single)
        assert abs(max(u[1] for u in rows)-entropy)<1e-10
        assert min(u[2] for u in rows) == col
        print(n,max(u[0] for u in rows),round(entropy,8),col)

@cache
def size(t):
    return 1+sum(map(size,t))

@cache
def parenthesized(n):
    # Preserve duplicates. Recursive lexicographic comparison is Python tuple order.
    if n==1:
        return [()]
    return [tuple(u for u in x if u>=y)+(y,)
            for i in range(1,n)
            for x in parenthesized(i) for y in parenthesized(n-i)]

@cache
def critical(t):
    # L(t) and F_t for z=1/4 by the first-child recursion.
    z = Fr(1,4)
    if not t:
        return Fr(0),z
    l,f = critical(t[0])
    a,b = critical(t[1:])
    return (z+f*a)/(1-l),f*b/(1-l)

def rtrees(n):
    a = [0,1]
    b = [0]*(n+1)
    for k in range(1,n):
        b[k] = sum(d*a[d] for d in range(1,k+1) if k%d==0)
        v = sum(b[j]*a[k+1-j] for j in range(1,k+1))
        assert v%k==0
        a.append(v//k)
    return a

def path(h):
    t = ()
    for _ in range(h):
        t = (t,)
    return t

def chain_row(n):
    # Coefficients of z^(h+1)/Q_h from Q_h's binomial formula.
    row = []
    for h in range(n):
        u = [1]
        for d in range(1,n-h):
            u.append(sum((-1)**(i+1)*comb(h-i,i)*u[d-i]
                        for i in range(1,min(h//2,d)+1)))
        row.append(u[-1])
    return row

def verify_powers(limit=12):
    a = rtrees(100)
    mass = Fr(0)
    s2 = Fr(0)
    print("n    answers   largest fiber  mode heights  mean size  entropy  collision")
    for n in range(1,limit+1):
        counts = Counter(parenthesized(n))
        N = comb(2*n-2,n-1)//n
        assert len(counts)==sum(a[:n+1])-n+1
        assert sum(counts.values())==N
        row = chain_row(n)
        assert row==[counts[path(i)] for i in range(n)]
        fresh = 0
        for t,v in counts.items():
            m = size(t)
            if m==n:
                fresh += 1
                assert v==1
                p = 2*critical(t)[1]
                mass += p
                s2 += p*p
            elif t!=path(m-1):
                assert v < row[m-1]
        assert fresh==a[n]
        print(n,len(counts),max(row),[i for i,w in enumerate(row) if w==max(row)],
              round(sum(size(t)*v for t,v in counts.items())/N,6),
              round(sum(v/N*log(N/v) for v in counts.values()),6),
              round(sum(v*v for v in counts.values())/N**2,8))
    assert 0 < mass < 1
    high = s2 + (1-mass)*Fr(1,(limit+1)*(2**(limit+1)))
    if limit==12:
        verify_rates(s2,high)
    print("Partial critical mass, second moment and rigorous tail bound (rounded)")
    print(float(mass),float(s2),float(high))
    for z in (s2,high):
        lam = -log(float(z))
        scale = (4*pi*pi/lam)**(1/3)
        print("q=2 height and exponential constants",scale,1.5*lam*scale)
    for n in (21,25,30,50,100):
        print("a(%d) ="%n,sum(a[:n+1])-n+1)
    for n in (20,50,100,200,500):
        row = chain_row(n)
        print("mode",n,[h for h,v in enumerate(row) if v==max(row)],max(row))
    print("Otter ratio constant for a(n)",0.4399240125710253/(1-1/2.955765285651995))

def verify_entropy_bound():
    ratios = []
    for n in range(4,100):
        b = sum(comb(n-1-r,2)*(r*comb(n-1,r)).bit_length()
                for r in range(1,n-2))
        ratios.append((Fr(7*b,10*n*comb(n-1,3)),n))
    assert max(ratios)[0] < Fr(1,2)
    print("Largest finite upper bound and index", max(ratios))

def verify_fiber_series(limit=12):
    # Compare the rational recursions for L and F with the entire enumeration.
    z = (0,1)+(0,)*(limit-1)
    zero = (0,)*(limit+1)
    def multiply(a,b):
        return tuple(sum(a[j]*b[i-j] for j in range(1,i))
                     for i in range(limit+1))
    def divide(a,L):
        # Divide a by 1-L in Z[[z]], where L has zero constant term.
        b = []
        for i in range(limit+1):
            b.append(a[i]+sum(L[j]*b[i-j] for j in range(1,i+1)))
        return tuple(b)
    @cache
    def series(t):
        if not t:
            return zero,z
        L,F = series(t[0])
        A,B = series(t[1:])
        return (divide(tuple(a+b for a,b in zip(z,multiply(F,A))),L),
                divide(multiply(F,B),L))
    counts = [Counter()]+[Counter(parenthesized(n)) for n in range(1,limit+1)]
    keys = sorted(set().union(*(c.keys() for c in counts)))
    prefix = zero
    for t in keys:
        a = tuple(c[t] for c in counts)
        assert series(t)==(prefix,a)
        prefix = tuple(u+v for u,v in zip(prefix,a))
    print("Full F and L coefficient vectors verified for",len(keys),"trees")

def verify_rates(low,high):
    # Elementary enclosures. Compress the rational endpoints first.
    den = 10**12
    left = Fr((low*den).__floor__(),den)
    right = Fr((high*den).__ceil__(),den)
    assert Fr("0.26905429") < left <= right < Fr("0.26905552")
    def atan_limits(x):
        a = sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(16))
        return a,a+x**33/33
    a,b = atan_limits(Fr(1,5))
    c,d = atan_limits(Fr(1,239))
    pi_min,pi_max = 16*a-4*d,16*b-4*c
    def log_limits(x):
        t = (1-x)/(1+x)
        a = 2*sum(t**(2*k+1)/(2*k+1) for k in range(28))
        return a,a+2*t**57/(57*(1-t*t))
    l,u = log_limits(right)[0],log_limits(left)[1]
    assert Fr("3.10968")**3 < 4*pi_min**2/u
    assert 4*pi_max**2/l < Fr("3.10969")**3
    assert Fr("6.12376")**3 < Fr(27,2)*pi_min**2*l*l
    assert Fr(27,2)*pi_max**2*u*u < Fr("6.12378")**3
    print("Rational enclosures for S2, a2 and kappa2 verified")

def verify_transitions():
    def b(k,t):
        return 1+k*t*(1+t)**(k-1)
    def sign56(t):
        return b(5,t)**6-b(6,t)**5
    def sign6(t):
        return b(6,t)-64
    for sign in (sign56,sign6):
        left,right = Fr("0.7"),Fr(1)
        for _ in range(54):
            mid = (left+right)/2
            if sign(mid) < 0:
                left = mid
            else:
                right = mid
        assert sign(left) < 0 < sign(right)
        print("Transition t, tau (rounded)",float(left),-log(float(left)))
    assert sign6(Fr("0.7126"))<0<sign6(Fr("0.7127"))
    assert b(5,Fr("0.7127"))<32
    assert sign56(Fr("0.7127"))<0<sign56(Fr(1))

if __name__=="__main__":
    verify_transitions()
    verify_entropy_bound()
    verify_sums()
    verify_powers()
    verify_fiber_series()
