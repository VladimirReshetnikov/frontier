#!/usr/bin/env python3
"""Exact finite checks of the frequency algebra in Sections 4--7.

No zero computations or analytic estimates are certified by this script.
"""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict

# Gaussian rationals, represented as exact pairs.
Z = (F(0), F(0))
ONE = (F(1), F(0))
def add(a, b): return (a[0] + b[0], a[1] + b[1])
def mul(a, b): return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])
def conj(a): return (a[0], -a[1])
def scale(a, f): return (f*a[0], f*a[1])
def sqnorm(a): return a[0]**2+a[1]**2

def times(A, B):
    out = defaultdict(lambda: Z)
    for x, a in A.items():
        for y, b in B.items():
            out[x*y] = add(out[x*y], mul(a, b))
    return {x:a for x,a in out.items() if a != Z}

def pp(n):
    """True exactly for positive integral prime powers, n >= 2."""
    if n < 2: return False
    p = 2
    while p*p <= n and n % p: p += 1
    if p*p > n: return True
    while n % p == 0: n //= p
    return n == 1

def resonant(x):
    return x == 1 or (x.denominator == 1 and pp(x.numerator)) or (x.numerator == 1 and pp(x.denominator))

phase = (2,3,13)
primes = (5,7,11,17)
K = 3
phase_freq = [F(2)**i*F(3)**j*F(13)**k for i,j,k in product(range(-K,K+1),repeat=3)]
assert len(set(phase_freq)) == len(phase_freq)
# Arbitrary exact coefficients with conjugate symmetry, chosen nonzero.
phi = {x:(F(1,1+x.numerator+x.denominator), F(x.numerator-x.denominator,2+x.numerator+x.denominator)) for x in phase_freq}
assert all(phi[1/x] == conj(a) for x,a in phi.items())
mu = phi[F(1)]
P = {F(p):a for p,a in zip(primes,[(F(1,3),F(2,3)),(F(-2,5),F(1,7)),(F(4,5),F(3,8)),(F(-1,2),F(-1,9))])}
Pstar = {1/x:conj(a) for x,a in P.items()}
P2 = times(P,Pstar)
assert P2[F(1)] == (sum(sqnorm(a) for a in P.values()), F(0))
assert all(not resonant(x) for x in P2 if x!=1)
for x in phase_freq:
    for p in primes:
        assert resonant(x*p) == (x==1)
        for q in primes:
            if p != q: assert not resonant(x*F(p,q))
signal = times(phi,P)
assert {x:a for x,a in signal.items() if resonant(x)} == {x:mul(mu,a) for x,a in P.items()}
noise = times(phi,P2)
assert {x:a for x,a in noise.items() if resonant(x)} == {x:mul(a,P2[F(1)]) for x,a in phi.items() if resonant(x)}
R = max(primes) * (2*3*13)**K
assert all(max(x.numerator,x.denominator) <= R for x in [*signal,*noise,*phi])
print(f'PASS: {len(phase_freq)} phase frequencies, {len(primes)} probe primes; exact resonance checks.')
print(f'PASS: numerator/denominator bounds, R = {R}.')

# Probe alignment: the coefficients before normalization are conjugates of w_p C_u(p).
# Arbitrary Gaussian rational values represent w_p C_u(p); normalization cancels algebraically.
B = [(F(1,7),F(4,5)),(F(-2,3),F(1,4)),(F(3,8),F(-1,3))]
inner = Z
for b in B: inner = add(inner, mul(conj(b), b))
assert inner == (sum(sqnorm(b) for b in B),F(0)) and inner[0]>0
print('PASS: complex coefficient alignment yields positive sum of squared moduli.')

# Check scalar constants, suppressing the common factor 1/(pi r).
kappa = F(1,6)
eta_s = F(1,48)
assert 5*kappa + 4*eta_s == F(11,12) < 1
assert kappa*kappa/8 == F(1,288)
assert F(1,5)**2/8 == F(1,200)
assert F(9,10)/288 == F(1,320)
assert F(1,1000)/F(9,10) == F(1,900)
assert F(1,320)-F(1,900) > F(1,500)
# Source corollary: divide 1/(200*r) by 5h, with r=2h.
for h in range(1,101):
    assert F(1,200*2*h)/ (5*h) == F(1,2000*h*h)
print('PASS: Fourier budget and all scalar constants (main, deletion, residue).')
print('All finite checks passed. Analytic estimates and GRH are not checked by this script.')
