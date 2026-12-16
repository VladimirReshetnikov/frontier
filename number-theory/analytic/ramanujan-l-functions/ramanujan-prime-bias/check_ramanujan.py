"""Arithmetic and numerical checks for ramanujan.tex. Requires Python 3 and mpmath."""
from functools import lru_cache
from math import comb, isqrt
import mpmath as mp

mp.mp.dps = 42
N = 320

def tau_product(n):
    # Coefficients of q times the product (1-q^d)^24; shifts use the old array.
    coeff = [1] + [0] * (n - 1)
    for d in range(1, n):
        old = coeff.copy()
        for j in range(1, min(24, (n - 1) // d) + 1):
            multiplier = (-1)**j * comb(24, j)
            for k in range(j*d, n):
                coeff[k] += multiplier * old[k-j*d]
    return [0] + coeff

tau = tau_product(N)
primes = [p for p in range(2, N+1)
          if all(p % q for q in range(2, isqrt(p)+1))]
traces = {}
for p in primes:
    power, last, current = p, 2, tau[p]
    while power <= N:
        traces[power] = (p, current)
        power, last, current = power*p, current, tau[p]*current - p**11*last

checked = 0
for n in range(2, N+1):
    for p in primes:
        if n % p:
            continue
        power, value, exponent = p, 0, 0
        while n % power == 0:
            value += traces[power][1]*tau[n//power]
            power *= p
            exponent += 1
        assert value == exponent*tau[n]
        checked += 1
print(f"{checked} exact prime-coefficient convolution checks through n={N}")

for t in map(mp.mpf, ["0.6", "1", "2", "5"]):
    weighted = mp.fsum(tau[n]*mp.log(n)*mp.exp(-n*t) for n in range(2,N+1))
    def delta(t):
        q = mp.exp(-t)
        return q * mp.qp(q, q)**24
    prime_sum = mp.fsum(value*mp.log(p)*delta(power*t)
                        for power, (p, value) in traces.items())
    assert weighted < 0 and abs(weighted-prime_sum) < mp.mpf("1e-33")
    print(f"t={mp.nstr(t, 3)}  bias={mp.nstr(weighted, 17)}")

two_pi = 2*mp.pi
@lru_cache(None)
def A(s):
    # Split the Mellin integral at 2*pi and reflect the small half by modularity.
    def tail(a):
        return mp.fsum(tau[n]*mp.gammainc(a, two_pi*n, mp.inf)*mp.power(n,-a)
                       for n in range(1,31))
    return tail(s) + two_pi**(2*s-12)*tail(12-s)

@lru_cache(None)
def L(s):
    return mp.rgamma(s) * A(s)

def H(s):
    # Formula also works at exact poles of Gamma(s+1).
    return A(s+1)-s*A(s)

def d_raw(t):
    q = mp.exp(-t)
    dd = q*mp.qp(q, q)**24
    return dd, dd*(-1 + 24*mp.fsum(j/mp.expm1(j*t) for j in range(1,26)))

def moment_integrand(t, s):
    if t == 0 or t == mp.inf:
        return 0
    if t >= two_pi:
        dd, derivative = d_raw(t)
    else:
        v = two_pi**2/t
        dv, dvprime = d_raw(v)
        scale = (two_pi/t)**12
        dd, derivative = scale*dv, scale*(-12*dv-v*dvprime)/t
    return t**s*(dd + derivative)

for s in [-2, 0, 3]:
    h_numeric = mp.quad(lambda t: moment_integrand(t,s), [0,1,two_pi,20,mp.inf])
    assert abs(h_numeric-H(s)) < mp.mpf("1e-32")
    print(f"s={s:2}  normalized difference H(s)={mp.nstr(h_numeric,17)}")

u_nodes = [-2,0,2]
v_nodes = [-1,1,4]
minor = mp.det(mp.matrix([[H(u+v) for v in v_nodes] for u in u_nodes]))
assert minor > 0
print("mixed-sign 3 by 3 determinant =", mp.nstr(minor,17))
print("Mixed-Poisson masses at m=0,...,6:")
for n in range(7):
    weight = L(n+1)-L(n)
    assert weight > 0
    print(n, mp.nstr(weight,17))
