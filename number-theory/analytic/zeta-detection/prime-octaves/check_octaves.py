"""Reproduce finite tests of the prime sampling theorem. Python 3.9+, standard library."""
from cmath import exp as cexp
from fractions import Fraction
from math import ceil, cos, exp, floor, fsum, isqrt, log, pi, sin, sqrt

L = log(2)
A = exp(-1)
DEN = (1 - A) ** 2


def sample_log(n):
    u = sqrt(n + 0.5) % 2
    return L * (n + min(u, 2 - u))


def kernel(v):
    r = abs(v)
    return (exp(-r) - exp(r - 2)) / (2 * DEN) if r <= 1 else 0.0


def transform(t):
    return (1 - 2 * A * cos(t) + A * A) / (DEN * (1 + t * t))


def integral_midpoint(f, a, b, intervals=4096):
    step = (b - a) / intervals
    return step * fsum(f(a + (i + 0.5) * step) for i in range(intervals))


def sample_mean(N, a):
    return sum(cexp(1j * a * sample_log(n) / L) for n in range(N + 1, 2 * N + 1)) / N


def test_multiplicities():
    # An unknown integral zeta digit, and a conjugate pair with unequal orders.
    digits_real, digits_imag = [3, 13, 4, 11], [0, -5, 0, 3]
    cutoff = 45
    encoded = [Fraction(3), Fraction(0)]
    for k in range(1, cutoff + 1):
        j = (k & -k).bit_length() - 1
        re = digits_real[j] if j < len(digits_real) else j + 2
        im = digits_imag[j] if j < len(digits_imag) else 0
        for i, digit in enumerate([re, im]):
            encoded[i] += Fraction(digit, 2 ** (k * k + 4))
    for j in range(4):
        k = max(k for k in range(5, cutoff - 1) if (k & -k) == 1 << j)
        modulus = 2 ** (2 * k - 1)
        components = []
        for x in encoded:
            digit = round(x * 2 ** (k * k + 4))
            components.append((digit + modulus // 2) % modulus - modulus // 2)
        assert components == [digits_real[j], digits_imag[j]]
    print("Exact binary decoding passed for four slots, including signed digits.")
    print("The encoded pair with component sum 13 and difference -5 has orders 4 and 9.")


def test_sampling():
    for n in range(1, 5000):
        assert n * L < sample_log(n) < (n + 1) * L
        assert abs(sample_log(n + 1) - sample_log(n) - L) <= L / (2 * sqrt(n + 0.5)) + 2e-12
    for t in [0, 0.75, 3.2, 11]:
        numeric = integral_midpoint(lambda v: kernel(v) * cos(t * v), -1, 1, 16384)
        assert abs(numeric - transform(t)) < 2e-8
    print("First 4,999 centers and four Fourier-transform quadratures passed.")
    print("Leakage at two exact dyadic aliases (an unperturbed grid gives 1):")
    for N in [256, 4096, 65536]:
        print(f"  N={N:5d}  k=1: {abs(sample_mean(N, 2*pi)):.8f}  k=3: {abs(sample_mean(N, 6*pi)):.8f}")
    # Real synthetic signal. Two positive frequencies have the same dyadic phase.
    t = 1.7
    t2 = t + 2*pi/L
    coeff1, coeff2 = 1.25 + 0.5j, 2.0 - 0.75j
    N = 65536
    h = N ** (-1/3)
    estimates = [0j, 0j]
    for n in range(N + 1, 2*N + 1):
        y = sample_log(n)
        e1, e2 = cexp(1j*t*y), cexp(1j*t2*y)
        value = 2*(coeff1*transform(h*t)*e1 + coeff2*transform(h*t2)*e2).real
        estimates[0] += value * e1.conjugate() / N
        estimates[1] += value * e2.conjugate() / N
    for freq, estimate, exact in zip([t, t2], estimates, [coeff1, coeff2]):
        rescaled = estimate / transform(h*freq)
        assert abs(rescaled - exact) < 0.025
        print(f"  synthetic frequency {freq:.7f}: estimated {rescaled:.7f}, input {exact}")


def primes_below(limit):
    sieve = bytearray([1]) * (limit + 1)
    sieve[:2] = b'\0\0'
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            sieve[p*p::p] = b'\0' * ((limit - p*p)//p + 1)
    return [p for p in range(limit + 1) if sieve[p]]


def prime_examples():
    print("Ordinary-prime observations for the zeta-only specialization (w=A=B=1):")
    primes = primes_below(1000000)
    for n in [8, 12, 16, 18]:
        N = 1 << ((n - 1).bit_length() - 1)
        y, h = sample_log(n), N ** (-1/3)
        low, high = exp(y - h), exp(y + h)
        assert high < 1000000
        selected = [p for p in primes if low <= p <= high]
        raw = fsum(log(p) / sqrt(p) * kernel((log(p)-y)/h) / h for p in selected)
        main = exp(y/2) * (1 - 2*A*((exp(h/2)+exp(-h/2))/2) + A**2) / (DEN*(1-h*h/4))
        print(f"  n={n:2d}, integers {ceil(low):6d}..{floor(high):6d}, "
              f"{len(selected):5d} primes, Y_n={main-raw-0.5:+.8f}")


if __name__ == "__main__":
    test_multiplicities()
    test_sampling()
    prime_examples()
