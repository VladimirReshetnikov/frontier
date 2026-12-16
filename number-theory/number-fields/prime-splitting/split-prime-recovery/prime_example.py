#!/usr/bin/env python3
"""Evaluate the manuscript's finite prime sums for two quadratic fields.

Uses the Python standard library. For each integer radius, compare inverse
Mellin quadratures on Re(s)=1 and Re(s)=3/2. Their integrals represent the
same kernel. The comparison is a floating-point consistency check.
"""
import cmath
import math


def primes_through(bound):
    sieve = bytearray([1]) * (bound + 1)
    sieve[:2] = bytes(2)
    for p in range(2, math.isqrt(bound) + 1):
        if sieve[p]:
            size = (bound - p * p) // p + 1
            sieve[p * p::p] = bytes(size)
    return [n for n in range(2, bound + 1) if sieve[n]]


def quadrature(contour, panels, endpoint=6.0):
    step = endpoint / panels
    nodes = []
    for j in range(panels + 1):
        v = j * step
        weight = 0.5 if j in (0, panels) else 1.0
        multiplier = cmath.exp(-cmath.cos(complex(contour - 1, v)))
        nodes.append((v, weight * step * multiplier / math.pi))

    def kernel(y):
        terms = ((weight * cmath.exp(1j * v * y)).real for v, weight in nodes)
        return math.exp(contour * y) * math.fsum(terms)

    return kernel


def split_sums(x, primes, kernel):
    terms_four, terms_three = [], []
    for p in primes:
        if p > x * x:
            break
        if p ** 3 < x or (p % 4 != 1 and p % 3 != 1):
            continue
        value = math.log(p) * kernel(math.log(x / p))
        if p % 4 == 1:
            terms_four.append(value)
        if p % 3 == 1:
            terms_three.append(value)
    return math.fsum(terms_four), math.fsum(terms_three)


if __name__ == "__main__":
    radii = (32, 40, 48, 56, 64)
    primes = primes_through(max(radii) ** 2)
    real_line = quadrature(1.0, 320)
    shifted_line = quadrature(1.5, 480)
    print("x    Q(i)           Q(sqrt(-3))    difference     contour agreement")
    for x in radii:
        values = split_sums(x, primes, real_line)
        reference = split_sums(x, primes, shifted_line)
        discrepancy = max(abs(a-b) for a, b in zip(values, reference))
        assert discrepancy <= 1e-10
        four, three = values
        print(f"{x:<4} {four:14.10f} {three:14.10f} {four-three:14.10f} {discrepancy:.2e}")
