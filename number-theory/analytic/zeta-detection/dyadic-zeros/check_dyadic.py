"""Finite checks accompanying Reading Dirichlet zeros at exact powers of two.

Requires Python 3.9+ and its standard library.  The random finite model below
illustrates the independent Gaussian coordinates on one prescribed phase. It
does not certify or construct an infinite successful Brownian test.
"""
from cmath import exp
from itertools import product
from math import ceil, comb, cos, exp as real_exp, floor, isqrt, log, pi, sqrt
from random import Random


def fejer(x, order):
    return abs(sum(exp(1j * k * x) for k in range(order))) ** 2 / order


def check_fejer():
    order = 11
    for x in (0.0, 0.07, 0.31, 0.95, pi, 2 * pi):
        cosine_series = 1 + 2 * sum(
            (1 - k / order) * cos(k * x) for k in range(1, order)
        )
        assert abs(fejer(x, order) - cosine_series) < 3e-13
    average = sum(fejer(j * 2 * pi / 64, order) for j in range(64)) / 64
    assert abs(average - 1) < 2e-15
    print(f"Fejer spike {fejer(0, order):.1f}, mean {average:.12f}")


def check_harmonic_isolation():
    for height in (128, 256, 1024, 10_000, 1_000_000):
        order = floor(log(height) / (2 * log(2)))
        for k in range(order):
            power = 2 ** k
            low = ceil(power * exp(-4 / height).real)
            high = floor(power * exp(4 / height).real)
            assert low == high == power
    print("Prime-support isolation checked at five heights, 128 through 1,000,000.")


def check_gaussian_covariance():
    size = 64
    phase = 0.193
    offsets = range(-5, 6)
    rows = [[exp(2j * pi * t * (phase + k) / size) for t in range(size)]
            for k in offsets]
    err = max(abs(sum(z * w.conjugate() for z, w in zip(a, b)) / size
                  - (i == j))
              for i, a in enumerate(rows) for j, b in enumerate(rows))
    assert err < 2e-14
    print(f"Finite Fourier covariance maximum error {err:.3g}.")


def check_nearest_profile():
    offsets = list(range(-2, 3))
    random = Random(20261128)
    reading_weights = [
        exp(-1.4 * abs(k + 0.193)) *
        complex(random.gauss(0, 1), random.gauss(0, 1)) / sqrt(2)
        for k in offsets
    ]
    # Two labels, budget 2 on the inner three sites and 4 on all five.
    # Generate only words of total mass at most four.
    def words(size, budget):
        if size == 0:
            yield ()
        else:
            for value in range(budget + 1):
                for suffix in words(size - 1, budget - value):
                    yield (value,) + suffix

    profiles = []
    for word in words(2 * len(offsets), 4):
        if sum(word[2:8]) > 2:
            continue
        reading = sum(reading_weights[i] *
                      (word[2 * i] + sqrt(2) * word[2 * i + 1])
                      for i in range(len(offsets)))
        profiles.append((word, reading))
    assert len(profiles) < comb(14, 4)
    target_index = len(profiles) // 7
    target_word, target = profiles[target_index]
    gap = min(abs(target - z) for w, z in profiles if w != target_word)
    noisy = target + gap * (0.18 + 0.2j)
    nearest = min(profiles, key=lambda pair: abs(pair[1] - noisy))
    assert gap > 1e-9 and nearest[0] == target_word
    # Verify that all sites share their time phase on the unchanged dyadic grid.
    phase_error = max(abs(exp(2j*pi*n*(0.193 + k)) - exp(2j*pi*n*0.193))
                      for n, k in product(range(1, 10), offsets))
    assert phase_error < 5e-14
    print(f"All {len(profiles)} profiles enumerated; target gap {gap:.8g}.")
    print(f"Target {target_word} recovered after error {abs(noisy-target):.8g}.")
    print(f"Exact-grid phase folding error {phase_error:.3g}.")


def check_square_prime_correction():
    # Numerical illustration for the principal squared character and for
    # the square of a character of order four modulo 5. The normalized
    # Gaussian here is a test for the PNT correction, independent of the
    # analytic multiplier used for decoding.
    bound = 250_000
    prime = bytearray([1]) * (bound + 1)
    prime[:2] = bytes(2)
    for p in range(2, isqrt(bound) + 1):
        if prime[p]:
            prime[p*p::p] = bytes((bound - p*p) // p + 1)
    for n in [20, 24, 28]:
        t = n * log(2)
        main = 0.0
        nonprincipal = 0.0
        for p in range(2, bound + 1):
            if not prime[p] or p == 5:
                continue
            y = t - 2 * log(p)
            kernel = real_exp(-y*y/2) / sqrt(2*pi)
            value = log(p) * kernel / p
            main += value
            nonprincipal += (1 if p % 5 in (1, 4) else -1) * value
        assert abs(main - 0.5) < 0.02 and abs(nonprincipal) < 0.05
        print(f"n={n:2}: Gaussian square-prime masses {main:.8f} and "
              f"{nonprincipal:+.8f} (limits 1/2 and zero).")


if __name__ == "__main__":
    check_fejer()
    check_harmonic_isolation()
    check_gaussian_covariance()
    check_nearest_profile()
    check_square_prime_correction()
