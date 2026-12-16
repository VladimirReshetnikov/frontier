#!/usr/bin/env python3
"""Check lagged quadratic covariations from the arithmetic formula for the zeta covariance.

Run with Python 3, NumPy, SciPy, and mpmath.  All logarithms are natural.
"""
import argparse
from math import ceil, exp, isqrt

import mpmath as mp
import numpy as np
from scipy.linalg import cholesky, toeplitz

mp.mp.dps = 70


def prime_powers(bound):
    """Return (p**a, p) for 1 <= a and p**a <= bound."""
    prime = [True] * (bound + 1)
    prime[:2] = [False, False]
    for p in range(2, isqrt(bound) + 1):
        if prime[p]:
            for m in range(p * p, bound + 1, p):
                prime[m] = False
    result = []
    for p in range(2, bound + 1):
        if prime[p]:
            n = p
            while n <= bound:
                result.append((n, p))
                n *= p
    return sorted(result)


def zeta_covariance(t):
    """Arithmetic expression for K, evaluated with 70 decimal digits."""
    t = abs(mp.mpf(t))
    if t == 0:
        return 2 + mp.euler - mp.log(4 * mp.pi)
    z = mp.exp(-t)
    u = -mp.expm1(-t)
    ramps = mp.fsum(
        mp.log(p) * max(mp.mpf(0), mp.mpf(1) / n - z)
        for n, p in prime_powers(int(mp.ceil(mp.exp(t))))
    )
    trivial = z + (u * mp.log(u) - (1 + z) * mp.log1p(z)) / 2
    return mp.exp(t / 2) * (ramps - t + 1 + mp.euler - z * mp.log(2 * mp.pi) + trivial)


def covariance_grid(step, max_index):
    """K(j h) for 0 <= j <= max_index, in NumPy's extended floating type."""
    real = np.longdouble
    grid = real(step) * np.arange(max_index + 1, dtype=real)
    z = np.exp(-grid)
    u = -np.expm1(-grid)
    ulogu = np.zeros_like(u)
    ulogu[1:] = u[1:] * np.log(u[1:])
    trivial = z + (ulogu - (1 + z) * np.log1p(z)) / 2
    ramps = np.zeros_like(z)
    for n, p in prime_powers(ceil(exp(float(grid[-1])))):
        ramps += np.log(real(p)) * np.maximum(0, 1 / real(n) - z)
    gamma = real(str(mp.euler))
    log_two_pi = real(str(mp.log(2 * mp.pi)))
    return np.exp(grid / 2) * (ramps - grid + 1 + gamma - z * log_two_pi + trivial)


def increment_grid(step, max_lag):
    values = covariance_grid(step, max_lag + 1)
    covariance = np.empty(max_lag + 1, dtype=values.dtype)
    covariance[0] = 2 * (values[0] - values[1])
    covariance[1:] = 2 * values[1:-1] - values[:-2] - values[2:]
    return covariance


def mean_bin(t, h):
    """The exact mean of a length-one bin statistic, evaluated by three K values."""
    return (2 * zeta_covariance(t) - zeta_covariance(t - h) - zeta_covariance(t + h)) / h


def mean_pair(s, h):
    m = int(mp.floor(s / h))
    return m, mean_bin(m * h, h), mean_bin((m + 1) * h, h)


def rms_fluctuations(level):
    """Exact Gaussian second-moment formula, evaluated numerically using Toeplitz covariances."""
    n = 2**level
    h = 1 / n
    cov = increment_grid(h, n)
    # For a proper complex Gaussian field the paired variance is independent
    # of the lag.  One cross-contraction remains after subtracting the mean.
    lags = np.arange(1, n)
    origin_variance = n * cov[0]**2 + 2 * np.sum((n - lags) * cov[lags]**2)
    paired_variance = n * cov[0] * (2 * cov[0] + 2 * cov[1])
    paired_variance += 2 * np.sum((n - lags) * cov[lags] *
                                  (2 * cov[lags] + cov[lags - 1] + cov[lags + 1]))
    return float(np.sqrt(origin_variance)), float(np.sqrt(paired_variance))


def print_means():
    origin_limit = 1 - mp.euler - mp.log(2 * mp.pi)
    print("T = 1; proper complex Gaussian process; all logs are natural.")
    print(f"Origin limit 1 - gamma - log(2 pi) = {float(origin_limit):.10f}")
    print(" j    E[V(0)]-log(1/h)       error        RMS(V(0))     RMS(pair)")
    for level in (4, 6, 8, 10, 12, 14, 16):
        h = mp.mpf(2)**(-level)
        centered = mean_bin(0, h) - mp.log(1 / h)
        rms_origin, rms_pair = rms_fluctuations(level)
        print(f"{level:2}   {float(centered): .10f}      {float(centered-origin_limit): .3e}"
              f"      {rms_origin:.6f}      {rms_pair:.6f}")
    print("\nGrid bins straddling s = log(2).  Their individual means split the jump.")
    print(" j   fractional position     left mean     right mean        sum        target")
    target = -mp.log(2) / mp.sqrt(2)
    for level in (4, 6, 8, 10, 14, 18):
        h = mp.mpf(2)**(-level)
        s = mp.log(2)
        m, left, right = mean_pair(s, h)
        print(f"{level:2}      {float(s/h-m):.7f}        {float(left): .7f}    "
              f"{float(right): .7f}    {float(left+right): .7f}    {float(target): .7f}")
    print("\nTwo-bin means at h = 2^-16; n=6 is the non-prime-power control.")
    print(" n       two-bin mean       target         error")
    for n, p in [(2, 2), (3, 3), (4, 2), (5, 5), (6, None), (8, 2), (9, 3)]:
        _, left, right = mean_pair(mp.log(n), mp.mpf(2)**-16)
        target = -mp.log(p) / mp.sqrt(n) if p else 0
        print(f"{n:2}     {float(left+right): .9f}    {float(target): .9f}    "
              f"{float(left+right-target): .2e}")


def print_path():
    finest = 8
    mesh = 2**finest
    length = ceil((1 + float(mp.log(6))) * mesh) + mesh // 16
    cov = increment_grid(1 / mesh, length - 1)
    dense = toeplitz(np.asarray(cov, dtype=np.float64))
    factor = cholesky(dense, lower=True)
    rng = np.random.Generator(np.random.PCG64(20261128))
    fine = factor @ (rng.standard_normal(length) + 1j * rng.standard_normal(length)) / np.sqrt(2)
    print("\nOne proper complex Gaussian path, nested grids, PCG64 seed 20261128.")
    print(" j    V(0)-log(1/h)        two-bin V at log(2)       two-bin V at log(6)")
    for level in (4, 5, 6, 7, 8):
        n = 2**level
        stride = mesh // n
        increments = fine[:len(fine)//stride*stride].reshape(-1, stride).sum(axis=1)
        base = increments[:n]
        obs = []
        for point in (2, 6):
            m = int(mp.floor(n * mp.log(point)))
            obs.append(np.vdot(base, increments[m:m+n] + increments[m+1:m+1+n]))
        origin = np.vdot(base, base).real - np.log(n)
        print(f"{level:2}       {origin: .7f}        {obs[0].real:+.6f}{obs[0].imag:+.6f}i"
              f"         {obs[1].real:+.6f}{obs[1].imag:+.6f}i")
    error = np.max(np.abs(factor @ factor.T - dense))
    print(f"Cholesky maximum absolute residual: {error:.2e}")
    print("A single short path has large sampling fluctuations at these mesh sizes.")


def verify():
    eps = mp.mpf('1e-45')
    assert abs(zeta_covariance(0) - (2 + mp.euler - mp.log(4 * mp.pi))) < eps
    for level in (6, 14):
        h = mp.mpf(2)**(-level)
        check = increment_grid(float(h), 10)
        for lag in (0, 1, 5, 10):
            assert abs(float(mean_bin(lag*h, h) * h) - float(check[lag])) < 1e-13
    h = mp.mpf(2)**-24
    for n, p in ((2, 2), (4, 2), (6, None), (9, 3)):
        _, left, right = mean_pair(mp.log(n), h)
        target = -mp.log(p) / mp.sqrt(n) if p else 0
        assert abs(left + right - target) < 2e-6
    assert abs(mean_bin(0, h)-mp.log(1/h)-(1-mp.euler-mp.log(2*mp.pi))) < 2e-6


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--no-path", action="store_true", help="omit the illustrative path simulation")
    args = parser.parse_args()
    verify()
    print_means()
    if not args.no_path:
        print_path()
