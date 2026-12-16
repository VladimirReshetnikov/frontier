"""Independent prime-side and zero-side check for the zeta specialization.

Apply the same compact smoothing a second time to the prime-power identity at
a continuous center, so the zero tail decays quartically. The explicit formula
then includes the negative even zeta zeros. Requires scipy and mpmath.
"""
from math import ceil, cos, cosh, exp, fsum, log, sqrt
from mpmath import mp
from scipy.integrate import quad
from check_octaves import A, DEN, kernel, primes_below, transform

mp.dps = 22
x, h = 64, 0.75
y = log(x)


def laplace(u):
    return (1 - 2*A*cosh(u) + A*A) / (DEN * (1-u*u))


def double_kernel(value):
    if abs(value) >= 2*h:
        return 0.0
    lower, upper = max(-h, value-h), min(h, value+h)
    points = [p for p in [0.0, value] if lower < p < upper]
    return quad(lambda v: kernel(v/h)*kernel((value-v)/h) / h**2,
                lower, upper, points=points, epsabs=1e-14)[0]


observed = []
max_n = ceil(x*exp(2*h))
for p in primes_below(max_n):
    power = p
    while power <= max_n:
        observed.append(log(p)/sqrt(power) * double_kernel(log(power)-y))
        power *= p
prime_side = sqrt(x)*laplace(h/2)**2 - fsum(observed)
nontrivial = []
for k in range(1, 51):
    gamma = float(mp.im(mp.zetazero(k)))
    nontrivial.append(2*cos(y*gamma)*transform(h*gamma)**2)
trivial = [exp(-(2*k+0.5)*y) * laplace(h*(2*k+0.5))**2 for k in range(1, 18)]
spectral_50 = fsum(nontrivial + trivial)
print(f"Prime powers, two compact smoothings at x={x}, h={h}: {prime_side:.12f}")
print(f"First 50 conjugate zeta-zero pairs plus 17 trivial zeros: {spectral_50:.12f}")
print(f"Absolute discrepancy (truncated zero sum): {abs(prime_side-spectral_50):.3g}")
assert abs(prime_side - spectral_50) < 1e-5
