# Inverting the Fabius function at zero

The PDF is the complete paper. The TeX file contains the bibliography, the
phase diagram and all tables. The numerical programs can be run separately.
The paper uses the increasing probability branch on the unit interval.

## Build the paper

Run this command in the directory containing the TeX source.

    tectonic fabius_inverse.tex

The PDF in this archive was compiled by Tectonic with its automatic
cross-reference passes. No data generation is required for compilation.
The TeX source uses the Palatino, AMS, TikZ, microtype, fancyhdr, titlesec,
booktabs, geometry and hyperref packages.

## Reproduce the computations

The recorded run used Python 3.12 and the versions pinned in requirements.txt.
Use a local Python environment and keep assertions enabled.

    python -m pip install -r requirements.txt
    python quantile.py 10000 -J 12
    python phase.py
    python exact.py
    python experiment.py
    python cayley.py
    python flat.py
    python transition.py
    python long.py
    python bessel.py

Each program except the command-line calculator has a matching text file
from the recorded run. Small changes in the last printed places of ball
enclosures are possible with different builds.

## How to interpret the results

- quantile.py uses only mpmath. Its first argument is the positive exponent r
  in y = 10^(-r). The option -J counts the displacement terms from T_0.
  The default J is 6. The --digits setting controls display precision.
  The first omitted term is an accuracy diagnostic. Large J can eventually
  reduce accuracy, especially at moderate r. This is an endpoint expansion.
- phase.py checks the inequalities in the phase separation proof using
  python-flint complex and real balls. The analytic bound for omitted
  Fourier modes is proved in the paper. The script propagates it.
- exact.py checks the 51 significant digits at y = 10^(-10000) by integer
  comparisons. It also works with pure Python integers without python-flint,
  with a longer running time. This is independent of the power series.
- experiment.py measures relative errors against dyadic control values and
  the certified bracket. It also compares the completed product to Fourier
  evaluation. All errors in this output are floating-point estimates.
- cayley.py evaluates the convergent disk expansion using hypergeometric
  kernels and guard digits. flat.py checks the signed dyadic-root error and
  the next term by high-precision arithmetic. Both are numerical tests.
- transition.py locates examples numerically and verifies the signs at every
  order through the reported first failure by ball arithmetic. The printed
  p is a floating-point locator. The signs do not depend on its accuracy.
- long.py encloses b_* D_m at orders 1024 and 4096. Its conversion to D_m
  and the relative errors of approximations use floating-point arithmetic.
- bessel.py checks signs by doubling the inverse Taylor series using real
  balls. It computes the first failure at odd depths 3, 5, 7 and 9. Bessel
  values, the first zero and its shift are floating-point evaluations.

The computer-assisted part of the phase proof depends on the indicated
analytic tail bound and ball operations. The proofs of the derivative
transition and the Bessel laws are independent of the numerical examples.
