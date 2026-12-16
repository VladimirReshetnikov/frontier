# Reproducible finite checks

Run:

~~~sh
python prime_sampling_checks.py
~~~

The script requires Python 3.9 or later and mpmath (the recorded run uses
mpmath 1.3.0). It writes prime_sampling_checks.json. An alternate output
path can be provided with --output.

These checks are supplementary. The proofs are in ../prime_sampling.tex;
finite grids do not prove theorems or asymptotic statements.

## What is checked

1. Both inward maps are evaluated at 90 decimal digits on a specified
   finite grid in the open right half-plane. Positive real parts, the first
   map's size estimate, and angular inequalities are checked. Radii range
   from \(10^{-8}\) to \(10^{80}\); the nearest angular grid points have
   \(|\theta|/(\pi/2)=0.99999999999999999999\).
2. The first map's proved angular lower bound is checked with the explicit
   conservative constant
   \[
   c_\rho=\frac{\rho\arctan(\sqrt2/3)}{3\pi\sqrt2\,2^\rho}.
   \]
   This follows from the inequalities in Lemma 3.1 of the paper and
   \(|\Phi_\rho(w)|\le3|w|\) when \(|w|\ge1\).
3. The second map's normalized angular gaps are reported at five large
   radii. These are observations, with no claim to prove their limit.
4. Positive real preimages of six specified primes are computed by
   bisection. Their residuals and increasing order are checked.
5. The finite product over 1 and prime powers at most 256 is checked
   using exact rational arithmetic: membership is independently verified
   by trial division, all designated positive and negative zeros vanish
   exactly, and four other rational points are nonzero and satisfy evenness.
6. A finite extension of the product to prime powers at most 2048 is
   compared with the rigorous tail estimate below on 72 complex points.

No numerical inversion of the infinite annihilator is performed. Finite
products do not substitute for its analytic proof. Decimal outputs
involving transcendental functions are mpmath approximations, not
formally rounded interval certificates.

## Elementary bound for every omitted product factor

Let
\[
P_N(w)=\prod_{\substack{n\in\mathcal S\\n\le N}}(1-w^2/n^2),
\qquad
\mathcal S=\{1\}\cup\{p^j:p\text{ prime},j\ge1\}.
\]
For \(0<R<N\) and \(|w|\le R\), every omitted factor has
\(|w^2/n^2|<1\). The series of the principal logarithm gives
\[
|\operatorname{Log}(1-w^2/n^2)|
\le\frac{|w|^2/n^2}{1-|w|^2/n^2}
\le\frac{R^2}{1-R^2/(N+1)^2}\frac1{n^2}.
\]
Summing over omitted prime powers is bounded by summing over all integers
\(n>N\), and
\(\sum_{n>N}n^{-2}\le\int_N^\infty x^{-2}\,dx=1/N\). Therefore
\[
\left|\log\frac{P(w)}{P_N(w)}\right|
\le E_N(R):=\frac{R^2}{N(1-R^2/(N+1)^2)},
\qquad
\left|\frac{P(w)}{P_N(w)}-1\right|\le e^{E_N(R)}-1.
\]
The ratio denotes the analytic tail product, including its continuation
across zeros of \(P_N\); its logarithm is the convergent sum of individual
principal logarithms. The same bound holds for every finite tail product.
This also establishes local uniform convergence as \(N\to\infty\).

The recorded run uses \(N=256\), \(R=3/2\). The exponent \(E_N(R)\) is
stored as an exact rational number in the JSON. Its exponential and the
finite-grid comparisons are displayed as numerical illustrations.
