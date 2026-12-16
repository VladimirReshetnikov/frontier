# Numerical checks for prime covariation

Run `python check_prime_covariation.py` with NumPy, SciPy, and mpmath. The option `--no-path` omits the Gaussian draw. The file `check_output.txt` records a complete run. All tables use a time window of length 1, natural logarithms, and a proper complex Gaussian process with covariance equal to the two-sided zeta zero sum.

## What the computations measure

The program evaluates the arithmetic expression for the covariance in the article's [mass of the zero spectrum lemma](https://github.com/VladimirReshetnikov/ProveIt/blob/main/Analysis/GeneralizedRiemannHypothesis/Article/sections/flu.tex), equation labeled `zer:eq:zetaexact`. The von Mangoldt sum includes all prime powers up to the exponential of the requested lag. The formula includes the pole and trivial-zero terms. For a positive mesh width h, write q(d) = 2K(dh) − K((d−1)h) − K((d+1)h). The mean of the length-one statistic at lag dh is q(d)/h. Scalar expectations are evaluated at 70 decimal digits and rounded in the tables.

- At zero lag, the expected centered statistic is −1.4150662 at mesh 2⁻¹⁶. Its limit is 1 − γ − log(2π) = −1.4150927. The root-mean-square fluctuation on this mesh is 0.038080.
- At log 2 the two adjacent means move with the fractional position of the lag. Their sum is −0.4901200 at mesh 2⁻¹⁸. The target is −(log 2)/√2 = −0.4901291.
- The table for log 4, log 8 and log 9 tests the prime-power weight log p, with p the underlying prime. At log 6 the limiting value is zero. Finite-mesh means at that lag include the smooth part of the covariance.

The root-mean-square columns use finite Gaussian moment formulas. With N = 1/h, the weights on differences d are N−|d| for |d|<N. For the origin, sum these weights times q(d)². For the pair of adjacent bins, sum the weights times q(d)[2q(d)+q(d−1)+q(d+1)]. The square roots give the RMS of the complex centered statistics. The latter expression is independent of the lag in this proper Gaussian model. The code evaluates these finite sums using NumPy's `longdouble` type, whose precision depends on the platform.

The final table is one joint draw using Cholesky factorization of the full Toeplitz covariance matrix of increments on a grid of width 2⁻⁸. Each coarser grid uses sums of the same fine increments. The real and imaginary parts have half the input covariance and independent Gaussian noise. The table illustrates finite-sample variability. In particular, the displayed coarse-grid path alone would give an unreliable estimate at log 2 or log 6. Numeric assertions check the arithmetic formula, the Toeplitz calculation, and the limiting constants at a finer mesh. The proof in the accompanying paper establishes convergence.
