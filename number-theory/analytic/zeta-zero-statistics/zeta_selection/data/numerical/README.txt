Numerical illustrations for the fixed-cardinality xi zero-subset ensemble
=======================================================================

Run from the root of the extracted archive:

  python3 code/check_ensemble.py --zeros data/numerical/zeros_approx.txt --output-dir rerun

Requirements: Python 3, mpmath 1.3.0 or a compatible later version.
The default sample sizes are 1, 2, 4, 8, 12, and 16.

What was checked
----------------

1. All 64 subsets of a six-element rational example satisfy the exact
   conditional-Bernoulli identity, using fractions.Fraction throughout.
2. The full normalized xi Taylor coefficients Z_n were evaluated by a
   Cauchy discrete Fourier transform at the saddle radius for n=16.
   Repeating with 20 more decimal digits and twice as many contour nodes
   changed the coefficients by at most 2.055e-63 in relative terms.
   Low coefficients n=1 and n=2 were checked independently by differentiation.
3. Maximum and joint-edge probabilities use finite elementary symmetric sums
   in the numerator and the FULL xi coefficient in the denominator. There is
   no finite-zero truncation of the probability normalization.
4. Expected bulk CDFs use the exact coefficient identity for each inclusion
   probability, evaluated numerically.

Scope and limitations
---------------------

The first 2273 entries of A. M. Odlyzko's table of 100000 zero ordinates are
included. Source:
  https://www-users.cse.umn.edu/~odlyzko/zeta_tables/zeros1

These input ordinates have nine digits after the decimal point. They are
approximate data, not certified interval enclosures. Seventy-digit working
precision does not make the data-derived probabilities accurate to seventy
digits. The CSV files preserve internal computed values for reproducibility;
eight significant figures are a sensible presentation limit here. Neither
the contour evaluation nor the zero table was interval-certified.

No simulation is used. The computations illustrate exact finite-event
formulas; they do not prove the limiting theorem. At n<=16 the bulk and left
edge can still be far from their asymptotic laws, consistent with the slow
logarithmic correction proved in the report. This is not hidden by fitting
parameters or deleting unfavorable cases.

Files
-----

checks.json: input hash, precision, rational checks, coefficient checks.
saddles_and_normalizers.csv: R, A, B, variance, Z_n, P(K=n).
maximum_cdf.csv: P(M_n<=B*y), y=0.5,1,2, and the limiting exp(-1/y).
joint_edge_cdf.csv: P(H_n>A*x,M_n<=B*y), x,y=0.5,1,2.
bulk_expected_cdf.csv: E[number selected below R*x]/n, x=0.5,1,2,4.
zeros_approx.txt: the source prefix plus a coverage witness above every cutoff.

The included prefix ends beyond the maximum default cutoff 2798.41481916.
Larger sample sizes may require a longer source table. The script checks
coverage and fails rather than silently substituting a truncated event.

For bulk expectations, the extended contour implementation in the adjoining
numerical_extended directory is preferred. Direct coefficient deletion in
this smaller run amplifies rounding in the input zeros; at n=16,x=1 it
differs from the more stable contour result by about 5e-9. The extended
checks independently regenerate the first five ordinates at high precision
and verify the contour value to within 8e-13 in that case.
