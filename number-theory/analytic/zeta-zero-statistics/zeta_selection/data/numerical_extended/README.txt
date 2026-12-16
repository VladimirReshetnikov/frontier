Higher-cardinality numerical illustrations
=========================================

From the root of the extracted archive, reproduce offline with:

  python3 code/check_ensemble_extended.py --zeros data/numerical_extended/zeros_approx.txt --output-dir rerun_extended

Dependencies: Python 3, mpmath and numpy. Defaults: n=16,32,64,128;
70 decimal digits for xi and 90 for the independent contour-grid comparison.

Source data: the first 49529 positive zero ordinates from A. M. Odlyzko's
table, https://www-users.cse.umn.edu/~odlyzko/zeta_tables/zeros1.
These have nine digits after the decimal point and are not interval
enclosures. The last included ordinate is a coverage witness beyond the
largest evaluated cutoff.

Numerical methods and scope
---------------------------

Every Z_n is extracted at its OWN exact-mean saddle radius. This avoids
attempting to recover tiny low coefficients at a high-n contour. A repeated
calculation with twice as many nodes and 20 extra digits checks stability.
The generating function is normalized before the transform so the contour
values have modulus at most one. The JSON records a positive Chernoff bound
for coefficient aliasing, evaluated numerically.

Finite-event probabilities use a Poisson-binomial dynamic program in
float64 arithmetic and an extended-precision sum of logarithms. The
normalization uses the FULL xi coefficient, not a finite zero product.
For n=16 the maximum CDFs agree to within 2e-15 with the independent
70-digit positive-coefficient implementation in check_ensemble.py.

Conditional expected bulk counts are extracted from
  G(t) * sum_{j in prefix} p_j*t/(1-p_j+p_j*t).
The extra CSV column is the first logarithmic correction
  (2/pi)*atan(x) + (2/pi)*I(x)/log(R/(2*pi)),
where I(x)=integral_0^x log(u)/(1+u^2) du.
At x=1 this equals 1/2 - 2*Catalan/(pi*log(R/(2*pi))).
An independent n=16,x=1 check regenerates the first five zero ordinates
at high precision and uses coefficient deletion; agreement is better
than 1e-10. Rounded zero inputs make direct high-order coefficient
deletion less stable, which is why the contour is used at larger n.

All numerical results are illustrations, not interval-certified proof.
Eight significant figures suffice for presentation. The asymptotic
convergence is logarithmically slow; the included finite values are not
represented as having reached their limiting distributions.

Coverage rule
-------------

At n=128, y=2 requires a maximum-ordinate cutoff approximately 80191.46.
It exceeds even the source table's final ordinate 74920.83. The event
is explicitly skipped and recorded in checks.json. There is no substitute
based on the shorter table. All other requested events are evaluated.
When reproducing with the bundled prefix the same event is skipped.

The original run read the complete 100000-entry source table, so its JSON
records the hash of that original input. The included prefix is sufficient
for every reported event. An offline rerun records the prefix's own input
hash and count; this expected provenance difference does not change the
evaluated probabilities. Bundled file hashes are in verification/SHA256SUMS.

Files
-----

checks.json
saddles_and_normalizers.csv
maximum_cdf.csv
joint_edge_cdf.csv
bulk_expected_cdf.csv
zeros_approx.txt
