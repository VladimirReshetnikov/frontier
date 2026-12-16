# Verification record

The complete proofs are in the paper. The following finite checks were performed independently of the displayed formulas where practicable. Every assertion in the delivered run passed.

## Exact algebra

`code/check_nilpotent.py` computes scalar formal coefficients recursively in truncated integral polynomial rings, then compares with the forest formula:

- Nilpotence indices 2 through 8; time degrees through 24.
- Six nonlinear supports and linear coefficients −2, 0, 1, and 3.
- 672 parameter/root-count cases; 100,800 exact integer coefficient comparisons.
- Arity optimization and closed formulas through nilpotence index 18.
- A coupled two-coordinate nonlinear system, with denominator 1−xy, through four constant-marker layers. The original residuals vanish. The cleared numerator degrees are 2, 6, 10, and 14 in both coordinates.

`code/check_inverse_jets.py` computes joint constant/forcing coefficients recursively:

- 48 exact scalar comparisons through degree 6 in each marker.
- Agreement with the Catalan coefficient formula and its cleared degrees.
- A three-coordinate acyclic chain modulo ε^4, through forcing degree 3.
- Zero truncated residual; sharp highest time degrees 15, 20, 25, and 30.

## Weighted blocks and log-concavity

`code/verify_bell_defects.py` uses exact rational arithmetic for its algebraic checks:

- 90 coefficient comparisons against an independent labelled-block Bell recurrence.
- 1,092 acceptance-weight, pointwise collision, and monotonicity checks.
- 840 mixed factorial-moment inequalities.
- 270 Hansen identities with signed rational input sequences.
- 120 Touchard minors, including equality conditions.
- Nine complete total-variation calculations for set partitions, permutation cycles, and Lah weights. The comparison includes the independent Poisson mass outside the admissible finite support. Exponentials are evaluated with 60-digit Decimal arithmetic after the rational calculations.

`code/check_stirling_bound.py` verifies the representative-marking inequality and its exact equality classification for every 1 ≤ k ≤ n ≤ 80: 3,240 pairs, using an independent integer Stirling recurrence.

## Saddle expansion

`code/check_bell_saddle.py` first obtains the required Bell numbers as exact integers by the Bell triangle. It then uses 80-digit mpmath arithmetic for 15 shifted cases: n = 100, 300, 1000, with standardized shifts nearest −2, −1, 0, 1, 2. It generates each correction from the finite Hermite–cumulant rule, checks the first central correction against the closed rational expression, and checks vanishing of the odd central corrections.

At n = 1000 and h = 0, the signed relative errors at weights 0, 2, and 4 are approximately 5.62895e−4, 5.88703e−8, and −4.72394e−10. These calculations illustrate the expansion; the proof of a uniform remainder is analytic and is supplied in Section 8.

## Mathematical cross-review

The algebraic tree and forest arguments were checked against the forcing-jet and acyclic specializations. In particular, the arity-sensitive jet bound uses enough leaves for all forcing variables, and sharpness extracts a nonzero coefficient in characteristic zero. The denominator exponent concerns the specified determinant D, not an arbitrary denominator containing nilpotent coefficients.

The Poisson proof was independently checked for zero weights, boundary resource counts, the normalization in total variation, coordinate monotonicity of the rejection factor, factorial-moment domination, and both sparse-weight exponents. The Hansen proof was checked against the exact finite identity and its necessary boundary condition. The saddle proof was independently checked for normalization, grading, Fourier/Hermite signs, central and complementary contours, parity, and the explicit first correction.

These checks do not assert proof-assistant verification, global novelty, or certification of the complete source monograph.
