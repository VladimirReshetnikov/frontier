# Independent checker's arithmetic range

The source admits endpoint bits 18 or 19, theta denominator at most 200,
depth denominator at most 8192 dividing the endpoint scale, theta at most
83/50, and 2 <= D <= gapD <= 2.07. These restrictions are checked at startup.
The GMP build evaluates the same polynomial expressions with arbitrary
precision; signed 64-bit interval endpoints and 2D line intersections remain
bounded by the same elementary estimates.

Write q <= 2^19, S=6q, F=10^6, and t=theta_den<=200. The initial depth cap
5/4 gives every row-vertex coordinate 0<=Y_ij<=9/4. Candidate weights have
sum at most 19, and multipliers are at most 32. Each scaled corner residual
has absolute value below 616*t*S^3: the two directed products are at most
2*(9/4)^3, the cubic budget is at most 27*theta, and theta<=1.66.

The transported defect constant C_n is between -2.07 and 2.8 after upward
rounding. There are at most two matching edges. The absolute offset of the
normalized transported defect polynomial is below 16. The magnitude of
its additional affine depth contribution is at most (9/4)*2.07 < 5,
because its matching degree is at most one and every partial lower-endpoint
allocation has nonnegative coordinates of total at most D. This also applies
to the capacity-free quick lower bound, whose hypothetical allocation can
be placed wholly in one coordinate without exceeding D.

Thus every partial affine objective, including all intermediate sums in
the lower-endpoint minimizer, has absolute value below

    [616 * 19 * 2.07 + 32 * 27 * 21] * F * t * q * S^3
      < 42372 * 10^6 * 200 * 2^19 * (6*2^19)^3
      = 138306433037519881954755241574400000000
      < 2^127
      = 170141183460469231731687303715884105728.

This bound permits positive and negative partial terms. It does not assume
that an accepted certificate's final value has a particular size or sign.

The initialization depth-gap comparison uses denominator 20*dd^2 at most
1342177280. Its largest unreduced terms, cubed and multiplied by theta
numerator or denominator, are below 2^108. Exact direct-defect tests have
terms below 2^110. Separately rounded mixed-budget formulas have smaller
intermediates than the primary checker's common-denominator evaluation.
The 2D vertex determinants are 0,+/-1,+/-2,+/-3, and their coordinate
numerators and comparisons fit signed 64-bit integers by more than 30 bits.
No division by a signed/unknown denominator is allowed: down/up check that
the divisor is positive.
