# Integer arithmetic for the main 13/8 certificate

This bound applies to the row-polygon certificate at

- theta numerator 13, denominator 8;
- D = 16934/8192;
- R = 3528/1000;
- endpoint scale Q = 2^22 and vertex scale S = 6Q;
- corner multipliers k_i at most 3;
- defect multiplier mu at most 16;
- a fixed mutual-minimum matching J, containing at most two edges.

Changing the order of safe subdivisions or sharing the cap cases does not alter these bounds. All estimates apply to the outer row polygons, including configurations that need not come from a convex body.

## Scaled objective

The exact acceptance expression is

`R_den * theta_den * Q * S^3 * Phi`.

For a row-vertex tuple, let C_i be S^3 times its corner determinant and let

`d_i = 8*C_i - 13*S^3`.

Every coordinate is nonnegative and at most `(1+D)*S < 4*S = 24*Q`, so

`C_i <= 2*(24*Q)^3 = 27648*Q^3`.

The triangle inequality gives the conservative bound

`abs(d_i) <= 223992*Q^3`.

Hence the corner portion of an affine depth coefficient has absolute value at most

`1000*3*223992*Q^3 = 671976000*Q^3`.

Because J is a matching, each row enters at most one retained edge. Its defect portion is at most

`16*8*1000*(24*Q)*(6*Q)^2 = 110592000*Q^3`.

Every full depth coefficient therefore has absolute value at most

`782568000*Q^3`.

## Intermediate partial sums

The four corner constant terms contribute at most

`12*671976000*Q^4 = 8063712000*Q^4`

in absolute value. The defect constant, before multiplication by `mu*theta_den`, consists of:

- linear depth terms: at most `10368000*Q^4`;
- at most two reciprocal row products: at most `6912000*Q^4`;
- the defect budget: less than `216000*Q^4`, since `0 < R-1-D < 1`.

Their total after multiplication by at most 128 is below

`2239488000*Q^4`.

The total allocated depth mass in the greedy minimization is at most `12*Q`. All allocation terms therefore contribute at most

`12*782568000*Q^4 = 9390816000*Q^4`.

Adding these absolute-value bounds controls every partial sum and the complete objective by

`19694016000*Q^4 < 2^35 * 2^88 = 2^123 < 2^127`.

Signed 128-bit arithmetic therefore has a margin of at least four bits under this deliberately loose estimate. A cheap affine lower bound that ignores capacities uses no larger terms.

## Other arithmetic

Row-vertex Cramer systems have coefficients in {-1,0,1}. The sum normal is (1,1,1), and the two active inequalities are coordinate or coordinate-difference inequalities. Their nonzero determinants are ±1, ±2, or ±3. Integer scaling by six represents every vertex exactly. The right sides are endpoint sums and differences bounded by fixed multiples of Q; these determinants, vertex coordinates, and their feasibility comparisons fit signed 64-bit integers.

The rational cap search uses parameter numerators at most 13, denominators 8 and 1000, cap scale 10^6, and positive denominators. Its intermediate products are far below the 128-bit limit. The frozen constants checker independently verifies the selected rational mixing weights and caps.

No floating-point number authorizes a proof leaf. Decimal diagnostics, plot coordinates, and elapsed times are outside the acceptance logic.

## Independent bounded arithmetic cross-check

The separate native/GMP sample compares 288 affine certificate evaluations over eight fixed cells using the independent evaluator at Q = 2^20. The completed primary forest uses Q = 2^22. This sample independently checks the formulas and exact minimization; it is not a byte-identical replay of the primary source. The native and arbitrary-precision traces agree byte for byte. A Python `Fraction` reconstruction independently evaluates the polynomials and enumerates the vertices of the depth slice; all minima agree. This is an implementation sample, explicitly not a complete arbitrary-precision replay of the main forest.
