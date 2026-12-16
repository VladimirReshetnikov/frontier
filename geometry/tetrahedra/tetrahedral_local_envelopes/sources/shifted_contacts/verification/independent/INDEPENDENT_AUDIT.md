# Audit of the independent verifier's new analytic gate

## Source identity and exact change

The supplied independent source has SHA-256 `4077172311cd4370488be86c8b846ad99000bdbdcce850b29ed0f86668699016`. The adapted source `code/verify_independent.cpp` has SHA-256 `307c2f9523c6459932a48fb16bb7d920a064aba615faf6db527d9be49585aa73`.

The saved unified diff changes only the block that authorizes the analytic depth gap. The former coefficient `3/20` and its old shifted-row formula are replaced by the paper's frozen polynomial

`Psi(e)=2-6e+(36/5)e^2-(608/125)e^3+(1208/625)e^4-(2/5)e^5+(4/125)e^6`.

The new block also checks `theta<=4107/2500` and `e>=321/5000`. The existing startup guard still checks `e<=7/100`. All of the finite algorithm is unchanged: two-dimensional row intersections, fixed-point depth contraction, lower-endpoint affine minimization, exact transported-defect tests, candidate families, minimum-coordinate and value-bin partitions, outward rounding, and fail-closed traversal.

The precise selected-case arguments are

`124 125 327 200 16922 8192 16922`.

The analytic depth parameter is `e=(16922-2*8192)/8192=269/4096`. The exact polynomial value exceeds `327/200`, and all range guards hold. The native and GMP builds use the same source and command-line arguments; `USE_GMP` changes the polynomial arithmetic type only. The endpoint scale remains `2^19`, independently of the primary verifier's `2^20`.

## New gate arithmetic

Writing `e=en/dd`, the exact homogeneous numerator of `625 Psi(e)` is computed with coefficients

`(1250,-3750,4500,-3040,1208,-250,20)`

as `sum_k coefficient[k]*en^k*dd^(6-k)`. The gate compares its product with `theta_den` against `625*theta_num*dd^6`. No floating-point value occurs in this authorization.

For every admitted input, `dd<=8192`, `en<=574` (an outward integer bound), `theta_den<=200`, and `theta_num<=332`. The sum of absolute values of all new polynomial partial terms, after multiplication by the theta denominator, is at most

`92840954668846795650738022400`

and is below `2^101`. The opposite comparison side is smaller. Thus all new native operations, including every power and partial sum, are safely inside signed-128 range. This bound uses absolute terms and does not rely on cancellation.

## Unchanged engine arithmetic

The new range guards restrict the old admitted parameter domain, so the supplied engine's native-range proof continues to apply. In that domain, `q<=2^19`, theta denominator is at most 200, `2<=D<=gapD<=2.07`, each depth is at most `5/4`, every row-vertex coordinate is at most `9/4`, candidate weights have sum at most 19, and defect multipliers are at most 32.

A scaled corner residual has magnitude below `616*t*S^3`, with `S=6q` and `t=theta_den`. The normalized transported-defect offset has absolute value below 16. Its additional affine-depth contribution is below 5 in absolute value, including capacity-free lower bounds, since its matching degree is at most one and every partial allocation has total at most D. Consequently every principal partial objective is bounded by

`[616*19*2.07+32*27*21] F t q S^3`

which is less than

`42372*10^6*200*2^19*(6*2^19)^3 = 138306433037519881954755241574400000000 < 2^127`.

This bound covers intermediate signed contributions and does not assume that the final candidate value is positive. Each accumulated corner term can be written with a coefficient `D-a_i` between zero and D throughout the lower-endpoint allocation, so cancellation is not being presumed in the corner bound.

The exact direct-defect calculations and separately rounded support budgets are smaller. The row-geometry calculations remain signed 64-bit in both builds. Their two-dimensional normals have small integral coefficients, their nonzero determinants divide six, and their right-hand sides are bounded multiples of q. Conservative Cramer numerators and all membership comparisons stay below `2^30`, far below signed-64 limits. The source checks unsupported nonzero denominators and positive divisors explicitly.

## Record scope

The accompanying `code/check_independent.py` checks the native and GMP execution records and manifest for source identity, exact arguments, zero exit codes, one recorded case (124), both tree-accounting identities, and agreement of every node, proof, empty, split, chamber, defect and maximum-depth counter. A successful checked JSON record is required before claiming those completed cross-checks. This is a selected-case cross-check of a second implementation. It is not a second completed 125-case universal proof. The complete numerical theorem is supported by the separate full primary forest.

The GMP build independently evaluates polynomial decisions with arbitrary-precision integers. Its small row-geometry operations are still covered by the signed-64 audit above. The source-difference audit and exact analytic gate check remain necessary even when arithmetic itself is arbitrary precision.
