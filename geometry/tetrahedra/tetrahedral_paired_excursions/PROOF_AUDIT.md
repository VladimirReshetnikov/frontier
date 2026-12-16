# Proof audit

## Analytic proof chain

1. Minimum enclosing tetrahedron exists by boundedness of a minimizing sequence; first-order facet tilting shows that its facet centroids belong to K. Affine normalization yields P ⊆ K ⊆ −3P, m(K)=27|P|, and 3 ≤ L ≤ r.
2. Surface-area-vector grouping: for convex weights on several inscribed polytopes, sublinearity of the support function and mixed-volume monotonicity give total support budget H ≤ 3|K|. The volume of the resulting supporting tetrahedron is H³/(6Δ).
3. Five-point polytope: for a point attaining a strictly positive pair excursion, both complementary barycentric coordinates are positive. Its convex hull with P has exactly the facet types described in Proposition 3.1. Their area vectors are obtained by affine cross-product interpolation. The grouping is different in the one-negative and two-negative cases, and both give the same 2×2 matrix. Zero coordinates are handled by a limit of points inside K. A zero excursion can use P itself.
4. Complementary pairing: the two groups of modified columns are disjoint. The induced linear map on R⁴ modulo the all-ones vector has determinant equal to that of the full coefficient matrix, since the matrix fixes that vector. The weighted determinant factors. The identity for the choice λ=b/(b+c) is a nonnegative sum because b,c∈[0,1]. Summing over the three complementary pairings proves B ≤ 3+12((r/3)^(3/2)−1).
5. The tilted star enclosures have support budget bounded by B+3−α(2B+9−3L). The shifted intercept enclosure is formed using nonnegative barycentric variables and a nonnegative shift. Minimality of m(K) gives the unnormalized geometric-mean inequality, which is averaged before minorization.
6. On the normal skeleton of P the mixed area measure S(P,K,·) is supported on the six edge-normal cones and the facet rays; polytopal approximation and continuity handle general convex bodies. Integrating the averaged bound yields the quadratic Ψ(L,B).
7. Separate concavity makes the minimum of Ψ on a rectangle occur at a corner. The paired-excursion bound and r≤3281/1000 force membership in the rectangle with B≤189/40. All four corners contradict the assumed bound. The pointwise strict inequality implies a non-strict bound on the supremum. The cube argument supplies the lower endpoint.

## What the exact verifier checks

- Valid tilt and shift coefficients; rational floor of the cube root of 432(1−3α).
- Rational upper bound B≤189/40 under the hypothesized r≤3281/1000.
- All crossings of vertex-value affine functions on the representative half normal-skeleton segment (exactly two interior crossings, plus the endpoints).
- Positive shifts at all four breakpoints, exact cube-root lower bounds via integer binary search, and strictly positive lower-minorant margins.
- Signs of the separate quadratic curvatures and all four exact rectangle corner margins.
- Improvement relative to 144/17.

The program is not a proof-assistant formalization of the geometric reasoning. That reasoning is supplied in the paper. The old mixed-area certificate was not replayed, since neither it nor the old normal-skeleton verifier is required by this argument. Parameters were selected via exploratory optimization and then certified exactly. No claims from exploratory searches are used as proof premises.
