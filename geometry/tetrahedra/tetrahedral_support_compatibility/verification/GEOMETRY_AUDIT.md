# Independent literature and geometry audit

## Literature

Primary sources are listed in SOURCES.md and the paper's bibliography.
The targeted search supports the classical context and the open extremal
question; it is not an exhaustive priority determination.

## Core mathematical reductions checked

No defect was found in the supplied core reductions on independent reading.
The following checks were made explicitly.

- Minimum enclosure exists: a fixed interior ball gives a cone-volume lower
  bound proportional to the distance of each enclosure vertex from the ball
  center, so volume-bounded minimizing sequences have bounded vertices.
  Limits retain containment and nonzero volume.
- Facet-centroid contact: strict separation and a small tilt of the selected
  barycentric facet give a supporting tetrahedron with volume divided by
  product(1+kappa d_j). The denominator has positive derivative at zero.
- Four-normal formula: balanced normals give a simplex of nonnegative slack
  coordinates with total slack H; change of coordinates gives H^3/(6 Delta).
- Corner inequality: the open-edge-arc mixed-area vectors are exactly
  G_ij u_i + G_ji u_j. The coefficient determinant of the three chosen arcs
  is the sum of the two directed 3-cycles. The remaining measure is assigned
  to the fourth normal, so sublinearity and balance prove the enclosure bound.
- Degenerate corner gaps: q_x + epsilon(v_m−v_x) increases every required
  off-diagonal gap by epsilon. The first mixed-volume inequality does not
  require Q_epsilon⊂K; after passage to the limit, monotonicity applies to the
  actual unperturbed Q⊂K. Thus this limit argument is legitimate.
- Pair-defect mixed-area chain: in the (z_i,z_j) projection, the lower-left
  boundary is oriented from the i-contact to the j-contact with increasing
  first coordinate and decreasing second coordinate. Its edge area vector
  is (y_s−y_next)u_i+(x_next−x_s)u_j. Its support value is
  2[(y_s−y_next)+(x_next−x_s)] + 8 det(p_s,p_next).
  Summation gives V(P,Q,Q)/|P| = L + sum A_ij. The origin lies in every
  projected body, so A_ij≥0, while closure by the endpoint chord gives
  A_ij≥a_i a_j−N_ij N_ji. The positive-part lower bound follows.
- Degenerate pair contacts: c_i−4epsilon v_i makes its own coordinate lower
  by 3epsilon and every other coordinate higher by epsilon. Therefore each
  chosen contact becomes the unique coordinate minimizer. Continuity and
  Q_0=conv(P,c_0,...,c_3)⊂K yield the original assertion.
- Complementary excursion mixing: the grouped-facet coefficient matrix
  preserves the all-ones null direction. The two deformations are disjoint
  2×2 blocks, with determinants 1+t b and 1+(1−t)c. Their determinant on
  the quotient is their product, and the support budgets combine linearly.

## New direct-pair residual audit

Fix total normalized depth D. For complementary pairs (i,j), (k,l), write
A=a_i+a_j, x=A−Y_ij=a_i−N_ij, y=D−A−Y_kl=a_k−N_kl. Every true contact has
x,y≥−1, and the original excursions satisfy b_ij(K)≥x, b_kl(K)≥y. Thus for
0<t<1, both factors are positive and

    C=(1+t x)(1+(1−t)y)−theta < 0

holds under the strict counterexample hypothesis. C is separately affine
in each row because the pairs are disjoint. For fixed rows, it is a concave
quadratic in the depths, with Hessian −2t(1−t) vv^T, where v records A on
the fixed-sum depth plane. Adding fixed nonnegative multiples of these
residuals to the old certificate preserves separate row affinity and depth
concavity. A valid exact certificate can therefore check all products of
outer row vertices and vertices of the depth box intersected with its sum
plane. It must use one fixed coefficient choice for the whole box/domain.
This proves validity of the proposed extension, not that a completed
certificate using it has been run.

## New capped-contact gap

The detailed proof is in the capped-contact depth-gap section of the paper. It gives the uniform slack
delta_i≥2e²/11 for theta≤4107/2500 and 0<e≤7/100, strengthening the original
product-support depth-gap argument. The following exact comparisons were
independently checked with rational arithmetic:

- (27/20)(307/100−27/20)^2/4 = 49923/50000 < 1.
- U=111/50 gives 2U²−6U+6=3171/1250.
- (27/10)(2/11)(7/100)^2=1323/550000<1/400, with margin13/137500.
- The refined squared-deviation coefficient is21/10.
- B=(3171/1250)(21/10)=66591/12500.
- With A=307/300,C=11/2,E=7/100,
  C−B−2AE=2209/75000>0.

The resulting authorized threshold is

    F(e)=2[(1−e)^3 +(3(.7−e)^2−2e+2e²/3) 2e²/11].

Examples (decimal values are explanatory, the comparisons are rational):

| Target theta | e | F(e) |
|---|---|---|
| 1.625 | 4404/65536 | 1.6250465657995317 |
| 1.630 | 4341/65536 | 1.6300292682449464 |
| 1.635 | 4278/65536 | 1.6350225502194324 |
| 1.640 | 4215/65536 | 1.6400264325307257 |

These gap comparisons alone do not certify a universal enclosure endpoint;
the remaining finite contact alternative must also pass at the selected
parameters.

## Sharp sum bound for complementary excursions

If b,c∈[0,1] and all mixing inequalities hold, then
b+c≤4(sqrt(theta)−1). Set s=b+c and evaluate at t=b/s. The product is
1+s−2q+q² forq=bc/s≤s/4≤1/2, which is at least(1+s/4)^2.
Consequently the reflected-simplex budget obeys g≤4sqrt(theta)−3. Equality
in this consequence of the pair constraints is possible at b=c when
1≤theta≤9/4. This improves the earlier elementary sum estimate without
adding variables or computational cases.


## Current final-parameter checker audit

The preferred primary source at this audit was
`code/primary_executed.cpp`, run with theta=1621/1000,
D=135527/65536, e=4455/65536, Q=2^20, S=6Q and R=3525/1000.
The independently adapted source is
`code/verify_independent.cpp`.

The following five origin-anchored rectangles have denominator10^6:
(621000,500380), (500380,621000), (583700,546340), (546340,583700),
(546400,546400). The fixed weights1/2 and321/500 yield the two smaller
caps by exact upward rounding. The square cutoff546400 is above
2(sqrt(theta)−1). All orientations of the three complementary matchings
are present among 125 roots.

The primary's cached certificate is an efficiency choice only: its
coefficients are always rechecked on every row-vertex tuple of the
current box and on the entire current depth box intersected with its
sum plane. A stale certificate can fail and be discarded, never be
accepted without checking. Mutual minimum edges form a matching.
The base candidate family and both added permutation families have
nonnegative coefficients and at least one positive corner coefficient.

All acceptance comparisons are exact. Below are conservative bounds
for fixed final parameters; they apply to intermediate partial sums,
not only to final polynomial values. Write Q=2^20 and S=6Q.

- Every retained row coordinate is nonnegative and at most4S.
- A cubic cycle sum is at most128S^3.
- Each scaled corner residual has absolute value at most129621S^3
  (1000*128+1621).
- Each RD*k times residual has absolute value at most2592420000S^3.
- Each depth coefficient has absolute value at most2808420000S^3
  (the raw defect contribution uses mu<=54 and at most one selected
  edge per row).
- The four upper-endpoint corner terms total at most
  31109040000 Q S^3 in absolute value.
- The allocation terms from the depth linear program total at most
  25275780000 Q S^3 in absolute value.
- The defect base term is at most4536000000 Q S^3.
- Adding these bounds gives60920820000 Q S^3<2^124<2^127.

The scalar determinants used for row vertices have coefficients0,±1
and one right-hand-side column bounded by4Q. A crude determinant bound
24Q and the factor6 imply all generated candidate coordinates have
absolute value at most144Q; their constraint tests therefore fit signed
64-bit arithmetic before infeasible points are rejected. Accepted
coordinates obey the tighter4S bound.

The primary source still had exploratory default parameters and accepted
parameter arguments; recorded commands must use the fixed final values.
The independent source fixes them in its declarations, rejects invalid
case ranges, and checks the enhanced gap polynomial and R cube bound
at startup. No conclusions about completion are drawn merely from
these source audits; completed exact execution records are required.


## Analytic transfer of the supplied finite theorem

The proof fragment the analytic-transfer section of the paper was independently
read and checked. Its explicit theta1=16201/10000 corollary is valid,
conditional only on the same supplied finite alternative at theta0=81/50
that it explicitly names. It does not assume a new finite certificate.

- Scaling complementary excursions by lambda gives a score at most
  1+lambda(score−1), since the quadratic term is nonnegative and
  lambda²<=lambda. The assumed kappa cap therefore restores the old
  complete excursion cover, including the individual caps.
- Each facet-centroid-interpolated contact gains a margin
  2(1−lambda)/3 when the facet centroid is replaced by the appropriate
  vertex ofP. The condition that this margin is at leasttheta1−theta0
  implies both old row upper bounds: one by the coordinate cap and one
  because(theta1−theta0)/(1+a_i)<=theta1−theta0.
- The reflected mixed-volume budget bounds every all-contact corner by
  theta0 while still using the minimum enclosure of the originalK.
- R<=R0 and the defect inequality onB⊂K give the strict old defect
  budget. Sorting/relabeling preserves the cap cover.
- All rational margins in the accompanying Python script are positive,
  and its exact formulas match those in the proof.

Thus the transfer provides a separate modest improvement even before
completion of a new 125-case finite calculation.
