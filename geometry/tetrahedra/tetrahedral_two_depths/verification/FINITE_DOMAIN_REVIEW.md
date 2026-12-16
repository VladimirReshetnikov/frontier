# Finite-domain review at theta0 = 821/500

This is a review of the supplied enriched C++ source, executed afresh at new
parameters. The source is byte-preserved from the cubic-amplification attachment:

- source SHA-256: `5c93ff1ff9ad3c61b880094deb7a4962cedebe095cc0f48893b65809935d430c`
- invocation: `FIRST LAST 821 500 16928 8192 16928`
- theta0 = 821/500, D0 = 529/256
- RN = 35393, R0 = 35393/10000
- Rhat0 = 1855613/524288
- tau0 = 6389431511359831397/3891110078048108544
- CN = 472894, C0 = 236447/500000

The fresh complete run has now passed all 125 roots. Its manifest is
`full_1642/run_manifest.json`, and the complete record audit is
`full_1642_audit.json`. The exact totals and elapsed time are recorded in
`FINAL_FINITE_SUMMARY.json`. This source/domain review is a separate component
of the proof and does not replace the execution or record audit.

## Algebraic alternative

Choose independently for each complementary pair one of the five rectangles
whose cap numerators over 10^6 are

    (642000,514089), (514089,642000),
    (602450,562722), (562722,602450), (562900,562900).

For sorted nonnegative depths summing to D0, assume (1+a_i)^2 <= 3 theta0.
Let Y_ii=0, each off-diagonal row sum be 1+D0, and

    max(0,a_i+a_j-c_ij) <= Y_ij <= a_j+min(1,theta0/(1+a_i)).

Put N_ij=Y_ij-a_j and T_m equal the sum of the two directed triangle products
on the indices other than m. The finite alternative is

    max_m T_m >= tau0  OR  sum_{i<j}(a_i a_j-N_ij N_ji)_+ >= C0.

This is the same theorem and algorithm as the supplied finite theorem with
new numerical parameters. GN=DN is essential to this simple statement.

## Cap cover

The assumption (1+t b)(1+(1-t)c) <= theta0 for every t in [0,1] gives
b,c <= .642. If both are <= .5629, use the central square. If the larger
coordinate b is in [.5629,.60245], t=1/2 gives

    c <= 14422/25629 < .562722.

If b is in [.60245,.642], t=643/1000 gives

    c <= 727499000/1415122857 < .514089.

The cap constructions and the outward roundings are rationally checked by
both arithmetic auditors. All interval boundaries are included.

## Continuous-domain and algorithm audit

1. Depth contraction preserves all real solutions of the nonnegative sorted
   depth simplex and the four depth caps. A finite number of contraction
   passes need not achieve full propagation: an outward remaining box is safe.
2. Each row polygon has the exact sum 1+D0 and outward coordinate bounds
   computed from the depth-box endpoints. Minimum-coordinate chambers impose
   N_im <= N_ik. The relaxed inequality is
   Y_im-Y_ik <= upper(a_m)-lower(a_k). The three possible m cover every row,
   including ties. Minimum-value bins with boundaries 1/8,1/4,3/8 are closed,
   and the first and last bins are unbounded in the outer direction.
3. A bounded nonempty row polygon has a vertex. Every vertex is the intersection
   of the row-sum equation and two active inequalities, including degenerate
   segments or points. The possible nonzero normal determinants divide 6;
   all vertices are represented exactly at scale S=6*2^20. Empty row-vertex
   lists therefore certify empty real domains, not missing grid points.
4. The pure-corner check minimizes the separately affine triangle product over
   the three participating row polygons. Its target is exactly Rhat0^3.
5. The cheap pure-defect check maximizes each relevant coordinate product at
   the endpoints of valid coordinate intervals and uses the product of lower
   nonnegative depth bounds. A contradictory coordinate interval certifies
   emptiness. The retained raw defects are a subset of the full positive sum.
6. The row-based pure-defect check uses the identity
   a_i a_j-N_ij N_ji = a_i Y_ij+a_j Y_ji-Y_ij Y_ji. For a matching, each row
   participates in one retained coordinate. Separate affinity reduces to
   endpoint values. The depth dependence is affine; the algorithm distributes
   the fixed depth slack to largest coefficients, respecting capacities.
7. The mixed separator uses a fixed nonzero nonnegative candidate (k,mu),

       sum_m k_m(D0-a_m)(27 T_m-Rhat0^3)
         + 27 mu(sum_{ij in E} Delta_ij-C0).

   If both alternatives fail, this expression is strictly negative: D0-a_m>0
   follows from the depth cap. E is the matching of mutual row minima, and
   its raw defect sum is bounded above by the full positive-defect sum.
8. For fixed depths the mixed separator is affine in each complete row. For
   fixed rows it is affine in depths. The source requires ONE fixed candidate
   to pass ALL row tuples. Its lazy cache preserves this quantifier order.
   The remaining affine depth minimization over a box intersected with the
   sum hyperplane is exact by greedy allocation of fixed slack to the least
   coefficients. Ignoring extra ordering and depth-cap constraints only
   enlarges this minimized domain and is safe.
9. If no test succeeds, closed binary depth splits, three row-minimum chambers,
   and four minimum-value bins cover the parent. A resource cap, failed
   assertion, or unresolved unsplittable box returns failure. Thus a complete
   successful run proves the continuous-domain alternative.

## Native arithmetic

The supplied parameter audit is rerun at the new tuple. The independent
companion is changed only in its declared tuple and expected exact constants.
It imports no primary auditing module. Both verify native signed-64 work and
signed-128 work before cancellation. The largest principal envelope is

    49597603446454028696230324862976000000 < 2^126 < 2^127.

The principal coefficient bound 189936 is independent of the chosen threshold
within the audited range. Every additional nonnegative defect multiplier is
at most 64. The source identity and the candidate extensions are unchanged.

The audit is not a proof-assistant formalization or a second implementation of
the full native finite traversal. A selected sanitizer run, if supplied,
checks only that selected root.
