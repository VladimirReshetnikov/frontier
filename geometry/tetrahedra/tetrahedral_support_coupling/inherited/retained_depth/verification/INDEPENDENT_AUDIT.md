# Independent audit of the retained-depth chamber certificate

## Parameters and exact analytic checks

The independently certified principal target is

- theta = 81/50;
- D = 16939/8192, the fixed sum of normalized contact depths;
- e = D - 2 = 555/8192;
- L0 = 1 + D = 25131/8192;
- R = 881/250 = 3.524, an upper bound on the normalized body volume in a hypothetical counterexample.

The variable depth-gap theorem from Section 7 of the paper is valid throughout 0 <= e <= 9/100. Its uniform bounds have the correct signs and directions. At the chosen value,

    2(1-e)^3 = 445418623853/274877906944,
    2(1-e)^3 - theta = 2910365093/6871947673600 > 0.

Furthermore,

    R^3 - 27 theta = 360341/15625000 > 0,
    R - (1+D) = 467201/1024000.

Thus a counterexample has original augmented depth sum greater than 3+e, can be normalized to total depth D, and satisfies r<R.

## Defect inequality and valid certificate polynomial

For any fixed subset J of unordered contact pairs, the pair-defect inequality gives

    Delta_J = sum_{ij in J}(a_i a_j - N_ij N_ji)
             <= sum_{i<j} max(0,a_i a_j-N_ij N_ji)
             <= r-(1+D) < R-(1+D).

The subset can be any fixed matching; individual raw defects need not be nonnegative. The identity

    a_i a_j-N_ij N_ji = a_i Y_ij+a_j Y_ji-Y_ij Y_ji

shows that every raw defect is separately affine in the contact rows. Therefore the valid certificate is

    F(a,Y) = sum_m k_m(D-a_m)(T_m(Y)-theta)
             + mu*(Delta_J-(R-(1+D))),

with fixed nonnegative k_m and mu on each accepted complete cell. The tested coefficient family has either every k_m=1 or three coefficients equal to 2 and the fourth equal to 0, 1 or 3. In all cases the weight sum is positive. Hence a counterexample makes F strictly negative, even for mu=0. Establishing F>=0 on an enclosing row-product domain gives the contradiction.

For fixed actual depths, F is separately affine in each complete row, including its signed defect terms. The minimum over the product of row polygons is therefore attained at a tuple of vertices. It would be invalid to minimize the positive-part defect expression by this argument, but the programs do not do that. They use the fixed raw subset J throughout each chamber.

## Minimum-coordinate chambers

For each contact row i, choose a label m_i among its three off-diagonal columns such that N_i,m_i is minimal. The three choices cover the whole row, including ties. Since N_ij=Y_ij-a_j, the exact chamber inequalities are

    Y_i,m_i - Y_i,j <= a_m_i-a_j.

On a depth box, the programs impose the weaker fixed inequality

    Y_i,m_i - Y_i,j <= H_m_i-L_j.

This is a valid outer row polygon. It introduces no coupling between the independent row variables at fixed depths. The subset J consists of mutually minimal pairs: m_i=j and m_j=i. Such pairs form a matching with at most two edges. This choice is not needed for validity of the defect bound; it selects useful small contact products while keeping the subset fixed throughout the cell.

The adaptive branching code visits all three labels when it introduces a row chamber. It does not retain only the most favorable branch. Thus the complete depth/chamber tree covers all original real configurations.

## Exact row vertices

Each row is a bounded polytope in a two-dimensional affine plane. At every extreme point, two of its bound or chamber inequalities have linearly independent restrictions to that plane. The primary source uses the plane equation together with two boundary equations and applies Cramer's rule. All nonzero determinants divide six, so every vertex is represented exactly with denominator 6Q.

The independent implementation eliminates one coordinate first and intersects pairs of planar half-planes. If the resulting inequalities are A_p y0+B_p y1<=C_p, the intersection has

    6y0 = (6/det)*(C_p B_q-C_q B_p),
    6y1 = (6/det)*(A_p C_q-A_q C_p).

It then checks every inequality exactly and reconstructs the third coordinate from the exact row sum. This independently confirms the denominator-six property and vertex coverage. No coordinatewise lower representatives are used in the signed polynomial calculation; the vertices of the enclosing polygon are evaluated exactly.

## Affine dependence on the depth variables

At a fixed tuple of enclosing-row vertices, every certificate polynomial is affine in a=(a_0,...,a_3). The primary program writes a_i=H_i-delta_i with

    0 <= delta_i <= H_i-L_i,
    sum delta_i = sum H_i-D.

It minimizes the resulting linear expression by allocating the fixed total delta to the smallest coefficients, subject to these capacities. This is the exact minimum over the box intersected with the sum hyperplane. Dropping the depth-order inequalities only enlarges the minimization domain and is safe.

The independent program expands the same polynomial at the lower endpoints instead:

    a_i=L_i+t_i,
    0 <= t_i <= H_i-L_i,
    sum t_i = D-sum L_i.

It allocates t to the smallest coefficients. It first tries a cheaper valid bound in which capacities are dropped; if that bound is inconclusive it performs the exact constrained minimization. The different expansion and contraction/subdivision rules yield a different proof forest.

In both implementations, one fixed pair (k,mu) must survive every row-vertex tuple in an accepted cell. The active-candidate lists implement this quantifier order correctly.

## Excursion cover

The full mixing-weight excursion inequality is used at two fixed rational weights. The exhaustive cases for M=max(b,c) are

    M <= .5456,
    .5456 < M <= .5828,
    .5828 < M <= .62.

The smaller excursion is respectively unrestricted by the central square, bounded by 868/1591 at the second case's lower breakpoint with t=1/2, and bounded by 204383000/408985269 at the third case's lower breakpoint with t=643/1000. Upward rounding gives .545569 and .499732. Thus the five exact outer rectangles are

    (.620000,.499732), (.499732,.620000),
    (.582800,.545569), (.545569,.582800),
    (.545600,.545600).

Each ordered pair denotes the upper corner of a rectangle starting at (0,0). Both orientations are included. Three complementary pairings give all 125 cap assignments, preserved by simultaneous relabeling when the depths are sorted.

## Primary signed-128 overflow audit for the principal target

Let Q=2^22, S=6Q, DQ=16939*Q/8192, and M=6(Q+DQ). Every retained row vertex has nonnegative coordinates with total M, so each coordinate is at most M. Let

    dmax = max(50*2*M^3, 81*S^3),
    V = 3*1000*dmax,
    threshold = (3524*Q-1000*(Q+DQ))*S^3,
    A = 2*1000*Q*S*M^2 + threshold,
    B = 4*1000*DQ*M*S^2,
    dbmax = max(A,B),
    coeffmax = V + 16*50*1000*M*S^2.

These bounds respectively dominate every cycle deficit, every weighted corner coefficient, each sign of the raw defect term, and each affine depth coefficient. The sum of the initial lower weights is at most 3DQ and the total allocated depth deficit is also at most 3DQ. Therefore every intermediate acceptance sum in the primary program has absolute value at most

    16*50*dbmax + 3*DQ*V + 3*DQ*coeffmax
    = 9557933276362451781774211861708800000
    < 2^123 < 2^127.

All determinants used in vertex construction involve two rows with entries in {-1,0,1} and one row of endpoint-sized constants, so their 64-bit intermediates are far smaller. The cover computations and depth contractions are also smaller than the preceding acceptance bound. Hence the principal native calculation has ample signed-128 headroom.

The independent checker uses Q=2^20, further reducing fourth-degree arithmetic magnitudes. Its admitted parameter bounds tn<=2000, td<=1000, 1.55<=theta<=1.63 and 2<D<=2.09 permit a deliberately loose common bound below 2^123 for its acceptance arithmetic as well. The optional GMP build eliminates these native polynomial overflow obligations entirely.

## Verification records

The principal 81/50 independent checker is `verify_chambers_independent.cpp`. Its native hard-case check at case 31 passed with 19867 nodes, 11740 proof leaves, 14 empty leaves, 4473 binary splits, 3640 ternary splits, 3321 defect leaves, and maximum depth 24. The GMP case-31 run also completed and agrees exactly with all those native counts.

All three disjoint principal ranges [0,42), [42,84), [84,125) have completed successfully. The exact record checker verifies that they cover every case from 0 through 124 exactly once, and that every per-case and aggregate tree identity holds. The totals are:

| Quantity | Independent complete proof |
| --- | ---: |
| Cases | 125 |
| Visited nodes | 3,726,330 |
| Polynomial proof leaves | 2,115,925 |
| Empty leaves | 3,132 |
| Binary splits | 1,095,614 |
| Ternary chamber splits | 511,659 |
| Leaves certified with a positive defect multiplier | 971,000 |
| Maximum subdivision depth | 28 |

The exact constants, complete per-case records, totals, and GMP agreement are collected in `independent_162_summary.json`, generated by `code/check_constants_and_records.py`. In this independent implementation, empty leaves include both depth contradictions and empty outer row polygons; the primary source counts an empty row polygon among successful proof leaves instead. The classifications should not be equated across the implementations.

An additional source review independently checked the new evaluator's signed certificate expansion, its lower-endpoint linear minimization, its capacity-relaxed quick bound, and its planar row-vertex construction. No soundness issue was found. The primary and independently structured checkers implement the same mathematical reduction, not two independent geometric proofs, and neither is a proof-assistant formalization. The main-threshold GMP execution covers case 31 only.

## Final source hardening

The finalized primary source `code/verify_162.cpp` freezes the principal constants, adds exact compile-time checks for the depth-gap and rational volume cap, and validates 0<=first<end<=125. I reviewed its diff against the audited exploratory source: the proof evaluator is unchanged. Its existing completed/progress runs use valid ranges. Coverage of a partial run remains explicitly identified by the terminal case range; a missing or incomplete range must never be summarized as a complete certificate.
