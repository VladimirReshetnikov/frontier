# Proof audit and completed result

## Statement established

For every three-dimensional convex body K, there is an enclosing tetrahedron
of volume at most cube_root(450) times the volume of K. Together with the
parallelepiped example,

    9/2 <= v_* <= cube_root(450) = 7.663094323935531...

The exact value of v_* is not determined.

## Geometric layer

The paper supplies proofs of the following ingredients rather than relying
on an unexamined numerical endpoint in an earlier report:

1. Existence of a minimum-volume enclosing tetrahedron and facet-centroid
   contact, giving P subset K subset -3P and m(K)=27|P|.
2. The four-normal volume formula, the mixed-area grouping inequality,
   and the corner determinant bound, including limiting cases with zero
   contact gaps.
3. Individual and complementary paired-excursion bounds, with nonnegative
   weights on actual facet measures.
4. Product-support points and the uniform depth-gap implication
   L<=3+e => r^3/27>=2(1-e)^3 for 0<=e<=9/100.
5. Normalization retaining total contact depth 2+e. The minimum-enclosure
   assumption remains attached to the original body K, not the interpolated
   body B.
6. The pair-defect volume estimate from projected lower-left chains and
   the mixed-volume identity.

The inherited product-support, corner, paired-excursion, and defect
arguments are attributed to the supplied reports. The new certificate
retains depth in the row sums and combines corner residuals with raw defects
on a fixed subset of edges in each minimum-coordinate chamber.

## Exact constants

    theta = 81/50
    e = 555/8192
    D = 16939/8192
    R = 881/250

The exact positive margins are

    2(1-e)^3 - theta = 2910365093/6871947673600
    R^3 - 27 theta = 360341/15625000.

The raw defect allowance is R-(1+D)=467201/1024000. The five excursion
rectangles cover the complete complementary-pair domain by exact rational
inequalities using mixing weights 1/2 and 643/1000.

## Finite proof and quantifier order

For a fixed nonnegative weight vector k, multiplier mu, and edge subset J,
the certificate is

    Phi = sum_i k_i (D-a_i) (T_i-theta)
          + mu [sum_{ij in J} d_ij - (R-1-D)],

where

    d_ij = a_i Y_ij + a_j Y_ji - Y_ij Y_ji.

Every hypothetical counterexample makes Phi strictly negative. The
certificate is separately affine in the contact rows and affine in the
depths when the rows are fixed. The depth objective is minimized over the
box intersected with its exact sum plane. One fixed candidate must survive
every row-vertex tuple in an accepted cell. Choosing a different candidate
at each tuple would not suffice, and neither verifier does that.

Depth boxes, enclosing row polygons, and closed minimum-coordinate chambers
cover continuous real domains. No proof decision samples only a numerical
mesh. All divisions are exact or rounded in the safe direction. Unresolved
terminal boxes cause failure.

## Completed main verification

| Quantity | Primary | Independent |
|---|---:|---:|
| Cases | 125 | 125 |
| Depth endpoint scale | 2^22 | 2^20 |
| Visited nodes | 3,702,260 | 3,726,330 |
| Proof-leaf counter | 2,080,422 | 2,115,925 |
| Empty-leaf counter | 3,962 | 3,132 |
| Binary splits | 1,151,493 | 1,095,614 |
| Ternary splits | 466,383 | 511,659 |
| Selected positive-defect certificates | 986,553 | 971,000 |
| Maximum depth | 29 | 28 |

The primary proof-leaf counter includes empty outer row polygons; its empty
counter counts depth contraction failures. The independent empty counter
includes both kinds of emptiness. A selected positive-defect certificate
does not establish that every possible zero-defect certificate would fail
on the same cell.

The final record checker confirms complete case coverage, all tree/forest
identities, exact analytical constants, integer-range estimates, and the
byte identity of the proof engines before and after theorem parameters were
frozen. Its output is `verification/all_records_checked.json`.

The independent program uses a different row-vertex algorithm and a
different affine-depth expansion. Its GMP arbitrary-precision run on main
case 31 exactly reproduces the native counts. This is a selected-case
cross-check, not a claim that the entire main proof was run in GMP.

## Scope and remaining limits

The geometric proofs and both source implementations were separately
reviewed. The native integer range is bounded explicitly; the primary
audit's conservative bound is below 2^125, and a sharper exact record audit
gives a 123-bit bound, both below the signed 128-bit limit. The independently
implemented checker completes the entire finite alternative.

This work has not been formalized in a proof-assistant kernel and does not
claim external peer review or exhaustive bibliographic priority. The Latin
contact example in the paper is an obstruction to a specified weaker
relaxation, not an extremal body or a counterexample to the enclosure
theorem.
