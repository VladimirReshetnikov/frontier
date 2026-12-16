# Mathematical verification scope

The paper's new upper bound is analytic. The following points were checked in deriving and independently reviewing it.

## Global minimality and normalization

- A minimum enclosure exists for every full-dimensional compact convex body.
- Its facet centroids belong to the body by a feasible facet variation.
- Affine normalization gives P contained in K contained in S = −3P, with |P| = 8/3 and m(K) = 72.
- The opposite tetrahedron is formed using actual support values. Every facet therefore meets K.
- Its scale is L = V(P,P,K)/|P| and obeys 3 <= L <= r = |K|/|P|.

## Tilted competitors

- Each normal quadruple sums to zero and has determinant magnitude 1−3 alpha.
- The volume formula has denominator 6(1−3 alpha).
- Support subadditivity uses only nonnegative coefficients.
- Averaging the four support sums produces B+3−alpha(2B+9−3L).
- Every competitor is a genuine enclosure. Its volume is compared with the global minimum.
- No symmetry assumption or volume-preserving symmetrization is used.

## Directional contact

- The omitted vertex minimizes the affine functional; the selected facet centroid maximizes it among all four centroids.
- The general admissibility condition for the finite tilt is k h <= 1, not k < 1.
- Product minimization over retained triples is a two-variable endpoint calculation with positive factors.
- The lower theta branch uses log-concavity and two endpoint products.
- The upper theta branch uses a feasible interior tilt followed by the boundary choice k = 1/h.
- Tightness of the omitted facet supplies h >= theta−2 in the upper branch.
- The two transition parameters are correctly ordered.
- Convexity provides an upper chord for the boundary deficit, and the supporting-facet cap handles the remaining interval.
- The final pointwise inequality rearranges into an ordinary Minkowski inclusion with nonnegative scales; no fictitious convex body with a negative scale is introduced.

## Monotonicity and certificate

- The error parameters vary with L until the final endpoint comparison.
- Their derivatives are used only on 3 < L <= R. Continuity handles L = 3.
- The comparison function is decreasing under the exact stated hypotheses.
- The lower bound B > b is obtained from one fixed rational tilted competitor parameter.
- Every squaring step has positive sides.
- All finite inequalities use exact Fraction arithmetic in verify.py.
- The reported theorem uses 67500/7673. Nearby numerical optimization values are explicitly exploratory.

## What this verification does not assert

The archive is not a Lean, Rocq, or other proof-assistant formalization. The exact checker validates arithmetic, not the geometry. The bibliographic search is targeted rather than exhaustive. The paper does not resolve the 9/2 conjecture or claim optimality of the new upper bound.

