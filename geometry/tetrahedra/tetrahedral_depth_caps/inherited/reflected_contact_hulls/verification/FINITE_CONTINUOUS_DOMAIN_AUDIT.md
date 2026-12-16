# Independent manual audit of the finite verifier at theta = 327/200

## Scope and conclusion

Reviewed source:

`research/certificate/main_1635/code/verify_contacts.cpp`

SHA-256:

`2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b`

Its bytes agree with the primary verifier in the supplied support-coupling
archive.  The reviewed invocation parameters are

`TN=327, TD=200, DN=GN=16922, DD=8192`.

This is an independent manual review of the continuous-domain acceptance
logic and its arithmetic qualifications.  It does not rerun the complete
forest or formalize the geometry in a proof assistant.  No unsound acceptance
step was found for these fixed parameters.  A universal finite conclusion
additionally requires completed successful records for all 125 root cases;
selected cases and this audit alone cannot replace that coverage.

The numerical parameter changes preserve the structural arithmetic
invariants of the supplied audit.  The new `audit_constants.py` recalculates
the parameter-dependent auxiliary bounds and outward thresholds.  The
unmodified source has exploratory command-line parameters, so its arithmetic
audit must not be interpreted as covering arbitrary invocations.

## 1. Continuous coverage by the outer domains

There are three complementary edge matchings, and each of the five rational
rectangles is chosen independently.  The mapping in `cap(i,j)` assigns the
same base-five digit to each complementary pair, with the two rectangle
coordinates in opposite positions.  Thus cases 0 through 124 enumerate all
5^3 choices.

The cover constructor uses endpoint bounds b,c <= theta-1.  Its central
square side is rounded upward from 2(sqrt(theta)-1).  If both excursions
exceeded that side, their t=1/2 competitor would exceed theta.  The remaining
long-axis interval is split into two overlapping closed intervals.  For a
lower endpoint b0, each sampled rational t supplies the exact upper bound

`c <= (theta/(1+t*b0)-1)/(1-t)`.

The smallest of these bounds is rounded upward.  Sampling t here only
selects valid inequalities; it is not sampling of the geometric domain.
The five resulting rectangles are

`(635000,509546), (509546,635000), (596200,557285),`
`(557285,596200), (557400,557400)`, all divided by 10^6.

Depths are real numbers in closed rational boxes.  The updates in
`contract` retain every point satisfying nonnegativity, sorted depth order,
the fixed sum D, and the one-contact depth cap.  Five passes need not reach
a fixed point: stopping early only leaves a larger domain.

Depth bisection keeps the common endpoint in both children.  The three
minimum-index children cover all possible minimizing coordinates, including
ties.  The four minimum-value children cover

`(-infinity,1/8], [1/8,1/4], [1/4,3/8], [3/8,infinity)`.

All subdivisions therefore cover their parent.  Resource limits, depth
limits, and an unresolved smallest interval return failure.

## 2. Row polygons and their complete vertex enumeration

At a given depth box, each contact row lies in a fixed polygon of row sum
1+D.  Lower depth bounds occur only in lower inequalities; upper depth
bounds occur only in upper inequalities.  Nonlinear caps use ceilings before
being used as upper bounds, and subtracted caps use ceilings in lower
bounds.  Hence every actual row remains in its outer polygon.

If m is the selected minimum-coordinate index, the exact condition is

`Y_im - Y_ik <= a_m-a_k`.

The implementation replaces the right side by `hi_m-lo_k`, an upper bound.
Minimum-value bins are likewise relaxed by replacing the relevant depth
with its lower or upper box endpoint.  This is a safe enlargement even
though independently selected polygon vertices may not correspond to one
common depth vector.

Each polygon is the intersection of its sum plane with coordinate bounds
and at most two minimum-index half-planes.  Every vertex is therefore found
by adding two active boundary planes.  A nonempty bounded polygon, including
a line segment or a point, has such vertices.  All nonzero determinants of
these normal matrices are +/-1, +/-2, or +/-3.  The common coordinate scale
S=6Q therefore represents every vertex exactly, with Q=2^20.  Cramer's rule,
membership checks, and deduplication are exact.  An empty vertex list thus
proves the row polygon empty.

## 3. Pure-defect and pure-corner acceptance

`pure_defect` uses the raw identity

`d_ij = a_i*a_j - N_ij*N_ji`.

The N intervals are outward bounds.  The maximum of their bilinear product
over the rectangle is the maximum of its four endpoint products, even when
an endpoint is negative.  Since depths are nonnegative, replacing their
product by `lo_i*lo_j` gives a lower bound for d_ij.  An empty interval
proves the represented node empty.  Otherwise a lower raw defect sum at
least the certified cap is a valid contradiction.

The selected mutually minimizing pairs form a matching, so each row
participates in at most one pair.  `pure_defect_rows` first projects each
row polygon onto its single participating coordinate.  The defect sum is
separately affine in these coordinates and affine in the depths.  Its
minimum over the enlarged coordinate box occurs at coordinate endpoints.
For each such tuple, the greedy depth allocation computes the exact minimum
on the box intersected with the depth-sum hyperplane.  Its preliminary
`slack*largest` subtraction is a lower bound, so early acceptance there is
also safe.  Nonparticipating rows receive zero coefficients.

`pure_corners` keeps a single corner index fixed while checking every
three-row vertex tuple.  The corner polynomial is separately affine in its
three complete rows.  Thus a successful test proves that one fixed corner
is large throughout the node; it does not select a different corner for
each tuple.

The positive-part defect operation causes no affinity problem: all tests
use one fixed raw subset, whose sum is at most the sum of all positive
defects.

## 4. Mixed candidates: order of quantifiers

For the principal stage, the code chooses one candidate `(k,mu)` and then
tests that same candidate on every row-vertex tuple.  It accepts only if a
single candidate survives the complete universal loop.  This is the needed
order of quantifiers:

`exists fixed candidate, for every row tuple and every admissible depth`.

It is not the weaker and insufficient converse order.  The lazy tuple
cache stores a prefix of a fixed lexicographic enumeration.  When that
prefix is extended, `last_c3` still belongs to the last appended triple;
it is recomputed whenever the fourth-row index resets to zero.  Reusing the
cache across candidates therefore changes no determinant or quantifier.

For every fixed candidate and depth vector, the polynomial is affine in
each complete row separately.  Its validity at all tuples of polygon
vertices extends to the entire product of the outer polygons.

At a fixed row tuple, write t_i = hi_i-Q*a_i.  The constraints are

`0 <= t_i <= hi_i-lo_i`, `sum t_i = sum hi_i-DQ`.

The implementation minimizes the affine expression by assigning this sum
to the smallest coefficients first.  This is the exact linear-program
minimum for a capped simplex.  Its cheaper preliminary estimate assigns
every unit to the smallest coefficient without capacity restrictions,
which is a lower bound and can only make acceptance harder.

The candidate coefficients are nonnegative, with 0<=k_i<=3 and
0<=mu<=16.  Every candidate either has a nonzero corner weight or is the
pure-defect candidate with mu=1.  For actual admissible depths,
D-a_i>0 follows from the one-contact depth cap and D>2.  A putative
counterexample has all corner residuals negative and every fixed raw
defect sum below its cap; hence its candidate value is strictly negative.
An accepted everywhere-nonnegative candidate is therefore contradictory.

## 5. Threshold directions and numerical qualifications

The exact parameters are

`Q=1048576`, `S=6291456`, `DQ=2166016`, `RN=35343`, `CN=468627`.

Because GN=DN, the first endpoint in `budget()` equals its uniform budget.
The final minimum/maximum expression therefore returns the constant

`Rhat = ceil(Q*35343/10000)/Q`.

The finite alternative actually uses the corner threshold
`tau=Rhat^3/27 > 327/200` and the defect threshold
`C=468627/10^6 > 35343/10000-1-16922/8192`.
Consequently it implies the weaker thresholds required by the analytic
transfer.  These are outward roundings; no inward rounding is assumed.

All acceptance calculations use signed integer arithmetic.  The large
products are promoted to signed 128-bit arithmetic before multiplication.
For the fixed parameters, the invariant bounds D<2.1, 1+D<3.1, C<1,
Rhat<4, at most two matching edges, k_i<=3, and mu<=16 imply that the
absolute values of all principal partial sums are below

`105000 * 10^6 * Q * S^3 < 2^125 < 2^127`.

The independent endpoint-row defect stage is below
`67 * 10^6 * Q * S^2 < 2^92`.  Cramer determinants and row-membership
checks are below 2^29 in signed 64-bit arithmetic.  The parameter-dependent
support-budget numerators, their directed-division adjustments, the cover
constructor, and the depth cap expressions are recalculated by
`audit_constants.py`; all fit the appropriate signed range.  The larger
new cap sum is 1905000, and the audit uses that updated value.

Floating point is used only to display diagnostics and elapsed time.  The
proof does not depend on those displays, on a numerical optimizer, or on
sampled depths or contact coordinates.

## Remaining external obligations

The mathematical reductions from arbitrary convex bodies to the stated
contact domain must be established in the paper.  The support-gap
authorization at the base parameters must use the coefficient 2/11 (the
older coefficient 3/20 is insufficient there).  Complete coverage must be
confirmed from the new run records and their source provenance.  This
manual audit verifies the acceptance mechanism and exact parameter scope;
it is not a second full execution or a proof-assistant certificate.
