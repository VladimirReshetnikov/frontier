# Independent audit of the 1.621 certificate

Audited source: `code/primary_executed.cpp`, SHA-256
`e36864bb8d6d9d97ccd861724fb3307eb894b32679f1534b1738e61d90079057`.
This audit concerns the source and constants, not completion of its full traversal.
Complete execution is a separate proof component, recorded in the full-run summary.

## Parameters and analytic authorization

The target is theta = 1621/1000, retained gap e = 4455/65536,
D = 2+e = 135527/65536, and R = 3525/1000 = 141/40.
The improved gap polynomial is

F(e) = 2 - 6e + (1797/275)e^2 - (234/55)e^3 + (4/3)e^4.

This is identically
2[(1-e)^3 + (3(7/10-e)^2 - 2e + 2e^2/3) 2e^2/11].
The independently checked excess is

F(e)-theta = 11923517034407327 / 576460752303423488000 > 0.

The restrictions e <= 7/100 and theta <= 4107/2500 hold.
R^3 - 27theta = 2133/64000 > 0, and (3524/1000)^3 < 27theta.
The included Python audit uses exact rational arithmetic for these decisions.

The capped-support-contact argument in `the capped-contact section of the paper`
was independently read: the logarithm bound, initial X_j < 27/20 bound,
variance cap 3171/1250, bootstrap to X_j < 21/20, and comparison
11/2 - 66591/12500 - 2(307/300)(7/100) = 2209/75000 > 0
are consistent. The use of original-depth one-contact caps is essential and
is justified by the same elementary corner lemma applied before normalization.

## Excursion cover

The five rectangles, with a common denominator 1,000,000, are

(621000,500380), (500380,621000),
(583700,546340), (546340,583700), (546400,546400).

For the central square, (1+0.5464/2)^2 >= theta.
For the two noncentral bands, the independently located mixing weights are
1/2 and 643/1000. The exact unrounded small caps are respectively
1739/3183 and 2456809000/4909889187; the stored caps round upward.
The cap computation selects a minimum among individually valid upper bounds.
It does not need to find the optimal continuous mixing weight.
All three complementary matchings receive one of the five rectangles, giving
125 closed cases. There is no sampling of the excursions themselves.

## Row polygons and depth boxes

The depth contractions use only necessary conditions: ordering, nonnegativity,
the exact sum D, and the lower-endpoint elementary depth cap. Removing a
reversed interval is sound; a finite number of contraction passes need not
reach a fixed point.

Each row polygon retains its exact sum 1+D, with lower bounds rounded downward
and upper bounds rounded upward. In a selected minimum-coordinate chamber,
the inequality Y_im-Y_ik <= a_m-a_k is replaced by the safe box inequality
Y_im-Y_ik <= hi_m-lo_k. Thus the polygons are outer relaxations.
Every vertex of the polygon is the intersection of the sum plane with at
least two independent constraint boundaries. The code enumerates all such
pairs, applies Cramer's rule, and checks every original polygon inequality.
The scale S=6Q clears the possible determinants (1, 2, 3 and their negatives).
An absent polygon vertex certifies that this compact polygon is empty.

## Certificate and exact minimization

For the reciprocal minimum-coordinate edges J, put

E_J = sum_{ij in J}(a_i Y_ij + a_j Y_ji - Y_ij Y_ji).

The certificate is

Phi = sum_i k_i(D-a_i)(T_i-theta) + mu(E_J-(R-1-D)).

The subtraction is a signed raw defect; no positive-part operation is
silently applied at row vertices. Each product uses at most one variable
from each row, hence Phi is affine separately in each row at fixed depths.
Minimizing over the product of row polygons therefore reduces to their
vertex tuples.

For a fixed row tuple, Phi is affine in the depths. Writing a_i=hi_i-delta_i,
with sum delta_i=sum hi_i-D, the code forms the exact constant term and four
coefficients. Allocating the remaining mass greedily to the smallest
coefficient is the exact minimum over the box intersected with the sum
hyperplane. Ignoring ordering at this stage enlarges the domain and is safe.
The scaling factor in the integer calculation is RD*TD*Q*S^3 > 0.

The candidate set has 91 original pairs (13 corner weight vectors times seven
mu values), 12 permutations of (7,11,20,20) with mu=54, and 12 permutations
of (1,2,3,3) with mu=11: 115 distinct pairs. Every k is nonnegative and nonzero,
and every mu is nonnegative. The maximum entries are k_i=20 and mu=54.

A candidate survives only after passing every row tuple. The cache retains
one previously successful pair (k,mu); it is rechecked from scratch on the
whole current box. It never retains prior geometric inequalities or partial
row-tuple results. Even a cached mu>0 tested in a chamber with J empty is
sound, because E_empty=0 and the same valid defect upper bound remains
available. Caching affects speed and the first selected witness, not validity.

## Finite coverage and arithmetic

A longest depth interval is divided into two closed overlapping intervals.
A minimum-coordinate chamber is divided into its three possible minimizing
indices; ties are covered more than once. Both mechanisms cover the parent.
Failure at a precision or depth limit is reported as failure, never acceptance.
The unused fine-cover arrays and cap-refinement counters in the current source
do not authorize any acceptance and can be removed when the final source is frozen.

For these fixed parameters, Q=2^20, S=6Q, every retained row entry is in [0,4S]
and a corner sum is at most 128S^3. Hence
|TD*C-TN*S^3| <= 129621S^3.
A reciprocal-edge set is a matching with at most two edges, each row sum in
the defect part is at most 4S, and the pair-product sum is at most 32S^2.
Using these deliberately loose bounds, the sum of absolute bounds for the
initial corner contribution, defect contribution, and all greedy corrections
is

18108201585829315086613826796257280000 < 2^124 < 2^127.

Thus every accepting signed 128-bit expression is safe. Row-vertex determinant
calculations involve at most one column of quantities of order Q and two
columns with entries 0 or +/-1; their intermediates fit signed 64-bit values.
Cap construction and rational floor/ceiling products are much smaller than
the acceptance bound. The division helper correctly implements mathematical
floor for negative numerators and positive denominators.

These bounds apply to the specified parameters, not arbitrary command-line
integers. The final standalone verifier should freeze the parameters or reject
parameter choices outside its audited scope.

## Resulting endpoint and completed traversal

The full traversal subsequently passed all 125 cases, with 4,377,633
visited nodes and zero unresolved leaves. The completed record is in
`verification/summary.json`; the source and arithmetic audit below is
separate from that completion record.

New: 9(1000/1621)^(1/3) = 7.661518204120625302902429294837...
Old: 9(50/81)^(1/3) = 7.663094323935531065986255284330...
Decrease: 0.001576119814905763083825989492...
Fraction of former interval width above 4.5 removed: 0.000498284165280519...

The arithmetic script `code/audit_constants.py` independently produces
`verification/constants_checked.json`. It explicitly does not claim to establish
completion of the 125-case traversal.
