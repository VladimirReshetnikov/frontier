# Proof obligations and verification scope

## 1. Comparison baseline

The retained-depth attachment proves the stronger supplied upper bound,
`450^(1/3) = 7.6630943239355315...`. The reflected-budget attachment has the
weaker numerical endpoint `9*(200/319)^(1/3)`, but its mixed-volume formulas
contribute to the present analytic transfer. The comparison in the paper uses
the final conclusions of both attachments.

## 2. Analytic reduction

The paper reconstructs existence and facet-centroid contact for a minimum
enclosure, affine normalization `P subset K subset -3P`, mixed-area competitor
grouping, the corner inequality, complementary-excursion inequalities and
the pair-defect mixed-volume bound. The reduction is valid for arbitrary
compact convex bodies with nonempty interior. Polytope approximations and
degenerate contact configurations are handled explicitly.

The new support-optimality argument is evaluated at actual original depth
contacts. Under the target counterexample it proves
`d_i < t - (3/20)t^2`. Its rational variance and Cauchy margins are checked
exactly. This conditional lemma must not be stated as an unconditional bound
for bodies outside its hypotheses.

## 3. Which parameters were actually verified

The complete new finite forest uses:

```text
theta_0 = 163/100
D_0 = gap_depth = 16929/8192
kappa_0 = 1
R_0 = 35307/10000
Q = 2^20
S = 6*Q
Rhat_0 = 57847/16384
corner threshold = Rhat_0^3/27 > theta_0
defect threshold = 464172/10^6 > R_0 - 1 - D_0
```

The finite numerical gain comes from the stronger depth gap, retained depth,
minimum-index/value subdivisions, expanded fixed weights and exact pure-defect
stages. Since `kappa_0=1`, that traversal does not exploit a strict gain from
the omission-specific reflected budgets or the transported-original-defect
formula. Both stronger formulas are proved separately. The final analytic
transfer does use a reflected uniform budget with `kappa<1`.

## 4. Continuous coverage and acceptance quantifiers

Five complementary-excursion rectangles give `5^3=125` cases. Every ordered
depth vector is covered by closed interval boxes. Every minimum index and
the four closed minimum-value bins are covered, including ties and bin
boundaries. Outer row polygons enlarge the feasible domain; they do not
replace real coordinates by sampled grid points.

The main combined predicate is:

```text
there exists one fixed nonnegative candidate
such that every row-vertex tuple has nonnegative exact affine-depth minimum.
```

The candidate cannot change with the row-vertex tuple. Separate affinity
then extends the certificate to the complete product of polygons. The lazy
candidate-first cache preserves these quantifiers and all acceptance
predicates. Its cheap affine bounds are valid lower bounds; a negative cheap
bound always falls through to exact capacity-constrained minimization.

Direct raw-contact interval leaves retain the actual coupling between a
coordinate and its minimum-value bin. Their proof applies to the coupled
branch, not necessarily to the larger independent polygon product. The paper
distinguishes these leaves from the reduced endpoint and full polygon-vertex
stages. Empty polygons or empty raw intervals are valid infeasibility leaves.

## 5. Complete primary execution

All 125 cases passed, with 8,778,238 visited nodes and zero unresolved leaves.
The nine ranges are disjoint and exhaustive. Every log has a completion
record, and the sum and branching identities are checked per range and in
aggregate. Source and log hashes are recorded in the run manifest.

Frozen source SHA-256:

```text
2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b
```

The supplied executable was compiled with `g++ -O3 -std=c++17`, with assertions
enabled. The archived source, rather than a platform-specific executable,
is the reproducible deliverable.

## 6. Arithmetic

All primary decision arithmetic is integral, with directed division and
outward rounding. The largest principal partial-sum envelope is
`105000*10^6*Q*(6Q)^3 < 2^125`; auxiliary budget numerators, including ceiling
adjustments, are below `2^115`; the 64-bit row-geometry expressions are below
`2^29`. The detailed source-level argument is in
`verification/audits/ARITHMETIC_AUDIT_MAIN.md`.

The independent source has its own arithmetic audit. Arbitrary-precision
polynomial arithmetic was actually run for its case 124. This is additional
evidence, not a substitute for the main source's range proof.

## 7. Independent implementation

The independent engine changes the endpoint grid, polygon construction,
depth-contraction schedule, objective expansion and several outer bounds.
It passes cases 42 and 124. Its GMP case 124 agrees with the native case in
every recorded node, leaf, split, defect and maximum-depth counter. Optimized
and preceding native implementations also agree on both selected cases.

The scope is exactly two independent native cases and one GMP case. No full
independent 125-case traversal is claimed. The complete primary forest is
the finite premise of the main theorem.

## 8. Final analytic transfer

The final target is `326001/200000 = 1.630005`, using
`e=33273/500000`, `Gamma=1033273/500000`,
`kappa=264515625/264517888`, and `R=176531/50000`.

The complementary-excursion cover is transferred using the **normalized
excursions** `b_ij(B)=lambda*b_ij(K)`. Contact caps, corner budgets and positive
defect budgets all transfer with positive exact rational margins. Some
margins are smaller than `1/Q`; this is harmless because the finite proof
covers real coordinates by outward polygons. It is not a grid sampling proof.

The final contradiction uses weaker thresholds than those actually excluded
by the primary program. The larger rounded thresholds therefore strengthen
the available finite alternative; they are not inward numerical assumptions.

## 9. Inherited certificate transfer

A separate result optimizes the transfer of the supplied `theta_0=81/50`
certificate, giving approximately `7.6627595499657087`. Its finite premise
is inherited, and its supplied records were checked for completeness and
consistency. The new stronger main result does not use that older finite
forest as a premise. Exact rational root isolation and all transfer
comparisons are supplied for this secondary result.

## 10. Limits of the conclusion

The proof improves the upper endpoint relative to the supplied reports.
The cube still gives the lower endpoint `9/2`. The exact extremal constant
and the parallelepiped extremality question are not settled here. No
exhaustive worldwide priority claim or proof-assistant formalization is made.
The paper includes future directions without claiming that incomplete
searches or successful selected cases prove further universal constants.
