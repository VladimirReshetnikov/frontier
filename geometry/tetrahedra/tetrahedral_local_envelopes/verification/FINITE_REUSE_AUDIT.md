# Independent audit of the inherited finite alternative

## Scope

Reviewed `verify_contacts.cpp` from the reflected-contact-hulls attachment.
Its SHA-256 is
`2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b`.
The finite invocation has

```
TN=327, TD=200, DN=GN=16922, DD=8192, Q=2^20.
```

No unsound acceptance step was found for these parameters. The new
`audit_inherited_forest.py` reads every supplied primary record without
modifying the attachment, checks the source and all 125 log hashes,
parameters, root coverage, exit codes and tree accounting. Fresh selected
replays are separately identified in `inherited_forest_audit.json` and
`selected_replay.json`. They do not constitute a new full traversal.

## Exact theorem available to the new paper

Let `theta0=327/200`, `D0=8461/4096`, `R0=35343/10000`, and let depths
`a0 >= a1 >= a2 >= a3 >= 0` sum to `D0`. For every one of the 125 root
rectangle assignments, suppose a zero-diagonal nonnegative matrix Y has
row sums `1+D0` and, for `i != j`, satisfies

```
Yij >= max(0, ai+aj-cij),
Nij := Yij-aj <= min(1, theta0/(1+ai)),
(1+ai)^2 <= 3 theta0.
```

The paired-excursion cap rectangles are the five pairs

```
(635000,509546), (509546,635000), (596200,557285),
(557285,596200), (557400,557400),
```

all divided by 1,000,000 and chosen independently for the three
complementary matchings. Then the executed source establishes at least
one of

```
max_m Tm >= tau0,
sum_{i<j} max(ai aj-Nij Nji,0) >= C0,
```

where the corner polynomial `Tm` is the sum of the two directed 3-cycles
on the three indices other than m, and

```
Rhat0 = 3705983/1048576,
tau0  = 50899119362977097087/31128880624384868352,
C0    = 468627/1000000.
```

In particular `tau0 > theta0` and `C0 > R0-1-D0`. The simpler disjunction
with thresholds `theta0` and `R0-1-D0` is a valid consequence. It is safer
to state the exact disjunction first and make this implication explicit.

### Independence from geometric depth authorization

The primary source has no startup check involving a support-gap lemma.
Its finite assertion is an algebraic statement on the displayed domain.
A new geometric construction can therefore reuse it whenever it places
its contact array in this domain and excludes its conclusions. It does
not need to repeat, inherit, or improve the old proof that a particular
body initially reaches `D0`.

At `GN=DN`, the full support budget in `budget()` is exactly
`ceil(Q R0)`. The first of its two endpoint budgets is also exactly
`ceil(Q R0)`. Consequently

```
min(full, max(endpoint1,endpoint2)) = full
```

for every box. Thus the theorem uses one constant corner threshold, even
though the implementation retains formulas for a more general parameter
regime.

## Continuous-domain soundness

1. The cap constructor uses exact rational product inequalities. Its
   selection of a rational support weight is a selection of a valid
   inequality, not sampling of possible convex bodies. The five closed
   rectangles cover the complementary-pair region; their 125 products
   include every orientation needed after sorting the depths.

2. `contract()` uses outward endpoints for the sorted nonnegative depths,
   their exact fixed sum, and the one-contact quadratic depth cap. Five
   passes suffice for soundness; a failure to reach the tightest possible
   fixed point merely leaves a larger box.

3. Each row is enclosed in a polygon in the plane of row sum `1+D0`.
   The minimum-coordinate chamber is a chamber for `Nij`, so its exact
   relation `Yim-Yik <= am-ak` is relaxed to `hi_m-lo_k`. Coordinate caps
   and minimum-value bins also use the appropriate outward endpoints.

4. A polygon vertex is obtained by intersecting the sum plane with two
   active inequalities. The only possible nonzero normal determinants
   are `+/-1`, `+/-2`, `+/-3`; scale `6Q` makes all candidate vertices
   integral. Complete enumeration and exact membership tests handle
   full polygons, segments and singleton polygons. An empty vertex list
   therefore certifies emptiness.

5. A selected matching J supplies raw defects whose sum is at most the
   sum of all positive defects. For any selected pair,

   `ai aj-Nij Nji = ai Yij + aj Yji - Yij Yji`.

   The interval test lower-bounds this quantity, including all possible
   signs of N. The row-endpoint test uses separate affinity in the four
   participating coordinates. A fixed corner is likewise separately
   affine in its three complete rows.

6. The main candidate is, up to one common positive integer scale,

   `sum_m km (D0-am)(Tm-tau0) + mu (EJ-C0)`.

   Its coefficients are nonnegative; each candidate is nonzero. Since
   the quadratic depth cap gives `am < D0`, every counterexample makes
   this expression strictly negative. At each node the source chooses
   one fixed candidate and tests it on **all** row-vertex tuples. It
   does not choose a different candidate for each tuple. For each tuple
   it minimizes the remaining affine depth dependence exactly over the
   box intersected with the fixed-sum plane, by greedy allocation to
   the least coefficients. The cheap preliminary estimate is a lower
   bound on that minimum.

7. Every split uses closed children covering its parent. The minimum
   index split covers ties, as do the adjacent minimum-value bins.
   Resource limits and unresolved minimal boxes return failure; they
   never count as acceptance.

## Integer range qualification

The stated parameter set satisfies `D0<2.1`, `1+D0<3.1`, `C0<1`,
`Rhat0<4`, `km<=3`, `mu<=16`, with at most two matching pairs. The source's
principal intermediate partial sums have the conservative envelope

```
105000 * 10^6 * Q * (6Q)^3 < 2^125 < 2^127.
```

The row-endpoint defect stage is below `67 * 10^6 * Q * (6Q)^2 < 2^92`.
Cramer determinants and row membership arithmetic fit well within signed
64-bit integers; all large products in candidate evaluation are promoted
before multiplication. These conclusions concern the fixed inherited
parameters, not arbitrary exploratory invocations of the command-line
program. The attachment's arithmetic audit supplies further conservative
parameter-by-parameter bounds, all consistent with this review.

## Reproduction and exploratory test

The local selected replay covers primary cases 42 and 124 and independent
native case 124. The recorded counters should match the supplied source
records exactly, apart from execution times. The audit script reports
which complete fresh replays are actually present.

A separate exploratory primary run at `theta=409/250=1.636` and
`D=GN=16920/8192` passed case 124 with 61,228 nodes in approximately
16.8 seconds. No other case at that new parameter set was completed;
there is no new universal finite conclusion at 1.636. It should not be
included as proof evidence for the paper's main bound.
