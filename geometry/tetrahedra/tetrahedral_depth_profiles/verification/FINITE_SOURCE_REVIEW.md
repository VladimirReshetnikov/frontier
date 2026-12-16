# Independent review of the inherited finite contact verifier

## Conclusion and precise scope

The full primary C++ source was read and reviewed at the final finite parameters

```
(TN, TD, DN, DD, GN) = (41, 25, 16928, 8192, 16928).
```

No unresolved soundness defect was identified in its domain coverage,
certificate quantifiers, row vertex enumeration, depth minimization, or native
integer arithmetic. The conclusion is restricted to these parameters and to
the source with SHA-256

```
5c93ff1ff9ad3c61b880094deb7a4962cedebe095cc0f48893b65809935d430c.
```

The accompanying `audit_finite_source_independent.py` imports no supplied
verification module. It independently reconstructs the exact thresholds, cap
rectangles, possible row determinants, and numerical arithmetic envelopes. Its
result is `finite_source_independent.json`, with status `PASS`. The review is
an implementation and mathematical source audit; it is neither a new finite
traversal nor an execution-record audit. Those are separate dependencies.

To replay the short companion in a relocated package, pass the source path:

```sh
python3 audit_finite_source_independent.py path/to/verify_contacts.cpp
```

## 1. Parameters and the constant support budget

Write `Q=2^20`, `S=6Q`, and `CD=FD=10^6`. The startup arithmetic gives

```
D0   = 529/256,
R0   = 35379/10000,
Rhat = 1854879/524288,
tau0 = Rhat^3/27 = 236364902385199757/144115188075855872,
C0   = 235747/500000.
```

Here `R0` is the first multiple of `10^-4` with `R0^3 >= 27(41/25)`;
the inequality is strict. `Rhat=ceil(Q R0)/Q`, and
`C0=ceil(FD(R0-1-D0))/FD`. Thus the actual alternative established by a
successful traversal is a corner determinant at least `tau0`, or a sum of
positive pair defects at least `C0`. Both thresholds are slightly larger than
the weaker thresholds `41/25` and `R0-1-D0` used in the reflected transfer.

The specialization `GN=DN` matters. Both row shifts disappear, the contraction
test is exactly the necessary depth cap `(1+a_i)^2 <= 3 theta0`, and the defect
initializer is the upward-rounded raw budget just stated. In `budget()`, the
uniform expression and the first endpoint both equal `ceil(Q R0)`. Therefore

```
min(full, max(endpoint(DN,GN), endpoint(...))) = full
```

identically. The corner budget is constant on every depth box. The second
endpoint is still evaluated by C++; its arithmetic is included in the audit.
This prevents reliance on an unevaluated or unverified generic contraction
formula in this parameter specialization.

## 2. Coverage of complementary excursions and depth boxes

The five cap rectangles, with denominator `10^6`, are

| First cap | Complementary cap |
|---:|---:|
| 640000 | 512816 |
| 512816 | 640000 |
| 600650 | 561200 |
| 561200 | 600650 |
| 561300 | 561300 |

For a complementary pair `(b,c)`, every residual counterexample satisfies
`(1+t b)(1+(1-t)c) <= theta0` for all `0<=t<=1`. In particular both
coordinates are at most `theta0-1=0.64`. If both are at most `0.5613`, the
central rectangle applies. Otherwise orient the pair so that the first
coordinate is larger. Partition its possible range into the closed bands
`[0.5613,0.60065]` and `[0.60065,0.64]`. At fixed `t`, the permitted upper
bound for the other coordinate decreases as the first coordinate increases.
Applying the inequality at the lower band endpoint and rounding upward gives
the other two rectangles. The selected exact supporting weights are `1/2`
and `321/500`; their transposes cover the opposite orientation. The finite
search over weights selects valid necessary inequalities; it is not used as
sampling evidence about the continuous excursion region.

The three complementary pairings give `5^3=125` root cases. The implementation
decodes the three base-five digits consistently for `(01,23)`, `(02,13)`, and
`(03,12)`. Descending relabeling of the depths causes no loss because all
rectangle orientations are included.

The initial depth box contains every ordered nonnegative depth vector of sum
`D0`. Every operation in `contract()` is necessary: nonnegativity, the common
upper bound `D0`, descending order, the fixed sum, and the individual depth
cap. Five passes need not reach a fixed point; this affects efficiency only.
Every discarded box is empty of feasible depth vectors. A box surviving the
routine has `sum(lo)<=D0 Q<=sum(hi)`, so the later greedy depth allocation is
well defined. The bounds are closed. Binary splits share their midpoint,
minimum-index children include all ties, and the four bins cover the whole
possible minimum-coordinate range with shared endpoints. Splitting only the
first three depths is sufficient because the fourth is fixed by the sum;
failure to refine enough returns failure rather than an acceptance.

## 3. Row relaxations and exact vertex enumeration

For each row, the three off-diagonal coordinates have fixed sum `1+D0`.
Their outward bounds are

```
Y_ij >= max(0, lo_i+lo_j-ceil(Q c_ij))/Q,
Y_ij <= hi_j/Q + min(1, ceil(theta0 Q^2/(Q+lo_i))/Q).
```

These inequalities enlarge the row domain of every depth vector in the box.
If `j` is the selected minimum of `N_ij=Y_ij-a_j`, the difference constraints
are also outward: `Y_ij-Y_ik <= hi_j/Q-lo_k/Q`. Binning the minimum adds the
appropriate outward lower and upper constraints. No correlation discarded by
these relaxations is needed for soundness.

There are at most eight row inequalities in addition to the sum equation.
The source intersects every pair of boundary planes with that equation.
Independently enumerating all possible normal pairs gives determinants
`0,+/-1,+/-2,+/-3`, so the common coordinate scale `S=6Q` is exact. The
membership tests are exact integer comparisons. A nonempty bounded polygon,
including a segment or point, has a vertex with two active independent
inequalities modulo its sum plane. Thus enumeration covers degenerate rows
as well. An empty returned vertex list proves the relaxed row domain empty.
There are at most 28 vertices per row and at most `28^4=614656` four-row
tuples.

## 4. The three early acceptance stages

The mutually minimizing pairs form a matching: each row has one selected
minimum index, so each index belongs to at most one reciprocal pair. For
such a pair,

```
delta_ij = a_i*a_j - N_ij*N_ji
         = a_i*Y_ij + a_j*Y_ji - Y_ij*Y_ji.
```

The sum over this fixed matching of raw defects is at most the sum of all
positive defects. This inequality holds regardless of the signs of individual
raw defects and justifies using the matching in every defect certificate.

The first pure-defect stage bounds each `N` in an outward interval. The
maximum of its product with the opposite coordinate occurs at one of the four
rectangle corners. Subtracting that maximum from the lower bound
`lo_i*lo_j` gives a valid lower bound for the raw defect. An empty interval
proves the whole current chamber empty. The comparison is correctly scaled
as `FD*lower >= CN*Q^2`.

The pure-row-defect stage uses only the one relevant coordinate of each
participating row. Its extrema over a row polygon are attained at enumerated
vertices. The matching defect is affine in the depths and separately affine
in each of these four row coordinates. Checking the 16 endpoints of their
coordinate intervals is therefore sufficient. At each endpoint tuple,
minimization over the depth box and sum plane is exact: set
`t_i=hi_i-Q*a_i`, allocate their prescribed total slack in descending order
of the row coordinate, and respect each interval capacity. Discarding the
descending-depth constraint only enlarges the domain. The preliminary
largest-coordinate test is a valid lower bound for this same minimum.

The pure-corner stage fixes one corner index first and checks every tuple of
the other three row vertices. The determinant is separately affine in those
rows. Passing therefore proves that this fixed corner is at least `tau0`
throughout the product of row polygons. The index is not chosen separately
at each tuple.

## 5. Mixed candidate quantifiers and depth minimization

Each candidate has fixed nonnegative corner weights `k_i` and defect weight
`mu`. The expression it certifies is

```
sum_i k_i (D0-a_i) (27 T_i-Rhat^3)
    +27 mu (DE-C0),
```

where `DE` is the raw matching defect sum. If all four corner alternatives
and the positive-defect alternative fail strictly, this expression is
negative. The factors `D0-a_i` are strictly positive in the retained domain:
`D0>=2`, whereas the depth cap gives `a_i<1.225`. Every candidate either has
a nonzero corner weight or is the pure-defect candidate with `mu=1`.

At a fixed row tuple the expression is affine in the depths. The source
starts at the upper depth corner and minimizes over the box intersected with
the sum plane by allocating slack to the smallest affine coefficients. This
greedy procedure is exact. Its preliminary minimum-coefficient test is a
valid lower bound and is safe when it accepts.

For fixed depths the expression is affine in each entire contact row
separately. Thus one fixed candidate that works at every row vertex tuple
works on the full product of relaxed row polygons. The implementation has
the required quantifier order: the outer loop chooses a candidate; its inner
loop must pass every tuple before accepting. Choosing different candidates
at different tuples is not used.

The lazy tuple cache stores a contiguous lexicographic prefix. Its fourth
index changes fastest. The cached corner omitting the fourth row is
recomputed exactly when that index is zero; otherwise the first three rows
have not changed. A resumed cache extension after another candidate fails
therefore remains correct. Cache reuse changes neither the mathematical
expression nor its quantifiers.

## 6. The multiplier extension

Relative to the inherited source, the only source change is a late block
which copies each original zero-defect-weight candidate and assigns it one
of the values `24,32,40,48,64`. It snapshots the original candidate count
before appending, so newly appended entries are not recursively copied.
All copied corner weights are unchanged, remain nonnegative, and are at most
3. The extra defect weights are nonnegative. Consequently the extension
adds valid opportunities for a certificate and changes no acceptance
inequality or domain condition.

The largest defect weight is now 64, which requires a new arithmetic bound;
the old bound for maximum weight 16 cannot simply be reused.

## 7. Signed arithmetic, including partial sums

The source uses signed 64-bit integers for coordinates, parameters, and small
coefficients, and signed 128-bit integers for all acceptance expressions.
The numerical checks are exact; floating-point values appear only in failure
diagnostics and elapsed time.

The post-contraction invariants imply `D0<2.1`, row sums `<3.1`, at most two
matching pairs, corner weights at most 3, and depth slack `<6.3Q`. In units
`FD*Q*S^3`, absolute termwise bounds for the principal expression are

| Contribution | Bound |
|---|---:|
| Initial corner terms | 42840 |
| Defect term with `mu<=64` | 81216 |
| Absolute affine coefficient in units `FD*S^3` | 10457 |
| Full depth correction | 65880 |
| Principal total | 189936 |

For example a corner residual is bounded by `1700*S^3`; the cached defect
expression is bounded by `47*FD*Q*S^3`. The affine coefficient bound is
`3*1700+27*64*3.1 < 10457`. Multiplying it by total slack gives the stated
correction. These are sums of absolute term bounds, so every intermediate
partial sum is controlled without assuming cancellation. The resulting
principal envelope is

```
49,597,603,446,454,028,696,230,324,862,976,000,000
    < 2^126 < 2^127.
```

The pure-row-defect envelope is `67*FD*Q*S^2 < 2^92`, and the direct
interval-defect envelope is `4*(2.1)^2*FD*Q^2 < 2^65`; the latter genuinely
requires the source's 128-bit type. Cramer determinants with one right-hand
column, their scaled coordinates, and membership expressions are bounded by
`336Q < 2^29`, including rejected candidate intersections. During an in-place
contraction pass, bounds can temporarily exceed their final ranges. A direct
sequential estimate gives lower-coordinate maxima `D,3D,5D,9D` and upper
coordinate minima `-2D,-2D,-4D,-8D`; a conservative `30DQ` envelope covers
all temporary 64-bit sums. The depth-cap expression is evaluated only after
the current coordinate's nonemptiness check, hence uses `0<=lo_i<=DQ`.

The two evaluated budget endpoint numerators need at most 112 bits. Their
denominators and ceiling corrections also fit signed 128 bits, and returned
quotients fit signed 64 bits. The audit separately covers the uniform budget,
defect initialization, cubic volume-ceiling search, cover ceilings, and
depth-cap products. All `fl`/`ce` arguments lie far from the signed minimum,
so their explicit negations and ceiling corrections are safe. The largest
returned cap-search quotient is only 50,784,478.

Products evaluated before promotion were checked according to C++ evaluation
types. Examples are `GN*CD=16928000000`, the depth-cap inner expression
`3*GN*(Q+DQ)=163288842240`, and
`mu*27*FD<=1728000000`; all fit signed 64 bits. Products needing the wider
type contain a `W` conversion before multiplication becomes large. The row
tuple count, indices, and at most 20,000,001 visited-node counter values also
fit their native types. This conclusion assumes the documented C++17
compiler with signed `__int128` support and the reviewed final arguments;
arbitrary command-line parameters are outside its scope.

## 8. Failure behavior and execution dependency

An unresolved leaf, excessive recursion, or exceeded node budget returns
failure. The program prints its final `PASS` only after all requested roots
have succeeded and both exact tree-accounting identities hold. Resource
limits are not treated as proof certificates. The full theorem additionally
requires successful execution records covering every root `0,...,124` with
the reviewed source and arguments. That provenance and record coverage are
checked by a separate audit and are not inferred merely from this review.

## 9. Interface with the final analytic transfer

The new analytic depth profiles use `Gamma=1293/625`, strictly exceeding
`D0`, and target `theta=40694834/24796875`. The separate fraction-only
`audit_transfer_independent.py` in the portable package verifies every scalar transfer
condition at these values. Its paired-excursion endpoint margin is exactly
zero, which is sufficient: actual original depth is strictly greater than
`Gamma`, so the actual contraction factor is strictly below its endpoint
`kappa`. The other scalar transfer margins are positive. Consequently the
stronger outward thresholds proved by this finite verifier are excluded by
the reflected configuration whenever the analytic depth theorem applies.
