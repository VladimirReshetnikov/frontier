# Independent finite-source and native-arithmetic review

## Scope and outcome

I reviewed the complete C++ source, its continuous-domain acceptance argument,
and native integer arithmetic specialized to

`TN=821, TD=500, DN=GN=16940, DD=8192`.

No flaw was found in the covering logic, acceptance implication, or arithmetic
at these parameters. This review does not replace the required successful full
125-root traversal. That traversal was still in progress when this note was
written. No additional full traversal was executed for this review.

The source was checked byte for byte against the enriched implementation in the
attached cubic-amplification archive. They are identical, with SHA-256

`5c93ff1ff9ad3c61b880094deb7a4962cedebe095cc0f48893b65809935d430c`.

The running driver's compile command uses `g++ -O3 -std=c++17` and does not define
`NDEBUG`. Its argument tuple is the stated fixed tuple. Each root runs in its
own process, so the per-process node cap cannot be mistaken for a complete
forest execution.

An independent fixed-parameter arithmetic script accompanies this review. It
imports neither the primary native-arithmetic auditor nor any finite verifier.
It verifies the source hash, the exact specialized constants, all five cap
rectangles, Cramer denominators, and termwise bounds for the native arithmetic.
It completed with status PASS. It does not claim a complete finite execution.

## Reduction to a purely algebraic finite domain

The equality GN=DN is important. In `budget`, the uniform budget is
`ceil(Q R0)`. The first endpoint in the inner maximum is identically that same
quantity, so the outer minimum returns `ceil(Q R0)` for every depth box and
corner. Thus the finite theorem has no assumption about an original geometric
depth. The extra generic budget terms are evaluated but cannot sharpen the
accepted threshold at these parameters.

The fixed constants were independently reconstructed as

- `theta0=821/500=1.642`,
- `D0=4235/2048=2.06787109375`,
- `R0=35393/10000=3.5393`,
- `Rhat0=1855613/524288=ceil(Q R0)/Q`,
- `tau0=Rhat0^3/27=6389431511359831397/3891110078048108544`,
- `C0=471429/1000000`,
- `C0-(R0-1-D0)=3/32000000`.

The comparison is with the continuous alternatives `max T_m >= tau0` or
`sum positive defects >= C0`, as in the attached paper. At no stage is a real
contact entry assumed to lie on the computational grid.

## Closed-domain coverage

The roots cover all 5^3 choices of the explicit complementary-pair rectangles.
The `cap` index map assigns (01,23), (02,13), and (03,12) to the three digits.
Each rectangle's transpose is also present; sorting depths or permuting pairings
does not omit a cap orientation.

The five rectangles, in millionths, are

`(642000,514089), (514089,642000), (602450,562722),
 (562722,602450), (562900,562900)`.

Direct rational tests give the central-square margin `45641/400000000`, the
inner-band margin `1069/20000000000`, and the outer-band margin
`661025911/20000000000000000`. The axis cap is exactly `theta0-1`.
These verify the standard cover of the complementary-excursion region; the
new geometric transfer may enter this same cover by the sharper direct tests.

Depth contraction uses only nonnegativity, descending order, exact fixed sum,
and the one-depth quadratic cap. All changes preserve every possible real
solution. Repeating the contraction only five times may leave a larger box but
cannot exclude a feasible point. Binary children share the split endpoint.

Each row polygon uses outward rounded lower and upper contact bounds and the
exact row-sum equation. A minimum-index chamber imposes only a necessary linear
comparison enlarged by depth-box endpoints. The four minimum-value bins cover
`(-infinity,1/8]`, `[1/8,1/4]`, `[1/4,3/8]`, and `[3/8,infinity)`; the first
and last bins deliberately have no finite outer boundary. Ties and all bin
boundaries are retained.

A bounded nonempty row polygon has a vertex even when it degenerates to a
segment or a point. Every vertex has the row-sum equality and two independent
active inequalities. Enumeration of all possible row-normal pairs gives
determinants `0,+/-1,+/-2,+/-3`; every nonzero denominator divides six. The
Cramer enumeration therefore represents all vertices exactly in `1/(6Q)`
units. An empty vertex list proves the relaxed row polygon empty.

A resource-limit exit or an unresolved unsplittable cell returns failure. The
algorithm never accepts solely because a depth interval is small.

## Acceptance implication and quantifiers

For a fixed chamber, mutually selected row-minimum pairs form a matching E
with at most two edges. Their raw defects satisfy

`sum_(ij in E) (a_i a_j - N_ij N_ji)
 <= sum_(i<j) max(0,a_i a_j-N_ij N_ji)`.

The identity

`a_i a_j-N_ij N_ji = a_i Y_ij+a_j Y_ji-Y_ij Y_ji`

is used correctly by both projected pure-defect and mixed tests. The interval
pure-defect bound uses all four endpoint products, so negative N coordinates
are covered.

For each nonzero nonnegative candidate (k,mu), the mixed test certifies

`sum_m k_m(D0-a_m)(27T_m-Rhat0^3)
 +27mu(sum_(ij in E) raw_defect_ij-C0) >= 0`.

If both finite alternatives were false, this expression would be negative:
`D0-a_m>0` follows from the depth cap, all corner residuals would be negative,
and the raw defect residual would be negative. All candidates, including the
late multipliers 24,32,40,48,64, are nonnegative and nonzero. The inherited
candidate extension therefore preserves the separating implication.

For fixed depths, the test expression is affine in each complete contact row
separately. For fixed row entries, it is affine in the depths. Evaluating every
row-vertex tuple and then minimizing the depth expression over the box with
fixed sum is valid. The greedy allocation of slack to sorted coefficients is
an exact minimum of that linear program. The preliminary `slack * cheapest`
shortcut is a lower bound, so it cannot cause an invalid acceptance.

The implementation loops over candidates first and row tuples second. One
candidate must pass every tuple. Lazy caching preserves that quantifier order.
The cached corner independent of row three is recomputed whenever the fastest
row index returns to zero; its reuse is consistent with the lexicographic tuple
enumeration. Pure-corner and pure-defect-row acceptances use the corresponding
valid multilinear endpoint arguments.

## Native arithmetic reconstructed term by term

Put `Q=2^20`, `S=6Q`, and `FD=10^6`. The reviewed invariants are

`D0<2.1`, `Y_ij<3.1`, `Rhat0<4`, `C0<1`, `k_m<=3`, `mu<=64`, `|E|<=2`.

Each corner residual, in S^3 units, has an absolute termwise bound

`27*2*(3.1)^3+4^3 = 836357/500 < 1700`.

The four weighted corner contributions have bound `42840 FD Q S^3`.
The raw defect accumulator has coefficient

`2*(3.1)^2+1+4*(2.1)*(3.1) = 2313/50 < 47`.

Multiplication by `27mu` therefore gives coefficient at most 81216.
Each depth-allocation coefficient has bound

`3*1700+27*64*3.1 < 10457`,

and total slack is less than `6.3Q`; the allocation correction has coefficient
at most 65880. The sum of absolute terms, before any cancellation, is bounded by

`189936 FD Q S^3
 = 49597603446454028696230324862976000000 < 2^126 < 2^127`.

This covers every intermediate in the main candidate stage. The projected
pure-defect stage is below `67 FD Q S^2 < 2^92`; the interval pure-defect stage
is below `4*(2.1)^2 FD Q^2 < 2^65`.

Before a prospective Cramer vertex is rejected, each determinant term contains
at most one right-hand-side entry. All rejected coordinates are bounded by
`111.6Q`, and every constraint dot product is below `334.8Q < 336Q < 2^29`.
This also covers the signed 64-bit determinant arithmetic before promotion.

The independent script checks all sensitive unpromoted parameter expressions,
including `TD*(Q+DQ)`, `3*GN*(Q+DQ)`, `GN*CD`, `DN*RD`, and
`DD*(RN-RD)`, inside signed 64-bit range. The evaluated auxiliary budget
numerators plus directed-division corrections remain below `2^115`; their
quotients are safely representable in signed 64 bits. Negation and floor/ceil
helpers therefore cannot encounter the minimum signed-128 value.

There are at most 28 enumerated row vertices before duplicate removal, so the
fourfold tuple count is at most 614656 and its size_t arithmetic is safe.
Node and recursion counters are bounded by explicit failure limits. Floating
point appears only in timing and diagnostic output, never in acceptance.

## Reproducing this independent range check

```sh
python3 audit_fixed_native_ranges.py \
  --source path/to/verify_contacts.cpp \
  --output independent_fixed_native_ranges.json
```

The remaining substantive premise is the successful complete forest, including
all 125 terminal PASS records and the final manifest/record audit. A partial run,
a selected-root success, or this source review alone does not establish it.
