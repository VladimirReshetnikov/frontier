# Finite contact theorem at the stronger parameter 409/250

This document records a fresh manual review of the unchanged primary verifier
for the exact parameter tuple

```
409 250 16922 8192 16922
```

The source SHA-256 is
`2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b`.
The mathematical and arithmetic review does not by itself establish complete
coverage. A universal theorem additionally requires all 125 new root runs to
complete successfully and pass `audit_fresh_records_1636.py`. Failed,
unfinished, capped, or sampled roots are not a proof of the theorem.

## Completed fresh execution

The complete new traversal has now finished successfully. All 125 roots
were run in separate processes with the unchanged source, the exact
parameters above, `g++ -O3 -std=c++17`, and assertions enabled. The
complete-record checker passed with Python assertions enabled. It verified
source identity, all parameter headers, all 125 return codes and log hashes,
closed root coverage, and both tree-accounting identities.

| Counter | Exact total |
| --- | ---: |
| Nodes | 20,431,471 |
| Proved leaves | 13,577,331 |
| Empty leaves | 4,052 |
| Binary subdivisions | 3,225,593 |
| Ternary subdivisions | 517,820 |
| Quaternary subdivisions | 3,106,675 |
| Leaves certified using defects | 6,423,383 |
| Maximum depth | 39 |
| Unresolved roots | 0 |

The eight-worker run took 1116.0052964687347 seconds. The manifest, all root
logs, and checked summary are in `verification/fresh_theta1636/`. The
standalone audit output is `verification/final_fresh_record_audit.log`.
The record audit checks execution provenance and accounting; validity of
the accepted leaves rests on the executed exact verifier and the mathematical
and arithmetic justification below.

A fresh selected execution of case 109 with `-O2 -g -fsanitize=undefined
-fno-sanitize-recover=undefined` also passed. It visited 52,815 nodes, reached
maximum depth 29, and produced no sanitizer diagnostic. Every non-timing
counter agrees with the optimized case 109. Its compiler/run metadata,
logs, hashes, and comparison are in `verification/ubsan_case109/`. This is
a check of the same implementation under instrumentation, not a second
independently implemented full traversal.

The program's 20,000,000-node limit is cumulative within one process.
Because the full forest has more nodes than that, complete reproduction
must use the supplied one-root-per-process driver. A single invocation
with case range `[0,125)` is not the full replay command for this result.

## Exact algebraic assertion

Set theta0=409/250, D0=8461/4096, R0=707/200, Q=2^20,
Rhat0=3706717/1048576, tau0=Rhat0^3/27, and C0=469327/1000000.
The five closed rectangles have cap numerators

```
(636000,510186), (510186,636000), (597100,558049),
(558049,597100), (558200,558200)
```

over 10^6. Choose one rectangle for each complementary matching
(01,23), (02,13), and (03,12). Let sorted nonnegative depths a_i sum to D0.
For every off-diagonal entry impose

```
sum_{j != i} Y_ij = 1+D0,
(1+a_i)^2 <= 3 theta0,
max(0,a_i+a_j-c_ij) <= Y_ij <= a_j+min(1,theta0/(1+a_i)).
```

Define N_ij=Y_ij-a_j and T_m to be the sum of the two directed three-cycle
products on the triple omitting m. The exact finite conclusion is

```
max_m T_m >= tau0
or
sum_{i<j} max(a_i a_j-N_ij N_ji,0) >= C0.
```

Since GN=DN, `budget()` returns ceil(Q R0) exactly. Its first endpoint
equals that uniform value; the maximum in its second argument can therefore
not make the final minimum smaller. Thus there is no varying hidden corner
threshold in this specialization. The primary verifier contains no analytic
support-depth startup condition. An old 2/11 authorization lemma at theta0
is neither asserted nor needed for this algebraic result. In a geometric
application the depth authorization must be supplied separately.

## The cover at the new parameter

The program reconstructs the cover from TN/TD. The maximum cap is theta0-1,
not a fixed literal from the inherited run. If both complementary excursions
exceed .5582, their product at weight 1/2 exceeds theta0. Otherwise a pair
outside the central square has one larger coordinate in one of the adjacent
closed intervals [.5582,.5971] or [.5971,.636]. For the first interval weight
1/2 bounds the other coordinate by 7138/12791 < .558049. For the second,
weight 643/1000 bounds it by 2520647000/4940649021 < .510186.
Transposing gives the five rectangles. The exact checker verifies the
outward roundings and the absence of gaps.

## Domain coverage and leaf validity

The same source handles real depths in closed rational boxes, intersected
with the exact sum plane. Contraction uses only necessary sortedness,
nonnegativity, sum, and one-contact cap conditions. Five passes need not
reach a fixed point, since retaining an enlarged domain is safe. Binary
subdivisions share their boundary. Each row-minimum coordinate has three
possible choices; ties belong to all applicable children. Its value has four
closed bins with breakpoints 1/8, 1/4, and 3/8. These subdivisions cover
negative minimum coordinates and all boundary cases.

Each actual row is contained in the fixed outward polygon computed from a
depth box. Its bounds use lower depth endpoints in lower constraints, upper
endpoints in upper constraints, and outward ceilings for nonlinear upper
caps. Minimum-coordinate inequalities likewise use safe endpoint bounds.
Enumerating the sum plane together with every pair of active inequalities
finds every vertex, including vertices of line segments and singleton
polygons. The possible nonzero normal determinants are +/-1, +/-2, and +/-3;
the scale S=6Q therefore represents all vertices exactly.

The acceptance polynomials are affine in the depths and separately affine
in each whole contact row. Hence universal validity at tuples of polygon
vertices implies universal validity over the enlarged product of polygons.
Depth minimization is exact: with t_i=hi_i-Q a_i, the code assigns the fixed
total slack among capacities hi_i-lo_i in coefficient order. Its cheaper
capacity-free estimate is a lower bound, so accepting there is also sound.

The mixed stage keeps one fixed nonnegative candidate combination throughout
the universal row-tuple loop. It does not use the invalid converse ordering
of these quantifiers. The lazy cache changes neither the tuple enumeration
nor the polynomial values. A nonzero candidate must be strictly negative
if all corner values and the positive-defect sum lie below their thresholds;
the positive coefficient D0-a_i follows from the one-contact depth cap.

Pure-corner leaves keep one fixed corner through every tuple. Pure-defect
leaves use a fixed raw subset, whose sum is bounded above by the sum of all
positive defects. Reciprocal minimum edges form a matching, so endpoint
projection in the pure-row-defect test preserves separate affinity. The
direct interval test retains signed N coordinates and maximizes each
bilinear product over all four endpoints; it does not incorrectly clamp
negative contacts to zero.

Resource exhaustion, a depth cap, or an unresolved terminal interval returns
failure. A successful full execution has only proved or empty leaves.

## Native integer arithmetic

The new independent exact scalar audit is `audit_finite_1636.py`. It retains
the unmodified source identity and checks all new constants. The structural
invariants D0<2.1, 1+D0<3.1, Rhat0<4, C0<1, at most two matching edges,
candidate k_i<=3, and mu<=16 are unchanged. Consequently the existing
absolute principal-expression bound remains

```
105000 * 10^6 * Q * S^3 < 2^125 < 2^127.
```

It is an absolute-term bound, not a cancellation estimate. The separate
pure-row-defect stage remains below 2^92. Cramer determinants and row
membership arithmetic remain below 2^29, within signed 64 bits. The script
recomputes the parameter-dependent initialization, cover construction,
depth cap, and budget endpoints (even though the second endpoint does not
alter the uniform returned value). It includes each divisor adjustment in
the bound for directed division. These values fit their promoted signed
128-bit expressions, while products evaluated before promotion fit signed
64 bits. Assertions must remain enabled in all executions.

Here is the explicit coefficient accounting for the principal bound. Every
row coordinate is below 3.1S. Each directed-cycle sum is below
2(3.1)^3 S^3, and every target cube is below 4^3 S^3. Thus each scaled corner
residual has absolute value below 1700 S^3. The initial four corner terms
are bounded by

```
4 * 2.1 * 3 * 1700 = 42840
```

times 10^6 Q S^3. The cached raw-defect expression has absolute bound
(2(3.1)^2 + 1 + 4(2.1)(3.1)) times the same scale, which is below 47.
Multiplication by 27 mu contributes at most 27*16*47=20304. Each affine
depth coefficient is bounded by

```
3*1700 + 27*16*3.1 < 6440
```

times 10^6 S^3. The total depth slack is below 6.3Q, so both the
capacity-free estimate and the sum of all greedy corrections have absolute
bound 6.3*6440=40572 times 10^6 Q S^3. Their sum is 103716<105000. The
pure-row-defect estimate has initial bound below 47 times 10^6 Q S^2 and
correction below 6.3*3.1<20 at that scale, giving 67.

For row geometry, expansion of a Cramer numerator gives an absolute bound
of 6*3.1Q=18.6Q. Multiplication by 6/determinant makes even rejected
candidate coordinates smaller than 112Q in magnitude. Membership dot
products are smaller than 336Q<2^29. The cast-back results of directed
integer division are also checked to fit signed 64 bits; bounding only the
128-bit numerator would not alone establish this.

## Geometry and transfer review

The source manuscripts' minimum-enclosure normalization, mixed-normal
competitor construction, corner inequality, complementary excursions,
contact-defect estimate, and reflected-hull transfer were reviewed. No
unsound step was identified. In particular, the corner perturbation is
allowed outside K before taking the limit because its first mixed-volume
inequality does not require Q to lie in K; containment is used only after
the limit. The contact-defect perturbation gives unique coordinate minima
and preserves P containment. In the final defect transfer the derivative
in lambda is positive because D_original+1 <= r < R.

The clipped-pair transfer bound is sharp under its scalar premises at
b=theta-1, c=0, t=1. Improving it while keeping the original finite cap .635
would require additional geometric information. Enlarging the finite
parameter to theta0=1.636 changes that cap to .636 and is therefore a real
change in the transferable domain. The new full forest has succeeded as
recorded above.

This is a manual mathematical and exact-arithmetic audit. It is not a
proof-assistant formalization or an independent second full implementation.
