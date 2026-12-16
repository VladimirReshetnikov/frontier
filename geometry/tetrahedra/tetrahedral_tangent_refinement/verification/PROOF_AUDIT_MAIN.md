# Independent audit of the completed 13/8 finite certificate

## Conclusion and scope

The independent full-record checker passed for all 729 fine cap cases,
numbered 0 through 728. Every case has a complete successful execution
record with the expected parameters and all nine cap rectangles. No case
is missing or unresolved. The source audit found no error in the exact
acceptance logic or its continuous-domain covering argument.

This audit concerns the finite contact alternative at

    theta = 13/8,
    D = 16934/8192,
    R = 3528/1000,
    Q = 2^22,
    S = 6Q.

The paper's subsequent improvement to theta = 162511/100000 is an
analytic transfer of this finite alternative. It is not the parameter
of the executed forest.

## Exact constants and coverage

The strengthened tangent gap authorizes the depth sum above. With
e = 550/8192, q = 2e^2/25, and h = e-q, the independently evaluated
quantity Gamma(e) = 2H_h(3+q) exceeds 13/8 by exactly

    117703659239984221 / 295147905179352825856.

The rational volume ceiling satisfies

    R^3 - 27(13/8) = 582093/15625000 > 0.

The nine rectangles cover each continuous complementary-excursion
region. The four outer bins are justified by the exact mixing weights
1/2, 283/500, 321/500, and 371/500, with both orientations included.
The central square and all bin endpoints were checked with rational
arithmetic. Applying this cover to the three complementary matchings
gives exactly 9^3 = 729 cases. No assumption that real excursions or
contact coordinates lie on a numerical grid is used.

The independent record checker requires each log's complete parameter
header and actual nine-rectangle table to agree with these constants.
It also requires exactly one case line and one successful summary for
each root, checks every case number and range, and verifies the per-case
and aggregate tree identities.

## Completed execution counts

| Quantity | Checked total |
| --- | ---: |
| Complete root cases | 729 |
| Visited nodes | 21,884,634 |
| Accepted leaves | 12,280,565 |
| Depth-contraction rejection leaves | 20,425 |
| Binary depth splits | 6,867,027 |
| Ternary row-minimum splits | 2,716,617 |
| Accepted leaves recorded with a positive defect multiplier | 5,819,295 |
| Maximum recursion depth | 30 |
| Missing or unresolved root cases | 0 |

The primary program's `good` counter means accepted leaves. It includes
both empty row polygons and nonempty domains with a surviving polynomial
certificate. Its `empty` counter counts only rejection by depth
contraction. Every nonempty accepted leaf has one fixed candidate that
survives all row-vertex tuples.

Writing N for the node count, B for binary splits, T for ternary splits,
A for accepted leaves, and E for depth-contraction rejections, both
identities hold for every root and for the complete forest:

    N = 729 + 2B + 3T = A + E + B + T = 21,884,634.

## Source identity and frozen release

The full forest was executed with `verify_fine_fast.cpp`, explicitly
passing theta = 13/8 and D = 16934/8192. Its SHA-256 is

    70f6b4f4c653c81531a76d3bfc44e8c6a4c865b8b01cbc1d6f4018a8109006c5

The released `verify_main_13_8.cpp` freezes those parameters and the
volume ceiling, and accepts only a case range. Its SHA-256 is

    41c507db84e9b7ee3790174e9538952c39e386ed9a3a4a84cc138ac2b70316c8

The proof-engine block, including the cap-cover construction, and the
data-layout block are byte-identical between the two sources. The
proof-engine block's SHA-256 is

    4d8e6f3234194c3bdfd55b41f923c734cf7d937a2e4cee09c2bfd0cb1ca27e64

The changed main function fixes the recorded constants and adds exact
compile-time checks of the volume ceiling. A complete representative
rerun of case 0 from the frozen source produced exactly the same tree
counts as the historical run: 23,647 nodes, 13,750 accepted leaves,
27 depth-contraction rejections, 5,964 binary splits, 3,906 ternary
splits, 4,289 selected defect certificates, and maximum depth 24.
The full 729-case execution is attributed to the recorded source;
the frozen source is connected to it by the checked source equivalence
and representative rerun.

## Acceptance logic and arithmetic

Depth contraction and directed rounding preserve every feasible real
depth vector. Row polygons keep the row sum exactly. Their vertices
are enumerated by exact integer linear algebra, with coordinate
denominators dividing six at the chosen depth scale. Row-minimum
chambers and both closed children of every depth split cover their
parent domains, including boundary ties.

A candidate's weights and defect multiplier remain fixed while every
tuple of row vertices is examined. Separate affinity then proves the
candidate inequality over the whole product of row polygons. For each
tuple, the depth objective is affine and is minimized exactly over the
depth box intersected with its sum plane. The inexpensive preliminary
bound using the least coefficient is also valid; when it is insufficient,
the exact capacity allocation is performed.

The independently derived conservative bound

    81,203,000 Q(6Q)^3 < 2^123

covers the primary acceptance-expression partial sums, including the
preliminary bound and the exact affine minimization. Signed 128-bit
arithmetic is therefore sufficient. The small geometric calculations
and interval endpoints fit signed 64-bit integers. Floating-point
diagnostics and elapsed-time displays are not acceptance inputs.

## Separate evaluator and arithmetic sample

The separate evaluator `verify_fine_independent.cpp` uses Q = 2^20,
two-dimensional half-plane intersections, depth contraction to a fixed
point, and an independently expanded affine objective. Its complete
native case-0 run has 23,881 nodes, 14,045 polynomial proof leaves,
18 empty-domain leaves, 5,574 binary splits, 4,244 ternary splits,
4,206 defect leaves, and maximum depth 24. This is a partial independent
replay, not a second complete forest.

The 288 native/GMP/Python comparisons also use this separate evaluator
at Q = 2^20. The complete primary forest uses Q = 2^22. The sample
contains eight fixed depth/chamber cells and at most twelve vertex
tuples per cell, with 222 nonnegative and 66 negative candidate minima.
Within the separate evaluator, the signed-128 and GMP traces are
byte-identical. Python `Fraction` arithmetic independently reconstructs
each certificate polynomial and enumerates vertices of the depth slice;
all minimum signs agree.

This sample checks the formulas and exact affine minimization. It is
not a byte-identical arithmetic replay of the primary source and is
not a full GMP verification of the 729-case forest. The common sample
trace has SHA-256

    a5a67930bf0cd447d62db01c02dd290ade228d28ced73eb304c9cade14c1c1d7

## Analytic transfer beyond the forest threshold

The final transfer to theta = 162511/100000 was reviewed separately.
The conditional tangent argument remains valid with target ceiling
813/500, since (221/100)^2 - 3(813/500) = 61/10000 > 0. With
D1 = 16937/8192, kappa = 16934/16937, R1 = 352709/100000, and G = 21/10,
the required scalar margins were independently recomputed as positive.
In particular, the scaled-pair margin is 613/846850000 and the
elementary upper-row margin is 13693/1693700000. The normalized body
recovers the existing 13/8 contact constraints, and the reflected
mixed-volume budget excludes its corner alternative. The defect
alternative is excluded using the original body's volume ceiling.
The minimum-enclosure assumption remains attached to the original body.

## Verification artifacts and limits

`check_fine_forest_independent.py` and
`fine_forest_independent_checked.json` record the independent complete
audit, including every successful log's hash. The source-equivalence
and representative-run checks are included in that output. The bounded
arithmetic comparison has its own checker, traces, and successful record.

The geometric arguments have been reviewed mathematically, but have not
been formalized in a proof-assistant kernel. The log checker verifies
the complete execution record and its arithmetic constants; it does
not independently rerun every C++ acceptance predicate. No complete
second forest or full arbitrary-precision forest is claimed. These
limitations are compatible with the stated status as a computer-assisted
proof with exact exhaustive primary checks.
