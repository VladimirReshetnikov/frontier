# Proof obligations and completed checks

## 1. Geometric normalization

A minimum-volume enclosing tetrahedron exists. Its facet centroids belong
to the body. Affine normalization gives

    P subset K subset -3P,
    m(K) = 27 volume(P),
    r = volume(K)/volume(P).

The opposite supporting tetrahedron gives L >= 3. The mixed-volume facet
formula and monotonicity give L <= r.

The paper reconstructs the proofs and their use for arbitrary compact
convex bodies with nonempty interior.

## 2. Corner and defect inequalities

The corner inequality follows from grouping mixed-area vectors into four
zero-sum supporting normals. The arc-sum calculation, determinant
normalization, and limiting argument are given in the paper.

The contact-defect inequality is derived from projected lower-left chains.
The mixed volume is L plus the sum of their determinant areas.
Each chain area is nonnegative and at least the determinant of its endpoint
chord, giving the positive-part defect bound. Arbitrary contact choices
are handled by a perturbation and continuity.

The separate analytic/domain audit checks the factors and the order in
which containment and limiting arguments are used.

## 3. Finite-target depth authorization

The fresh finite target is theta0 = 327/200. The retained depth is
D0 = 16922/8192, so e0 = 269/4096.

The compatibility report's slack gives

    d0 = e0 - 2 e0^2/11.

The generic shifted-product theorem uses a valid diagonal cap directly.
It does not impose the older, weaker sufficient cap d >= f(e).
Its exact threshold at e0,d0 exceeds theta0.
The scalar comparisons, range hypotheses, and bootstrap constants are
checked by code/audit_constants.py.

## 4. Continuous finite domain

All complementary excursions are covered by five outward rectangles for
each of three matchings. All 125 choices are required.

Depth boxes have exact dyadic endpoints and preserve the exact depth sum.
Row polygons are outward relaxations with exact vertex enumeration.
Minimum-index chambers and minimum-value bins are closed and cover ties.

At an accepted combined leaf, one fixed polynomial works at every row
vertex tuple and throughout the depth-sum slice. Candidate selection is
existential outside the universal tuple loop. The two pure-defect tests
have separately justified domains; negative raw contact coordinates are
retained in product bounds.

No unsound acceptance step was found in the separate continuous-domain
audit. That source inspection is distinct from executing the full forest.

## 5. Finite arithmetic

All primary acceptance decisions use exact signed integers. The complete
parameter-specific audit is in verification/ARITHMETIC_AUDIT.md.

The principal signed-128 expression envelope is below 2^125. Auxiliary
support-budget numerators, including directed-division adjustments, are
below 2^115. Signed-64 row calculations are below 2^29. The bounds apply
to every partial sum, without relying on cancellation.

The primary source is byte-identical to the source supplied in the
support-coupling report, but its new theorem parameters and complete new
execution are recorded explicitly. Default exploratory parameters in
the source are not used.

## 6. Complete primary execution and selected independent execution

The primary record set contains all cases 0 through 124. The record audit
requires successful exit codes, exact parameter headers, complete case
coverage, source/log digests, and both traversal-accounting identities.
The summary distinguishes proof leaves, empty contraction leaves, and
the three kinds of subdivision.

The separately implemented verifier completed native cases 42 and 124
and an arbitrary-precision GMP traversal of case 124. Every recorded
counter for case 124 agrees between native and GMP arithmetic.
The independent source uses a different scale and row/depth computation.
It retains the original corner threshold theta0 and checks the alternative
needed by the transfer; the primary run proves the slightly larger rounded
corner threshold tau0. Primary and independent leaf counts are not expected
to agree.
Only its analytic startup authorization was changed; the exact diff is
checked by reconstruction of the inherited source hash.

These selected checks do not constitute a second full traversal.

## 7. New analytic transfer

The weighted-AM–GM dual gives an original product-support diagonal cap

    e = 16451/250000,
    d = 32453/500000.

Its rational square-root lower bounds and all hypotheses are verified by
code/check_amgm_diagonal.py. The shifted depth threshold exceeds
theta = 81753/50000.

The smaller interpolation body

    C_lambda = conv(P, lambda K + (1-lambda) F), F = -P/3,

has the same selected contacts and depths as the previous interpolation
while clipping every paired excursion to

    b# = max(0, lambda b - (1-lambda)/3).

The paper proves both this excursion transfer and the sharper row-cap
transfer. Corner and defect budgets remain valid by mixed-volume
monotonicity. Every final scalar comparison has positive rational margin;
code/check_reflected_hull_transfer.py checks all of them.

## 8. Scope and reproducibility

The result is computer assisted, with a mathematical soundness argument
for the finite engine and complete exact execution records. It is not
proof-assistant formalized or externally peer reviewed. Decimal displays
and the explanatory figure never decide proof acceptance.

The primary and independent summaries, exact scalar checks, source
differences, input provenance, and package hashes accompany the paper.
The user can replay the full calculation from the provided source.
