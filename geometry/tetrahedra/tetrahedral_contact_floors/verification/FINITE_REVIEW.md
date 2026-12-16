# Independent review of the newly supplied finite 1.64 premise

## Conclusion

The supplied completed finite theorem at

    (TN,TD,DN,DD,GN)=(41,25,16928,8192,16928)

is safely reusable as a computer-assisted premise. I found no defect in the
source change, continuous-domain interpretation, candidate quantifiers, or
parameter-specific native arithmetic. Four fresh exact audits and an endpoint
transfer audit pass. This review does not claim a new full native traversal.

The finite source is SHA-256
`5c93ff1ff9ad3c61b880094deb7a4962cedebe095cc0f48893b65809935d430c`.
The supplied complete manifest is SHA-256
`cbd7472fb61ca4d4b498f163352c93327fe2d2ba8666331fd4b35b5faa70c017`.
The fresh receipt and detailed outputs are in `verification/aggregate.json` and
the other JSON files next to it.

## Source difference and its soundness

An exact text comparison with the previously reviewed primary source shows
one insertion and no other change. The eight inserted lines snapshot the
original candidate count, copy original candidates with zero defect weight,
and try the additional defect weights 24,32,40,48,64. The source diff is
retained as `verification/source_diff.patch`.

Each new candidate therefore has the same nonnegative corner weights as an
existing candidate and a nonnegative defect multiplier. It still proves an
inequality of the form

    sum_i k_i (D0-a_i)(27 T_i-Rhat0^3) +27 mu(D_E-C0) >= 0.

If both finite alternatives fail, this expression is negative: the corner
residuals are negative, D0-a_i>0, and D_E is at most the sum of positive
defects. Thus adding these candidates is sound. The original candidate loop
remains outside the universal row-vertex loop; one fixed candidate must pass
all relevant tuples. The exact affine minimization over the fixed-sum depth
box is unchanged.

The snapshot of the original count prevents recursive copying of appended
candidates. Vector reallocation does not invalidate a persistent reference:
the original candidate is read anew into a local value before each push.
All original candidates are still tried, so the change only expands the
available sufficient certificates.

## Continuous-domain coverage

The prior review of the unchanged parts continues to apply: closed depth
boxes, necessary fixed-sum/order/cap contractions, outward row polygons,
minimum-index chambers with ties included, and four closed minimum-coordinate
bins cover the complete real domain. Row vertices, including degenerate
polygons, are represented exactly at scale 6Q because the relevant nonzero
determinants divide 6. The principal and pure acceptance tests are separately
affine in their contact rows, and their depth minima are exact. Unresolved
branches and resource limits return failure.

At GN=DN the generic support budget reduces identically to ceil(Q R0). The
first endpoint budget equals the uniform budget, so no analytic authorization
of the original body's depth is assumed by this finite theorem. Its exact
constants are

    theta0=41/25, D0=529/256, R0=35379/10000,
    Rhat0=1854879/524288,
    tau0=236364902385199757/144115188075855872,
    C0=235747/500000.

The exact cap rectangles in units of 10^-6 are

    (640000,512816), (512816,640000), (600650,561200),
    (561200,600650), (561300,561300).

All 125 combinations of the three complementary-pair choices are covered.

## Native arithmetic after the multiplier increase

The old maximum multiplier 16 bound is not reused. At maximum multiplier 64,
the absolute principal contributions, in units of 10^6 Q S^3, are bounded by

    initial corner terms 42840,
    weighted defect term 81216,
    affine depth correction 65880,
    total 189936.

Hence every principal acceptance intermediate is below

    189936*10^6*Q*S^3 < 2^126 < 2^127.

The affine coefficient bound is 10457, multiplied by depth slack below 6.3Q.
These are termwise absolute bounds and control partial sums, not merely final
values after cancellation. The smaller pure-defect, Cramer, membership,
contraction, auxiliary budget, directed-division, and pre-promotion 64-bit
bounds were independently reconstructed at the new tuple. In particular the
largest unpromoted multiplier factor is 64*27*10^6=1728000000, safely within
the native type, and every quotient narrowed back to 64 bits is small.

## Fresh audit results

The following were executed afresh, with outputs directed to this research
folder so that the supplied package remains unchanged:

- Supplied `audit_finite_parameters.py`: PASS.
- Supplied complete `audit_records.py`: PASS.
- Parameter-specific `recheck_finite_1640.py`: PASS.
- Independent `audit_finite_source_independent.py`: PASS.
- Independent exact scalar transfer audit: PASS.

The record checks agree on all 125 roots, zero unresolved cases, 19,699,686
visited nodes, 13,216,949 accepted leaves, 3,492 empty leaves, 2,833,474 binary
splits, 550,471 ternary splits, 3,095,300 quaternary splits, 6,199,808 defect
leaves, and maximum depth 35. Every root has the exact parameter header,
source/log hashes, zero exit status, and both complete-tree identities.
The independent selected case 124 is not treated as a second full proof.

## Exact paired-transfer endpoint

The newly supplied report uses Gamma=1293/625 and

    kappa=330625/331008,
    theta=2/3+(Gamma/D0)(theta0-2/3)=40694834/24796875.

Its scalar pair margin is exactly zero. This is valid because the analytic
contradiction proves the strict statement D_original>Gamma: all corner-product
certificate margins are strictly positive. Therefore the actual contraction
lambda=D0/D_original is strictly smaller than kappa. The nonconstant clipped
pair bound 2/3+lambda(theta-2/3) is strictly increasing in lambda, and its
constant branch is 1<theta0. Thus the actual excursion-cover inequality is
strict at the scalar endpoint. All remaining transfer margins are positive.

## Focused improvement directions

The finite premise can be held fixed while improving the analytic depth cut.
The exact transfer sensitivity is

    dtheta/de=(theta0-2/3)/D0=18688/39675.

For orientation only, e=0.0689 would give upper endpoint
7.6299948538743685..., and e=0.0690 would give 7.6299218601072623...; these
values are conditional targets until the corresponding analytic certificates
are proved.

The supplied analytic bottleneck is the band [1,1.025] at a deficit vertex
with only the distinguished coordinate nonzero. Retaining quadratic and cubic
row-expansion terms alone does not improve that particular vertex. Promising
changes are finer or adapted bands there, a more favorable band-dependent
tilt, a stronger local pair intercept, or a tighter distinguished-contact
constraint. Reusing the completed 1.64 finite premise avoids conflating those
analytic changes with an uncompleted stronger finite search.
