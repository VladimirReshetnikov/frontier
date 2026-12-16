# Integrated review of the final five-input argument

Reviewed final target: `theta=82029/50000=1.64058`.

Reviewed finite base: `(TN,TD,DN,DD,GN)=(41,25,16928,8192,16928)`.

**Conclusion:** no unresolved mathematical or computational gap was identified in the reviewed argument. The complete primary finite traversal, exact analytic certificates, independent short arithmetic checks, and final scalar transfer all pass. The independence limits below are part of this conclusion.

## 1. Inputs and attribution

All five supplied reports were read and compared. Their final thresholds, in increasing order, are `81791/50000`, `409/250`, `81809/50000`, `81859/50000`, and `163723/100000`. The last is the sharp-support report and is the strongest supplied comparison.

The original three reports share an inherited finite base at `327/200=1.635`. The two later reports contain completed records for the stronger base `409/250=1.636`, at retained depth `8461/4096`. Their 125-case record sets were independently audited; both have 20,431,471 nodes and identical per-case mathematical counters. Their short analytic checks also passed. Neither later input traversal was rerun in full during this work.

The final analytic argument appropriately attributes its full-product convex dual and greatest-depth contact bounds to the asymmetric-contact report, and its sharp envelope, affine pair bounds, and sixteen-vertex amplification to the sharp-support report. New compatible parameter certificates and the enriched complete finite computation give the present improvement. No priority claim is made for the supplied lemmas.

The complete input identities are recorded in `verification/input_manifest.json`; all five archives are preserved unchanged.

## 2. Geometric interface

The minimum-enclosure normalization uses the simplex `P` of facet centroids of a minimizing tetrahedron, with `P` contained in `K` and the minimizing tetrahedron equal to `-3P` after translation. For `r=volume(K)/volume(P)`, the enclosure ratio is `27/r`.

The centroid argument, mixed-area construction of comparison tetrahedra, corner determinant inequality, complementary-excursion bound, and pair-defect mixed-volume inequality were reviewed against the inherited source and the manuscript's reconstruction. The corner determinant is the sum of its two directed triangular cycles. The mixed-volume defect estimate permits any selected reciprocal matching as a lower bound for the full positive-defect sum. These are the geometric facts used by the finite separator.

The cube lower bound `9/2` is unchanged. The new work improves only the universal upper endpoint.

## 3. Analytic depth authorization

The final parameters are

```text
theta = 82029/50000
beta  = 13/5
e     = 1691/25000
d     = 123417/2000000
d0    = 118133/2000000
A     = 204893/250000
b     = 549/500
C     = 94/125
k     = 6.
```

The two diagonal certificates use the same full-product rational dual. The logarithmic functions in its proof are strictly convex; the upper bound increases with the actual sum `L` and decreases with the diagonal `a`, because `0<mu<ell`. The estimate `log(t)>=1-1/t` has the correct direction. Consequently the positive rational exclusion margins imply the stated diagonal caps without numerical logarithm evaluation.

For the distinguished contact, the lower cap is `(L+2)/3-theta` at the **actual** sum. Extending its minimizing reciprocal weights to `L*=3+e` adds exactly `(L*-L)(0,2/3,1/3)`. The uniform extension adds `(L*-L)(0,1,0)`. Both vectors remain feasible on the whole sum interval, and both extensions are bounded by the stated `(L*-L)/ell` term. No endpoint lower cap is incorrectly imposed at a smaller actual sum.

The new independent diagonal checker imports no producer. It solves the stationarity equations after clearing denominators, checks contact-vector feasibility at both sum endpoints, reconstructs all rational certificate fields, and compares them with the emitted certificates. Both margins exceed the paper's rational floors: `64/10^8` and `133/10^8`.

The sharp variance estimate uses `54*J^2<=W^3`. In the polynomial envelope, the additional sign condition `Z>=0` is checked before the inequality is squared; this prevents an invalid implication from squaring. The coordinate barriers place `W<1`, and the exact monotonicity condition is sufficient throughout that full interval. The pair-product certificate uses the decreasing branch of the same coordinate barrier, with its branch and denominator side conditions checked.

The final certificate has two envelope intervals and three affine-pair intervals. The separate rational interpolation checker passes, with 149 strictly positive polynomial coefficients in total. The four-row product is positive and separately logarithmically concave on the stated box. Therefore checking its sixteen vertices is sufficient. The correct vertex test is

```text
16*product(U_i) > theta^4.
```

Its minimum exact margin is positive. The factor 16 agrees with the eight directed-cycle AM–GM argument. These certificates prove original total supporting depth greater than `Gamma=2+e=51691/25000=2.06764` in any target counterexample.

The final portable analytic wrapper was freshly rerun from the delivered code and parameters during this review and returned `PASS`.

## 4. Enriched finite theorem

The primary source differs from the inherited source only by the appended nonnegative defect multipliers `24,32,40,48,64`, tried after the original family when the reciprocal matching is nonempty. The original candidate count is snapshotted before appending, so the new loop neither recurses over its own additions nor changes candidate weights. This gives the same expanded mathematical family as extending the multiplier list, with a different search order.

For each accepted nonempty cell, the required quantifier is one separating candidate valid for **all** combinations of relaxed row vertices. This quantifier agrees with the implementation. Separate affinity then extends the separator over the row polygons, while exact minimization over the depth box intersected with the fixed-sum plane covers the depth variables. The closed subdivisions, minimum-coordinate chambers, and four minimum bins cover boundary ties.

The source and parameter auditor verifies the exact source change, finite domain, rounded caps, startup guards, and integer envelopes for maximum multiplier 64. Its principal separating-expression bound is below `2^126`, safely inside signed 128-bit arithmetic; auxiliary and pre-promotion ranges are checked separately.

The completed primary traversal has all 125 cases successful, 19,699,686 visited nodes, no unresolved cases, and maximum depth 35. The independent complete record audit checks every source and log hash, root range, exact header and cap, return code, and both tree-accounting identities. These records establish that the new traversal was completed; mathematical validity additionally relies on the source and domain review described above.

The resulting finite alternative is a corner at least

```text
tau0 = (1854879/524288)^3/27
```

or a positive-defect sum at least `C0=235747/500000`. This is the precise outward-threshold statement used in the final proof.

## 5. Transfer and endpoint

The reflected-hull transfer uses `kappa=D0/Gamma=1653125/1654112`. The rounded root bounds and all four scalar transfer inequalities pass in exact rational arithmetic. The pair margin is `747/661644800>0`; the row, corner, and defect margins are also strictly positive. The actual finite thresholds `tau0` and `C0` are at least as strong as the rounded thresholds excluded by the transfer.

The original-depth bound, complete finite alternative, and transfer are separate premises and agree on their parameters. The finite computation is at `1.64`; it is the analytic transfer that yields `1.64058`.

The transfer checker was freshly rerun during this review and returned `PASS`. Independently, exact cubing gives

```text
7.63091656 < (12150000/27343)^(1/3) < 7.63091657.
```

The strongest supplied endpoint is approximately `7.63611765889442573`. The new endpoint is approximately `7.63091656624587673`, lowering it by `0.005201092648549...` and reducing the interval width above `4.5` by approximately `0.1658449463%`.

## 6. Independence and remaining scope

The independent finite implementation was freshly executed only on case 124. Its successful 79,909-node replay proves a weaker finite alternative with corner threshold `theta0` or unrounded defect budget `R0-1-D0`. It is a selected cross-check, not a second complete proof of the primary outward-threshold theorem.

The separate short diagonal and polynomial checkers audit the exact analytic arithmetic. The complete record auditor audits execution records without repeating the finite traversal. Mathematical source review, exact arithmetic checks, and full execution complement each other; none is represented as a proof-assistant formalization or a full independent second traversal.

The exact extremal constant remains open in this report. No global optimization or worldwide priority assertion is made for the improved bound.
