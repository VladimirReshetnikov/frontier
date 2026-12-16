# Proof status and verification scope

## Completion status

**COMPLETE: the new primary finite traversal passed all 125 cases, with zero unresolved cases; the full record audit also passed.**

The exact final analytic target is `theta=82029/50000=1.64058`. The complete finite computation uses

```text
theta0 = 41/25
D0 = 16928/8192 = 529/256
GN = DN = 16928
```

The result is a computer-assisted argument for

```text
9/2 <= v_* <= (12150000/27343)^(1/3) < 7.63091657.
```

No finite case or analytic certificate remains pending. The independent finite replay has the limited scope described below.

## Verification layers

| Layer | Status and exact scope |
|---|---|
| Geometric reductions | Reconstructed and reviewed: minimum enclosure and facet centroids, mixed-area competitors, corner inequalities, complementary excursions, and pairwise defects. |
| Uniform diagonal | **PASS.** Full-product rational convex dual at `beta=13/5`, `e=1691/25000`, `d=123417/2000000`, and `M=11093/5000`. Its exact strict margin exceeds `64/10^8`. |
| Distinguished diagonal | **PASS.** Greatest-original-depth contact bounds and the same full-product dual give `d0=118133/2000000` with `Mstar=9203/5000`. Its exact strict margin exceeds `133/10^8`. |
| Independent diagonal arithmetic | **PASS.** Separate implementation solves denominator-cleared stationarity equations, checks both contact vectors at both actual-sum endpoints, and reconstructs every emitted dual quantity. It imports no producer. |
| Sharp product envelope | **PASS.** Two contiguous intervals cover `[0,7/100]`, with all required rational Bernstein comparisons nonnegative and the strict side conditions satisfied. |
| Affine pair products | **PASS.** Three contiguous intervals cover `[0,d]`; all required rational Bernstein comparisons pass. |
| Independent polynomial arithmetic | **PASS.** Separate rational interpolation reconstructs the envelope and pair polynomials, checks interval coverage, and reevaluates all sixteen amplification vertices. |
| Four-row amplification | **PASS.** All sixteen vertices of `[d-d0,d] x [0,d]^3` satisfy `16 * product(U_i) > theta^4`. The smallest exact margin is `1486573311269145365057768751/953674316406250000000000000000 > 0`. This forces original depth greater than `Gamma=51691/25000=2.06764`. |
| Primary source and arithmetic | **PASS.** The source diff is restricted to additional nonnegative defect multipliers tried after the original family. Native integer bounds, outward rounding, cap coverage, and parameter guards are audited at the final parameters. |
| Full new primary finite run | **PASS.** All 125 roots, 19,699,686 visited nodes, zero unresolved cases, maximum depth 35. |
| Complete record audit | **PASS.** All source and log hashes, root ranges, exact headers and caps, return codes, and both tree identities checked. This audits the execution records; it does not repeat the traversal. |
| Selected independent finite replay | **PASS for case 124 only.** The different implementation visited 79,909 nodes and checked the weaker thresholds described below. |
| Final scalar transfer | **PASS.** All four transfer margins are strictly positive in exact arithmetic. The narrow pair margin is `747/661644800 > 0`. |
| Decimal endpoint | **PASS.** Exact cubing proves `7.63091656 < (12150000/27343)^(1/3) < 7.63091657`. Decimal evaluations and figures are presentation data. |
| Input preservation | **PASS.** All five packaged input archives match the uploaded bytes and the hashes in `verification/input_manifest.json`. |

## Complete finite run

| Recorded quantity | Total |
|---|---:|
| Visited nodes | 19,699,686 |
| Accepted leaves (`good`) | 13,216,949 |
| Empty leaves (`empty`) | 3,492 |
| Binary branch nodes | 2,833,474 |
| Ternary branch nodes | 550,471 |
| Quaternary branch nodes | 3,095,300 |
| Accepted leaves counted by `defectleaves` | 6,199,808 |
| Maximum depth | 35 |

The `defectleaves` counter is a subset of the accepted-leaf count; it is not an additional disjoint category. It can include an empty row polygon detected inside the pure-defect routine. The node identities are

```text
nodes = good + empty + binary + ternary + quaternary
nodes - 125 = 2*binary + 3*ternary + 4*quaternary.
```

The run manifest SHA-256 is

```text
cbd7472fb61ca4d4b498f163352c93327fe2d2ba8666331fd4b35b5faa70c017
```

The complete log set and manifest are in `verification/primary/`. The independent audit is `verification/primary_record_audit.json`.

## What the completed finite theorem establishes

The primary theorem is an algebraic alternative on the complete closed contact domain at `theta0=41/25` and `D0=529/256`. It asserts a corner determinant at least

```text
tau0 = (1854879/524288)^3 / 27
     = 236364902385199757/144115188075855872
```

or a sum of positive contact defects at least

```text
C0 = 235747/500000.
```

The final primary source SHA-256 is

```text
5c93ff1ff9ad3c61b880094deb7a4962cedebe095cc0f48893b65809935d430c
```

The unchanged starting source SHA-256 is

```text
2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b
```

The enlarged candidate family has maximum defect multiplier 64. The audited principal separating-expression bound is `189936 * 10^6 * Q * S^3 < 2^126`, where `Q=2^20` and `S=6*2^20`; auxiliary operations and pre-promotion integer ranges are separately checked. The paper and arithmetic audit also justify the all-vertex quantifier and the closed branching cover. Source identity and record accounting alone would not establish these mathematical properties.

## Scope of the independent finite check

The selected independent source uses a different row and subdivision implementation. Its finite-only mode requires `GN=DN` and replaces an obsolete analytic startup authorization with that explicit algebraic-domain requirement. The change is documented in `verification/independent_finite_only.diff` and `verification/FINITE_ONLY_SCOPE.md`.

Its conclusion uses a corner threshold `theta0`, or the unrounded defect budget `R0-1-D0`, where `R0=35379/10000`. These are slightly weaker than the primary outward thresholds `tau0` and `C0`. Only root range `[124,125)` was freshly run independently. Neither a full independent traversal nor an independent proof of the primary outward-threshold theorem is claimed.

## Logical dependency of the final bound

The geometric lemmas and the two rational diagonal certificates feed the sharp envelope, affine pair inequalities, and sixteen-vertex amplification. These imply original depth greater than `Gamma=2.06764` in a target counterexample. The reflected-hull construction contracts such a counterexample into the new finite domain. Exact transfer inequalities exclude both conclusions of the completed finite theorem, proving the final enclosure bound.

The final analytic target and finite base are different: the finite traversal is at `1.64`, while the rigorous transfer gives `1.64058`. The two later input reports certify a finite base of `409/250=1.636`; those inherited logs were audited but not rerun in full, and they are not the finite premise of the new theorem.

This is a computer-assisted mathematical proof. It has not been formalized in Lean, Rocq, or another proof assistant. No global optimality claim is made for the tilt, the candidate family, the final threshold, or the extremal body.
