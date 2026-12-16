# Proof status and computational dependency

## Final theorem

The completed argument establishes

```text
9/2 <= v_* <= (18076921875/40694834)^(1/3)
            = 7.6300678504348155482419542401...
            < 7.630067850434816.
```

The exact analytic target is `theta=40694834/24796875`; the authorized depth is `Gamma=1293/625`. The finite theorem is the supplied completed theorem at `theta0=41/25`, `D0=529/256`.

No unresolved analytic case or incomplete finite trial is used as a premise. The endpoint improves the fourth and strongest supplied report. The exact optimal enclosure constant remains unknown.

## Completed verification layers

| Layer | Status and scope |
|---|---|
| Foundational geometry | Reconstructed in the paper: minimum enclosure and facet centroids; mixed-area competitors; corner inequalities; complementary excursions; pair-defect bound; cube lower bound. |
| New depth-profile contact bounds | Proved on all 29 closed intervals `[n/40,(n+1)/40]`, `20 <= n <= 48`; common and distinguished caps are checked against the geometric inequalities. |
| Tilted diagonal duals | PASS for all 58 rational convex-dual witnesses. The logarithmic derivation ends in strictly positive rational comparisons. |
| Sharp product envelopes | PASS over 58 contiguous closed intervals, with 2,668 nonnegative Bernstein coefficients and all strict side conditions. |
| Affine pair bounds | PASS over 170 contiguous closed intervals, with 3,230 nonnegative Bernstein coefficients and all side conditions. The common slope is `23/4`. |
| Four-row amplification | PASS at all 464 vertices. Separate concavity extends each check to its entire deficit box. Minimum margin exceeds `761/500000`. |
| Independent analytic reconstruction | PASS. It imports no primary proof-formula module and independently reconstructs the caps, dual arithmetic, rational polynomial coefficients, coverage, signs, and vertices. |
| Scalar transfer | PASS in two separate fraction-only implementations. The pair margin is zero at the endpoint; strictness follows from actual depth exceeding `Gamma`. All other transfer margins are strictly positive. |
| Finite source/provenance | PASS. The supplied source differs from its starting source only in additional nonnegative defect multipliers `24,32,40,48,64`. No unexecuted source change is substituted for that source. |
| Finite integer ranges and domain | PASS. Fresh supplied-parameter audits and an independent complete source review cover closed subdivision, row vertices including degeneracy, outward rounding, the candidate/vertex quantifier, depth minimization, matching defects, failure paths, and signed 64-/128-bit arithmetic. |
| Complete finite execution records | PASS. All supplied 125 roots, 19,699,686 nodes, maximum depth 35, zero unresolved cases. Exact parameters, source/log hashes, return codes, cap cases, and both tree identities are checked. |
| Additional finite recheck | PASS. A separate parameter-specific recheck reconstructs arithmetic constants and all 125 record totals without importing the new input's producer modules. |
| Selected independent native record | Preserved from the supplied archive: only case 124, with slightly weaker thresholds. It is not a second full proof of the primary finite theorem. |
| Decimal endpoint | PASS by exact integer cube comparisons: `7.630067850434815 < U < 7.630067850434816`. |

## Exact final constants

```text
theta0 = 41/25
D0 = 529/256
Gamma = 1293/625
e = 43/625
kappa = 330625/331008
theta = 40694834/24796875
beta = 13/5
E = 7/100
b = 11/10
k = 23/4
R0 = 35379/10000
R = 442329/125000
G = 106213/50000
Rhat0 = 1854879/524288
tau0 = 236364902385199757/144115188075855872
C0 = 235747/500000
```

The exact pair endpoint is

```text
theta0 - [2/3 + kappa*(theta-2/3)] = 0.
```

The strict lower bounds for the other three transfer margins are

```text
row:    > 138/1000000
corner: > 3099/100000
defect: > 357/1000000.
```

The exact defect margin is `195794628503/547831480320000`.

The least amplification margin is

```text
368293730750570677696434886935656099107270214273736518177
/
241973488150062561035156250000000000000000000000000000000000
```

It occurs in profile `[1,41/40]`, at deficit vertex
`(894253/125000000,0,0,0)`.

## Reused finite theorem and trust boundary

The fourth attachment already contains the complete native computation at the stronger finite parameters. Its source and all 125 completed records are included byte for byte where specified in `finite/PROVENANCE.json`. This work audits those records and source; it does not claim to have rerun the entire native search.

The complete finite theorem is a continuous-domain assertion, not a sample of contact matrices. Its validity depends on the geometric/domain reductions, outward closed coverage, and exact acceptance arguments described in the paper and source review, together with the successful completed execution. Hash checks and tree counts alone would not prove the mathematics.

The source uses signed 128-bit integers. The principal termwise bound is

```text
189936 * 10^6 * Q * S^3 < 2^126 < 2^127,
Q=2^20, S=6Q.
```

The independent source review also covers the auxiliary and pre-promotion integer operations. See `verification/FINITE_SOURCE_REVIEW.md` and `verification/finite_source_independent.json`.

This is a computer-assisted mathematical proof. It is not a Lean, Rocq, or other proof-assistant formalization. Independent analytic reconstruction, arithmetic audits, and record checks are not described as an independent second complete native traversal. Compiler, runtime, and recorded execution remain part of the computational trust boundary.

## Frozen identities

Final profile data SHA-256:

```text
767d09feaa6db3ed13e7b0b486e247b07a95a225c91ffaf7ef2b834c38e7e44c
```

Finite source SHA-256:

```text
5c93ff1ff9ad3c61b880094deb7a4962cedebe095cc0f48893b65809935d430c
```

Finite run-manifest SHA-256:

```text
cbd7472fb61ca4d4b498f163352c93327fe2d2ba8666331fd4b35b5faa70c017
```

The outer `SHA256SUMS` identifies all delivered files. The final integrated replay receipt is `verification/replay/aggregate.json`.

## Superseded exploratory work

Earlier incomplete attempts to strengthen the older finite base were stopped when the stronger fourth report arrived. Their partial forests contribute no root or theorem to this result. A separately explored `(0,1,1,2)` corner-weight family is not silently added to the inherited source, and its uncompleted full run is not claimed as a proof. Only the new completed analytic certificates and the supplied complete 1.64 finite theorem enter the final dependency chain.
