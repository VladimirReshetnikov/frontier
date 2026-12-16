# Proof dependencies and completed checks

## Claimed result

    9/2 <= v_* <= (36450000/81791)^(1/3)
                  = 7.6383110203994494963...

The lower bound is proved independently using the cube. The upper bound
uses the geometric reductions reproduced in the paper, the inherited
finite contact alternative, and the new exact analytic transfer.

## New analytic component

The selected constants are beta=12/5, theta=81791/50000,
e=13487/200000, and k=4713/5000. The exact checker verifies:

1. Global tilted-row coordinate bounds and positive variance denominators.
2. Global variance and product-loss bounds.
3. The original-contact coordinate cap and quadratic variance estimate.
4. The bootstrap contradiction giving d_i <= t-k*t^2.
5. Positivity of shifted entries and of the coefficient used to replace
   the pair sum by its variance lower bound.
6. A local variance bound for g <= 3/500.
7. Four degree-seven Bernstein certificates proving the derivative bounds.
8. The positive local/global splice margin.
9. The improved two-entry product coefficient and its monotonicity premise.
10. Positivity of every affine row bound on the whole four-dimensional box.
11. All four nontrivial cube-vertex product comparisons.
12. The exact depth authorization and all reflected-hull transfer tests.

All these decisions use arbitrary-precision rational arithmetic. The
certificate JSON includes the full fractions and conservative rational
lower bounds printed in the paper. The independent symbolic checker
reconstructs the four Bernstein polynomial identities and verifies them
exactly. Its output records the SHA256 of the delivered main checker.

Selected margins, shown only for readability:

| Check | Positive margin |
|---|---:|
| Diagonal bootstrap contradiction | 0.0008160972941... |
| Local/global splice | 0.0000774765403... |
| Depth authorization | 0.0000496126664... |
| Smallest nontrivial cube-vertex margin | 0.0018510858162... |
| Paired-excursion transfer | 0.0000055860974... |
| Row-cap transfer | 0.0001089966155... |
| Corner transfer, cubed | 0.0161452139234... |
| Defect transfer | 0.0000977638497... |

The older coordinatewise-monotonicity sufficient condition fails at
these constants. Its exact negative margin is recorded separately in
`verification/aggregation_comparison.json`. The new cube-vertex proof
does not require that sufficient condition.

## Inherited finite component

The finite theorem is at theta0=327/200, D0=8461/4096,
R0=35343/10000. Its actual outward thresholds are stronger than those
needed in the new transfer. The complete supplied verifier and records
are preserved under `inherited/reflected_contact_hulls/`.

The review checked closed and exhaustive subdivisions, outward row
polygons, exact rational vertices, affine depth minimization, and the
critical quantifier order: one fixed certificate must work for every
tuple of row vertices. Signed raw contact coordinates are retained in
the defect tests. Resource exhaustion returns failure.

The complete inherited record contains all 125 root cases, 17,679,990
nodes, and no unresolved leaves. All record and parameter audits passed.
Fresh selected replays were:

| Replay | Nodes | Outcome |
|---|---:|---|
| Primary case 109 with UBSan and assertions | 47,273 | PASS; no sanitizer diagnostic |
| Primary case 124, optimized native | 53,266 | PASS |
| Independent case 124, optimized native | 49,201 | PASS |

All non-timing counters match the corresponding supplied logs. The
independent native replay also matches the supplied GMP counters.
The complete traversal and the GMP execution were not repeated here.

## Limits of the verification

The short new checker is a certificate for the new analytic inequalities;
it does not establish the finite contact theorem by itself. A record
audit checks provenance and tree accounting, not every leaf inequality.
Selected replays provide implementation checks, not a second complete
finite proof. The overall result therefore retains the inherited
computer-assisted premise and is not a proof-assistant formalization.

The paper includes the mathematical justification for every reduction,
including the continuous-domain interpretation of the finite program.
No counterexample search over sampled bodies, plot, or floating-point
optimization is used as proof acceptance.
