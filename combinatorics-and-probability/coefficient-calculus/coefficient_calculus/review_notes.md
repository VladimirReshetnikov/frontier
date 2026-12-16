# Review record and contribution map

The canonical monograph source was reviewed at commit
`734ca6d57353663146439e54b2dacb56b54c7079`, using the path recorded in
`source_provenance.json`. This is a focused mathematical review of the
implicit-series, inversion, interpolation, and Bell/Stirling strands. It is
not a claim to have certified every statement in the full monograph or
rebuilt its Lean development.

| Stable label in the monograph | Result in this paper |
| --- | --- |
| `prop:lagrange-existence-arbitrary-ring` | Coupled systems over arbitrary rings; exact equality of source and solution ideals |
| `cor:lagrange-nilpotent-constant` | Finite rational construction, sharp determinant powers, arity and observable refinements |
| `thm:merged-good` | Integral support-aware Good formula, without invertible constants or characteristic-zero restrictions |
| `thm:merged-grid-certificate` | Weighted lower-set evaluations with exact factorial diagonalization and optimal value counts |
| `thm:merged-crt-certificate` | Exact loss of prime-power precision for the lower-set scheme |
| `thm:bell-log-shape` | Explicit counterexample to the auxiliary hypothesis as written; complete Hansen-based proof of the intended Bell shape statement |
| `eq:second-bounds` | Marked-partition sandwich, equality conditions, and a further refined upper bound |
| `prop:merged-low-order-reversion` | Five-node certificate for the fifth inverse-series coefficient |

## Literature boundary

The basic Lagrange–Good formula, rooted-tree inversion, falling-factorial
Newton interpolation, and Hansen's log-concavity criterion are established
results. They are cited as such. Labelle's work already contains closely
related scalar nilpotent-series phenomena. The paper does not claim the
scalar denominator exponent in isolation, or any classical mechanism, as
an unprecedented discovery.

The contribution is a unified arbitrary-ring coupled-system formulation
with precise ideal equality, constructive rationality and optimal refinements;
an explicit integral specialization of Good's formula with inactive
coordinates removed; weighted and bihomogeneous certificate constructions
with exact arithmetic and evaluation counts; and rigorous improvements or
repairs of the relevant monograph arguments. Global priority beyond these
specific comparisons is not asserted.

## Review decisions reflected in the final text

1. The exact ideal statement is not a componentwise divisibility assertion.
   Coupling can propagate a nonzero source into a coordinate whose own
   constant term is zero.
2. Denominator optimality always identifies the denominator family being
   optimized. A nilpotent-dependent denominator can have lower degree than
   the optimal power of the prescribed determinant.
3. A homogeneous observable's arity-sensitive exponent need not decrease
   with its ordinary degree. General observables therefore use the separately
   proved order-only bound.
4. Source-jet support requires source-independent observable coefficients.
5. The near-diagonal certificate uses both homogeneities and the inequality
   n <= 2k. The cases n-k = 0 and 1 are treated separately.
6. The factorial diagonal is an integral diagonal equivalence, not necessarily
   the ordered Smith normal form. Small-prime failure concerns the specified
   integer nodes and does not rule out interpolation over extension fields.
7. The Bell repair restores the missing boundary log-concavity condition;
   it does not infer log-concavity from the sequence starting at index one
   alone.

Independent mathematical reviews of the main implicit-system proofs,
certificate proofs, and marked-partition inequalities found no remaining
fatal gap after the listed hypotheses and scope distinctions were made
explicit. These are human-readable proofs supported by exact finite
computations; they are not a formal proof-assistant certification.
