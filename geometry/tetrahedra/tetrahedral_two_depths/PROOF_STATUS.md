# Proof status

All required mathematical and computational components for the delivered
main bound are complete. The result is an exact computer-assisted proof,
with the verification boundary described below.

## Established bounds

Main result:

    9/2 <= v_* <= (451923046875/1018547758)^(1/3)
                 = 7.6271279297721990965373429914808959856...

Separate result retaining the supplied finite theorem:

    v_* <= (3615384375/8139434)^(1/3)
           = 7.6299218601072622969453226360863701654...

Both strictly improve the strongest final upper endpoint in the three
actual attachments, 7.6299948538743685354926717498830465509....
The lower endpoint 9/2 is unchanged.

## Completed proof components

| Component | Evidence | Status |
|---|---|---|
| Minimum-enclosure normalization and mixed-volume competitors | Full proofs in Sections 2–7; supplied reports and published background attributed | Reviewed |
| New inequalities for the two largest original depths | Full pointwise and interval derivations in Section 10; independent geometric review | Reviewed |
| Unequal-cap cubic amplification | Separate-affinity argument and all 16 vertices per profile, Sections 11–13 | Reviewed and exact PASS |
| Main analytic authorization | 86 profiles, 197 duals, 1,376 vertices, 980 closed polynomial cells, 31,796 recorded coefficients | Exact PASS |
| Independent main analytic reconstruction | Interval caps and duals derived again, 32,772 reconstructed Bernstein coefficients, all vertices compared | Exact PASS |
| Secondary analytic authorization | 86 profiles, 197 duals, 1,376 vertices, 986 closed polynomial cells, 32,072 recorded coefficients | Exact PASS |
| Independent secondary reconstruction | 33,060 reconstructed coefficients and every vertex | Exact PASS |
| New finite domain and acceptance rules | Continuous closed cover, exact row polygons, nonnegative separators, correct order of quantifiers, Section 15 | Reviewed |
| New finite native arithmetic | Parameter-specific primary and independent exact audits | Exact PASS |
| New complete finite execution | All 125 roots at `821 500 16928 8192 16928`; complete records and manifest | PASS |
| New execution-record audit | All roots, hashes, exact headers, return codes, terminal records and complete tree accounting | PASS |
| Inherited finite theorem for secondary result | All supplied 125 records at `41 25 16928 8192 16928`; record and independent arithmetic audits | PASS |
| Reflected-hull transfer | Full proof in Sections 16–17; strictness and defect monotonicity independently reviewed | Reviewed |
| Scalar transfers and decimal enclosures | Independent fraction/integer implementations for both bounds | Exact PASS |

## New complete finite run

| Quantity | Count |
|---|---:|
| Root cases | 125 |
| Visited nodes | 25,005,330 |
| Accepted leaves | 16,601,838 |
| Empty depth nodes | 3,523 |
| Binary subdivisions | 4,012,202 |
| Three-way subdivisions | 570,267 |
| Four-way subdivisions | 3,817,500 |
| Defect-assisted accepted leaves | 7,350,003 |
| Maximum recursion depth | 38 |
| Unresolved cases | 0 |

The defect-assisted count is a subset of accepted leaves.
The two complete-forest identities hold exactly:

    nodes = good + empty + binary + ternary + quaternary
    nodes = 125 + 2*binary + 3*ternary + 4*quaternary

The execution manifest preserves compilation, runtime, invocation, process
return codes and record hashes. Reproduction uses the unchanged inherited
engine with source SHA-256:

    5c93ff1ff9ad3c61b880094deb7a4962cedebe095cc0f48893b65809935d430c

The observed full-run wall time was 2803.095 seconds
(46.72 minutes), using 7 workers.
This is an execution observation, not a bound on reproduction time.

## What independence means here

The independent analytic checker imports no primary verification code.
It reconstructs interval extrema, the dual multipliers, polynomial
coefficients through exact evaluation and interpolation, and the vertex
products. The higher coefficient counts in its records reflect polynomial
degree elevation, not additional geometric cases. Both implementations
are extensions of methods in the supplied cubic-amplification package;
their lineage is stated in SOURCES.md.

The finite arithmetic audit was independently reconstructed. The complete
finite traversal was executed once with the inherited enriched C++ engine.
The record audit checks coverage and consistency of that execution; it
does not independently reexecute every leaf inequality. The finite proof
therefore rests jointly on the reviewed acceptance logic, the arithmetic
bounds, the compiler/runtime and the successful complete execution.

All verification of continuous inequalities uses exact integers or
fractions. Numerical discovery annotations in the parameter files are
ignored. The polynomial subdivision covers closed intervals, and the
finite integer grid defines outward box endpoints; neither method proves
the result by sampling real variables.

## Scope and limits

This is not a Lean or Rocq formalization or a second independently
implemented complete finite traversal. It does not determine the optimal
constant, improve the lower endpoint, or establish worldwide priority.
The numerical comparison is with the final theorems of the three supplied
archives. The delivered paper makes the inherited ingredients, new
geometric inequalities and new finite invocation explicit.

Use `python3 code/verify_all.py` to replay the analytic certificates,
independent reconstructions, scalar checks and finite evidence audits.
Use the separate command in `finite/README.md` to repeat all native root
cases. Assertions must be enabled.
