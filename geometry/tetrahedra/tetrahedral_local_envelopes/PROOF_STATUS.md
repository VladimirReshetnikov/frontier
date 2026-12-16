# Proof status and dependency boundary

## New result

Theorem: 9/2 <= v_* <= (36450000/81809)^(1/3).

The main proof's constants are theta=81809/50000, beta=5/2,
e=68193/1000000, d=312107/5000000, A=818091/1000000, and b=28/25.

## Reconstructed mathematical arguments

The paper supplies proofs of minimum-enclosure position, the mixed-area
competitor mechanism, corner inequalities, complementary excursions,
pair-defect bounds, tilted supports, the local diagonal dual, the shifted-product
envelope reduction, four-row amplification, reflected-hull transfer, and the
parallelepiped lower endpoint. The first group and the transfer originate in the
attached reports and are attributed there. Independent reviews of the geometric
and new analytic steps are included.

## Inherited complete finite proof

The strongest attachment supplies the complete 125-case finite contact theorem
at theta0=327/200, D0=8461/4096, outward corner threshold
(3705983/1048576)^3/27, and defect threshold 468627/1000000.

The complete primary run covers 17,679,990 nodes. Its original source, all primary
logs, domain justification, integer-range audit, original independent checks,
and manifests are included unchanged under `inherited/reflected_contact_hulls`.
A fresh read-only audit checks source identity, parameters, complete root
coverage, successful results, log hashes, and tree accounting. Selected fresh
primary cases 42 and 124 and independent native case 124 reproduce all old
counters. A new complete traversal was not performed.

The finite assertion is algebraic and has no dependency on the present paper's
new depth authorization. The new proof uses its existing domain and thresholds.

## New exact work executed

- Global beta=5/2 coordinate barriers and variance bound.
- Four-step local variance bootstrap and tilted AM-GM dual.
- Nine closed intervals covering [0,7/100], with split at q=e-d.
- All 54 degree-five Bernstein coefficients, positive in exact arithmetic.
- Independent recovery of all coefficients by rational interpolation in the
  Bernstein basis, with no import of the primary polynomial implementation.
- Row-amplification monotonicity, positive shifted coordinates and products,
  and all final reflected-transfer margins.
- Exact comparison of the new and strongest-input endpoint cubes.

The integrated package's completed results are in `verification/diagonal_checked.json`,
`verification/envelope_certificate.json`,
`verification/envelope_independent_checked.json`, and
`verification/transfer_checked.json`. `final_checks.json` records the commands
and their successful return codes. Plotting and Decimal outputs are explanatory.

## What is not claimed

No optimality of the tilt, weights, partition, or final threshold is asserted.
The exact constant and an extremal-body classification remain undetermined.
No proof-assistant formalization, independent second full finite run, or
exhaustive worldwide bibliographic priority claim is asserted.
