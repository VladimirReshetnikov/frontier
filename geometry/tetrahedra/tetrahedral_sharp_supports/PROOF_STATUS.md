# Proof status and verification boundaries

## Established results in this package

The main theorem is

```text
9/2 <= v_* <= (72900000/163723)^(1/3)
             = 7.6361176588944257302734276435...
```

Its normalized target is theta=163723/100000. The proof uses the new finite theorem at theta_0=409/250 and D_0=8461/4096.

The separately certified subsidiary theorem is

```text
9/2 <= v_* <= (1518750/3409)^(1/3)
             = 7.6375329442744284854914987765...
```

Its normalized target is theta=10227/6250, and it uses the inherited finite theorem at theta_0=327/200. This separates the new analytic gain from the additional gain obtained by the new finite computation.

## Geometric arguments

The manuscript reconstructs the following mathematical components, with attribution to the supplied reports and classical sources:

- Existence of a minimum enclosing tetrahedron and its facet-centroid contacts.
- Minimum-enclosure normalization, opposite supporting depths, and mixed-volume identities.
- Mixed-area competitors, corner-simplex determinants, and complementary excursions.
- Nonlinear contact-coordinate caps and pairwise contact-defect estimates.
- Tilted tangent tetrahedra and their transformed product constraint.
- The reflected-hull transfer into the fixed-total-depth contact domain.
- The cube argument proving the unchanged lower endpoint 9/2.

The new analytic arguments retain the full transformed constraint in the diagonal optimization, use a stronger cap for the largest-depth row, exploit the sharp centered-variance identity, and amplify affine two-factor estimates through separately concave four-row products.

The finite program's continuous-domain interpretation is part of the proof. Closed depth subdivisions and outward row polygons cover their entire domains. One fixed polynomial certificate must hold at every relevant row-vertex tuple before a leaf is accepted. Exact vertex calculations therefore certify continuous cells, rather than only sampled configurations.

## New exact analytic certificates

Main parameters:

```text
theta = 163723/100000       beta = 13/5
E     = 7/100              e    = 8537/125000
d     = 6223293/100000000  d0   = 6019373/100000000
A     = 409021/500000      b    = 549/500
C     = 94/125             k    = 6
```

Completed acceptance work:

| Component | Exact coverage and result |
|---|---|
| Global tilted diagonal | Eight quartic intervals; 40 positive Bernstein coefficients; PASS. |
| Largest-depth-row diagonal | Eight quartic intervals; 40 positive Bernstein coefficients; PASS. |
| Sharp shifted-product envelope | Two closed intervals covering `[0,7/100]`; 92 coefficients for all sign and squared-margin polynomials; PASS. |
| Affine two-factor estimate | Four closed intervals covering `[0,d]`; 76 coefficients; PASS. |
| Four-row amplification | All sixteen vertices of the specified four-dimensional box; PASS. |
| Scalar geometry and reflected transfer | All strict rational margins positive; PASS. |
| Independent polynomial reconstruction | Exact evaluation and rational interpolation recover the same coefficient vectors without importing the primary polynomial construction; PASS. |

All acceptance comparisons use integers or arbitrary-precision rational numbers. The highest-degree envelope polynomial in the delivered certificate has degree 19 after exact cancellation of its nominal leading terms. The main analytic results are recorded in `verification/analytic/`. The subsidiary theorem's separate configuration and completed results are in `verification/analytic_inherited_base/`.

The analytic checker does not prove the finite contact theorem by itself. It supplies the depth authorization and transfer that connect the geometric counterexample to that theorem.

## Newly completed finite theorem

The unmodified inherited C++ engine was executed freshly at the explicit parameter tuple

```text
409 250 16922 8192 16922
```

This gives

```text
theta_0 = 409/250
D_0     = 8461/4096
R_0     = 707/200
Rhat_0  = 3706717/1048576
C_0     = 469327/1000000
```

The actual corner threshold is `Rhat_0^3/27`, strictly greater than theta_0. The actual defect threshold is C_0, strictly greater than `R_0-1-D_0`.

### Fresh complete execution

All 125 root cases were executed and passed. The complete recorded counters are:

| Counter | Total |
|---|---:|
| Root cases | 125 |
| Visited nodes | 20,431,471 |
| Accepted nonempty leaves | 13,577,331 |
| Empty leaves | 4,052 |
| Binary subdivisions | 3,225,593 |
| Ternary subdivisions | 517,820 |
| Quaternary subdivisions | 3,106,675 |
| Defect-certified leaves, included among accepted leaves | 6,423,383 |
| Maximum recursion depth | 39 |
| Unresolved cases | 0 |

The execution used eight workers and took approximately 848.45 seconds in this environment. Every case log and the run manifest are retained under `verification/finite/`.

### Separate complete-record and arithmetic audit

The new audit reconstructs the rational constants and cap cover, checks every root index and header, verifies successful return codes and log hashes, and checks both node-count and tree-accounting identities. It also verifies the exact row-vertex denominator structure and conservative absolute bounds for all relevant native integer expressions, including initializer expressions evaluated even when their contribution simplifies away.

The audit passed and is recorded in `verification/finite_audit.json`. It checks the evidence and implementation ranges; it does not independently recompute every accepted leaf. The full exact leaf computation is supplied by the fresh complete traversal described above. These are distinct verification activities.

The finite engine's SHA-256 is

```text
2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b
```

The engine was not changed to obtain acceptance at the new threshold.

## Inherited finite theorem

The earlier complete theorem at theta_0=327/200 uses the same D_0 and a 125-case traversal containing 17,679,990 nodes. Its original source, complete records, domain explanation, arithmetic audit, and previously supplied independent checks are retained under `inherited/reflected_contact_hulls/`.

That inherited theorem supports the subsidiary analytic result. Its full original traversal was not newly repeated for this subsidiary theorem. This limitation does not describe the main theorem's stronger finite base: the main theorem has the fresh complete traversal at 409/250 documented above.

## Unsuccessful exploration

Exploration at theta_0=819/500=1.638 produced unresolved cases, including cases 50 and 75. Relevant records are retained under `verification/exploratory_1638/`.

These failures do not establish the desired stronger finite theorem, and no argument in the paper uses them as a premise. They also do not produce a geometric counterexample to a proposed universal enclosure bound: an unresolved program cell is a failure of that verification attempt.

## What has not been claimed

- The exact value of v_* or an extremal-body classification.
- Optimality of the tilt, diagonal caps, envelope parameters, or subdivision choices.
- A second independent complete implementation of the new finite traversal.
- A proof-assistant formalization of the geometry or native finite engine.
- An exhaustive worldwide priority search.

Numerical optimization helped propose rational parameters. Decimal values and plots explain the scale of the results. None is used for proof acceptance. The result rests on the geometric arguments, the completed finite computation with its exact arithmetic justification, and the rational analytic certificates.
