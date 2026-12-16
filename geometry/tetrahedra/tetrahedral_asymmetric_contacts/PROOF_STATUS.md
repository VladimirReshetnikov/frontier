# Proof status and verification boundary

## Main theorem

The reported upper bound is `(36450000/81859)^(1/3)`. All proof computations
required by the manuscript have completed. The unchanged lower endpoint is
`9/2`. The decimal approximations in the paper are explanatory; exact
rational inequalities are used for acceptance.

## Mathematical components

The paper reconstructs the minimum-enclosure normalization, corner competitors,
complementary excursions, mixed-volume defect bounds, reflected transfer, and
the cube lower bound, with attribution to the supplied reports and classical
sources. The new arguments are a full-product rational dual, largest-depth
contact caps, a refined local variance estimate, and a forced positive-deficit
amplification. These arguments are proved in the manuscript.

## Exact analytic checks

- Two rational dual certificates for the uniform and distinguished rows.
- Independent reconstruction of these duals, with an additional controlled
  rational logarithm expansion as a cross-check.
- Coordinate barriers and all local variance bootstrap updates.
- Twenty-eight closed intervals covering the full row-envelope domain, with
  all 168 degree-five Bernstein coefficients strictly positive.
- Independent recovery of the envelope coefficients by rational interpolation.
- The deficit-product monotonicity and strict corner contradiction.
- All four scalar inequalities needed for the reflected transfer.

The integrated standard-library command is `python3 code/check_all.py`.
Its logs and the final machine-readable result are under `verification/`.

## Complete finite computation

The parameter is `theta0=409/250`, fixed total depth `8461/4096`.
All 125 root cases completed successfully, with zero unresolved cases.

| Record | Count |
|---|---:|
| Visited nodes | 20,431,471 |
| Proved leaves | 13,577,331 |
| Empty leaves | 4,052 |
| Binary subdivisions | 3,225,593 |
| Three-way subdivisions | 517,820 |
| Four-way subdivisions | 3,106,675 |
| Leaves using a defect certificate | 6,423,383 |
| Maximum recursion depth | 39 |

The inherited C++ source is unchanged, with SHA-256

`2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b`.

The new finite-domain audit checks the continuous-domain reduction, five
covering cap rectangles, all threshold constants, and signed 128-bit
arithmetic bounds. The complete primary execution uses exact integer
computations. The fresh-record audit checks the source hash, parameters,
successful return codes, all log hashes, complete root coverage, and both
tree identities in each root and in the complete forest.

Checking a recorded `PASS` line alone would not establish terminal
inequalities. The proof depends on the mathematical justification of the
unchanged verifier, its arithmetic audit, and its complete successful
execution. The code and every original log are included so the computation
can be repeated.

An additional run of root 109 with undefined-behavior sanitization passed
with no diagnostics and matched the optimized execution in every non-timing
counter. This is a selected-case implementation check, not a second full
traversal.

## Limits of the verification

The geometric proof and implementation have been reviewed, and the main new
scalar certificates have independently implemented exact checks. The entire
finite search has not been reimplemented independently or checked inside a
proof assistant. The finite domain covers a relaxed set of contact data; no
finite grid sampling substitutes for coverage of real data. All accepted
terminal inequalities are justified over their complete closed cells.
