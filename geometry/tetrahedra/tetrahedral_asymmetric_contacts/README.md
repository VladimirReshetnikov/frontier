# Asymmetric Tilted Contacts and Stronger Finite Certificates for Tetrahedral Enclosures

Research report prepared for Vladimir Reshetnikov — 11 December 2026.

## Result

For each compact convex body K in three-dimensional Euclidean space with
nonempty interior, let m(K) be the least volume of a tetrahedron containing K.
The paper proves the computer-assisted bound

    9/2 <= sup_K m(K)/volume(K) <= (36450000/81859)^(1/3)
                              = 7.6361953945936536991131452702...

The strongest of the three supplied reports had upper endpoint
(36450000/81809)^(1/3) = 7.6377507736323777229.... The new endpoint is
lower by 0.0015553790387240238..., reducing the previous interval width
above 9/2 by approximately 0.0495698718902 percent. The lower bound is unchanged.

The improvement combines a rational dual for the complete tilted-product
constraint, stronger geometry for the contact corresponding to the largest
depth, a 28-interval local product envelope, and a complete new finite run at
theta0 = 409/250. The final transfer target is theta = 81859/50000.

## Main files

- `tetrahedral_asymmetric_contacts.pdf`: the complete paper.
- `tetrahedral_asymmetric_contacts.tex`: the complete LaTeX source.
- `figures/certificate_gain.pdf`: the included publication figure.
- `code/`: exact rational analytic checkers and optional figure generator.
- `finite/`: the unchanged inherited C++ verifier, new execution driver,
  and source, arithmetic, cap-cover, and execution-record audits.
- `verification/`: exact certificate data, checker outputs, all 125 fresh
  finite logs, execution manifest, aggregate audit, and selected sanitizer run.
- [Earlier sources](sources/README.md) include both tilted-variance papers.
- `PROOF_STATUS.md`: proof boundaries and verification details.
- `SOURCES.md`: provenance and attribution.
- `SHA256SUMS`: hashes of the packaged files, excluding the checksum list itself.

## Short exact replay

From the package root, with ordinary Python 3 and assertions enabled:

```sh
python3 code/check_all.py
```

Only the Python standard library is required. Do not run Python with `-O`:
assertions are proof acceptance checks. The short replay verifies the new
analytic inequalities and the finite execution records. It does not execute
the full C++ subdivision again. The separate diagonal checker reconstructs
the rational dual without importing its implementation; the separate envelope
checker obtains the Bernstein coefficients by exact rational interpolation.

## Repeat the full finite proof computation

A C++17 compiler supporting signed `__int128_t` is required. The recorded run
used GCC 14.2.0, `-O3 -std=c++17`, and eight worker processes. Run:

```sh
python3 finite/run_finite.py --workers 8 --output verification/replayed_finite
python3 finite/audit_fresh_records_1636.py verification/replayed_finite
```

The output directory must be new or empty. The driver compiles the source
with assertions enabled and starts one process per root case. This matters:
the verifier's node cap is cumulative within a process, while the complete
proof visits more than twenty million nodes. A single process spanning
`[0,125)` is therefore not the documented full-replay method.

The frozen parameters, after the selected half-open root-case range, are
`409 250 16922 8192 16922`. The complete recorded run finished all 125 cases,
with 20,431,471 visited nodes and maximum recursion depth 39.
The wall time for the recorded run was about 18.6
minutes; a new machine or worker count can give a different running time.
An unresolved case, nonzero exit status, or incomplete root coverage is not
an accepted proof computation.

For an individual selected case, a direct invocation is:

```sh
g++ -O3 -std=c++17 finite/verify_contacts.cpp -o /tmp/tetra_verify
/tmp/tetra_verify 124 125 409 250 16922 8192 16922
```

## Build the paper

The figure PDF is already included. The delivered PDF was built with Tectonic:

```sh
tectonic -X compile --keep-logs tetrahedral_asymmetric_contacts.tex
```

A standard LaTeX installation with the packages named in the preamble can
also build it by running `pdflatex -interaction=nonstopmode -halt-on-error
tetrahedral_asymmetric_contacts.tex` twice. The optional plot generator is
`python3 code/make_figure.py`; it uses NumPy and Matplotlib. Plots do not
decide proof acceptance. The bibliography uses the original
comparison paths. The [reference map](../../../source-manifests/tetrahedra-references.tsv) identifies the archived
local-envelope paper. The build uses the main TeX file and the included figure.

## Scope

This is an exact computer-assisted mathematical proof with a fresh complete
primary traversal. It is not a Lean, Rocq, or other proof-assistant
formalization. There is no claim of a second independently implemented full
finite traversal. The paper does not determine the extremal constant or claim
that the selected parameters are optimal.
