# Supporting Depths and Tilted Products for Tetrahedral Enclosures

Research paper prepared for Vladimir Reshetnikov, 11 December 2026.

## Result

For a three-dimensional convex body K, let m(K) be the minimum volume of an enclosing tetrahedron. The paper obtains

    9/2 <= sup_K m(K)/volume(K)
        <= (96376078125/216324158)^(1/3)
         = 7.637561889170921352609980400976323...

The strongest actual attachment gives 7.6377507736323777229326113296....
The new upper endpoint decreases by 0.00018888446145637032263092866...,
reducing the previous interval width above 4.5 by 0.0060197407341473...%.
The exact extremal constant remains undetermined.

## New ideas

1. Retain the mean in the centered-variance and ordinary-product estimates.
2. Split according to the largest original supporting depth. In one case all
   four tilted diagonals improve; in the other, one diagonal improves more.
   This forces total diagonal deficit at least 0.0022363.
3. Multiply the exact gap factors and use concavity at fixed total deficit,
   with a stronger local coordinate cap when the deficit is small.
4. Transfer the resulting depth threshold 2.06845 into the existing finite
   contact theorem. The final paired-excursion budget is used at its exact
   endpoint, with actual strictness supplied by the strict depth bound.

## Main files

- tetrahedral_depth_caps.tex: complete single-file manuscript.
- tetrahedral_depth_caps.pdf: compiled paper.
- figures/deficit_amplification.pdf: publication figure needed for compilation.
- code/: primary and independent exact checkers, finite-record audit, and figure source.
- verification/: exact certificates, completed logs, and independent mathematical reviews.
- inherited/reflected_contact_hulls/: unchanged full finite package, including all 125 primary records and its arithmetic/domain audits.
- The [input guide](inputs/README.md) lists the two tilted-variance ZIPs. The manuscript describes the original three-archive delivery. The [reference map](../../../source-manifests/tetrahedra-references.tsv) locates the local-envelope input.
- [Earlier sources](sources/README.md) include the two tilted-variance manuscripts and PDFs.
- PROOF_STATUS.md: precise dependency and verification boundary.
- SOURCES.md: source mapping and attribution.
- SHA256SUMS.txt: hashes of the delivered files, excluding this manifest itself.

## Reproduce the new exact work

Python 3 and its standard library are sufficient. Keep assertions enabled;
do not use Python's optimization flag.

    python3 code/verify_all.py
    python3 code/check_new_bound_independent.py \
      --verification verification \
      --output verification/independent_replay.json
    python3 code/check_finite_records.py \
      --base inherited/reflected_contact_hulls \
      --replay-dir verification/fresh_finite \
      --output verification/finite_replay_audit.json

The primary envelope checker constructs rational polynomials. The independent
checker imports no primary proof module and recovers the coefficients by
exact rational interpolation. All 342 degree-five Bernstein coefficients on
57 contiguous intervals are strictly positive. It also checks the three
diagonal certificates, bootstraps, mean-retention identities, cap dichotomy,
multiplicative amplification, and transfer.

The last command is a record and arithmetic audit, not a fresh traversal.
All proof acceptance decisions use integers or fractions. Decimal values,
plots, and exploratory numerical optimization are explanatory only.

## Replay the finite computation

The inherited source is fixed at SHA-256:

    2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b

Its exact parameter tuple is:

    327 200 16922 8192 16922

A selected replay requires a C++17 compiler with signed 128-bit support:

    g++ -O3 -std=c++17 \
      inherited/reflected_contact_hulls/code/verify_contacts.cpp \
      -o /tmp/tetrahedral_verify_contacts
    /tmp/tetrahedral_verify_contacts 124 125 327 200 16922 8192 16922

Keep assertions enabled; do not compile with -DNDEBUG.
To request a new complete 125-case traversal:

    python3 inherited/reflected_contact_hulls/code/run_primary.py \
      --workers 4 --output verification/full_finite_replay
    python3 inherited/reflected_contact_hulls/code/audit_records.py \
      verification/full_finite_replay

A failed assertion, resource limit, or unresolved branch is a failure.
A new universal assertion requires all 125 cases to complete.

## Build the paper

With a standard LaTeX installation:

    pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_depth_caps.tex
    pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_depth_caps.tex

Alternatively, Tectonic (used for the delivered PDF) resolves references automatically:

    tectonic -X compile tetrahedral_depth_caps.tex

The figure PDF is already supplied. Optional regeneration uses NumPy and Matplotlib:

    python3 code/make_figure.py

## Proof scope

This is a computer-assisted mathematical proof, not a proof-assistant
formalization. The complete inherited forest contains 17,679,990 nodes.
Its full records and arithmetic/domain invariants were independently
audited. Fresh primary case 124 and sanitized case 109 reproduce all
inherited integer counters. The full traversal was not repeated.
The numerical comparison is with the actual final bounds of the three
attached reports, without an exhaustive worldwide priority claim.
