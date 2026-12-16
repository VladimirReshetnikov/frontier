# Tilted Supports and Local Product Envelopes for Tetrahedral Enclosures

Research report prepared for Vladimir Reshetnikov, 11 December 2026.

## Result

For a three-dimensional convex body K, let m(K) be the minimum volume of an enclosing tetrahedron, and let v_* be the supremum of m(K)/volume(K). The paper proves

```text
9/2 <= v_* <= (36450000/81809)^(1/3)
             = 7.6377507736323777229326113296...
```

The strongest attached endpoint is 7.6394943036170127264520357613....
The upper endpoint decreases by 0.0017435299846350035194..., removing
approximately 0.05553537659% of the previous interval width above 4.5.

The main new threshold is theta=81809/50000=1.63618. The exact value of
v_* remains undetermined.

## Main files

- `tetrahedral_local_envelopes.pdf`: complete paper.
- `tetrahedral_local_envelopes.tex`: complete LaTeX source in one file.
- `figures/local_envelope.pdf`: included publication figure.
- `code/`: new exact checks, the inherited-record audit, and figure source.
- `verification/`: complete new certificates, independently checked results,
  fresh selected finite rerun logs, proof reviews, and input provenance.
- `inherited/reflected_contact_hulls/`: the complete strongest input's finite
  source, arithmetic audits, geometric development, and all 125 primary records.
- `sources/tilted_support/` and `sources/shifted_contacts/`: the other two
  supplied reports and their accompanying materials.
- `SOURCES.md`: sources, attribution, and proof dependencies.
- `PROOF_STATUS.md`: exact separation of inherited and newly executed work.
- `SHA256SUMS.txt`: delivered-file hashes, excluding this manifest itself.

## Proof strategy

1. Normalize a minimum enclosing tetrahedron to -3P, where P consists of its
   facet centroids, and write r=volume(K)/volume(P).
2. Use tilted product supports with beta=5/2. A local variance bootstrap and
   weighted AM-GM dual bound every tilted diagonal by d=0.0624214 if L<=3.068193.
3. Retain the relation between the second and third symmetric functions in the
   transformed product constraint. Nine exact intervals certify the shifted-row
   lower envelope A-b max(g-q,0), with A=0.818091 and b=1.12.
4. Amplify the four row inequalities through their directed three-cycles.
   A corner has determinant at least 2A=1.636182>theta. Thus the original total
   depth exceeds 2.068193.
5. Contract into the reflected contact hull at total depth D0=8461/4096. Exact
   rational comparisons place the contacts in the already excluded finite domain
   at theta0=327/200 and exclude both conclusions of its finite alternative.

## Fast exact checks

Python 3 with its standard library is sufficient. Keep assertions enabled;
do not use Python's `-O` flag. Run from the package directory:

```sh
python3 code/check_beta25_dual.py --output verification/dual_replay.json
python3 code/check_local_envelope.py verification/envelope_params.json --output verification/envelope_replay.json
python3 code/check_envelope_independent.py verification/envelope_replay.json --output verification/envelope_independent_replay.json
python3 code/check_final_transfer.py --output verification/transfer_replay.json
python3 code/audit_inherited_forest.py
```

All proof acceptance comparisons use integers or fractions. Decimal values
are displayed only after the comparisons pass.

The primary envelope checker converts rational power coefficients to Bernstein
coefficients. The independent checker uses exact direct evaluations and rational
interpolation in the Bernstein basis. Both recover the same 54 positive
coefficients. Positivity certifies every point of all nine intervals.

The last command audits the inherited full execution records and compares the
selected fresh rerun logs. It does not rerun every node of the inherited forest.

## Replaying the inherited finite computation

The inherited primary source is unmodified and has SHA-256
`2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b`.
Its required parameter tuple is

```text
327 200 16922 8192 16922
```

Requires a C++17 compiler with signed `__int128_t` support. Assertions must be
enabled; do not pass `-DNDEBUG`. A selected case can be run as follows:

```sh
g++ -O3 -std=c++17 inherited/reflected_contact_hulls/code/verify_contacts.cpp -o /tmp/tetrahedral_verify_contacts
/tmp/tetrahedral_verify_contacts 42 43 327 200 16922 8192 16922
```

For a complete replay, use the inherited driver's explicit defaults for this
parameter tuple, writing to a new output directory:

```sh
python3 inherited/reflected_contact_hulls/code/run_primary.py --workers 4 --output verification/full_finite_replay
python3 inherited/reflected_contact_hulls/code/audit_records.py verification/full_finite_replay
```

The complete replay can take substantially longer than the new scalar checks.
All 125 cases are necessary for a new full execution. An unresolved branch,
resource cap, failed assertion, or nonzero return code does not prove a case.
The inherited README also documents the selected independent native/GMP checks.

## Rebuild the PDF

The figure PDF is included. With Tectonic:

```sh
tectonic -X compile --keep-logs tetrahedral_local_envelopes.tex
```

With a complete standard LaTeX installation:

```sh
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_local_envelopes.tex
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_local_envelopes.tex
```

Regenerating the figure is optional and uses NumPy and Matplotlib:

```sh
python3 code/make_figure.py
```

## Status

This is a computer-assisted mathematical proof, relying on the reconstructed
geometric lemmas, the inherited complete finite theorem, and the new exact
certificates. It is not a proof-assistant formalization. The numerical comparison
is with the three supplied reports, without an exhaustive priority claim.
