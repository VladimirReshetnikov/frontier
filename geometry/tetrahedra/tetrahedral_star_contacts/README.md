# A further universal tetrahedral enclosure bound

**Theorem.** For every compact convex body K in R^3 with interior, its minimum-volume enclosing tetrahedron has volume strictly less than (27000/3071)|K|. Consequently

    9/2 <= v_* <= 27000/3071 = 8.791924454575057...

The stronger supplied upper endpoint was 67500/7673 = 8.797080672487946...; the other was 270000/30691 = 8.797367306376461.... The new endpoint decreases by 121500/23563783, approximately 0.00515622 (0.119994% of the strongest supplied interval width).

## Lean formalization

The [Lean 4 project](../Lean/README.md) proves Theorem 1 and the exact cube minimum. See the [module guide](../Lean/EnclosingTetrahedron/README.md) for the correspondence between the geometric arguments and the proof files.

## Contents

- `star_contacts.tex` — standalone LaTeX research paper.
- `star_contacts.pdf` — compiled 11-page paper.
- `verify.py` — standard-library-only exact rational certificate, including the finite template geometry.
- `verification.txt` — successful verifier output.
- `SOURCES.md` — provenance and scope of literature checks.
- `PROOF_AUDIT.md` — key proof obligations and verification limitations.
- `SHA256SUMS.txt` — file hashes (excluding itself).

## Reproduction

Run `python3 verify.py` from this directory. All assertions use exact arithmetic; the displayed approximate decimal values are not used to certify inequalities. Run `pdflatex -interaction=nonstopmode -halt-on-error star_contacts.tex` twice to regenerate the PDF using a standard TeX installation. No figures or external files are required for compilation.

## Main new ideas

1. Individual (not merely averaged) untilted-star inequalities give a cap on the barycentric coordinates of K in the opposite supporting tetrahedron. The cap strengthens the directional affine support minorant.
2. The stronger directional inequality confines the width parameter B to a very narrow interval. Each tilted star must then have volume close to the global minimum.
3. Averaging the four approximately inscribed facet-centroid tetrahedra gives a Minkowski inclusion for an explicit combination of P and -P. A rational template witness, controlled mean squared deficit, and mixed-volume monotonicity imply a contradiction.

The proof uses the actual convex body and genuine supporting enclosures, without symmetrizing K or assuming centrally symmetric geometry. The Python script checks the finite certificates. The separate Lean project also formalizes the geometric argument. The cube conjecture remains unresolved by this work; bibliographic priority beyond the two supplied reports is not claimed.
