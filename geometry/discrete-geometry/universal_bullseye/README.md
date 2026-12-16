# The Universal Bullseye

This archive contains a proposed new theorem and a complete ZFC proof.

## The theorem in ordinary language

There is one fixed black-or-white assignment to every possible distance from a center point. In the plane, this colors every centered circle a single color. Nevertheless, every nonempty countable constellation of black and white points can be slid—without turning or resizing—until every point lands on its prescribed color.

The assertion is substantially stronger:

- the same assignment of colors to distances works in every finite dimension;
- the translation vector can be required to lie in any preassigned nonempty open region;
- continuum many successful translations exist in that region;
- continuum many can be selected so that no radius used by one selected copy is used by another;
- in every interval of radii, each color has inner length zero and full outer length, and the analogous statement holds for volume in every spherical shell.

The construction is nonalgorithmic and uses the well-ordering theorem and a transfinite recursion of length continuum.

## Files

- `universal_bullseye.tex` — complete LaTeX source.
- `universal_bullseye.pdf` — compiled manuscript.
- `proof_audit.md` — independent proof-structure and edge-case audit.
- `NOVELTY_AND_SCOPE.md` — literature-search record, nearest predecessors, and novelty caveat.
- `finite_demo.py` — executable finite-stage version of the geometric fresh-radii step.
- `finite_demo.json` — machine-readable witness ledger produced by the script.
- `finite_demo_bullseye.png` — finite-stage ring-and-pattern illustration.
- `finite_demo_translation_region.png` — the eight witness translations inside one prescribed open disk.
- `build.sh` — rebuilds the PDF and reruns the executable illustration.
- `requirements.txt` — Python packages used only by the finite illustration.
- `SHA256SUMS` — checksums of the principal artifacts.

## Rebuilding

A recent TeX Live installation with `latexmk` is sufficient for the manuscript. The finite illustration uses Python 3, NumPy, and Matplotlib.

```bash
./build.sh
```

The script exits nonzero if any finite-stage invariant fails. It verifies that all eight translations lie in the same specified open disk, every point in a witness receives a distinct fresh radius, and the radius sets of different witnesses are pairwise disjoint.

## Proof idea

At any stage, fewer than continuum many radii have already been colored. For a new countable constellation, choose a generic line segment of candidate translation vectors inside the requested open region.

- For one point and one previously used radius, the forbidden translations on the line solve a quadratic equation, so there are at most two.
- For two distinct constellation points, the translations making their new radii equal solve a linear equation, so there is at most one.

Fewer than continuum many points of the candidate line are excluded, while the line segment itself has continuum cardinality. A legal translation therefore remains. A transfinite recursion schedules every countable labeled constellation, every basic open translation region, every finite dimension, and every perfect set of radii.

## Status and novelty

The proof is self-contained and has been checked for the singular-continuum case; it does not assume the continuum hypothesis or regularity of the continuum. The literature search identified close but materially different predecessors, documented in `NOVELTY_AND_SCOPE.md`. The novelty assessment is necessarily provisional: no finite search can certify that an equivalent theorem has never appeared under different terminology.
