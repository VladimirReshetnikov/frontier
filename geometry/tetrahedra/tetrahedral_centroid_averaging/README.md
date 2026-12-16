# Averaging Near-Minimal Tetrahedra Improves a Universal Enclosure Bound

Research paper prepared for Vladimir Reshetnikov, 10 December 2026.

## Main result

For every compact convex body K in R^3 with nonempty interior, the minimum
volume m(K) of a containing tetrahedron satisfies

    m(K) < (60000/6821) volume(K).

The universal constant therefore obeys

    9/2 <= v_* <= 60000/6821 = 8.796364169476616...

The stronger attachment had upper endpoint 67500/7673. The decrease is
exactly 37500/52337533 = 0.0007165030113284..., reducing the interval
width above 9/2 by approximately 0.01667418%.

The improvement is small and rigorous. The lower endpoint is unchanged;
the cube conjecture remains unresolved. Bibliographic priority and
optimality of the new constant are not claimed.

## The additional argument

The four tilted enclosures in the supplied reports contain additional
information when their average support sum is nearly minimal. Each then
has approximate facet-centroid contacts. A Cauchy--Schwarz estimate
averages the contact errors and forces a translated contracted polytope
inside K. Convexity of the volume of a translated hull removes the
unknown translation. An exact five-orbit facet calculation shows that
the hull with the original contact tetrahedron has too much volume.

The final contradiction separates B <= 4.6243 from B > 4.6243:

- The first case gives normalized body volume at least
  3.072281284134838... from the new averaged-centroid argument.
- The second case gives volume greater than 3.06945 from the stronger
  attachment's directional mixed-volume inequality.

Both exclude the assumption r <= 3.06945, and 27/3.06945 = 60000/6821.

## Contents

- `tetrahedral_centroid_averaging.tex`: complete paper source.
- `tetrahedral_centroid_averaging.pdf`: compiled paper.
- `verify.py`: exact geometric and parameter verifier; Python standard library only.
- `verification.txt`: recorded successful verification output.
- `make_figure.py`: reproducible illustrative plotting script.
- `figures/averaged_body.pdf`: vector figure used in the paper.
- `figures/averaged_body.png`: preview of the same figure.
- `PROOF_AUDIT.md`: scope and results of the independent checks.
- `SOURCES.md`: source identification, attribution, and primary-source access record.
- `SHA256SUMS.txt`: hashes of the other archive members.

The input archives and third-party papers are not duplicated.

## Rebuild the paper

From this directory, with a standard TeX Live or MiKTeX installation:

    pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_centroid_averaging.tex
    pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_centroid_averaging.tex

Alternatively:

    latexmk -pdf tetrahedral_centroid_averaging.tex

The distributed PDF was compiled with Tectonic:

    tectonic tetrahedral_centroid_averaging.tex

The vector figure is already included. Rebuilding the paper does not
require Python or numerical packages. The source uses standard packages
including amsmath, amsthm, lmodern, geometry, microtype, graphicx, booktabs,
hyperref, and cleveref.

## Verify the certificate

    python3 verify.py

Run without Python's `-O` option. The script checks all comparisons with
integers and `fractions.Fraction`; floating-point numbers appear only in
human-readable output. It does not require NumPy, SciPy, or internet access.

The polytope verification constructs 159 distinct integer Minkowski sums,
checks 44 supporting planes, enumerates all their feasible independent
triple intersections, proves the complete 42-vertex representation,
calculates the facet areas exactly, and verifies the hull-volume polynomial.
It also checks the six-vector width comparison and every final rational
parameter inequality. No numerical optimizer or sampled-direction test
is used to prove the theorem.

This verifies finite geometry and arithmetic. The continuous contact,
translation, and mixed-volume arguments are proved in the paper; the
archive is not a proof-assistant formalization.

## Reproduce the illustration

With NumPy, SciPy, and Matplotlib installed:

    python3 make_figure.py

The plotting script uses a numerical hull to draw the already certified
polytope. That hull is not part of the proof or its arithmetic verifier.
