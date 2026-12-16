# Joint gap products and the volume of enclosing tetrahedra

Research paper prepared for Vladimir Reshetnikov, 11 December 2026.

For a full-dimensional compact convex body K in three dimensions, let
m(K) be the least volume of a tetrahedron containing K. The paper gives

    9/2 <= sup_K m(K)/Vol(K) <= 20/3.

The best upper endpoint in the three supplied manuscripts is
(3615384375/8139434)^(1/3), approximately 7.629921860107262.
The new interval has width 13/6, a reduction of about 30.78%.
The exact value remains open in this work.

## Reading guide

* Sections 2–4 give an analytic bound of 9 / cuberoot(2), approximately
  7.143304733856898. The key step is a simultaneous optimization over
  four points in K. The tangent planes lead to a directed spanning-tree
  inequality, which feeds directly into the triangular cycle estimate.
* Sections 5–7 prove the upper bound 20/3 subject to Lemma 10. Section 8,
  the JSON certificate and the primary checker supply that lemma.
  In the matching estimate (Lemma 7) the coefficient in b squared is
  16/9, from (2/3)(8/3).
* Section 9 verifies the lower bound using the cube.
* The manuscript cites the supplied reports for the comparison, the
  corner geometry and the cube argument. The new proof uses no numerical
  certificates or code from those reports. It makes no priority claim.

## Reproduce the proof computations

Extract the ZIP and open a terminal in the extracted directory. Both
programs use only the Python standard library. They were tested with
CPython 3.12.16. Run with assertions enabled, without -O or -OO.

    python3 verify.py
    python3 audit.py

On Windows, the corresponding commands are py -3 verify.py and
py -3 audit.py. No network access, external solver or installation of
packages is needed. A failed assertion or exception is a failure to
verify. Expected outputs are in proof.txt and audit.txt.

| File | Role |
| --- | --- |
| tetrahedral_gap_products.pdf | Paper, including the full parameter table |
| tetrahedral_gap_products.tex | Standalone source with embedded TikZ figure |
| certificate.json | Rational proof data, with integers scaled as specified in Section 8 |
| verify.py | Primary proof checker, including the continuous scalar cover |
| audit.py | Second implementation using a different scalar subdivision, determinant expansion, Laurent algebra and exponential enclosure |
| proof.txt, audit.txt | Recorded successful runs |
| SHA256SUMS | SHA-256 checksums of all other files |

The primary program checks 32 rectangles with 382 scalar subrectangles.
Its 2,377 affine tests consist of 384 outer bounds, one skew bound,
1,614 positive leaves and 378 empty leaves. Numerical margins printed
in decimal are for display only. All decisions use rational arithmetic.
The second program checks the same affine data. It uses 1,035 scalar
strips and introduces a switch in 252 of them.

## Scope of verification

The certificate covers continuous regions using convexity, affine
lower bounds and inclusive splits. In particular, successful checks at
endpoints imply inequalities on intervals by the concavity argument in
Section 8. The programs check the finite inequalities and selected
algebraic identities. The geometric reduction and analytic estimates
are given in the text. There is no proof-assistant formalization.

Numerical optimization was used to find candidate tangent sites and
multipliers. On each box the negative exponentials were bounded with
chords. Approximate constrained minimization of the resulting convex
expression suggested tangent sites and nonnegative Lagrange multipliers.
When the bound was insufficient, the search subdivided a coordinate
with a large chord error. The resulting integer data are supplied so
that verification is independent of the optimizer and its convergence.
No search run is required to reproduce the proof.

## Compile the paper

With a full TeX Live installation, run the following command twice.

    pdflatex -halt-on-error -interaction=nonstopmode tetrahedral_gap_products.tex

The supplied PDF was built with pdfTeX 1.40.26. All bibliography entries
and figure code are embedded. To check the distributed files on systems
with GNU coreutils, run sha256sum -c SHA256SUMS before rebuilding.
