# Matching variance and the volume of enclosing tetrahedra

Research paper and reproducible finite proof, 11 December 2026.

For a three-dimensional convex body K, let m(K) be the smallest volume of a tetrahedron containing K. Theorem 1 places the supremum of m(K)/vol(K) in [9/2, 162/25]. The previous upper endpoint in the supplied *Weighted corners* manuscript was 72/11. The improvement is 18/275. The general lower endpoint is unchanged.

Theorem 2 proves the sharp upper bound 9/2 between the cube and its edge-tangent rhombic dodecahedron. It requires no symmetry of K. Corollary 4 allows some positive excess at the twelve edge directions. Section 9 gives a small rational obstruction to the uncompensated one-sided test at the new target.

## Files

- The paper and self-contained LaTeX source have the base name tetrahedral_matching_variance.
- The proof directory has one gzip-compressed JSON file per row of Table 1, in table order.
- verify.py checks the scalar and multivariable parts of the proof.
- audit.py is a separate implementation of the multivariable replay on the same proof data. It expands the determinant and the edge polynomial directly and uses a different exponential enclosure.
- example.py verifies the exact comparisons for Proposition 14.
- verification.txt, audit.txt and example.txt contain successful reference runs.
- SHA256SUMS covers the other files.

## Replay

Use Python 3.10 or later with assertions enabled. No third-party packages or internet access are needed. From this directory run

```sh
python3 verify.py 3
python3 audit.py 3
python3 example.py
```

The optional integer specifies the number of worker processes. Use 1 to minimize memory. Each command must exit successfully and print PASS. Both multivariable replays cover 196 initial tests and 131,476 terminal regions. The first also covers 5,073 rectangles in the endpoint estimate and 295 intervals for the power majorants. Floating-point numbers in the primary log are for display. All verification decisions use integer or rational arithmetic.

Sections 3 through 7 give the mathematical reduction. Section 8 specifies the finite proof and data format. The checkers certify those explicit inequalities. They do not formalize the geometric arguments. Numerical minimization was used only to find witnesses. Replay does not require the search program, the earlier manuscript, or any of its data.

## Integrity and typesetting

On systems with GNU coreutils, check the extracted files before rebuilding.

```sh
sha256sum -c SHA256SUMS
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_matching_variance.tex
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_matching_variance.tex
```

A full TeX Live distribution with Latin Modern, AMS packages, TikZ and pdfLaTeX suffices. The diagram and bibliography are embedded in the source. Rebuilding may change PDF metadata.
