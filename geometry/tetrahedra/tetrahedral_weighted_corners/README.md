# Weighted corners and the volume of enclosing tetrahedra

Research paper and proof data, 11 December 2026.

Let m(K) be the least volume of a tetrahedron containing a convex body K in three dimensions. The paper bounds the supremum of m(K)/vol(K) between 9/2 and 72/11. This cuts 4/33 from the previous upper bound of 20/3 in the supplied joint gap products manuscript. The general lower bound is unchanged.

An independent geometric argument proves the sharp value 9/2 for the class of affine images of bodies invariant under all coordinate permutations and sign changes. Precisely the parallelepipeds attain equality within this class.

## Read the paper

The PDF and its single LaTeX source share the base name tetrahedral_weighted_corners. The paper includes the definitions, geometric reductions, finite inequalities, certificate conventions, and references. The symmetry result requires no computation.

## Replay the finite proof

Use Python 3.10 or newer with assertions enabled. Both programs use only the standard library. In this directory run

```sh
python3 verify.py 3
python3 audit.py 3
```

The optional positive integer sets the number of worker processes. Both programs read certificate.json.gz directly. Each should exit successfully and print PASS. The reference logs are verification.txt and audit.txt. They record 126 initial affine tests and 48,046 terminal tests in nine parameter bands.

The checkers use different implementations of the polynomial and exponential estimates on the same certificate. All decisions about inequalities use integer or rational arithmetic. Decimal output in the first log is for display. The checkers verify the finite statements used in the paper. The geometric arguments and the reduction to those statements are given in the text. No numerical optimizer, external data, or earlier certificate is needed to check the result.

## Check file integrity and rebuild

Before rebuilding, the included files can be checked with `sha256sum -c SHA256SUMS`. A full TeX Live installation with pdfLaTeX and TikZ suffices to rebuild the paper.

```sh
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_weighted_corners.tex
pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_weighted_corners.tex
```

The diagram and bibliography are included in the source. PDF metadata can vary across builds.
