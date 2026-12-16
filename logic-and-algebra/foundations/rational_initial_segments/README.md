# Linear Orders with Rational Proper Initial Segments

This archive contains a self-contained paper answering the following question:

> Let eta be the order type of the rationals. Which linear orders have every nonempty proper initial segment isomorphic to eta or eta + 1, and how many such order types are there?

Allowing the code to vary only on a prescribed set gives one isomorphism type if that set is nonstationary and the full number of types if it is stationary. See the corollary after the Ulam matrix argument.

[PDF](rational_initial_segments.pdf) · [TeX](rational_initial_segments.tex) · [Other foundations papers](../README.md)

## Files

- `rational_initial_segments.tex`: complete LaTeX source, with bibliography included.
- `rational_initial_segments.pdf`: compiled paper.
- `README.md`: this file.
- `Makefile`: an optional standard LaTeX build recipe.

## Main result

In ZFC, the types of at most countable size are exactly

    0, 1, eta, eta + 1, eta + 2.

Every uncountable solution has cardinality aleph_1 and is represented by

    L_S = eta + sum_{alpha < omega_1} B_alpha(S),

where B_alpha(S) is 1 + eta if alpha is in S and eta otherwise.
Two parameter sets give isomorphic orders exactly when their symmetric
difference is nonstationary. The total number of types is 2^(aleph_1).

The empty type 0 is omitted if linear orders are required to be nonempty.
No continuum hypothesis is assumed. The proof includes the elementary
stationary-set construction that establishes the lower bound.

## Rebuilding

With a standard TeX Live or MiKTeX installation:

    latexmk -pdf -interaction=nonstopmode -halt-on-error rational_initial_segments.tex

Equivalently, run `pdflatex rational_initial_segments.tex` twice, or use
`tectonic rational_initial_segments.tex` if Tectonic and its bundle are installed.
The bibliography is embedded, so BibTeX is not required. The source uses
standard packages including Latin Modern, AMS mathematics, geometry,
microtype, booktabs, enumitem, fancyhdr, xcolor, and hyperref.

## Scope and sources

Initial segments are downward-closed subsets and may include a greatest
point. The answer is unchanged if only strict principal initial segments
are tested. All orders are sets, and the proof works in ZFC.

The classification of aleph_1-like dense orders is classical. The paper
provides full proofs and references to David Marker's expositions and
the Conway normal-form discussion in Saarinen, Vaananen, and Woodin,
*On the categoricity of complete second-order theories* (2025).

Prepared December 10, 2026.
