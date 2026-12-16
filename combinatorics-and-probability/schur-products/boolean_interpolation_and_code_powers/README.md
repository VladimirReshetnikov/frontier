# Random Boolean interpolation at linearly growing degree

Read **boolean_interpolation.pdf** for the theorem statements, proofs, and references. The source is **boolean_interpolation.tex**. The bounds in the paper are asymptotic as the number of input variables tends to infinity.

## Main results

- Section 1 gives the law of the space of polynomial relations at a fixed offset from the interpolation dimension.
- Sections 2 and 3 give the abstract kernel comparison and its application to polynomial evaluation. The paper gives the explicit sufficient degree bound r ≤ m/4096.
- Section 4 applies the law to unique interpolation, mean observation count, and the dimension of the coordinatewise powers of random binary codes.
- Section 5 proves the distance formula for fixed powers, growing powers, and products of independent codes under the conditions stated there.
- Section 6 treats more general subspaces and gives a family showing where that extension fails. Section 7 places the work in context and lists open questions.

## Reproduction

From this directory, compile with a LaTeX distribution containing pdfLaTeX and the packages named in the source.

    pdflatex -halt-on-error boolean_interpolation.tex
    pdflatex -halt-on-error boolean_interpolation.tex

The vector figure **cube_distance.pdf** is supplied. To regenerate it, run the following command from this directory with Python 3, NumPy, and Matplotlib installed.

    python3 plot_distance.py

The **checks** directory contains independent finite computations and their outputs. See its README for details and run instructions. The calculations illustrate the formulas and check finite identities. The asymptotic arguments are in the manuscript.

## Starting point

The source repository is Vladimir Reshetnikov's *ProveIt*, revision 261d0f2bc3ea4c75f58a8406dd3ab75f82cd89a6. The relevant source is Article/sections/cmp.tex in Analysis/GeneralizedRiemannHypothesis. It poses a higher-code-power question after its relation-space comparison and square-code result. The manuscript cites the relevant labels, the published dimension and distance questions, and the weight estimates it uses. The argument uses finite-field probability and coding theory. It is a human-readable mathematical proof. Independent peer review, formal verification, and priority beyond the literature compared in the note remain open.

The companion manuscript *Distance and rank of random Schur powers* gives the fixed-power results and logarithmic growing-degree cases across finite fields. The advances here concern linear growth in the binary case, the mean interpolation time, and the different threshold for arbitrary dense polynomial subspaces.
