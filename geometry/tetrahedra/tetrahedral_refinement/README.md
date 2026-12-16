# A Smaller Universal Tetrahedral Enclosure Bound

Research note prepared for Vladimir Reshetnikov, 10 December 2026.

## Main theorem

For every compact convex body K in three-dimensional Euclidean space with nonempty interior, the minimum volume m(K) of a tetrahedron containing K satisfies

    m(K) < (67500/7673) volume(K).

Thus the universal constant obeys

    9/2 <= v_* <= 67500/7673 = 8.797080672487944741...

The stronger attached report had upper endpoint 90000/10097 = 8.913538674853917..., while the other gave 8.99992. The upper endpoint decreases by 9022500/77474281 = 0.116458002365972..., reducing the width of the stronger supplied interval by approximately 2.63865%.

The lower endpoint remains 9/2. The cube conjecture is not resolved.

## What changes in the proof

1. Four families of tilted supporting tetrahedra strengthen the previous star-enclosure constraint on normalized widths.
2. A finite facet motion tracks the direction of the functional and uses the fact that every facet of the opposite tetrahedron meets the body.
3. The resulting directional support estimate is rearranged into an ordinary Minkowski inclusion and used with standard mixed-volume monotonicity.
4. The error parameters depend on the actual opposite-enclosure scale L. A decreasing comparison function reduces the whole argument to one endpoint.
5. Four substantive rational comparisons certify the endpoint.

No numerical optimizer is needed for the theorem. The claimed contribution is a rigorous improvement over the supplied reports, without a claim of exhaustive bibliographic priority.

## Contents

- tetrahedral_refinement.tex — complete LaTeX paper, including proofs and bibliography.
- tetrahedral_refinement.pdf — compiled paper.
- verify.py — exact parameter checker; Python standard library only.
- verification.txt — recorded successful checker output.
- make_figures.py — reproducible scientific plotting script.
- figures/directional_refinement.pdf — vector figure included by the paper.
- figures/directional_refinement.png — high-resolution preview.
- figures/figure_values.json — numerical values used by the illustrative plots.
- SOURCES.md — attachment identification and primary-source access record.
- PROOF_AUDIT.md — scope and key points of the mathematical checks.
- SHA256SUMS.txt — checksums of the archive contents, excluding the checksum list.

The original attachments and third-party papers are not duplicated in this archive.

## Rebuild the paper

From this directory, with a standard TeX Live or MiKTeX installation:

    pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_refinement.tex
    pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_refinement.tex

Alternatively:

    latexmk -pdf tetrahedral_refinement.tex

The included PDF was compiled with Tectonic, which is another option:

    tectonic tetrahedral_refinement.tex

The vector figure is included, so rebuilding the PDF does not require Python packages. The source uses standard packages including amsmath, amsthm, lmodern, microtype, graphicx, booktabs, hyperref, cleveref, and fancyhdr.

## Verify the exact certificate

    python3 verify.py

All proof assertions use fractions.Fraction, including the comparison after squaring that bounds the square-root expression. Floating-point values are printed only for human-readable summaries.

The checker certifies the finite arithmetic. It does not formally verify the continuous geometric arguments, which are proved in the paper.

## Reproduce the figure

With NumPy, SciPy, and Matplotlib installed:

    python3 make_figures.py

The figure numerically evaluates explicitly defined functions. It is illustrative and is not part of the exact certificate. The endpoint inset distinguishes the plotted numerical slack from the smaller certified rational slack.

