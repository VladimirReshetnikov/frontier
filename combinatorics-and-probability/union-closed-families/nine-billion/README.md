# Strict 39 percent abundance for finite union-closed families

[Topic](../README.md) · [Comparative review](../../REVIEW.md)

1. [Nine billion members](nine_billion.pdf) · [TeX](nine_billion.tex) · [Checks](verify.py). The recursive projection onto a most frequent element and its successor supplies the base case and the entropy deficit estimate.
2. [Twenty billion members](three_coordinate.pdf) · [TeX](three_coordinate.tex) · [Rational certificate](check_entropy.py). A third coordinate refines the projection. A smallest counterexample would have entropy deficit both below 0.30834 and above it.

Both statements require a finite union-closed family with a nonempty member. The second result uses Theorem 1 and Lemmas 2–3 from the first. Compile each source twice with pdfLaTeX. Run `python check_entropy.py` for the decimal inequalities used in the second paper.

[Shared material and related papers](../../../source-manifests/bundles/union_closed_three_results/README.md) · `union_closed_three_results.zip`
