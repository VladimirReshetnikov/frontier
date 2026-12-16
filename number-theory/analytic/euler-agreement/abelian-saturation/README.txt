EXACT EULER-FACTOR AGREEMENT FOR ARBITRARY FINITE ABELIAN GROUPS
29 November 2026

The .tex and .pdf contain the full proof, equality classification, canceled-
degree gap, primitive example, conditional effective prime-window theorem,
and sharp error/erasure uniqueness consequences.

For X = direct sum over p,j of C_(p^a_pj), define b_p=min_j a_pj,
L=product p^b_p, M=|X|/L, and s=number of primes dividing |X|.
Then the exact minimum positive complete-factor disagreement density is
phi(L)/|X|, and its first attaining packet degree is k*=2^(s-1)M.
This solves the saturated portion of the source's arbitrary-abelian profile
question, not the full profile for degrees below k*.

The classification and natural prime density are unconditional. The finite
prime-window bound uses the explicitly stated Dirichlet-GRH analytic input.
That scale is sufficient, not asserted optimal. No general efficient decoder
or Lean formalization is claimed.

Compile twice:
  pdflatex -interaction=nonstopmode -halt-on-error abelian_saturation.tex

Check exact value histograms (requires NumPy):
  python3 check_exact_histograms.py

The output exact_histogram_results.json records an exhaustive check of
8,928,550 unordered distinct packet pairs across 19 group/degree instances,
and all 900 dual evaluations in the primitive degree-120 construction.
These integer checks verify finite examples; the paper proves the theorem.

Source: VladimirReshetnikov/ProveIt at commit
ef7dd0cf7be1ded73d26ec52e8b00e030a50c792,
Analysis/GeneralizedRiemannHypothesis/Article/sections/eul.tex.
Key labels: rec:thm:cyclic, rec:thm:psat, rec:prop:psateq, eul:sec:open.

See the top-level REVIEW_AND_SCOPE.txt for the comparison and review record.
