# Preprocessing cannot defeat the latency cost of exact matrix queries

[Matrix algorithms](../README.md) · [Paper](paper.pdf) · [Source](paper.tex)

This paper proves a finite causal tensor-rank transfer, and obtains a sharp streaming work exponent conditional on the exact rectangular matrix-multiplication theorem in the supplied catalog.

## Main statements

For a real matrix varying over an open set of shape m by k, q sequential vector queries, and a deadline of b-1 additional arrivals (1 <= b <= q), even with arbitrary finite free smooth preprocessing the online work is at least

    floor(q/b) R(m,k,b) / (2 a)

on an open dense set of joint inputs, where a >= 2 is the fixed scalar gate arity and R is ordinary real matrix-multiplication tensor rank. For b=1 the stronger lower bound is q m k / a. Matching exponent upper bounds use rectangular batch multiplication.

For m=n^(u+o(1)), k=n^(v+o(1)), b=n^(beta+o(1)), q=n^(alpha+o(1)), the optimal exponent is alpha + Omega(u,v,beta) - beta. For square matrices the amortized exponent is 2-beta up to beta=1/2, then 1+1/(4 beta). For unequal positive exponents u,v, input-size amortized exponent becomes attainable at beta >= uv/|u-v|. This holds for arbitrary finite preprocessing without a memory bound in the specified real bounded-arity smooth model. The numerical law is conditional on the catalogued exponent.

The same exponent applies to scalar bilinear readouts and, for square symmetric positive-definite matrices arbitrarily close to identity, matrix-vector products, linear solves, scalar quadratic forms, Gaussian log density, and Gaussian density (the latter using exp as a real primitive). All lower bounds use twice continuously differentiable gates. For each batch, scalar bilinear readouts cost at least R(m,k,b)/(a² + 2a) gates within its window. Section 5 adapts [Study 118, Lemma 18](../../matrix-products/attention-loss/papers/attention_loss_complexity.tex) to nonlinear retained data. [Study 316](../dynamic_fault_tolerant_matrix_inverse_complexity/README.md) applies the argument to delayed determinant updates.

## Contents

- `paper.tex`, `paper.pdf`: complete proof, assumptions, significance, caveats, further questions and references.
- `latency_curves.pdf`, `make_figure.py`, `exponent_samples.csv`: publication figure and reproducible data.
- `verify.py`, `verification.txt`: standard-library exact checks of the mixed derivative decomposition, reverse gradients, symmetric inverse tangent, causal windows and rational phase law; 19,348 cases passed.
- `SOURCES.md`: exact source links, dependency and limited novelty audit.
- `Makefile`, `SHA256SUMS`: rebuild and integrity instructions.

## Reproduce

Python 3.10+ standard library for tests; matplotlib and NumPy for optional figure regeneration; pdfLaTeX with the AMS, lmodern, graphicx, booktabs, geometry, microtype, xcolor and hyperref packages for paper rebuilding.

    sha256sum -c SHA256SUMS
    python3 verify.py
    make pdf
    # optional: python3 make_figure.py

The test script verifies finite identities with exact rational arithmetic, not the imported theorem or large-scale speed. The source inspection and literature screen were targeted, not exhaustive. The paper is not independently peer-reviewed or Lean-formalized. The work model is exact real scalar computation with nonuniform exponent upper bounds; it does not resolve the Boolean OMv conjecture or give an approximate, uniform bit-complexity, or wall-clock result.
